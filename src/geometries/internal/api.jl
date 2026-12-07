"""Public operations supported by the internal geometry engine."""

import StaticArrays: SVector, SMatrix
import LinearAlgebra: I, norm, ⋅
import Bessels: besseli0x
import ....Properties: FixedPool, FixedFreePool, FixedBoundPool
import ....Properties: pool_index
import ....Properties: Property, accumulate_volume, is_volume_property, is_surface_property,
    for_free_pool, for_bound_pool, gap_value, _gap_value, volume_density, diffusivity,
    permeability, surface_density, surface_relaxivity, dwell_time_from_free,
    dwell_time_from_bound
import ..BoundingBoxes: BoundingBox
import .InternalBoundingBoxes: InternalBoundingBox
import .InternalBoundingBoxes
import .PhysicalGeometries: PhysicalGeometry, find_intersection, find_intersection_requires_inside, get_intersection_params, random_surface_positions, volume_sampling, inside_sampling, inside_sampling_per_obstruction, projected_surface_area, normal_second_moment, tortuosity_tensor, inverse_mean_free_path, inside_indices, size_scale, geometry_mesh, distance_to_surface, to_property_index, to_inside_index, all_property_indices, inside_indices_eltype, bound_intersection_type, contains_repeat, estimate_volume, estimate_surface, is_liminal
import .PhysicalGeometries.Groups: GeometryTuple, inside_indices_for_any_type
import .PhysicalGeometries.Transparents: IgnoreOverlapping
import .InsideViews: InsideView
import .PhysicalGeometries: get_intersection_params_requires_inside
import .PhysicalGeometries.Transparents: SizeScaleOverride
import .Properties: get_value, sum_values, prod_values,
    additional_product_factor
import .Susceptibility: susceptibility_off_resonance, off_resonance_gradient
import .RayGridIntersection: ray_grid_intersections

export FixedGeometry, Intersection, flip, IsInside, collision_normal,
    inside_cache_type, IgnoreOverlapping, detect_intersection, random_surface_positions, volume_sampling, inside_sampling, inside_sampling_per_obstruction, projected_surface_area, inverse_mean_free_path, geometry_mesh, distance_to_surface,
    iter_pools,
    ray_grid_intersections,
    all_property_indices,
    size_scale, SizeScaleOverride, max_timestep_sticking, max_permeability_non_inf,
    max_surface_relaxivity, min_dwell_time,
    bound_intersection_type,
    is_liminal,
    tortuosity_tensor,
    volume, surface,
    surface_label, volume_labels, inside_labels, bound_label,
    permeability_probability, max_directional_permeability_probability,
    maximum_diffusivity,
    susceptibility_off_resonance, off_resonance_gradient

"""
    FixedGeometry

The fixed representation of a user-defined geometry used by the simulation.
It contains the geometry, fixed property trees, and lookup tables needed for
geometry queries. `free_parameter_tables` and `bound_parameter_tables` hold the
corresponding pool-family tables when the geometry was fixed with
`GlobalProperties`; otherwise they are `nothing`.
"""
struct FixedGeometry{G <: PhysicalGeometry{3}, V, S, O, TF, TB}
    geometry::G
    volume::V
    surface::S
    susceptibility::O
    free_parameter_tables::TF
    bound_parameter_tables::TB
end

FixedGeometry(geometry, volume, surface, susceptibility) =
    FixedGeometry(geometry, volume, surface, susceptibility, nothing, nothing)

"""Return a tuple of indexed pool tokens for `:free`, `:bound`, or `:all` pools."""
iter_pools(family::Symbol, geometry::FixedGeometry) =
    iter_pools(Val(family), geometry)

_pool_count(parameter_tables) =
    isnothing(parameter_tables) ? 0 : length(parameter_tables.pool_names)

iter_pools(::Val{:free}, geometry::FixedGeometry) =
    ntuple(index -> FixedFreePool{index}(), _pool_count(geometry.free_parameter_tables))
iter_pools(::Val{:bound}, geometry::FixedGeometry) =
    ntuple(index -> FixedBoundPool{index}(), _pool_count(geometry.bound_parameter_tables))
iter_pools(::Val{:all}, geometry::FixedGeometry) =
    (iter_pools(Val(:free), geometry)..., iter_pools(Val(:bound), geometry)...)

"""
    all_geometry_ids(fixed_geometry, index::Tuple)
    all_geometry_ids(fixed_geometry, indices::AbstractVector{<:Tuple})

Return the source obstruction IDs associated with one or more property paths.

An index may identify a property-tree subtree, in which case all IDs below that
path are returned.
"""
all_geometry_ids(geometry::FixedGeometry, index::Tuple) =
    Set{Tuple{UInt, Int}}(
        value
        for property_index in all_property_indices(
            geometry.geometry; sub_tree=index,
        )
        for value in (first(Properties.get_value(
            geometry.surface.geometry_id, property_index, nothing,
        )),)
        if !isnothing(value)
    )

function all_geometry_ids(geometry::FixedGeometry, indices::AbstractVector{<:Tuple})
    ids = Set{Tuple{UInt, Int}}()
    for index in indices
        union!(ids, all_geometry_ids(geometry, index))
    end
    ids
end

"""Return the source obstruction identity for a property path in a fixed geometry."""
geometry_id(geometry::FixedGeometry, property_index::Tuple) =
    first(Properties.get_value(geometry.surface.geometry_id, property_index, nothing))

"""Return the finite public bounding box of a fixed geometry."""
function BoundingBox(geometry::FixedGeometry)
    box = InternalBoundingBox(geometry.geometry)
    BoundingBox(InternalBoundingBoxes.lower(box), InternalBoundingBoxes.upper(box))
end

inside_cache_type(geometry::FixedGeometry) = Vector{inside_indices_eltype(typeof(geometry.geometry))}

"""Maximum volume density including the extracellular default and local geometry values."""
function _maximum_volume_density(geometry::FixedGeometry, pool::FixedFreePool)
    maximum_density = volume_density(pool, geometry, IsInside(nothing))
    for index in all_property_indices(geometry.geometry; volumes_only=true)
        maximum_density = max(
            maximum_density,
            volume_density(pool, geometry, index; inside=true),
        )
    end
    maximum_density
end

"""Whether the extracellular default and every local volume density are one."""
function _all_volume_densities_one(geometry::FixedGeometry, pool::FixedFreePool)
    isone(volume_density(pool, geometry, IsInside(nothing))) || return false
    all(
        isone(volume_density(pool, geometry, index; inside=true))
        for index in all_property_indices(geometry.geometry; volumes_only=true)
    )
end

is_liminal(geometry::FixedGeometry) = is_liminal(typeof(geometry.geometry))

inverse_mean_free_path(geometry::FixedGeometry, direction::SVector{3, Float64}) =
    inverse_mean_free_path(geometry.geometry, direction)

function volume_sampling(
    fixed_geometry::FixedGeometry,
    pool::FixedFreePool,
    bounding_box::InternalBoundingBox{3},
    sample_density::Number,
    ; no_deproject=false,
)
    pool_density = _maximum_volume_density(fixed_geometry, pool)
    density_indices = all_property_indices(
        fixed_geometry.geometry; volumes_only=true,
    )
    density_values = (
        volume_density(pool, fixed_geometry, index; inside=true)
        for index in density_indices
    )
    if _all_volume_densities_one(fixed_geometry, pool) &&
       all(==(1.), density_values)
        return volume_sampling(
            fixed_geometry.geometry, bounding_box, sample_density;
            no_deproject,
        )
    end

    initial_density_scale = max(
        1., pool_density, maximum(density_values; init=pool_density),
    )
    volume_sampling(
        fixed_geometry.geometry,
        bounding_box,
        sample_density;
        no_deproject,
        density_at_inside=inside -> volume_density(pool, fixed_geometry, IsInside(inside)),
        initial_density_scale,
    )
end

volume_sampling(
    geometry::FixedGeometry,
    pool::FixedFreePool,
    bounding_box::BoundingBox,
    sample_density::Number;
    no_deproject=false,
) = volume_sampling(
    geometry,
    pool,
    InternalBoundingBox(bounding_box),
    sample_density;
    no_deproject,
)

volume_sampling(::FixedGeometry, ::InternalBoundingBox{3}, ::Number; kwargs...) =
    throw(ArgumentError("volume_sampling requires an explicit free pool"))
volume_sampling(::FixedGeometry, ::BoundingBox, ::Number; kwargs...) =
    throw(ArgumentError("volume_sampling requires an explicit free pool"))

function inside_sampling(geometry::FixedGeometry, pool::FixedFreePool, density::Number; kwargs...)
    density_at_inside = inside -> volume_density(pool, geometry, IsInside(inside))
    pool_density = _maximum_volume_density(geometry, pool)
    density_indices = all_property_indices(geometry.geometry; volumes_only=true)
    density_values = (
        volume_density(pool, geometry, index; inside=true)
        for index in density_indices
    )
    initial_density_scale = max(
        1., pool_density, maximum(density_values; init=pool_density),
    )
    inside_sampling(
        geometry.geometry,
        density;
        density_at_inside,
        initial_density_scale,
        kwargs...,
    )
end

inside_sampling(::FixedGeometry, ::Number; kwargs...) =
    throw(ArgumentError("inside_sampling requires an explicit free pool"))

# A fixed geometry represents one user geometry unless it is a tuple of groups.
Base.length(geometry::FixedGeometry) =
    geometry.geometry isa GeometryTuple ? length(geometry.geometry) : 1

function bound_intersection_type(geometry::FixedGeometry)
    indices_types = Any[]
    for pool in iter_pools(Val(:bound), geometry)
        pool_indices_type = bound_intersection_type(
            geometry.geometry, geometry, pool, (),
        )
        pool_indices_type === Union{} && continue
        append!(indices_types, pool_indices_type isa Union ?
            Base.uniontypes(pool_indices_type) : (pool_indices_type,))
    end
    isempty(indices_types) && return Union{}

    Union{
        (
            Intersection{
                index_type,
                Core.Compiler.return_type(
                    to_property_index,
                    Tuple{typeof(geometry.geometry), index_type},
                ),
            }
            for index_type in unique(indices_types)
        )...
    }
end

distance_to_surface(geometry::FixedGeometry, position::SVector{3, Float64}) =
    distance_to_surface(geometry.geometry, position)


function Base.show(io::IO, geometry::FixedGeometry)
    print(io, "fixed(")
    show(io, typeof(geometry.geometry))
    print(io, ")")
end

"""
    Intersection(distance, indices, property_indices, normal, inside, hit_gap)

Intersection between a path and a physical geometry. 

- `distance` is normalized to the path from start (0) to destination (1) 
- `indices` is a tuple containing any information required to find the obstruction of the intersection again, excluding `inside` and `distance`
- `normal` is the normal of the surface hit by the collision
- `inside` is whether the surface got hit on the "inside" of the obstruction (arbitrarily defined for some obstructions such as infinite walls)
- `hit_gap` is whether the collision actually hit something that represents a gap in the obstruction. In that case the spin will be left through unaltered except for an update to whether it is inside/outside of that obstruction.
"""
struct Intersection{T, PT}
    distance::Float64
    indices::T
    property_indices::PT
    normal::SVector{3, Float64}
    inside::Bool
    hit_gap::Bool
end

"""
    surface_label(fixed_geometry, collision)

Return the optional compartment assigned to the obstruction at `collision`.
"""
surface_label(fixed_geometry::FixedGeometry, collision::Intersection) =
    first(Properties.get_value(
        fixed_geometry.surface.compartment, collision.property_indices, nothing,
    ))

function bound_label(fixed_geometry::FixedGeometry, surface_index::Tuple)
    cell = first(Properties.get_value(fixed_geometry.surface.cell, surface_index, nothing))
    compartment = first(Properties.get_value(
        fixed_geometry.surface.compartment, surface_index, nothing,
    ))
    layer = hasproperty(fixed_geometry.surface, :layer) ?
        first(Properties.get_value(fixed_geometry.surface.layer, surface_index, nothing)) :
        nothing
    (; cell, compartment, layer)
end

bound_label(fixed_geometry::FixedGeometry, collision::Intersection) =
    bound_label(fixed_geometry, collision.property_indices)

"""
    flip(intersection)

Flip an intersection to the opposite side of its surface while preserving its
distance, obstruction indices, property indices, and gap state.
"""
function flip(intersection::Intersection{T, PT}) where {T, PT}
    Intersection{T, PT}(
        intersection.distance,
        intersection.indices,
        intersection.property_indices,
        -intersection.normal,
        !intersection.inside,
        intersection.hit_gap,
    )
end


"""
    detect_intersection(fixed_geometry, start, dest, previous_intersection=nothing) -> Optional[Intersection]

Finds the closest intersection between `start` and `dest` with `fixed_geometry`.

If no intersection is found, `nothing` is returned instead.
`previous_intersection` represents the intersection that just finished, which should not be immediately returned again. `isinside` optionally supplies the particle's cached obstruction indices to geometry wrappers.
"""
function detect_intersection(fixed_geometry::FixedGeometry, start::SVector{3, Float64}, dest::SVector{3, Float64}, previous_intersection=nothing, isinside=nothing)
    length(fixed_geometry) == 0 && return nothing
    inside_view = isnothing(isinside) ? nothing : InsideView(isinside)
    full_indices = find_intersection(
        fixed_geometry.geometry,
        start,
        dest,
        isnothing(previous_intersection) ?
        nothing :
        (previous_intersection.indices..., previous_intersection.inside, previous_intersection.distance),
        find_intersection_requires_inside(typeof(fixed_geometry.geometry)) === Val(true) ? inside_view : nothing,
    )
    if isnothing(full_indices)
        return nothing
    end
    params_inside = get_intersection_params_requires_inside(typeof(fixed_geometry.geometry)) === Val(true) ? inside_view : nothing
    params = get_intersection_params(fixed_geometry.geometry, start, dest, full_indices, params_inside)
    inside = full_indices[end - 1]
    distance = full_indices[end]
    indices = full_indices[1:end - 2]
    property_indices = to_property_index(fixed_geometry.geometry, indices)
    return Intersection{typeof(indices), typeof(property_indices)}(
        distance,
        indices,
        property_indices,
        params.normal,
        inside,
        params.hit_gap
    )
end



"""
    IsInside

Identifies which obstructions this position/spin is inside of.
Use `Base.length` to get the number of obstructions.
"""
struct IsInside{T, P}
    inside_of::T
    property_indices::P
end

IsInside(indices) = IsInside(indices, nothing)

"""
    volume_labels(fixed_geometry, inside)

Return the set of non-`nothing` compartments for the volumes containing `inside`.
"""
function volume_labels(fixed_geometry::FixedGeometry, inside::IsInside)
    property_indices = if !isnothing(inside.property_indices)
        inside.property_indices
    elseif !isnothing(inside.inside_of)
        sorted_property_indices(fixed_geometry, inside.inside_of)
    else
        ()
    end
    labels = Set{Symbol}()
    for index in property_indices
        label = first(Properties.get_value(fixed_geometry.volume.compartment, index, nothing))
        isnothing(label) || push!(labels, label)
    end
    labels
end

function inside_labels(fixed_geometry::FixedGeometry, inside_indices)
    property_indices = sorted_property_indices(fixed_geometry, inside_indices)
    labels = map(property_indices) do index
        cell = first(Properties.get_value(fixed_geometry.volume.cell, index, nothing))
        compartment = first(Properties.get_value(
            fixed_geometry.volume.compartment, index, nothing,
        ))
        layer = hasproperty(fixed_geometry.volume, :layer) ?
            first(Properties.get_value(fixed_geometry.volume.layer, index, nothing)) :
            nothing
        (; cell, compartment, layer)
    end
    tables = fixed_geometry.free_parameter_tables
    isnothing(tables) && (tables = fixed_geometry.bound_parameter_tables)
    isnothing(tables) && return labels

    priority = Dict(label => i for (i, label) in enumerate(tables.volume_labels))
    sort!(labels; by=label -> priority[
        (label.cell, label.compartment, label.layer)
    ], alg=Base.Sort.MergeSort)
    labels
end

inside_labels(fixed_geometry::FixedGeometry, inside::IsInside) =
    inside_labels(fixed_geometry, inside.inside_of)

function property_cache_type(geometry::FixedGeometry)
    index_type = inside_indices_eltype(typeof(geometry.geometry))
    index_type === Union{} && return Vector{Tuple{}}
    Vector{Core.Compiler.return_type(to_property_index, Tuple{typeof(geometry.geometry), index_type})}
end

function update_property_indices!(properties, geometry::FixedGeometry, indices)
    empty!(properties)
    for index in indices
        push!(properties, to_property_index(geometry.geometry, index))
    end
    sort!(properties)
end

function sorted_property_indices(geometry::FixedGeometry, indices)
    update_property_indices!(property_cache_type(geometry)(), geometry, indices)
end

"""Accumulate a volume property over the obstructions containing `inside`."""
function accumulate_value(
    accumulator,
    properties::Properties.GeometryProperties,
    geometry::FixedGeometry,
    inside::IsInside,
    pool::Union{FixedPool, Symbol},
)
    property_indices = isnothing(inside.inside_of) ? () :
        isnothing(inside.property_indices) ?
            sorted_property_indices(geometry, inside.inside_of) : inside.property_indices
    accumulator === (+) && return sum_values(properties, property_indices, pool)
    accumulator === (*) && return prod_values(properties, property_indices, pool)
    throw(ArgumentError("unsupported volume-property accumulator: $accumulator"))
end

"""Look up a surface property at a collision for the supplied fixed pool."""
function get_value(
    properties::Properties.GeometryProperties,
    collision::Intersection,
    pool::FixedPool,
)
    first(Properties.get_value(properties, collision.property_indices, pool))
end

_family_tables(geometry::FixedGeometry, ::Val{:free}) = geometry.free_parameter_tables
_family_tables(geometry::FixedGeometry, ::Val{:bound}) = geometry.bound_parameter_tables

function _family_global_default(geometry::FixedGeometry, inside::IsInside, family::Symbol)
    tables = _family_tables(geometry, Val(family))
    isnothing(tables) && return nothing
    indices = isnothing(inside.inside_of) ? () :
        isnothing(inside.property_indices) ?
            sorted_property_indices(geometry, inside.inside_of) : inside.property_indices
    if isempty(indices)
        return tables.extracellular
    end
    index_tree = family === :free ? geometry.volume.free_index : geometry.volume.bound_index
    table_index = minimum(first(Properties.get_value(index_tree, index, nothing)) for index in indices)
    tables.volume[table_index]
end

function (prop::Property{name})(
    family::Symbol,
    geometry::FixedGeometry,
    inside::IsInside,
    collision=nothing,
) where {name}
    family in (:free, :bound) || throw(ArgumentError("pool family must be :free or :bound"))
    isnothing(collision) || throw(ArgumentError(
        "family-wide property lookup is only supported for volume properties",
    ))
    is_volume_property(prop) || throw(ArgumentError(
        "Cannot retrieve surface property $name without providing a collision",
    ))
    base_values = _family_global_default(geometry, inside, family)
    isnothing(base_values) && throw(ArgumentError(
        "family-wide property lookup requires GlobalParameterTables",
    ))
    base = map(value -> getproperty(value, name), base_values)
    accumulator = accumulate_volume(prop)
    isnothing(accumulator) && return base
    volume_name = name === :diffusivity ? :relative_diffusivity : name
    local_values = accumulate_value(
        accumulator, getproperty(geometry.volume, volume_name), geometry, inside, family,
    )
    if local_values isa Number
        return map(value -> accumulator(value, local_values), base)
    end
    accumulator.(base, local_values)
end

function _replace_optional_components(
    base::SVector{N, T},
    override::SVector{N, Union{Nothing, T}},
) where {N, T}
    SVector{N, T}(ntuple(i -> something(override[i], base[i]), N))
end
_replace_optional_components(_, override) = override

_global_parameter_table(geometry::FixedGeometry, pool::FixedFreePool) =
    (geometry.free_parameter_tables, pool_index(pool))
_global_parameter_table(geometry::FixedGeometry, pool::FixedBoundPool) =
    (geometry.bound_parameter_tables, pool_index(pool))

function _global_default_value(
    pool::FixedPool,
    geometry::FixedGeometry,
    inside::IsInside,
    ::Nothing
)
    tables, pool_index = _global_parameter_table(geometry, pool)
    isnothing(tables) && return pool
    
    property_indices = isnothing(inside.inside_of) ? () :
        isnothing(inside.property_indices) ?
            sorted_property_indices(geometry, inside.inside_of) :
            inside.property_indices
    if isempty(property_indices)
        return tables.extracellular[pool_index]
    end
    index_tree = pool isa FixedFreePool ? geometry.volume.free_index : geometry.volume.bound_index
    table_index = minimum(
        first(Properties.get_value(index_tree, property_index, nothing))
        for property_index in property_indices
    )
    return tables.volume[table_index][pool_index]
end

function _global_default_value(
    pool::FixedPool,
    geometry::FixedGeometry,
    ::IsInside,
    collision,
)
    tables, pool_index = _global_parameter_table(geometry, pool)
    isnothing(tables) && return pool

    index_tree = pool isa FixedFreePool ? geometry.surface.free_indices : geometry.surface.bound_indices
    table_indices = first(Properties.get_value(
        index_tree, collision.property_indices, nothing,
    ))
    table_index = table_indices[collision.inside ? 2 : 1]
    tables.surface[table_index][pool_index]
end

function (prop::Property{name})(
    pool::FixedPool,
    geometry::FixedGeometry,
    inside::IsInside,
    collision=nothing,
) where {name}
    retrieve_surface = !isnothing(collision)
    if !retrieve_surface && !is_volume_property(prop)
        throw(ArgumentError(
            "Cannot retrieve surface property $name without providing a collision",
        ))
    end
    if retrieve_surface && !is_surface_property(prop)
        throw(ArgumentError(
            "Cannot retrieve volume property $name when a collision is provided",
        ))
    end
    if retrieve_surface && pool isa FixedFreePool && for_bound_pool(prop) && for_free_pool(prop)
        throw(ArgumentError(
            "Bound-state surface MRI properties cannot be queried with a free-pool collision",
        ))
    end
    if retrieve_surface && collision.hit_gap
        is_surface_property(prop) || throw(ArgumentError(
            "Cannot retrieve volume property $name for a gap",
        ))
        return gap_value(prop, geometry)
    end

    base = getproperty(
        _global_default_value(pool, geometry, inside, collision),
        name,
    )
    accumulator = accumulate_volume(prop)
    volume_name = name === :diffusivity ? :relative_diffusivity : name
    after_volume = isnothing(accumulator) ? base : accumulator(
        base,
        accumulate_value(
            accumulator, getproperty(geometry.volume, volume_name), geometry, inside, pool,
        ),
    )
    retrieve_surface || return after_volume

    surface_value = get_value(getproperty(geometry.surface, name), collision, pool)
    if isnothing(surface_value)
        return isnothing(accumulator) ? base : after_volume
    end
    surface_value = _replace_optional_components(base, surface_value)
    if isnothing(accumulator)
        return surface_value
    end
    accumulator(after_volume, surface_value)
end

function gap_value(prop::Property, geometry::FixedGeometry)
    free_count = _pool_count(geometry.free_parameter_tables)
    bound_count = _pool_count(geometry.bound_parameter_tables)
    _gap_value(prop, Val(free_count), Val(bound_count))
end

function (prop::Property)(
    pool::FixedPool,
    geometry::FixedGeometry,
    property_index::Tuple;
    inside::Bool=true,
)
    inside_context = inside ? IsInside(property_index, (property_index,)) :
        IsInside(nothing)
    if is_surface_property(prop)
        collision = Intersection(
            0.,
            property_index,
            property_index,
            zero(SVector{3, Float64}),
            inside,
            false,
        )
        return prop(pool, geometry, inside_context, collision)
    end
    prop(pool, geometry, inside_context)
end

(::Property{:diffusivity})(::FixedBoundPool, ::FixedGeometry, ::IsInside, collision=nothing) = 0.

Base.length(inside::IsInside) = length(inside.inside_of)


"""
    collision_normal(intersection)

Returns the normal of the intersection.
"""
collision_normal(intersection::Intersection) = intersection.normal

"""
    isinside_fixed(geometry, position[, intersection])

Return the obstruction indices containing `position`. 

An intersection may be provided when the particle is already attached or is currently hitting a surface.
"""
function isinside_fixed(
    geometry::FixedGeometry,
    position::SVector{3, Float64},
    intersection=nothing,
)
    length(geometry) == 0 && return IsInside(SVector{0, Union{}}(), Tuple{}[])
    as_vec = inside_indices_for_any_type(geometry.geometry, position, intersection)
    IsInside(as_vec, sorted_property_indices(geometry, as_vec))
end

isinside_fixed(geometry::FixedGeometry, position::SVector{3, Float64}, intersection::Intersection) =
    isinside_fixed(geometry, position, (intersection.indices..., intersection.inside, intersection.distance))


function _filter_to_box(positions, values, bounding_box)
    keep = [all(position .>= InternalBoundingBoxes.lower(bounding_box)) &&
        all(position .<= InternalBoundingBoxes.upper(bounding_box)) for position in positions]
    positions[keep], values[keep]
end

function random_surface_positions(
    fixed_geometry::FixedGeometry,
    pool::FixedBoundPool,
    bounding_box::InternalBoundingBox{3},
    sample_density::Number;
    include_gap=false,
    kwargs...,
)
    all_positions, all_indices = random_surface_positions(
        fixed_geometry.geometry,
        bounding_box,
        sample_density;
        include_gap,
        fixed_geometry, pool, property_index=(), use_property_index=true,
        kwargs...,
    )
    
    positions, indices = _filter_to_box(all_positions, all_indices, bounding_box)
    intersections = map(positions, indices) do pos, full_index
        inside = full_index[end]
        index = full_index[1:end - 1]
        params = get_intersection_params(fixed_geometry.geometry, pos, pos, (full_index..., 0.))
        property_index = to_property_index(fixed_geometry.geometry, index)
        return Intersection{typeof(index), typeof(property_index)}(
            0.,
            index,
            property_index,
            params.normal,
            inside,
            params.hit_gap
        )
    end
    return (positions, intersections)
end

function volume(fixed_geometry::FixedGeometry; bounding_box=nothing, kwargs...)
    contains_repeat(typeof(fixed_geometry.geometry)) &&
        throw(ArgumentError("Monte Carlo volume estimates do not support repeating geometries"))
    geometry = fixed_geometry.geometry
    isnothing(bounding_box) ?
        estimate_volume(geometry; kwargs...) :
        estimate_volume(geometry; bounding_box=InternalBoundingBox(bounding_box), kwargs...)
end

"""
    surface(fixed_geometry; bounding_box=nothing, outer=false, kwargs...)

Estimate the total surface area of a fixed geometry using Monte Carlo sampling.
When `outer=true`, only surfaces exposed to the outside of the union of the
geometry's obstructions are included. Enclosed surfaces, such as the inner
surface of an annulus, are excluded. Both sides of retained boundary surfaces
remain represented by the samples.
"""
function surface(fixed_geometry::FixedGeometry; bounding_box=nothing, outer=false, kwargs...)
    contains_repeat(typeof(fixed_geometry.geometry)) &&
        throw(ArgumentError("Monte Carlo surface estimates do not support repeating geometries"))
    geometry = fixed_geometry.geometry
    estimate = isnothing(bounding_box) ?
        estimate_surface(geometry; outer, kwargs...) :
        estimate_surface(geometry; bounding_box=InternalBoundingBox(bounding_box), outer, kwargs...)
    estimate.area
end

function random_surface_positions(
    geometry::FixedGeometry,
    pool::FixedBoundPool,
    bounding_box::BoundingBox,
    sample_density::Number;
    include_gap=false,
    kwargs...,
)
    random_surface_positions(
        geometry, pool, InternalBoundingBox(bounding_box), sample_density;
        include_gap, kwargs...,
    )
end

random_surface_positions(::FixedGeometry, ::InternalBoundingBox{3}, ::Number; kwargs...) =
    throw(ArgumentError("random_surface_positions requires an explicit bound pool"))
random_surface_positions(::FixedGeometry, ::BoundingBox, ::Number; kwargs...) =
    throw(ArgumentError("random_surface_positions requires an explicit bound pool"))

"""
    geometry_mesh(geometry)

Return render-ready mesh data for `geometry`.
"""
function geometry_mesh(geometry::FixedGeometry; bounding_box=nothing, kwargs...)
    bounding_box = bounding_box isa BoundingBox ? InternalBoundingBox(bounding_box) : bounding_box
    geometry_mesh(geometry.geometry; bounding_box, kwargs...)
end

function geometry_mesh(geometry::FixedGeometry, bounding_box::BoundingBox; kwargs...)
    geometry_mesh(geometry; bounding_box=InternalBoundingBox(bounding_box), kwargs...)
end

function geometry_mesh(geometry::PhysicalGeometry, bounding_box::BoundingBox; kwargs...)
    geometry_mesh(geometry; bounding_box=InternalBoundingBox(bounding_box), kwargs...)
end

"""Return the smallest relevant obstruction size in `geometry`."""
size_scale(geometry::FixedGeometry) = size_scale(geometry.geometry)

"""
    stick_rate_coefficient(surface_density, dwell_time, diffusivity, volume_density)

Return the coefficient `C` in the finite-step sticking probability
`1 - exp(-C * sqrt(timestep))`, using the local free-pool diffusivity and
volume density. `surface_density` is the density on the colliding side of the
surface.
"""
function stick_rate_coefficient(surface_density, dwell_time, diffusivity, volume_density)
    isnothing(surface_density) && (surface_density = 0.)
    isnothing(dwell_time) && (dwell_time = 0.)
    if iszero(surface_density)
        return 0.
    elseif isinf(dwell_time)
        return 0.
    elseif iszero(dwell_time)
        error("Cannot have a dwell time of zero for any surface containing bound spins.")
    end

    if iszero(diffusivity) || iszero(volume_density)
        throw(ArgumentError(
            "Cannot balance magnetisation transfer with positive surface density, finite dwell time, " *
            "and zero free-pool diffusivity or volume density.",
        ))
    end

    surface_density * sqrt(π) /
        (dwell_time * volume_density * sqrt(diffusivity))
end

function _extracellular_parameters(geometry::FixedGeometry, pool::FixedPool)
    tables, pool_index = _global_parameter_table(geometry, pool)
    tables.extracellular[pool_index]
end

"""Return the largest timestep permitted by local-pool surface-sticking constraints."""
function max_timestep_sticking(geometry::FixedGeometry, scaling)
    max_coefficient = 0.
    free_pools = iter_pools(Val(:free), geometry)
    bound_pools = iter_pools(Val(:bound), geometry)
    (isempty(free_pools) || isempty(bound_pools)) && return Inf

    indices = all_property_indices(geometry.geometry)
    for index in indices, inside in (false, true), pool in free_pools
        local_diffusivity = diffusivity(pool, geometry, index; inside)
        local_volume_density = volume_density(pool, geometry, index; inside)
        reference = _extracellular_parameters(geometry, pool)
        dwell_times = dwell_time_from_free(pool, geometry, index; inside)
        reference_coefficient = 0.
        local_coefficient = 0.
        for bound_pool in bound_pools
            density = surface_density(bound_pool, geometry, index; inside)
            bound_index = pool_index(bound_pool)
            dwell = dwell_times[bound_index]
            reference_coefficient += stick_rate_coefficient(
                density, dwell, reference.diffusivity, reference.volume_density,
            )
            local_coefficient += stick_rate_coefficient(
                density, dwell, local_diffusivity, local_volume_density,
            )
        end
        max_coefficient = max(
            max_coefficient, reference_coefficient, local_coefficient,
        )
    end
    iszero(max_coefficient) && return Inf
    scaling / max_coefficient^2
end

"""Return the largest finite permeability in `geometry`, or zero if absent."""
function max_permeability_non_inf(geometry::FixedGeometry)
    maximum_permeability = 0.
    for index in all_property_indices(geometry.geometry),
        inside in (false, true),
        pool in iter_pools(Val(:free), geometry)
        value = permeability(pool, geometry, index; inside)
        isinf(value) || (maximum_permeability = max(maximum_permeability, value))
    end
    maximum_permeability
end

"""Return the largest surface-relaxation value in `geometry`."""
function max_surface_relaxivity(geometry::FixedGeometry)
    maximum_relaxivity = 0.
    for index in all_property_indices(geometry.geometry),
        inside in (false, true),
        pool in iter_pools(Val(:free), geometry)
        maximum_relaxivity = max(
            maximum_relaxivity,
            surface_relaxivity(pool, geometry, index; inside),
        )
    end
    maximum_relaxivity
end

"""Return the smallest effective bound-pool residence time where density is nonzero."""
function min_dwell_time(geometry::FixedGeometry)
    minimum_dwell_time = Inf
    for index in all_property_indices(geometry.geometry),
        inside in (false, true),
        pool in iter_pools(Val(:bound), geometry)
        density = surface_density(pool, geometry, index; inside)
        dwell_times = dwell_time_from_bound(pool, geometry, index; inside)
        iszero(density) && continue
        total_release_rate = sum(dwell_times) do dwell_time
            iszero(dwell_time) ? Inf : isinf(dwell_time) ? 0. : inv(dwell_time)
        end
        effective_dwell_time = isinf(total_release_rate) ? 0. :
            iszero(total_release_rate) ? Inf : inv(total_release_rate)
        minimum_dwell_time = min(minimum_dwell_time, effective_dwell_time)
    end
    minimum_dwell_time
end

function tortuosity_tensor(
    geometry::FixedGeometry,
    inside::IsInside,
)
    if is_liminal(geometry) && isempty(inside.inside_of)
        transform = geometry.geometry.tortuosity_transform[]
        return transform * transform
    end
    SMatrix{3, 3, Float64, 9}(I)
end

function tortuosity_transform(
    geometry::FixedGeometry,
    inside::IsInside,
)
    if is_liminal(geometry) && isempty(inside.inside_of)
        return geometry.geometry.tortuosity_transform[]
    end
    SMatrix{3, 3, Float64, 9}(I)
end

"""Return the direction-specific probability of passing through a collision."""
function permeability_probability(
    geometry::FixedGeometry,
    intersection::Intersection,
    inside::IsInside,
    timestep::Number,
    pool::FixedFreePool,
    surface_permeability::Number,
)
    normed_rate = sqrt(timestep) * surface_permeability
    base_probability = isinf(normed_rate) ? 1. :
        1. - besseli0x(normed_rate)
    iszero(base_probability) && return 0.

    hit_volume = to_inside_index(geometry.geometry, intersection.indices)
    isnothing(hit_volume) && return base_probability

    density_factor = additional_product_factor(
        geometry.volume.volume_density,
        hit_volume,
        inside.inside_of,
        index -> to_property_index(geometry.geometry, index),
        pool,
    )
    diffusivity_factor = additional_product_factor(
        geometry.volume.relative_diffusivity,
        hit_volume,
        inside.inside_of,
        index -> to_property_index(geometry.geometry, index),
        pool,
    )
    if iszero(density_factor) || iszero(diffusivity_factor) ||
       !isfinite(density_factor) || !isfinite(diffusivity_factor)
        throw(ArgumentError(
            "A permeable surface cannot connect a zero-density or zero-diffusivity pool; " *
            "make the complete boundary impermeable.",
        ))
    end

    activity_ratio = density_factor * sqrt(diffusivity_factor)
    perfectly_permeable = intersection.hit_gap || isinf(normed_rate)
    if perfectly_permeable 
        if !isapprox(activity_ratio, 1.; rtol=1e-12, atol=1e-12)
            throw(ArgumentError(
                "A perfectly permeable surface or gap requires equal volume_density * " *
                "sqrt(relative_diffusivity) on both sides.",
            ))
        end
        return 1.
    end

    probability = base_probability * sqrt(density_factor * sqrt(diffusivity_factor))
    probability > 1 && throw(ArgumentError(
        "Permeability pass probability exceeds 1; the timestep is too large " *
        "to model permeability accurately.",
    ))
    probability
end

"""Return the largest directional pass probability and its surface parameters."""
function max_directional_permeability_probability(geometry::FixedGeometry, timestep::Number)
    maximum_probability = 0.
    maximum_permeability = 0.
    maximum_factor = 1.

    for index in all_property_indices(geometry.geometry), pool in iter_pools(Val(:free), geometry)
        inside_activity = volume_density(
            pool, geometry, index; inside=true,
        ) * sqrt(diffusivity(pool, geometry, index; inside=true))
        outside_activity = volume_density(
            pool, geometry, index; inside=false,
        ) * sqrt(diffusivity(pool, geometry, index; inside=false))
        activity_ratio = inside_activity / outside_activity
        factor = iszero(activity_ratio) || !isfinite(activity_ratio) ?
            Inf : sqrt(max(activity_ratio, inv(activity_ratio)))

        for inside in (false, true)
            surface_permeability = permeability(pool, geometry, index; inside)
            iszero(surface_permeability) && continue
            (surface_permeability >= 0 && !isnan(surface_permeability)) ||
                throw(ArgumentError("permeability values must be nonnegative"))

            if iszero(activity_ratio) || !isfinite(activity_ratio)
                isinf(surface_permeability) && isapprox(activity_ratio, 1.; rtol=1e-12, atol=1e-12) && continue
                throw(ArgumentError(
                    "A permeable surface cannot connect a zero-density or zero-diffusivity pool; " *
                    "make the complete boundary impermeable.",
                ))
            end

            if isinf(surface_permeability)
                isapprox(activity_ratio, 1.; rtol=1e-12, atol=1e-12) || throw(ArgumentError(
                    "A perfectly permeable surface requires equal volume_density * " *
                    "sqrt(relative_diffusivity) on both sides.",
                ))
                continue
            end

            normed_rate = sqrt(timestep) * surface_permeability
            base_probability = 1. - besseli0x(normed_rate)
            probability = base_probability * factor
            if probability > maximum_probability
                maximum_probability = probability
                maximum_permeability = surface_permeability
                maximum_factor = factor
            end
        end
    end

    (
        probability=maximum_probability,
        permeability=maximum_permeability,
        factor=maximum_factor,
    )
end

"""Return the largest absolute diffusivity across extracellular and local volume states."""
function maximum_diffusivity(geometry::FixedGeometry)
    maximum_value = 0.
    indices = all_property_indices(geometry.geometry; volumes_only=true)
    for pool in iter_pools(Val(:free), geometry)
        maximum_value = max(
            maximum_value,
            diffusivity(pool, geometry, IsInside(nothing)),
        )
        for index in indices
            maximum_value = max(
                maximum_value,
                diffusivity(pool, geometry, index; inside=true),
            )
        end
    end
    maximum_value
end

"""Return susceptibility-induced off-resonance for `geometry`."""
function susceptibility_off_resonance(
    geometry::FixedGeometry,
    position::SVector{3, Float64},
    previous_hit=nothing,
    isinside=nothing,
)
    susceptibility_off_resonance(
        geometry.susceptibility, position, previous_hit, isinside,
    )
end

"""Return the maximum susceptibility off-resonance gradient in `geometry`."""
function off_resonance_gradient(geometry::FixedGeometry, B0)
    off_resonance_gradient(geometry.susceptibility, B0)
end
