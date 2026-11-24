"""Public operations supported by the internal geometry engine."""

import StaticArrays: SVector, SMatrix
import LinearAlgebra: I, norm, ⋅
import Bessels: besseli0x
import ....MolecularPoolsConfig: FixedMolecularPools, FixedPool, FixedFreePool, FixedBoundPool
import ..BoundingBoxes: BoundingBox
import .InternalBoundingBoxes: InternalBoundingBox
import .InternalBoundingBoxes
import .PhysicalGeometries: PhysicalGeometry, find_intersection, find_intersection_requires_inside, get_intersection_params, random_surface_positions, volume_sampling, inside_sampling, inside_sampling_per_obstruction, projected_surface_area, normal_second_moment, tortuosity_tensor, inverse_mean_free_path, inside_indices, size_scale, geometry_mesh, distance_to_surface, to_property_index, to_inside_index, inside_indices_eltype, bound_intersection_type, contains_repeat, estimate_volume, estimate_surface, is_liminal
import .PhysicalGeometries.Groups: GeometryTuple, inside_indices_for_any_type
import .PhysicalGeometries.Transparents: IgnoreOverlapping
import .InsideViews: InsideView
import .PhysicalGeometries: get_intersection_params_requires_inside
import .PhysicalGeometries.Transparents: SizeScaleOverride
import .Properties: all_property_values, get_value, sum_values, prod_values,
    additional_product_factor
import .Susceptibility: susceptibility_off_resonance, off_resonance_gradient
import .RayGridIntersection: ray_grid_intersections

export FixedGeometry, Intersection, flip, IsInside, collision_normal,
    inside_cache_type, IgnoreOverlapping, detect_intersection, random_surface_positions, volume_sampling, inside_sampling, inside_sampling_per_obstruction, projected_surface_area, inverse_mean_free_path, geometry_mesh, distance_to_surface,
    ray_grid_intersections,
    size_scale, SizeScaleOverride, max_timestep_sticking, max_permeability_non_inf,
    max_surface_relaxation, min_dwell_time,
    bound_intersection_type,
    is_liminal,
    tortuosity_tensor,
    volume, surface,
    permeability, permeability_probability, max_directional_permeability_probability,
    surface_relaxation, surface_density, dwell_time, dwell_time_from_free, dwell_time_from_bound,
    R1, R2, off_resonance, relative_diffusivity, volume_density,
    maximum_relative_diffusivity,
    additional_relative_diffusivity_factor, additional_volume_density_factor,
    susceptibility_off_resonance, off_resonance_gradient

"""
    FixedGeometry

The fixed representation of a user-defined geometry used by the simulation.
It contains the geometry and all fixed state needed for geometry queries.
"""
struct FixedGeometry{G <: PhysicalGeometry{3}, V, S, O, M <: FixedMolecularPools}
    geometry::G
    volume::V
    surface::S
    susceptibility::O
    molecular_pools::M
end

"""
    all_geometry_ids(fixed_geometry, index::Tuple)
    all_geometry_ids(fixed_geometry, indices::AbstractVector{<:Tuple})

Return the source obstruction IDs associated with one or more property paths.

An index may identify a property-tree subtree, in which case all IDs below that
path are returned.
"""
all_geometry_ids(geometry::FixedGeometry, index::Tuple) =
    Properties.get_all_values(geometry.surface.geometry_id, index)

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

function _first_free_pool(geometry::FixedGeometry)
    isempty(geometry.molecular_pools.free) && throw(ArgumentError(
        "This geometry has no free molecular pool",
    ))
    first(geometry.molecular_pools.free)
end

is_liminal(geometry::FixedGeometry) = is_liminal(typeof(geometry.geometry))

inverse_mean_free_path(geometry::FixedGeometry, direction::SVector{3, Float64}) =
    inverse_mean_free_path(geometry.geometry, direction)

function volume_sampling(
    fixed_geometry::FixedGeometry,
    bounding_box::InternalBoundingBox{3},
    sample_density::Number,
    ; no_deproject=false,
)
    pool = _first_free_pool(fixed_geometry)
    pool_density = isnothing(pool.density) ? 1. : pool.density
    density_properties = fixed_geometry.volume.volume_density
    if isone(pool_density) && all(==(1.), all_property_values(density_properties))
        return volume_sampling(
            fixed_geometry.geometry, bounding_box, sample_density;
            no_deproject,
        )
    end

    initial_density_scale = max(
        1., pool_density * maximum(all_property_values(density_properties); init=1.),
    )
    volume_sampling(
        fixed_geometry.geometry,
        bounding_box,
        sample_density;
        no_deproject,
        density_at_inside=inside -> volume_density(fixed_geometry, IsInside(inside), pool),
        initial_density_scale,
    )
end

volume_sampling(
    geometry::FixedGeometry,
    bounding_box::BoundingBox,
    volume_density::Number;
    no_deproject=false,
) = volume_sampling(
    geometry,
    InternalBoundingBox(bounding_box),
    volume_density;
    no_deproject,
)

function inside_sampling(geometry::FixedGeometry, density::Number; kwargs...)
    pool = _first_free_pool(geometry)
    density_properties = geometry.volume.volume_density
    density_at_inside = inside -> volume_density(geometry, IsInside(inside), pool)
    pool_density = isnothing(pool.density) ? 1. : pool.density
    initial_density_scale = max(
        1., pool_density * maximum(all_property_values(density_properties); init=1.),
    )
    inside_sampling(
        geometry.geometry,
        density;
        density_at_inside,
        initial_density_scale,
        kwargs...,
    )
end

# A fixed geometry represents one user geometry unless it is a tuple of groups.
Base.length(geometry::FixedGeometry) =
    geometry.geometry isa GeometryTuple ? length(geometry.geometry) : 1

function bound_intersection_type(geometry::FixedGeometry)
    indices_type = bound_intersection_type(
        geometry.geometry,
        geometry.surface.density,
    )
    indices_type === Union{} && return Union{}

    index_types = indices_type isa Union ? Base.uniontypes(indices_type) : (indices_type,)
    Union{
        (
            Intersection{
                index_type,
                Core.Compiler.return_type(
                    to_property_index,
                    Tuple{typeof(geometry.geometry), index_type},
                ),
            }
            for index_type in index_types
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
    bounding_box::InternalBoundingBox{3},
    volume_density::Number;
    include_gap=false,
    kwargs...,
)
    all_positions, all_indices = random_surface_positions(
        fixed_geometry.geometry,
        fixed_geometry.surface.density,
        bounding_box,
        volume_density;
         include_gap, kwargs...,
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
    bounding_box::BoundingBox,
    volume_density::Number;
    include_gap=false,
    kwargs...,
)
    random_surface_positions(
        geometry, InternalBoundingBox(bounding_box), volume_density;
        include_gap, kwargs...,
    )
end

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
volume density.
"""
function stick_rate_coefficient(surface_density, dwell_time, diffusivity, volume_density)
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
        (2 * dwell_time * volume_density * sqrt(diffusivity))
end

"""Return the largest timestep permitted by local-pool surface-sticking constraints."""
function max_timestep_sticking(geometry::FixedGeometry, diffusivity::Number, scaling)
    max_coefficient = 0.
    surface_properties = all_property_values(
        geometry.surface.density, geometry.surface.dwell_time,
    )
    volume_properties = all_property_values(
        geometry.volume.volume_density, geometry.volume.relative_diffusivity,
    )
    for pool in geometry.molecular_pools.free
        pool_diffusivity = isnothing(pool.diffusivity) ? diffusivity : pool.diffusivity
        pool_density = isnothing(pool.density) ? 1. : pool.density
        for (density, dwell) in surface_properties, (volume_density, relative_diffusivity) in volume_properties
            # Check both the reference-water state and the pool-specific local state.
            max_coefficient = max(
                max_coefficient,
                stick_rate_coefficient(density, dwell, pool_diffusivity, 1.),
                stick_rate_coefficient(
                    density,
                    dwell,
                    pool_diffusivity * relative_diffusivity,
                    pool_density * volume_density,
                ),
            )
        end
    end
    iszero(max_coefficient) && return Inf
    scaling / max_coefficient^2
end

"""Return the largest finite permeability in `geometry`, or zero if absent."""
function max_permeability_non_inf(geometry::FixedGeometry)
    values = (value for value in all_property_values(geometry.surface.permeability) if !isinf(value))
    maximum(values; init=0.)
end

"""Return the largest surface-relaxation value in `geometry`."""
function max_surface_relaxation(geometry::FixedGeometry)
    maximum(all_property_values(geometry.surface.surface_relaxation); init=0.)
end

"""Return the smallest dwell time in `geometry` when a bound pool exists."""
function min_dwell_time(geometry::FixedGeometry)
    dwell_times = (
        dwell
        for (density, dwell) in all_property_values(
            geometry.surface.density,
            geometry.surface.dwell_time,
        )
        if !iszero(density)
    )
    minimum(dwell_times; init=Inf)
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

"""Return the permeability associated with a collision state and free pool."""
function permeability(geometry::FixedGeometry, intersection::Intersection, pool::FixedFreePool)
    intersection.hit_gap && return Inf
    first(get_value(geometry.surface.permeability, intersection.property_indices, pool))
end

"""Return the direction-specific probability of passing through a collision."""
function permeability_probability(
    geometry::FixedGeometry,
    intersection::Intersection,
    inside::IsInside,
    timestep::Number,
    pool::FixedFreePool,
)
    normed_rate = sqrt(timestep) * permeability(geometry, intersection, pool)
    base_probability = isinf(normed_rate) ? 1. :
        1. - besseli0x(normed_rate)
    iszero(base_probability) && return 0.

    hit_volume = to_inside_index(geometry.geometry, intersection.indices)
    isnothing(hit_volume) && return base_probability

    density_factor = additional_volume_density_factor(
        geometry, hit_volume, inside.inside_of,
        pool,
    )
    diffusivity_factor = additional_relative_diffusivity_factor(
        geometry, hit_volume, inside.inside_of,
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

    for (surface_permeability, density_factor, diffusivity_factor) in all_property_values(
        geometry.surface.permeability,
        geometry.volume.volume_density,
        geometry.volume.relative_diffusivity,
    )
        iszero(surface_permeability) && continue
        (surface_permeability >= 0 && !isnan(surface_permeability)) ||
            throw(ArgumentError("permeability values must be nonnegative"))

        activity_ratio = density_factor * sqrt(diffusivity_factor)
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

        factor = sqrt(max(activity_ratio, inv(activity_ratio)))
        normed_rate = sqrt(timestep) * surface_permeability
        base_probability = 1. - besseli0x(normed_rate)
        probability = base_probability * factor
        if probability > maximum_probability
            maximum_probability = probability
            maximum_permeability = surface_permeability
            maximum_factor = factor
        end
    end

    (
        probability=maximum_probability,
        permeability=maximum_permeability,
        factor=maximum_factor,
    )
end

"""Return the collision-relaxation value for a free pool."""
function surface_relaxation(geometry::FixedGeometry, intersection::Intersection, pool::FixedFreePool)
    intersection.hit_gap && return 0.
    first(get_value(geometry.surface.surface_relaxation, intersection.property_indices, pool))
end

"""Return the target bound-pool density associated with a collision state."""
function surface_density(geometry::FixedGeometry, intersection::Intersection, pool::FixedBoundPool)
    intersection.hit_gap && return 0.
    first(get_value(geometry.surface.density, intersection.property_indices, pool))
end

"""Return the dwell-time value associated with a collision state."""
function dwell_time(geometry::FixedGeometry, intersection::Intersection)
    intersection.hit_gap && return 0.
    first(get_value(geometry.surface.dwell_time, intersection.property_indices, nothing))
end

function dwell_time_from_free(geometry::FixedGeometry, intersection::Intersection, pool::FixedFreePool)
    intersection.hit_gap && return SVector{length(geometry.molecular_pools.bound), Float64}(ntuple(_ -> 0., length(geometry.molecular_pools.bound)))
    first(get_value(geometry.surface.dwell_time_from_free, intersection.property_indices, pool))
end

function dwell_time_from_bound(geometry::FixedGeometry, intersection::Intersection, pool::FixedBoundPool)
    intersection.hit_gap && return SVector{length(geometry.molecular_pools.free), Float64}(ntuple(_ -> 0., length(geometry.molecular_pools.free)))
    first(get_value(geometry.surface.dwell_time_from_bound, intersection.property_indices, pool))
end

for symbol in (:relative_diffusivity, :volume_density)
    additional_factor = Symbol(:additional_, symbol, :_factor)
    @eval begin
        """Return the product of the active volume factors, counting each shared leaf once."""
        function $symbol(geometry::FixedGeometry, inside::IsInside, pool::FixedFreePool)
            pool_density = isnothing(pool.density) ? 1. : pool.density
            # Geometries without enclosed volumes use `Nothing` for their inside cache.
            isnothing(inside.inside_of) && return pool_density
            property_indices = isnothing(inside.property_indices) ?
                sorted_property_indices(geometry, inside.inside_of) : inside.property_indices
            pool_density * prod_values(geometry.volume.$symbol, property_indices, pool)
        end

        function $symbol(geometry::FixedGeometry, position::SVector{3, Float64}, pool::FixedFreePool)
            $symbol(geometry, isinside_fixed(geometry, position), pool)
        end

        """Return the factor contributed by entering or leaving the hit volume."""
        function $additional_factor(
            geometry::FixedGeometry,
            hit_volume::Tuple,
            already_inside,
            pool::FixedFreePool,
        )
            additional_product_factor(
                geometry.volume.$symbol,
                hit_volume,
                already_inside,
                index -> to_property_index(geometry.geometry, index),
                pool,
            )
        end
    end
end

"""Return the largest relative-diffusivity leaf, or one if all are below one."""
maximum_relative_diffusivity(geometry::FixedGeometry) = max(
    1., maximum(all_property_values(geometry.volume.relative_diffusivity); init=1.),
)

# Generate the shared volume-plus-surface lookup for MRI properties.
for symbol in (:R1, :R2, :off_resonance)
    @eval begin
        function $symbol(
            geometry::FixedGeometry,
            inside::IsInside,
            pool::P,
            intersection=nothing,
        ) where {P<:FixedPool}
            property_indices = isnothing(inside.property_indices) ?
                sorted_property_indices(geometry, inside.inside_of) : inside.property_indices
            volume = sum_values(geometry.volume.$symbol, property_indices, pool)
            surface = isnothing(intersection) || pool isa FixedFreePool ? 0.0 :
                first(get_value(geometry.surface.$symbol, intersection.property_indices, pool))
            volume + surface
        end

        function $symbol(
            geometry::FixedGeometry,
            position::SVector{3, Float64},
            pool::P,
            intersection=nothing,
        ) where {P<:FixedPool}
            $symbol(geometry, isinside_fixed(geometry, position, intersection), pool, intersection)
        end
    end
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
