module BaseObstructions

import StaticArrays: SVector
import ..PhysicalGeometries: PhysicalGeometry, IntersectionParams, child_type, find_intersection, get_intersection_params, has_inside, has_single_inside, inside_indices_eltype, intersection_type, bound_intersection_type, isinside_single
import ..PhysicalGeometries: to_property_index
import ..PhysicalGeometries: all_property_indices
import ..PhysicalGeometries: leaf_bounding_boxes
import ..PhysicalGeometries: simplify
import ..PhysicalGeometries: child_geometry
import ...InternalBoundingBoxes: InternalBoundingBox
import ...InternalBoundingBoxes
import ...Properties: GeometryLeafProperties
import ...Properties: get_value
import .....Properties: surface_density
import ..PhysicalGeometries: random_surface_positions, size_scale, distance_to_surface, _geometry_mesh, _mesh_result
import ..PhysicalGeometries: inside_sampling_per_obstruction, finalise!
import ..PhysicalGeometries: filter_bounding_box, _bounding_boxes_overlap
import ..PhysicalGeometries: number_of_leaves
import ..PhysicalGeometries: contains_mesh
import ..PhysicalGeometries: contains_repeat
import ..PhysicalGeometries: filter_bounding_box_indices, geometry_from_indices
import Distributions: Poisson
import Random: rand

abstract type BaseObstruction{N} <: PhysicalGeometry{N} end

function all_property_indices(
    geometry::BaseObstruction;
    volumes_only=false,
    sub_tree=(),
)
    isempty(sub_tree) || throw(ArgumentError(
        "sub_tree $sub_tree extends beyond base obstruction $(typeof(geometry))",
    ))
    volumes_only && !has_inside(typeof(geometry)) && return ()
    ((),)
end

contains_mesh(::Type{<:BaseObstruction}) = false
contains_repeat(::Type{<:BaseObstruction}) = false

filter_bounding_box_indices(geometry::BaseObstruction, box) =
    _bounding_boxes_overlap(InternalBoundingBox(geometry), box)
filter_bounding_box_indices(geometry::BaseObstruction, box, parent_selection::Bool) =
    parent_selection && filter_bounding_box_indices(geometry, box)
function geometry_from_indices(
    geometry::BaseObstruction, selection::Bool, ::Val{preserve_type},
) where {preserve_type}
    preserve_type || selection === true ? geometry : nothing
end

number_of_leaves(::BaseObstruction) = 1

child_geometry(geometry::BaseObstruction) = throw(ArgumentError(
    "base obstruction $(typeof(geometry)) does not have a child geometry",
))

simplify(geometry::BaseObstruction, ::Val) = geometry

function leaf_bounding_boxes(geometry::BaseObstruction{N}; inside=false) where {N}
    inside && !has_inside(typeof(geometry)) && return InternalBoundingBox{N}[]
    InternalBoundingBox(geometry)
end

function Base.show(io::IO, ::Type{T}) where {T <: BaseObstruction}
    print(io, nameof(T))
    T isa UnionAll && return
    N = isempty(T.parameters) ? Base.unwrap_unionall(supertype(T)).parameters[1] : T.parameters[1]
    print(io, "{", N, "}")
end

child_type(::Type{<:BaseObstruction}) =
    throw(ArgumentError("base obstructions do not have child geometries"))

inside_indices_eltype(::Type{<:BaseObstruction}) = Tuple{}
intersection_type(::Type{<:BaseObstruction}) = Tuple{}
finalise!(::BaseObstruction) = nothing

function bound_intersection_type(
    ::BaseObstruction, fixed_geometry, pool, property_index::Tuple,
)
    maximum(
        surface_density(
            pool,
            fixed_geometry,
            to_property_index(fixed_geometry.geometry, property_index);
            inside,
        )
        for inside in (false, true)
    ) > 0 ? Union{Tuple{}} : Union{}
end

function surface_sampling end

function _surface_density_values(fixed_geometry, pool, property_index, use_property_index)
    use_property_index || return (1.0, 1.0)
    (
        Float64(surface_density(pool, fixed_geometry, property_index; inside=true)),
        Float64(surface_density(pool, fixed_geometry, property_index; inside=false)),
    )
end

function _validate_surface_densities(inside_density, outside_density)
    all(value -> isfinite(value) && value >= 0., (inside_density, outside_density)) ||
        throw(ArgumentError("surface density must be finite and nonnegative"))
    # Each side has its own surface density, so both contribute to the total.
    total_density = inside_density + outside_density
    isfinite(total_density) || throw(ArgumentError("surface density must be finite"))
    inside_density, outside_density, total_density
end

_sample_surface_sides(inside_density, outside_density, count) =
    rand(count) .< (inside_density / (inside_density + outside_density))

include("infinite_walls.jl")
include("rounds.jl")
include("finite_cylinders.jl")
include("triangles.jl")

function random_surface_positions(
    geometry::BaseObstruction{N},
    bounding_box::InternalBoundingBoxes.InternalBoundingBox{N}, scale_density;
    include_gap=false,
    fixed_geometry=nothing,
    pool=nothing,
    property_index=(),
    use_property_index,
    kwargs...,
) where {N}
    iszero(scale_density) && return SVector{N, Float64}[], Tuple{Bool}[]

    inside_density, outside_density = _surface_density_values(
        fixed_geometry, pool, property_index, use_property_index,
    )
    inside_density, outside_density, total_density =
        _validate_surface_densities(inside_density, outside_density)
    iszero(total_density) && return SVector{N, Float64}[], Tuple{Bool}[]

    positions = surface_sampling(
        geometry, GeometryLeafProperties(total_density), scale_density,
    )
    inside = _sample_surface_sides(inside_density, outside_density, length(positions))
    return positions, [(i, ) for i in inside]
end

to_property_index(geometry::BaseObstruction, index) = ()

end
