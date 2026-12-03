module Transparents

import StaticArrays: SVector
import ..PhysicalGeometries: PhysicalGeometry, IntersectionParams, child_type, find_intersection, find_intersection_requires_inside, get_child, get_intersection_params, get_intersection_params_requires_inside, has_inside, has_single_inside, inside_indices_eltype, intersection_type, bound_intersection_type, isinside_single, inside_indices, InternalBoundingBox, size_scale, to_inside_index, to_property_index
import ..PhysicalGeometries: random_surface_positions, _geometry_mesh
import ..PhysicalGeometries: inside_sampling_per_obstruction
import ..PhysicalGeometries: leaf_bounding_boxes
import ..PhysicalGeometries: filter_bounding_box
import ..PhysicalGeometries: number_of_leaves
import ..PhysicalGeometries: contains_mesh
import ..PhysicalGeometries: contains_repeat
import ..PhysicalGeometries: filter_bounding_box_indices, geometry_from_indices
import ..PhysicalGeometries: distance_to_surface
import ..PhysicalGeometries: simplify, rewrap, rewrap_extracted_wrapper, has_equivalent_wrapper
import ..PhysicalGeometries: child_geometry, finalise!
import ..PhysicalGeometries: all_property_indices
import ...Properties: GeometryProperties
import ...InsideViews: has_other

abstract type Transparent{N, P <: PhysicalGeometry{N}} <: PhysicalGeometry{N} end

function all_property_indices(wrapper::Transparent; volumes_only=false, sub_tree=())
    all_property_indices(wrapper.geometry; volumes_only, sub_tree)
end

contains_mesh(::Type{<:Transparent{N, P}}) where {N, P} = contains_mesh(P)
contains_repeat(::Type{<:Transparent{N, P}}) where {N, P} = contains_repeat(P)

filter_bounding_box_indices(wrapper::Transparent, box) =
    filter_bounding_box_indices(child_geometry(wrapper), box)
filter_bounding_box_indices(wrapper::Transparent, box, selection) =
    filter_bounding_box_indices(child_geometry(wrapper), box, selection)
function geometry_from_indices(wrapper::Transparent, selection, ::Val{preserve_type}) where {preserve_type}
    original_child = child_geometry(wrapper)
    child = geometry_from_indices(original_child, selection, Val(preserve_type))
    isnothing(child) && !preserve_type && return nothing
    child === original_child ? wrapper : rewrap(wrapper, child)
end
inside_sampling_per_obstruction(wrapper::Transparent, density::Real, rng; kwargs...) =
    inside_sampling_per_obstruction(
        child_geometry(wrapper), density, rng; kwargs...,
    )

get_intersection_params_requires_inside(::Type{<:Transparent{N, P}}) where {N, P} =
    get_intersection_params_requires_inside(P)

"""Treat intersections inside another obstruction as gaps.

`K` is the number of vector/tuple group levels this wrapper has been extracted
through. For `K > 0`, gap detection only considers other inside regions sharing
the same first `K` non-repeat indices, preserving the scope of the original
wrapper placement.
"""
struct IgnoreOverlapping{N, P <: PhysicalGeometry{N}, K} <: Transparent{N, P}
    geometry::P
end

IgnoreOverlapping(geometry::P) where {N, P<:PhysicalGeometry{N}} =
    IgnoreOverlapping{N, P, 0}(geometry)

has_equivalent_wrapper(::IgnoreOverlapping{N, P, K}, ::IgnoreOverlapping{N, Q, K}) where {N, P, Q, K} = true

get_intersection_params_requires_inside(::Type{<:IgnoreOverlapping}) = Val(true)

function Base.show(io::IO, ::Type{T}) where {T <: Transparent}
    print(io, nameof(T))
    T isa UnionAll && return
    print(io, "{")
    for index in T.parameters[3:end]
        show(io, index)
        print(io, ", ")
    end
    show(io, T.parameters[2])
    print(io, "}")
end

child_type(::Type{<:Transparent{N, P}}) where {N, P} = P
inside_indices_eltype(::Type{<:Transparent{N, P}}) where {N, P} = inside_indices_eltype(P)
intersection_type(::Type{<:Transparent{N, P}}) where {N, P} = intersection_type(P)
bound_intersection_type(wrapper::Transparent, density) =
    bound_intersection_type(child_geometry(wrapper), density)

bound_intersection_type(
    wrapper::Transparent, fixed_geometry, pool, property_index::Tuple,
) = bound_intersection_type(
    child_geometry(wrapper), fixed_geometry, pool, property_index,
)

struct SizeScaleOverride{N, P <: PhysicalGeometry{N}} <: Transparent{N, P}
    geometry::P
    size_scale::Float64
end

function SizeScaleOverride(geometry::P, size_scale::Real) where {N, P <: PhysicalGeometry{N}}
    size_scale > 0 || throw(ArgumentError("size_scale must be positive"))
    SizeScaleOverride{N, P}(geometry, Float64(size_scale))
end

child_geometry(wrapper::Transparent) = wrapper.geometry
number_of_leaves(wrapper::Transparent) = number_of_leaves(child_geometry(wrapper))

finalise!(wrapper::Transparent) = finalise!(child_geometry(wrapper))

function simplify(wrapper::Transparent, pass::Val)
    geometry = simplify(child_geometry(wrapper), pass)
    geometry === child_geometry(wrapper) ? wrapper : rewrap(wrapper, geometry)
end

rewrap(wrapper::IgnoreOverlapping{N, P, K}, geometry::PhysicalGeometry{N}) where {N, P, K} =
    IgnoreOverlapping{N, typeof(geometry), K}(geometry)

function rewrap_extracted_wrapper(
    reference::IgnoreOverlapping{N, P, K},
    references::Union{AbstractVector, Tuple},
    geometry::PhysicalGeometry{N},
) where {N, P, K}
    all(wrapper -> has_equivalent_wrapper(reference, wrapper), references) ||
        throw(ArgumentError("cannot extract IgnoreOverlapping wrappers with different scopes"))
    IgnoreOverlapping{N, typeof(geometry), K + 1}(geometry)
end
rewrap(wrapper::SizeScaleOverride{N}, geometry::PhysicalGeometry{N}) where {N} =
    SizeScaleOverride(geometry, wrapper.size_scale)
has_equivalent_wrapper(first::SizeScaleOverride{N}, second::SizeScaleOverride{N}) where {N} =
    first.size_scale == second.size_scale

leaf_bounding_boxes(wrapper::Transparent; inside=false) =
    leaf_bounding_boxes(child_geometry(wrapper); inside)
distance_to_surface(wrapper::Transparent, position) =
    distance_to_surface(child_geometry(wrapper), position)

has_inside(::Type{<:Transparent{N, P}}) where {N, P} = has_inside(P)
has_single_inside(::Type{<:Transparent{N, P}}) where {N, P} = has_single_inside(P)
InternalBoundingBox(wrapper::Transparent; kwargs...) =
    InternalBoundingBox(child_geometry(wrapper); kwargs...)

inside_indices(
    wrapper::Transparent{N},
    position::SVector{N, Float64},
    intersection=nothing,
    ; no_deproject=false,
    kwargs...,
) where {N} = inside_indices(
    child_geometry(wrapper), position, intersection; no_deproject, kwargs...
)

isinside_single(
    wrapper::Transparent{N},
    position::SVector{N, Float64},
    previous_intersection=nothing,
    ; no_deproject=false,
    kwargs...,
) where {N} = isinside_single(
    child_geometry(wrapper), position, previous_intersection;
    no_deproject, kwargs...
)

function find_intersection(
    wrapper::Transparent{N},
    start::SVector{N, Float64},
    destination::SVector{N, Float64},
    previous_hit=nothing,
    inside=nothing,
    candidate::Union{Nothing, Tuple}=nothing,
) where {N}
    find_intersection(child_geometry(wrapper), start, destination, previous_hit, inside, candidate)
end

find_intersection_requires_inside(::Type{<:Transparent{N, P}}) where {N, P} =
    find_intersection_requires_inside(P)

get_child(wrapper::Transparent, indices) = (child_geometry(wrapper), indices)

function get_intersection_params(
    wrapper::IgnoreOverlapping{N, P, K},
    start::SVector{N, Float64},
    destination::SVector{N, Float64},
    indices::Tuple,
    isinside=nothing,
) where {N, P, K}
    result = get_intersection_params(
        child_geometry(wrapper),
        start,
        destination,
        indices,
        isinside,
    )
    collision_indices = indices[1:(end - 2)]
    obstruction_indices = to_inside_index(child_geometry(wrapper), collision_indices)
    overlapping = !isnothing(obstruction_indices) && _has_scoped_other(
        Val(K), child_geometry(wrapper), isinside, obstruction_indices,
    )
    IntersectionParams{N}(result.inside, result.normal, result.hit_gap || overlapping)
end

size_scale(wrapper::SizeScaleOverride) = wrapper.size_scale
size_scale(wrapper::Transparent) = size_scale(child_geometry(wrapper))

function random_surface_positions(
    wrapper::Transparent{N},
    density::GeometryProperties,
    bounding_box::InternalBoundingBox{N},
    scale_density;
    include_gap=false,
    kwargs...,
) where {N}
    random_surface_positions(
        child_geometry(wrapper), density, bounding_box, scale_density;
        include_gap, kwargs...,
    )
end

function random_surface_positions(
    wrapper::IgnoreOverlapping{N, P, K},
    density::GeometryProperties,
    bounding_box::InternalBoundingBox{N},
    scale_density;
    include_gap=false,
    kwargs...,
) where {N, P, K}
    geometry = child_geometry(wrapper)
    positions, indices = random_surface_positions(
        geometry, density, bounding_box, scale_density; include_gap, kwargs...,
    )
    inside_indices_at(position) = has_single_inside(typeof(geometry)) ?
        (isinside_single(geometry, position) ? [()] : Tuple{}[]) :
        inside_indices(geometry, position)
    keep = [if K == 0
        # Retain the legacy surface-path comparison when no group was lifted.
        all(inside_index == index[1:(end - 1)] for inside_index in inside_indices_at(position))
    else
        obstruction_indices = to_inside_index(geometry, index[1:(end - 1)])
        isnothing(obstruction_indices) || !_has_scoped_other(
            Val(K), geometry, inside_indices_at(position), obstruction_indices,
        )
    end for (position, index) in zip(positions, indices)]
    positions[keep], indices[keep]
end

# Preserve the original, allocation-free comparison when no group wrapper has
# been extracted. Lifted wrappers compare prefixes after removing repeat indices.
_has_scoped_other(::Val{0}, geometry, inside, obstruction_indices) =
    has_other(inside, obstruction_indices)

function _has_scoped_other(::Val{K}, geometry, inside, obstruction_indices) where {K}
    obstruction_property_index = to_property_index(geometry, obstruction_indices)
    (isnothing(obstruction_property_index) || length(obstruction_property_index) < K) && return false
    obstruction_prefix = _index_prefix(obstruction_property_index, K)
    for inside_index in inside
        property_index = to_property_index(geometry, inside_index)
        (isnothing(property_index) || length(property_index) < K) && continue
        property_index == obstruction_property_index && continue
        _index_prefix(property_index, K) == obstruction_prefix && return true
    end
    false
end

_index_prefix(index::Tuple, count::Int) = index[1:min(count, length(index))]

_geometry_mesh(wrapper::Transparent; kwargs...) = _geometry_mesh(child_geometry(wrapper); kwargs...)

end
