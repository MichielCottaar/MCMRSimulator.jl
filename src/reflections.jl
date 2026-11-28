"""Collision and movement state for diffusing spins."""
module Reflections

import StaticArrays: SVector
import LinearAlgebra: ⋅, norm
import ..Geometries.Internal: FixedGeometry, Intersection, bound_intersection_type, flip

"""
    Reflection

State carried by a spin while it is reflecting from or bound to a surface.
`Reflection{Nothing}` is a local movement checkpoint for free-to-free pool
exchange; it records the same movement history without a surface intersection.

`diffusivity_time_moved` is the accumulated sum of diffusivity times free-motion
duration, and `distance_moved` is the corresponding accumulated physical path
length. Time spent bound to the surface contributes to neither value.
"""
struct Reflection{I<:Union{Nothing, Intersection}}
    intersection::I
    inside::Bool
    direction::SVector{3, Float64}
    ratio_displaced::Float64
    diffusivity_time_moved::Float64
    distance_moved::Float64
end

"""Return the concrete union of reflection states supported by `geometry`."""
function possible_reflection_types(geometry::FixedGeometry)
    intersection_types = bound_intersection_type(geometry)
    intersection_types === Union{} && return Nothing

    types = intersection_types isa Union ? Base.uniontypes(intersection_types) : (intersection_types,)
    Union{Nothing, (Reflection{I} for I in types)...}
end

"""
    Reflection(collision, direction, ratio_displaced, diffusivity_time_moved,
               distance_moved, permeable=false; ignore_reflection=false)

Create the reflection state following a collision. `direction` is the incoming
displacement vector; it is reflected about the collision normal unless the spin
passes through or reflection is ignored. A permeable collision is flipped to
represent the destination side.
"""
function Reflection(
    collision::Intersection,
    direction::SVector{3},
    ratio_displaced,
    diffusivity_time_moved,
    distance_moved,
    permeable=false;
    ignore_reflection=false,
)
    updated_collision = permeable ? flip(collision) : collision
    if permeable || ignore_reflection
        reflection_direction = direction
    else
        reflection_direction =
            -2 * (collision.normal ⋅ direction) * collision.normal /
            norm(collision.normal)^2 + direction
    end
    inside = updated_collision.inside

    normalized_direction = reflection_direction / norm(reflection_direction)
    Reflection{typeof(updated_collision)}(
        updated_collision,
        inside,
        normalized_direction,
        ratio_displaced,
        diffusivity_time_moved,
        distance_moved,
    )
end

"""
    Reflection(geometry_index, obstruction_index, inside, direction,
               ratio_displaced, diffusivity_time_moved, distance_moved)

Temporary compatibility constructor for surface samplers that provide flat
geometry and obstruction indices instead of an `Intersection`.
"""
function Reflection(
    geometry_index::Integer,
    obstruction_index::Integer,
    inside::Bool,
    direction::SVector{3},
    ratio_displaced,
    diffusivity_time_moved,
    distance_moved,
)
    indices = (geometry_index, obstruction_index)
    collision = Intersection(0., indices, indices, zero(SVector{3, Float64}), inside, false)
    Reflection(collision, inside, direction, ratio_displaced, diffusivity_time_moved, distance_moved)
end

"""Return whether `reflection` or the supplied collision represents a hit."""
has_intersection(reflection::Reflection) = !isnothing(reflection.intersection)
has_intersection(intersection::Intersection) = true
has_intersection(::Nothing) = false

"""Return the indices of the surface hit by `reflection`, or `()` if absent."""
has_hit(reflection::Reflection) = isnothing(reflection.intersection) ? () : reflection.intersection.indices
has_hit(::Nothing) = ()

"""Return the intersection stored in `reflection`."""
previous_hit(reflection::Reflection) = reflection.intersection
previous_hit(::Nothing) = nothing

"""
    direction(reflection, new_time, diffusivity)

Return the displacement along the stored reflection direction for `new_time`
of free motion at `diffusivity`. The accumulated diffusivity-time and distance
already travelled are accounted for when determining the remaining step length.
"""
function direction(reflection::Reflection, new_time, diffusivity)
    displacement_size =
        reflection.ratio_displaced *
        sqrt(2 * (reflection.diffusivity_time_moved + diffusivity * new_time)) -
        reflection.distance_moved
    @assert displacement_size > 0
    reflection.direction * displacement_size
end

end
