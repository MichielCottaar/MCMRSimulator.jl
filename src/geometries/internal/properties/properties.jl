"""MRI-property storage and lookup for physical geometries."""
module Properties

"""
MRI properties assigned to obstructions or groups of obstructions of type `S`.
"""
abstract type GeometryProperties{S} end

Base.eltype(::GeometryProperties{S}) where {S} = S

struct GeometryLeafProperties{S} <: GeometryProperties{S}
    value :: S
end

struct GeometryVectorProperties{S, G<:GeometryProperties{S}} <: GeometryProperties{S}
    properties::Vector{G}
end

struct GeometryTupleProperties{S, P<:Tuple} <: GeometryProperties{S}
    properties::P
end

function _as_properties(value)
    value isa GeometryProperties && return value
    GeometryLeafProperties(value)
end

function GeometryVectorProperties(properties::AbstractVector)
    children = [_as_properties(property) for property in properties]
    isempty(children) && throw(ArgumentError("cannot infer a property type from an empty vector"))
    G = typeof(children[1])
    S = eltype(children[1])
    isconcretetype(S) || throw(ArgumentError("property type must be concrete"))
    all(typeof(property) === G for property in children) ||
        throw(ArgumentError("all vector children must have the same concrete type"))
    all(eltype(property) === S for property in children) ||
        throw(ArgumentError("all property children must have the same concrete type"))
    GeometryVectorProperties{S, G}(G[children...])
end

function GeometryTupleProperties(properties::Tuple)
    children = map(_as_properties, properties)
    isempty(children) && throw(ArgumentError("cannot infer a property type from an empty tuple"))
    S = eltype(children[1])
    isconcretetype(S) || throw(ArgumentError("property type must be concrete"))
    all(eltype(property) === S for property in children) ||
        throw(ArgumentError("all property children must have the same concrete type"))
    properties = Tuple(children)
    GeometryTupleProperties{S, typeof(properties)}(properties)
end

"""Build the property-tree node storing source obstruction IDs."""
function geometry_id_properties(ids::AbstractVector)
    isempty(ids) && return GeometryVectorProperties{Tuple{UInt, Int}, GeometryLeafProperties{Tuple{UInt, Int}}}(
        GeometryLeafProperties{Tuple{UInt, Int}}[],
    )
    GeometryVectorProperties([GeometryLeafProperties(id) for id in ids])
end

"""Return the property value and the path consumed before reaching its scalar leaf."""
function get_value(property, ::Tuple)
    property, ()
end

get_value(properties::GeometryLeafProperties, ::Tuple) = (properties.value, ())

function get_value(properties::GeometryProperties, index::Tuple)
    isempty(index) && throw(ArgumentError("property index is empty for a nested property"))
    child_index = index[1]
    value, consumed = get_value(properties.properties[child_index], Base.tail(index))
    value, (child_index, consumed...)
end

"""Return all property values matching the specific index"""
function get_all_values(properties::GeometryProperties{S}, index::Tuple) where {S}
    if isempty(index)
        return Set{S}(all_property_values(properties))
    end
    child_index = index[1]
    return get_all_values(properties.properties[child_index], index[2:end])
end

get_all_values(properties::GeometryLeafProperties{S}, ::Tuple) where {S} = Set{S}((properties.value, ))

"""Sum each distinct property-tree leaf once, assuming that the `indices` are ordered."""
function sum_values(properties::GeometryProperties, indices)
    total = zero(eltype(properties))
    previous = nothing
    for index in indices
        value, consumed = get_value(properties, index)
        if consumed == previous
            continue
        end
        previous = consumed
        total += value
    end
    total
end

"""
    additional_product_factor(properties, hit_volume, already_inside, to_property_index)

Returns the factor by which the value or `properties` would change if entering/leaving the `hit_volume`.

If `hit_volume` is in `already_inside` this is the factor when leaving, otherwise while entering.
This is the factor change assuming that the properties are combined multiplicatively like for diffusivity or volume density (i.e., those using `prod_values`).

Arguments:
- `hit_volume`: inside (not property!) index of the volume corresponding to the the surface element that just got hit
- `already_inside`: inside indices corresponding to the volume that the spin is already inside of
- `to_property_index`: maps an inside index to the matching property-tree index
"""
function additional_product_factor(
    properties::GeometryProperties,
    hit_volume::Tuple,
    already_inside,
    to_property_index,
)
    property_index = to_property_index(hit_volume)
    isnothing(property_index) && return one(eltype(properties))
    value, consumed = get_value(properties, property_index)
    inside_hit_volume = false
    for other_index in already_inside
        if other_index == hit_volume
            inside_hit_volume = true
            continue # this is not one of the other indices
        end
        other_property_index = to_property_index(other_index)
        isnothing(other_property_index) && continue
        _, other_consumed = get_value(properties, other_property_index)
        consumed == other_consumed && return one(value)
    end
    if inside_hit_volume
        return inv(value)
    else
        return value
    end
end

"""Multiply each distinct property-tree leaf once, assuming that the `indices` are ordered."""
function prod_values(properties::GeometryProperties, indices)
    total = one(eltype(properties))
    previous = nothing
    for index in indices
        value, consumed = get_value(properties, index)
        if consumed == previous
            continue
        end
        previous = consumed
        total *= value
    end
    total
end

function _all_property_values(properties::Tuple)
    all(property -> property isa GeometryLeafProperties, properties) && return (
        length(properties) == 1 ? properties[1].value : Tuple(property.value for property in properties)
        for _ in 1:1
    )

    if all(property -> property isa GeometryVectorProperties || property isa GeometryLeafProperties, properties)
        vector_properties = filter(property -> property isa GeometryVectorProperties, properties)
        length_properties = length(first(vector_properties).properties)
        all(length(property.properties) == length_properties for property in vector_properties) ||
            throw(ArgumentError("property vector structures must have matching lengths"))
        return Iterators.flatten(
            (
                _all_property_values(Tuple(
                    property isa GeometryLeafProperties ? property : property.properties[index]
                    for property in properties
                ))
                for index in 1:length_properties
            ),
        )
    end

    if all(property -> property isa GeometryTupleProperties || property isa GeometryLeafProperties, properties)
        tuple_properties = filter(property -> property isa GeometryTupleProperties, properties)
        length_properties = length(first(tuple_properties).properties)
        all(length(property.properties) == length_properties for property in tuple_properties) ||
            throw(ArgumentError("property tuple structures must have matching lengths"))
        return Iterators.flatten(
            (
                _all_property_values(Tuple(
                    property isa GeometryLeafProperties ? property : property.properties[index]
                    for property in properties
                ))
                for index in 1:length_properties
            ),
        )
    end

    throw(ArgumentError("property structures must match, apart from scalar leaves"))
end

"""
    all_property_values(properties...)

Iterate over all scalar values in one or more nested geometry properties. Scalar
leaves broadcast over nested properties, while non-leaf structures must match.
"""
function all_property_values(properties::GeometryProperties...)
    isempty(properties) && throw(ArgumentError("at least one property is required"))
    _all_property_values(properties)
end

end
