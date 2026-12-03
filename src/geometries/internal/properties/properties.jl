"""MRI-property storage and lookup for physical geometries."""
module Properties

import ....MolecularPoolsConfig: FixedPool, FixedFreePool, FixedBoundPool

export select_pool_tree

"""
MRI properties assigned to obstructions or groups of obstructions of type `S`.
"""
abstract type GeometryProperties{S} end

Base.eltype(::GeometryProperties{S}) where {S} = S

struct GeometryLeafProperties{S} <: GeometryProperties{S}
    value::S
    is_set::Bool

    GeometryLeafProperties{S}(value::S) where {S} = new{S}(value, true)
    GeometryLeafProperties{S}(value::S, is_set::Bool) where {S} =
        new{S}(value, is_set)
end

GeometryLeafProperties(value::S) where {S} = GeometryLeafProperties{S}(value)
unset_property(::Type{S}) where {S} =
    GeometryLeafProperties{S}(zero(S), false)

function Base.getproperty(properties::GeometryLeafProperties, name::Symbol)
    name === :value && !getfield(properties, :is_set) && return nothing
    getfield(properties, name)
end

struct GeometryVectorProperties{S, G<:GeometryProperties{S}} <: GeometryProperties{S}
    properties::Vector{G}
end

struct GeometryTupleProperties{S, P<:Tuple} <: GeometryProperties{S}
    properties::P
end

"""Select a property tree by pool family and the pool's family-local index."""
struct GeometryPoolProperties{S, P<:Tuple, F, NF} <: GeometryProperties{S}
    properties::P
    family::Symbol
    free_count::Int
end

function _as_properties(value)
    value isa GeometryProperties && return value
    GeometryLeafProperties(value)
end

_is_property_value_type(::Type{S}) where {S} =
    isconcretetype(S) || (S isa Union && all(isconcretetype, Base.uniontypes(S)))

function GeometryVectorProperties(properties::AbstractVector)
    children = [_as_properties(property) for property in properties]
    isempty(children) && throw(ArgumentError("cannot infer a property type from an empty vector"))
    G = typeof(children[1])
    S = eltype(children[1])
    _is_property_value_type(S) || throw(ArgumentError(
        "property type must be concrete or a union of concrete types",
    ))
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
    _is_property_value_type(S) || throw(ArgumentError(
        "property type must be concrete or a union of concrete types",
    ))
    all(eltype(property) === S for property in children) ||
        throw(ArgumentError("all property children must have the same concrete type"))
    properties = Tuple(children)
    GeometryTupleProperties{S, typeof(properties)}(properties)
end

function GeometryPoolProperties(properties::Tuple; family=:either, free_count=0)
    family in (:either, :free, :bound, :both) || throw(ArgumentError(
        "pool property family must be :either, :free, :bound, or :both",
    ))
    children = map(_as_properties, properties)
    isempty(children) && throw(ArgumentError("cannot infer a property type from an empty pool tuple"))
    S = eltype(first(children))
    _is_property_value_type(S) || throw(ArgumentError(
        "property type must be concrete or a union of concrete types",
    ))
    all(eltype(property) === S for property in children) || throw(ArgumentError(
        "all pool property children must have the same concrete value type",
    ))
    family === :both && !(0 <= free_count <= length(children)) && throw(ArgumentError(
        "free pool count must fit within the combined pool property tuple",
    ))
    GeometryPoolProperties{S, typeof(children), family, free_count}(children, family, free_count)
end

"""Build the property-tree node storing source obstruction IDs."""
function geometry_id_properties(ids::AbstractVector)
    isempty(ids) && return GeometryVectorProperties{Tuple{UInt, Int}, GeometryLeafProperties{Tuple{UInt, Int}}}(
        GeometryLeafProperties{Tuple{UInt, Int}}[],
    )
    GeometryVectorProperties([GeometryLeafProperties(id) for id in ids])
end

"""Return a property value and the consumed path for an explicit fixed pool."""
function get_value(property, ::Tuple, ::Union{Nothing, FixedPool})
    property, ()
end

get_value(properties::GeometryLeafProperties, ::Tuple, ::Union{Nothing, FixedPool}) = (properties.value, ())

function _pool_property_index(::GeometryPoolProperties{S, P, F}, ::FixedFreePool{I}) where {S, P, F, I}
    F === :bound && throw(ArgumentError("free pool used with bound-only geometry properties"))
    I
end

function _pool_property_index(properties::GeometryPoolProperties{S, P, F, NF}, ::FixedBoundPool{I}) where {S, P, F, NF, I}
    F === :free && throw(ArgumentError("bound pool used with free-only geometry properties"))
    F === :both ? NF + I : I
end

function get_value(properties::GeometryPoolProperties, index::Tuple, pool::FixedPool)
    pool_index = _pool_property_index(properties, pool)
    value, consumed = get_value(properties.properties[pool_index], index, pool)
    value, (pool_index, consumed...)
end

"""Select the property-tree branch for `pool`, wherever pool nodes occur."""
function select_pool_tree(properties::GeometryPoolProperties, pool::FixedPool)
    pool_index = _pool_property_index(properties, pool)
    select_pool_tree(properties.properties[pool_index], pool)
end
select_pool_tree(properties::GeometryVectorProperties, pool::FixedPool) =
    GeometryVectorProperties([select_pool_tree(child, pool) for child in properties.properties])
select_pool_tree(properties::GeometryTupleProperties, pool::FixedPool) =
    GeometryTupleProperties(Tuple(select_pool_tree(child, pool) for child in properties.properties))
select_pool_tree(properties::GeometryLeafProperties, ::FixedPool) = properties
select_pool_tree(properties::GeometryProperties, ::FixedPool) = properties

get_value(::GeometryPoolProperties, ::Tuple, ::Nothing) = throw(ArgumentError(
    "a fixed pool is required to look up pool-indexed geometry properties",
))

function get_value(properties::GeometryProperties, index::Tuple, pool::Union{Nothing, FixedPool})
    isempty(index) && throw(ArgumentError("property index is empty for a nested property"))
    child_index = index[1]
    value, consumed = get_value(properties.properties[child_index], Base.tail(index), pool)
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

function get_all_values(properties::GeometryLeafProperties{S}, ::Tuple) where {S}
    value = properties.value
    isnothing(value) ? Set{S}() : Set{S}((value,))
end

function get_all_values(properties::GeometryPoolProperties, index::Tuple)
    Set{eltype(properties)}(Iterators.flatten(
        get_all_values(child, index) for child in properties.properties
    ))
end

get_all_values(properties::GeometryPoolProperties, index::Tuple, pool::FixedPool) =
    get_all_values(properties.properties[_pool_property_index(properties, pool)], index)

"""Combine each distinct property-tree leaf once for the requested pool."""
function _combine_values(combine, initial, properties::GeometryProperties, indices, pool::Union{Nothing, FixedPool})
    total = initial
    previous = nothing
    for index in indices
        value, consumed = get_value(properties, index, pool)
        consumed == previous && continue
        previous = consumed
        isnothing(value) && continue
        total = combine(total, value)
    end
    total
end

sum_values(properties::GeometryProperties, indices, pool::Union{Nothing, FixedPool}) =
    _combine_values(+, zero(eltype(properties)), properties, indices, pool)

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
    pool::Union{Nothing, FixedPool},
)
    property_index = to_property_index(hit_volume)
    isnothing(property_index) && return one(eltype(properties))
    value, consumed = get_value(properties, property_index, pool)
    isnothing(value) && return one(eltype(properties))
    inside_hit_volume = false
    for other_index in already_inside
        if other_index == hit_volume
            inside_hit_volume = true
            continue
        end
        other_property_index = to_property_index(other_index)
        isnothing(other_property_index) && continue
        _, other_consumed = get_value(properties, other_property_index, pool)
        consumed == other_consumed && return one(value)
    end
    inside_hit_volume ? inv(value) : value
end

prod_values(properties::GeometryProperties, indices, pool::Union{Nothing, FixedPool}) =
    _combine_values(*, one(eltype(properties)), properties, indices, pool)

function _pool_for_tree(properties::GeometryPoolProperties, pool::FixedPool)
    pool
end

function _pool_for_tree(properties::GeometryPoolProperties, pools::NamedTuple)
    if properties.family === :free
        hasproperty(pools, :free) || throw(ArgumentError(
            "pool context is missing the free-pool selector",
        ))
        pool = getproperty(pools, :free)
        pool isa FixedFreePool || throw(ArgumentError(
            "pool.free must be a FixedFreePool",
        ))
        return pool
    elseif properties.family === :bound
        hasproperty(pools, :bound) || throw(ArgumentError(
            "pool context is missing the bound-pool selector",
        ))
        pool = getproperty(pools, :bound)
        pool isa FixedBoundPool || throw(ArgumentError(
            "pool.bound must be a FixedBoundPool",
        ))
        return pool
    end
    throw(ArgumentError(
        "pool context must provide the matching free or bound pool; " *
        "a single FixedPool is required for $(properties.family)-family properties",
    ))
end

function _all_property_values(properties::Tuple, pool=nothing)
    if !isnothing(pool) && any(property -> property isa GeometryPoolProperties, properties)
        return _all_property_values(Tuple(
            property isa GeometryPoolProperties ?
                property.properties[_pool_property_index(property, _pool_for_tree(property, pool))] :
                property
            for property in properties
        ), pool)
    end

    all(property -> property isa GeometryLeafProperties, properties) && return (
        length(properties) == 1 ? properties[1].value :
            Tuple(property.value for property in properties)
        for _ in 1:1
        if all(property -> !isnothing(property.value), properties)
    )

    if all(property -> property isa GeometryPoolProperties || property isa GeometryLeafProperties, properties)
        pool_properties = filter(property -> property isa GeometryPoolProperties, properties)
        first_pool_properties = first(pool_properties)
        length_properties = length(first_pool_properties.properties)
        all(
            property.family === first_pool_properties.family &&
            property.free_count == first_pool_properties.free_count &&
            length(property.properties) == length_properties
            for property in pool_properties
        ) ||
            throw(ArgumentError("pool property structures must have matching lengths"))
        return Iterators.flatten(
            (
                _all_property_values(Tuple(
                    property isa GeometryLeafProperties ? property : property.properties[index]
                    for property in properties
                ), pool)
                for index in 1:length_properties
            ),
        )
    end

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
                ), pool)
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
                ), pool)
                for index in 1:length_properties
            ),
        )
    end

    throw(ArgumentError("property structures must match, apart from scalar leaves"))
end

"""
    all_property_values(properties...; pool=nothing)

Iterate over all values in one or more nested geometry properties. Scalar leaves
broadcast over nested properties, while non-leaf structures must match. In
particular, volume and surface property trees are assumed to share a geometry
hierarchy so their values can be iterated together.

When `pool` is a `FixedPool`, pool branches at every depth are selected for that
pool. Alternatively, `pool=(free=..., bound=...)` selects each family
independently. Properties in a `:both` pool tree require one explicit `FixedPool`
because the named-tuple form does not identify which branch to select.
"""
function all_property_values(properties::GeometryProperties...; pool=nothing)
    isempty(properties) && throw(ArgumentError("at least one property is required"))
    (isnothing(pool) || pool isa FixedPool || pool isa NamedTuple) || throw(ArgumentError(
        "pool must be nothing, a FixedPool, or a named tuple of free and bound pools",
    ))
    _all_property_values(properties, pool)
end

end
