"""MRI-property storage and lookup for physical geometries."""
module Properties

import ....Properties: FixedPool, FixedFreePool, FixedBoundPool, pool_index
import StaticArrays: SVector

export select_pool_tree

"""
MRI properties assigned to obstructions or groups of obstructions of type `S`.
"""
abstract type GeometryProperties{S} end

Base.eltype(::GeometryProperties{S}) where {S} = S

struct GeometryLeafProperties{S} <: GeometryProperties{S}
    value::Union{Nothing, S}
end

GeometryLeafProperties(::Nothing) = throw(ArgumentError(
    "the property type must be specified when constructing a nothing-valued leaf",
))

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

_family_child_indices(properties::GeometryPoolProperties{S, P, :free}, ::Val{:free}) where {S, P} =
    Tuple(eachindex(properties.properties))
_family_child_indices(::GeometryPoolProperties{S, P, :free}, ::Val{:bound}) where {S, P} = ()
_family_child_indices(::GeometryPoolProperties{S, P, :bound}, ::Val{:free}) where {S, P} = ()
_family_child_indices(properties::GeometryPoolProperties{S, P, :bound}, ::Val{:bound}) where {S, P} =
    Tuple(eachindex(properties.properties))
_family_child_indices(::GeometryPoolProperties{S, P, :both, NF}, ::Val{:free}) where {S, P, NF} =
    Tuple(1:NF)
_family_child_indices(properties::GeometryPoolProperties{S, P, :both, NF}, ::Val{:bound}) where {S, P, NF} =
    Tuple((NF + 1):length(properties.properties))

_is_pool_family(::Val{:free}) = true
_is_pool_family(::Val{:bound}) = true
_is_pool_family(::Val) = false

function get_value(properties::GeometryPoolProperties, index::Tuple, family::Val)
    _is_pool_family(family) || throw(ArgumentError("pool family must be :free or :bound"))
    child_indices = _family_child_indices(properties, family)
    isempty(child_indices) && return (SVector{0, eltype(properties)}(), ())
    results = map(child_index -> get_value(
        properties.properties[child_index], index, nothing,
    ), child_indices)
    values = map(first, results)
    consumed = map(last, results)
    SVector{length(child_indices)}(values), (child_indices, consumed)
end

function _pool_property_index(::GeometryPoolProperties{S, P, F}, pool::FixedFreePool) where {S, P, F}
    F === :bound && throw(ArgumentError("free pool used with bound-only geometry properties"))
    pool_index(pool)
end
function _pool_property_index(properties::GeometryPoolProperties{S, P, F, NF}, pool::FixedBoundPool) where {S, P, F, NF}
    F === :free && throw(ArgumentError("bound pool used with free-only geometry properties"))
    index = pool_index(pool)
    F === :both ? NF + index : index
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

function _get_nested_value(properties::GeometryProperties, index::Tuple, selector)
    isempty(index) && throw(ArgumentError("property index is empty for a nested property"))
    child_index = index[1]
    value, consumed = get_value(properties.properties[child_index], Base.tail(index), selector)
    value, (child_index, consumed...)
end

get_value(properties::GeometryProperties, index::Tuple, selector::Union{Nothing, FixedPool},) = _get_nested_value(properties, index, selector)
get_value(properties::GeometryProperties, index::Tuple, selector::Val) = _get_nested_value(properties, index, selector)

function get_value(properties::GeometryLeafProperties, ::Tuple, ::Val)
    properties.value, ()
end

"""Combine each distinct property-tree leaf once for the requested pool."""
_identity_value(::typeof(+), ::Type{T}) where {T} = zero(T)
_identity_value(::typeof(*), ::Type{T}) where {T} = one(T)
_identity_value(::typeof(+), ::Type{Union{Nothing, T}}) where {T} =
    _identity_value(+, T)
_identity_value(::typeof(*), ::Type{Union{Nothing, T}}) where {T} =
    _identity_value(*, T)
_identity_value(::typeof(+), ::Type{SVector{N, T}}) where {N, T} =
    SVector{N}(ntuple(_ -> _identity_value(+, T), N))
_identity_value(::typeof(*), ::Type{SVector{N, T}}) where {N, T} =
    SVector{N}(ntuple(_ -> _identity_value(*, T), N))

_array_depth(::Type) = 0
_array_depth(::Type{<:AbstractArray{T}}) where {T} = 1 + _array_depth(T)

_combine_contribution(combine, total, value::Nothing) = total

function _combine_contribution(
    combine,
    total,
    value,
)
    depth_total = _array_depth(typeof(total)) 
    depth_value = _array_depth(typeof(value))
    if iszero(depth_total) && iszero(depth_value)
        combine(total, value)
    elseif depth_total == depth_value
        map((t, v) -> _combine_contribution(combine, t, v), total, value)
    elseif depth_total > depth_value
        map(t -> _combine_contribution(combine, t, value), total)
    else
        error("New values cannot have a greater depth of embedded vectors than original depth")
    end
end

function _combine_values(combine, initial, properties::GeometryProperties, indices, pool::Union{Nothing, FixedPool, Val})
    total = initial
    previous = nothing
    for index in indices
        value, consumed = get_value(properties, index, pool)
        consumed == previous && continue
        previous = consumed
        if isnothing(value)
            continue
        end
        total = _combine_contribution(combine, total, value)
    end
    total
end

sum_values(
    properties::GeometryProperties,
    indices,
    pool::Union{Nothing, FixedPool, Val};
    initial=_identity_value(+, eltype(properties)),
) = _combine_values(+, initial, properties, indices, pool)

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
    isnothing(property_index) && return _identity_value(*, eltype(properties))
    value, consumed = get_value(properties, property_index, pool)
    isnothing(value) && return _identity_value(*, eltype(properties))
    inside_hit_volume = false
    for other_index in already_inside
        if other_index == hit_volume
            inside_hit_volume = true
            continue
        end
        other_property_index = to_property_index(other_index)
        isnothing(other_property_index) && continue
        _, other_consumed = get_value(properties, other_property_index, pool)
        consumed == other_consumed && return _identity_value(*, typeof(value))
    end
    inside_hit_volume ? inv(value) : value
end

prod_values(
    properties::GeometryProperties,
    indices,
    pool::Union{Nothing, FixedPool, Val};
    initial=_identity_value(*, eltype(properties)),
) = _combine_values(*, initial, properties, indices, pool)

end
