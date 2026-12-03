"""
Defines a flexible `Field` interface to set the properties of user-defined geometries.
"""
module Fields

import StaticArrays: SMatrix
import .....Methods: get_rotation

const PoolKey = Union{Symbol, Tuple{Symbol, Symbol}}
const PoolValue{T} = Union{Nothing, T, Vector{Union{Nothing, T}}}

abstract type PoolKeyStyle end
struct NoPoolKey <: PoolKeyStyle end
struct SinglePoolKey <: PoolKeyStyle end
struct SymmetricPoolPairKey <: PoolKeyStyle end

"""Mutable storage for a default value plus values keyed by one pool or a pool pair."""
mutable struct PoolSpecificValues{T, K <: PoolKeyStyle}
    default::PoolValue{T}
    overrides::Dict{PoolKey, PoolValue{T}}
end

function PoolSpecificValues{T, K}(default=nothing) where {T, K <: PoolKeyStyle}
    PoolSpecificValues{T, K}(default, Dict{PoolKey, PoolValue{T}}())
end

_pool_key_name(pool::Symbol) = pool
_pool_key_name(pool::AbstractString) = Symbol(pool)

function _pool_key_name(pool)
    hasproperty(pool, :name) || throw(ArgumentError(
        "pool keys must be named pool objects, Symbols, or Strings",
    ))
    name = getproperty(pool, :name)
    name isa Symbol || throw(ArgumentError("pool names must be Symbols"))
    name
end

normalize_pool_key(::Type{SinglePoolKey}, key) = key isa Tuple ? throw(ArgumentError(
    "this pool value must be indexed by a single pool",
)) : _pool_key_name(key)

normalize_pool_key(::Type{NoPoolKey}, key) = throw(ArgumentError(
    "this field is not pool-specific and cannot be indexed by a pool",
))

function normalize_pool_key(::Type{SymmetricPoolPairKey}, key)
    key isa Tuple && length(key) == 2 || throw(ArgumentError(
        "this pool value must be indexed by a pair of pools",
    ))
    names = (_pool_key_name(key[1]), _pool_key_name(key[2]))
    isless(String(names[1]), String(names[2])) ? names : reverse(names)
end

normalize_pool_key(::PoolSpecificValues{T, K}, key) where {T, K} =
    normalize_pool_key(K, key)

function Base.getindex(values::PoolSpecificValues, key)
    normalized_key = normalize_pool_key(values, key)
    get(values.overrides, normalized_key, values.default)
end

function set_pool_value!(values::PoolSpecificValues, key, value)
    normalized_key = normalize_pool_key(values, key)
    values.overrides[normalized_key] = value
    value
end

Base.setindex!(values::PoolSpecificValues, value, key) =
    set_pool_value!(values, key, value)

pool_value(values::PoolSpecificValues, key) = values[key]
pool_override(values::PoolSpecificValues, key) =
    get(values.overrides, normalize_pool_key(values, key), nothing)

function copy_pool_overrides!(
    destination::PoolSpecificValues,
    source::PoolSpecificValues;
    transform=identity,
)
    empty!(destination.overrides)
    for (key, value) in source.overrides
        destination.overrides[key] = transform(value)
    end
    destination
end

"""
    Field{T}(name::Symbol[, description::String[, default_value::T]]; per_surface=false, per_volume=false, pool_specific=false, only_group=false, required=false)

Represents a property of an obstruction with:
- `Type`: type of the property value (can also be Nothing unless `required` is true).
- `name`: name of the property.
- `description`: describes the property to the user.
- `default_value`: what the value is set to if not provided by the user.
- `per_surface`: can have a different value for each surface in the obstruction.
- `per_volume`: can have a different value within each enclosed volume of the obstruction.
- `pool_specific`: can have a different value for each molecular pool.
- `required`: if true, the user has to provide a value, which cannot be nothing.
"""
struct Field{T}
    name :: Symbol
    description :: String
    default_value :: Union{Nothing, T}
    per_surface :: Bool
    per_volume :: Bool
    pool_specific :: Bool
    only_group :: Bool
    required :: Bool
    function Field{T}(name, description="", default_value=nothing; per_surface=false, per_volume=false, pool_specific=false, only_group=false, required=false) where {T}
        new{T}(name, description, default_value, per_surface, per_volume, pool_specific, only_group, required)
    end
end

description(f::Field) = f.description

"""Scope and geometric region associated with a per-volume or per-surface field value."""
struct FieldCategory
    scope::Symbol
    region::Symbol
    function FieldCategory(scope::Symbol, region::Symbol)
        scope in (:surface, :volume) || throw(ArgumentError(
            "field category scope must be :surface or :volume",
        ))
        new(scope, region)
    end
end

function FieldCategory(category::Symbol)
    category === :surface && return FieldCategory(:surface, :surface)
    category === :inside && return FieldCategory(:volume, :inside)
    text = String(category)
    endswith(text, "_surface") && return FieldCategory(
        :surface, Symbol(text[1:(end - length("_surface"))]),
    )
    endswith(text, "_volume") && return FieldCategory(
        :volume, Symbol(text[1:(end - length("_volume"))]),
    )
    throw(ArgumentError("cannot determine field scope from category $category"))
end

function FieldCategory(field::Field, category::Symbol)
    if category in (:surface, :inside) || endswith(String(category), "_surface") ||
       endswith(String(category), "_volume")
        return FieldCategory(category)
    elseif field.per_surface && !field.per_volume
        return FieldCategory(:surface, category)
    elseif field.per_volume && !field.per_surface
        return FieldCategory(:volume, category)
    end
    throw(ArgumentError("scope is required for field category $category on $(field.name)"))
end

function Base.show(io::IO, category::FieldCategory)
    print(io, "$(category.region)_$(category.scope)")
end

function field_value_name(field::Field, category::FieldCategory)
    region = String(category.region)
    scope_is_implied = if field.per_surface && field.per_volume
        region == "surface" || region == "inside"
    else
        true
    end
    suffix = scope_is_implied ? region : "$(region)_$(category.scope)"
    Symbol(field.name, "_", suffix)
end

"""
    convert_value(T, value, required::Bool)

Convert `value` into type `T` or a vector of `T`.
If required is false `value` can also be nothing
or a vector containing `T` and nothing.
"""
function convert_value(::Type{T}, value) where {T}
    if isnothing(value) || value isa T
        return value
    end
    try
        return T(value)
    catch
        if ~(value isa AbstractVector)
            error("New values can not be converted into $T or vector of $T's: $value")
        end
        if value isa Vector{Union{Nothing, T}}
            return value
        elseif value isa AbstractVector{<:Union{Nothing, T}}
            return Vector{Union{Nothing, T}}(value)
        else
            return Union{Nothing, T}[isnothing(v) ? v : T(v) for v in value]
        end
    end
end

convert_value(::Type{Symbol}, value::Symbol) = value
convert_value(::Type{Symbol}, value::AbstractString) = Symbol(value)
convert_value(::Type{Symbol}, value::Integer) = throw(ArgumentError(
    "labels must be Symbols or strings, not integers",
))
convert_value(::Type{Symbol}, value::Nothing) = nothing
convert_value(::Type{Symbol}, value::AbstractVector) =
    Union{Nothing, Symbol}[
        isnothing(item) ? nothing : convert_value(Symbol, item)
        for item in value
    ]
convert_value(::Type{Symbol}, value) = throw(ArgumentError(
    "labels must be Symbols or strings, got $(typeof(value))",
))

convert_value(T::Type{SMatrix{3, N, Float64, M}}, value) where {N, M} = T(get_rotation(value, N))

"""
    FieldValue(field::Field{T}, n_obstructions, [, category::Symbol][, value])

Represents the value for a specific field across a vector of obstructions.
For fields with multiple values (one per volume or surface),
`category` is required to set this.
The current value is given by `value`.
This has to be type `T` or a vector of type `T`.
For a non-required field, it can also be nothing (or a vector containing nothings).
"""
mutable struct FieldValue{T, K}
    field :: Field
    n_obstructions :: Int
    category :: Union{Nothing, FieldCategory}
    pool_data :: PoolSpecificValues{T, K}
    function FieldValue(field::Field{T}, n_obstructions, varargs...) where {T}
        if field.per_surface || field.per_volume
            (category, varargs...) = varargs
        else
            category = nothing
        end
        if iszero(length(varargs))
            value = nothing
        elseif isone(length(varargs))
            value = varargs[1]
        else
            error("Too many arguments to FieldValue")
        end
        if field.per_surface || field.per_volume
            category = category isa FieldCategory ? category : FieldCategory(field, category)
        else
            @assert isnothing(category)
        end
        if isnothing(value)
            value = field.default_value
        end
        key_style = if !field.pool_specific
            NoPoolKey
        elseif field.name in pair_pool_fields
            SymmetricPoolPairKey
        else
            SinglePoolKey
        end
        pool_data = PoolSpecificValues{T, key_style}(value)
        res = new{T, key_style}(field, n_obstructions, category, pool_data)
        return res
    end
end

function Base.getproperty(fv::FieldValue, name::Symbol)
    pool_data = getfield(fv, :pool_data)
    name === :value && return pool_data.default
    name === :pool_values && return pool_data.overrides
    getfield(fv, name)
end

value_as_vector(fv::FieldValue{T}) where {T} = fv.value isa Union{Nothing, T} ? fill(fv.value, fv.n_obstructions) : fv.value

description(fv::FieldValue{T}) where {T} = (
    description(fv.field) * 
    (isnothing(fv.category) ? "" : " $(uppercasefirst(String(fv.category.region))) $(fv.category.scope) property.") *
    (fv.field.required ? " Field is required." : " Field can be null.") *
    (" Expected type: $T.")
)

function Base.setproperty!(v::FieldValue{T}, s::Symbol, value) where {T}
    if s === :value
        value = convert_value(T, value)
        if v.field.required && any(isnothing.(value))
            error("Cannot set nothing(s) to required $(v.field)")
        end
        if v.field.only_group && ~isglobal(v, value)
            error("Cannot set an array of values to $(v.field), which expects to be the same across obstructions.")
        end
        if v.n_obstructions > 0 && ~isglobal(v, value) && length(value) != v.n_obstructions
            error("Expected one value for each of the $(v.n_obstructions) obstructions to $(v.field), not $(length(value)) values.")
        end
        getfield(v, :pool_data).default = value
        return value
    elseif s === :pool_values
        throw(ArgumentError("pool_values is managed through pool-specific indexing"))
    else
        setfield!(v, s, value)
    end
end

const pair_pool_fields = (:dwell_time, :free_exchange, :bound_exchange)

function _validated_value(fv::FieldValue{T}, value) where {T}
    value = convert_value(T, value)
    if isnothing(value) && fv.field.required
        throw(ArgumentError("Cannot set nothing to required $(fv.field)"))
    elseif value isa AbstractVector
        fv.field.required && any(isnothing, value) && throw(ArgumentError(
            "Cannot set nothing(s) to required $(fv.field)",
        ))
        fv.field.only_group && throw(ArgumentError(
            "Cannot set an array of values to $(fv.field), which expects to be the same across obstructions.",
        ))
        fv.n_obstructions > 0 && length(value) != fv.n_obstructions && throw(ArgumentError(
            "Expected one value for each of the $(fv.n_obstructions) obstructions to $(fv.field), not $(length(value)) values.",
        ))
    end
    value
end

"Set a value for one pool or a (symmetric) pair of pools, retaining the default for other pools."
function Base.setindex!(fv::FieldValue, value, pool_key)
    set_pool_value!(getfield(fv, :pool_data), pool_key, _validated_value(fv, value))
    value
end

"Return the pool-specific value, falling back to the geometry-wide value."
function value_for_pool(fv::FieldValue, pool_key; obstruction_index=nothing)
    value = pool_value(getfield(fv, :pool_data), pool_key)
    if !isnothing(obstruction_index) && value isa AbstractVector
        specific_value = value[obstruction_index]
        return isnothing(specific_value) ? fv[obstruction_index] : specific_value
    end
    value
end

Base.getindex(fv::FieldValue, pool_key) = value_for_pool(fv, pool_key)

function set_pool_value!(fv::FieldValue{T}, pool_key, value, indices) where {T}
    pool_data = getfield(fv, :pool_data)
    key = normalize_pool_key(pool_data, pool_key)
    selected = collect(indices)
    if selected == collect(1:fv.n_obstructions)
        set_pool_value!(pool_data, key, _validated_value(fv, value))
        return value
    end

    incoming = value isa AbstractVector ? value : fill(value, length(selected))
    length(incoming) == length(selected) || throw(ArgumentError(
        "Expected one pool-specific value for each of the $(length(selected)) selected obstructions, got $(length(incoming))",
    ))
    existing = pool_override(pool_data, key)
    values = if existing isa AbstractVector
        Union{Nothing, T}[existing...]
    elseif isnothing(existing)
        Union{Nothing, T}[nothing for _ in 1:fv.n_obstructions]
    else
        Union{Nothing, T}[existing for _ in 1:fv.n_obstructions]
    end
    for (index, item) in zip(selected, incoming)
        if isnothing(item)
            fv.field.required && throw(ArgumentError("Cannot set nothing to required $(fv.field)"))
            values[index] = nothing
        else
            values[index] = convert_value(T, item)
        end
    end
    set_pool_value!(pool_data, key, values)
    value
end

function copy_pool_values!(destination::FieldValue, source::FieldValue; transform=identity)
    copy_pool_overrides!(getfield(destination, :pool_data), getfield(source, :pool_data); transform)
end

isglobal(fv::FieldValue{T}) where {T} = fv.value isa Union{Nothing, T}
isglobal(::FieldValue{T}, value) where {T} = value isa Union{Nothing, T}

Base.length(fv::FieldValue) = fv.n_obstructions
Base.getindex(fv::FieldValue{T}, index::Integer) where {T} = isglobal(fv) ? fv.value : fv.value[index]
function Base.setindex!(fv::FieldValue{T}, value, index::Integer) where {T}
    if fv.field.only_group
        error("$(fv.field) only accepts a single value across a whole obstruction group.")
    end
    if isglobal(fv)
        fv.value = fill(fv.value, fv.n_obstructions)
    end
    if isnothing(value)
        if fv.field.required
            error("Cannot set nothing to obstruction in required $(fv.field)")
        end
    elseif T === Symbol || ~(value isa T)
        value = convert_value(T, value)
    end
    fv.value[index] = value
end


function Base.show(io::IO, field::Field)
    print(io, "Field($(field.name))")
end

function Base.show(io::IO, fv::FieldValue)
    text = isnothing(fv.category) ? "" : " in $(fv.category)"
    print(io, "$(fv.field)$(text) = $(fv.value)")
    isempty(fv.pool_values) || print(io, ", pool-specific = $(fv.pool_values)")
end

property_fields = (
    Field{Float64}(:relative_diffusivity, "Diffusivity relative to the global extracellular diffusivity (finite and nonnegative).", 1., per_volume=true, pool_specific=true, required=true),
    Field{Float64}(:volume_density, "Volume proton density relative to extracellular free water (finite and nonnegative).", 1., per_volume=true, pool_specific=true, required=true),
    Field{Float64}(:R1, "Additional longitudinal relaxation rate (kHz).", 0., per_volume=true, per_surface=true, pool_specific=true, required=true),
    Field{Float64}(:R2, "Additional transverse relaxation rate (kHz).", 0., per_volume=true, per_surface=true, pool_specific=true, required=true),
    Field{Float64}(:off_resonance, "Additional off-resonance field offset (kHz).", 0., per_volume=true, per_surface=true, pool_specific=true, required=true),
    Field{Float64}(:dwell_time, "Average time a particle stays stuck to the surface (ms).", per_surface=true, pool_specific=true),
    Field{Float64}(:free_exchange, "Symmetric free-pool exchange rate coefficient.", 0., per_volume=true, pool_specific=true),
    Field{Float64}(:bound_exchange, "Symmetric bound-pool exchange rate coefficient.", per_surface=true, pool_specific=true),
    Field{Float64}(:surface_density, "Surface density of stuck particles per side relative to the volume density (um).", per_surface=true, pool_specific=true),
    Field{Float64}(:permeability, "Rate of particle passing through the obstruction in arbitrary units.", per_surface=true, pool_specific=true),
    Field{Float64}(:surface_relaxivity, "Rate of signal loss at each collision. The actual signal loss at each collision is e^(-x * sqrt(t)), where x is this rate and t is the timestep.", per_surface=true, pool_specific=true),
    Field{Float64}(:size_scale, "Size of the smallest obstructions. If not set explicitly, this will be determined by the minimum radius or distance between objects (see `size_scale`).", only_group=true),
)

end
