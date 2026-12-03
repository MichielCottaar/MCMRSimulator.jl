"""
    MolecularPoolsConfig

User-facing molecular-pool definitions and their immutable, simulation-ready
representation. Pool objects are mutable so their defaults can be edited before
constructing a [`Simulation`](@ref).
"""
module MolecularPoolsConfig

import LinearAlgebra: diag
import StaticArrays: SVector
import ..Properties: Property, for_free_pool, for_bound_pool, gap_value

export FreePool, BoundPool, MolecularPools, FixedPool, FixedFreePool, FixedBoundPool,
    FixedMolecularPools, PoolSpecificValues, fix_pools

const PoolKey = Union{Symbol, Tuple{Symbol, Symbol}}
const PoolValue{T} = Union{Nothing, T, Vector{Union{Nothing, T}}}

abstract type PoolKeyStyle end
struct NoPoolKey <: PoolKeyStyle end
struct SinglePoolKey <: PoolKeyStyle end
struct SymmetricPoolPairKey <: PoolKeyStyle end

"""
Mutable storage for a default value plus values keyed by named pools.

`PoolSpecificValues{T, SinglePoolKey}` accepts a single pool name as a key;
`PoolSpecificValues{T, SymmetricPoolPairKey}` accepts an unordered pair.
"""
mutable struct PoolSpecificValues{T, K <: PoolKeyStyle}
    default::PoolValue{T}
    overrides::Dict{PoolKey, PoolValue{T}}
end

function PoolSpecificValues{T, K}(default=nothing) where {T, K <: PoolKeyStyle}
    PoolSpecificValues{T, K}(default, Dict{PoolKey, PoolValue{T}}())
end

function pool_name(pool::Symbol)
    pool
end
pool_name(pool::AbstractString) = Symbol(pool)
function pool_name(pool)
    hasproperty(pool, :name) || throw(ArgumentError(
        "pool keys must be named pool objects, Symbols, or Strings",
    ))
    name = getproperty(pool, :name)
    name isa Symbol || throw(ArgumentError("pool names must be Symbols"))
    name
end

normalize_pool_key(::Type{SinglePoolKey}, key) = key isa Tuple ? throw(ArgumentError(
    "this pool value must be indexed by a single pool",
)) : pool_name(key)

normalize_pool_key(::Type{NoPoolKey}, key) = throw(ArgumentError(
    "this field is not pool-specific and cannot be indexed by a pool",
))

function normalize_pool_key(::Type{SymmetricPoolPairKey}, key)
    key isa Tuple && length(key) == 2 || throw(ArgumentError(
        "this pool value must be indexed by a pair of pools",
    ))
    names = (pool_name(key[1]), pool_name(key[2]))
    isless(String(names[1]), String(names[2])) ? names : reverse(names)
end

normalize_pool_key(::PoolSpecificValues{T, K}, key) where {T, K} = normalize_pool_key(K, key)

function Base.getindex(values::PoolSpecificValues, key)
    normalized_key = normalize_pool_key(values, key)
    get(values.overrides, normalized_key, values.default)
end

function set_pool_value!(values::PoolSpecificValues, key, value)
    normalized_key = normalize_pool_key(values, key)
    values.overrides[normalized_key] = value
    value
end

Base.setindex!(values::PoolSpecificValues, value, key) = set_pool_value!(values, key, value)

pool_value(values::PoolSpecificValues, key) = values[key]
pool_override(values::PoolSpecificValues, key) =
    get(values.overrides, normalize_pool_key(values, key), nothing)

function copy_pool_overrides!(destination::PoolSpecificValues, source::PoolSpecificValues; transform=identity)
    empty!(destination.overrides)
    for (key, value) in source.overrides
        destination.overrides[key] = transform(value)
    end
    destination
end

"""
    FreePool(name; diffusivity=nothing, volume_density=nothing, R1=nothing, R2=nothing,
             off_resonance=nothing, surface_relaxivity=nothing,
             permeability=nothing)

Define a free molecular pool. `name` is a unique `Symbol` within a
[`MolecularPools`](@ref) configuration. `diffusivity=nothing` means use the
simulation's global diffusivity; otherwise it is an absolute diffusivity in
μm²/ms. `volume_density` is relative to the reference free-water density and
defaults to one when unspecified.
Unspecified MRI properties inherit the corresponding global simulation value;
explicit values, including zero, replace it.
Unspecified `surface_relaxivity` and `permeability` inherit their corresponding
global simulation values.
"""
mutable struct FreePool
    name::Symbol
    diffusivity::Union{Nothing, Float64}
    volume_density::Union{Nothing, Float64}
    R1::Union{Nothing, Float64}
    R2::Union{Nothing, Float64}
    off_resonance::Union{Nothing, Float64}
    surface_relaxivity::Union{Nothing, Float64}
    permeability::Union{Nothing, Float64}
end

_optional_float(value) = isnothing(value) ? nothing : Float64(value)

function FreePool(
    name::Symbol;
    diffusivity=nothing,
    volume_density=nothing,
    R1=nothing,
    R2=nothing,
    off_resonance=nothing,
    surface_relaxivity=nothing,
    permeability=nothing,
)
    FreePool(name, isnothing(diffusivity) ? nothing : Float64(diffusivity),
             _optional_float(volume_density), _optional_float(R1), _optional_float(R2),
             _optional_float(off_resonance), _optional_float(surface_relaxivity),
             _optional_float(permeability))
end
FreePool(name::AbstractString; kwargs...) = FreePool(Symbol(name); kwargs...)

"""
    BoundPool(name; surface_density=nothing, R1=nothing, R2=nothing, off_resonance=nothing)

Define a bound molecular pool. Bound pools have zero diffusivity.
`surface_density` is measured in μm relative to the reference free-water
density, per side of the surface. When unspecified, it inherits the global
`Simulation.surface_density` value.
Unspecified MRI properties inherit the corresponding global simulation value;
explicit values, including zero, replace it.
"""
mutable struct BoundPool
    name::Symbol
    surface_density::Union{Nothing, Float64}
    R1::Union{Nothing, Float64}
    R2::Union{Nothing, Float64}
    off_resonance::Union{Nothing, Float64}
end

function BoundPool(
    name::Symbol;
    surface_density=nothing,
    R1=nothing,
    R2=nothing,
    off_resonance=nothing,
)
    BoundPool(name, _optional_float(surface_density), _optional_float(R1), _optional_float(R2),
              _optional_float(off_resonance))
end
BoundPool(name::AbstractString; kwargs...) = BoundPool(Symbol(name); kwargs...)

"""Common parent for fixed pools; `I` is the local index and `Nf`/`Nb` are the free/bound pool counts."""
abstract type FixedPool{I, Nf, Nb} end

"""Immutable free-pool data whose local index is encoded in its type."""
struct FixedFreePool{I, Nf, Nb} <: FixedPool{I, Nf, Nb}
    name::Symbol
    diffusivity::Float64
    volume_density::Float64
    R1::Float64
    R2::Float64
    off_resonance::Float64
    dwell_time_from_free::SVector{Nb, Float64}
    free_exchange::SVector{Nf, Float64}
    surface_relaxivity::Float64
    permeability::Float64
end

"""Immutable bound-pool data whose local index is encoded in its type."""
struct FixedBoundPool{I, Nf, Nb} <: FixedPool{I, Nf, Nb}
    name::Symbol
    diffusivity::Float64
    surface_density::Float64
    R1::Float64
    R2::Float64
    off_resonance::Float64
    dwell_time_from_bound::SVector{Nf, Float64}
    bound_exchange::SVector{Nb, Float64}
end

# Temporary index-only pool tokens for lookups through GlobalProperties. The
# value fields remain for compatibility while pool values are being migrated.
FixedFreePool{I}() where {I} = FixedFreePool{I, 0, 0}(
    Symbol("free_pool_", I),
    0.,
    1.,
    0.,
    0.,
    0.,
    SVector{0, Float64}(),
    SVector{0, Float64}(),
    0.,
    0.,
)

FixedBoundPool{I}() where {I} = FixedBoundPool{I, 0, 0}(
    Symbol("bound_pool_", I),
    0.,
    0.,
    0.,
    0.,
    0.,
    SVector{0, Float64}(),
    SVector{0, Float64}(),
)

function (prop::Property{name})(pool::FixedFreePool) where {name}
    for_free_pool(prop) || throw(ArgumentError(
        "Property $name is not defined for free pool $(pool.name)",
    ))
    getproperty(pool, name)
end

function (prop::Property{name})(pool::FixedBoundPool) where {name}
    name === :diffusivity && return 0.
    for_bound_pool(prop) || throw(ArgumentError(
        "Property $name is not defined for bound pool $(pool.name)",
    ))
    getproperty(pool, name)
end

gap_value(prop::Property, pool::FixedPool{I, Nf, Nb}) where {I, Nf, Nb} =
    gap_value(prop, Val(Nf), Val(Nb))

"""
    MolecularPools(; free=(water=()), bound=(bound=()),
        free_exchange=0., bound_exchange=0., dwell_time=nothing)

`free` and `bound` may be vectors of [`FreePool`](@ref) and [`BoundPool`](@ref)
objects, or named tuples whose keys are pool names and whose values are named
tuples of pool properties. For example,
`free=(water=(volume_density=1.,), metabolite=(volume_density=0.2,))` defines
two free pools in that order. `free_exchange` and
`bound_exchange` are pool-pair values with a scalar default (zero by default)
and symmetric pair-specific overrides, set using `pools.free_exchange[(a, b)]`.
For compatibility, square symmetric matrices can also be supplied at
construction; rows and columns follow the corresponding pool order.
`dwell_time` stores values for free-bound pool pairs, set with
`pools.dwell_time[(free_pool, bound_pool)]`. A matrix can also be supplied, with
free pools in rows and bound pools in columns. Unspecified pair values inherit
`Simulation.dwell_time`.
"""
mutable struct MolecularPools
    free::Vector{FreePool}
    bound::Vector{BoundPool}
    free_exchange::PoolSpecificValues{Float64, SymmetricPoolPairKey}
    bound_exchange::PoolSpecificValues{Float64, SymmetricPoolPairKey}
    dwell_time::PoolSpecificValues{Float64, SymmetricPoolPairKey}
end

function _exchange_matrix(value, nrow::Int, ncol::Int, name::AbstractString; symmetric=false)
    matrix = if isnothing(value)
        zeros(nrow, ncol)
    else
        Matrix{Float64}(value)
    end
    size(matrix) == (nrow, ncol) || throw(ArgumentError(
        "$name must have size ($nrow, $ncol), got $(size(matrix))",
    ))
    all(isfinite, matrix) && all(>=(0.), matrix) || throw(ArgumentError(
        "$name coefficients must be finite and nonnegative",
    ))
    if symmetric
        nrow == ncol || throw(ArgumentError("$name must be square"))
        isapprox(matrix, transpose(matrix); rtol=0., atol=0.) || throw(ArgumentError(
            "$name must be symmetric",
        ))
        all(iszero, diag(matrix)) || throw(ArgumentError("$name diagonal must be zero"))
    end
    matrix
end

function _exchange_values(value, pools::Vector{<:Union{FreePool, BoundPool}}, name::AbstractString)
    if value isa PoolSpecificValues
        value isa PoolSpecificValues{Float64, SymmetricPoolPairKey} || throw(ArgumentError(
            "$name must use symmetric pool-pair values",
        ))
        _validate_exchange_coefficient(value.default, name)
        foreach(coefficient -> _validate_exchange_coefficient(coefficient, name), Base.values(value.overrides))
        return deepcopy(value)
    elseif isnothing(value)
        return PoolSpecificValues{Float64, SymmetricPoolPairKey}(0.)
    elseif value isa Number
        isfinite(value) && value >= 0 || throw(ArgumentError(
            "$name default must be finite and nonnegative",
        ))
        return PoolSpecificValues{Float64, SymmetricPoolPairKey}(Float64(value))
    end

    matrix = _exchange_matrix(value, length(pools), length(pools), name; symmetric=true)
    exchange_values = PoolSpecificValues{Float64, SymmetricPoolPairKey}(0.)
    for i in eachindex(pools), j in (i + 1):length(pools)
        exchange_values[(pools[i], pools[j])] = matrix[i, j]
    end
    exchange_values
end

function _validate_exchange_coefficient(value, name::AbstractString)
    value isa Real && isfinite(value) && value >= 0 || throw(ArgumentError(
        "$name coefficients must be finite, nonnegative scalar values",
    ))
    Float64(value)
end

function _exchange_matrix(values::PoolSpecificValues{Float64, SymmetricPoolPairKey}, pools, name::AbstractString)
    names = Set(pool.name for pool in pools)
    _validate_exchange_coefficient(values.default, name)
    for (pair, value) in values.overrides
        all(in(names), pair) || throw(ArgumentError(
            "$name contains an exchange pair that is not present in the pool configuration: $pair",
        ))
        _validate_exchange_coefficient(value, name)
        pair[1] == pair[2] && !iszero(value) && throw(ArgumentError(
            "$name diagonal coefficients must be zero",
        ))
    end
    matrix = zeros(Float64, length(pools), length(pools))
    for i in eachindex(pools), j in (i + 1):length(pools)
        coefficient = pool_value(values, (pools[i], pools[j]))
        coefficient = _validate_exchange_coefficient(coefficient, name)
        matrix[i, j] = matrix[j, i] = coefficient
    end
    matrix
end

function _pool_definitions(::Type{T}, definitions) where {T}
    T[definitions...]
end

function _pool_definitions(::Type{T}, definitions::NamedTuple) where {T}
    pools = T[]
    for (name, properties) in pairs(definitions)
        properties isa NamedTuple || throw(ArgumentError(
            "named pool definitions must map names to named tuples of properties",
        ))
        push!(pools, T(name; pairs(properties)...))
    end
    pools
end

function MolecularPools(; free=[FreePool(:water)], bound=[BoundPool(:bound)],
                        free_exchange=0., bound_exchange=0.,
                        dwell_time=nothing)
    free_pools = _pool_definitions(FreePool, free)
    bound_pools = _pool_definitions(BoundPool, bound)
    names = [pool.name for pool in (free_pools..., bound_pools...)]
    length(unique(names)) == length(names) || throw(ArgumentError(
        "pool names must be unique across free and bound pools",
    ))

    nfree, nbound = length(free_pools), length(bound_pools)
    kff = _exchange_values(free_exchange, free_pools, "free_exchange")
    kbb = _exchange_values(bound_exchange, bound_pools, "bound_exchange")
    dwell_values = _dwell_time_values(dwell_time, free_pools, bound_pools)
    MolecularPools(free_pools, bound_pools, kff, kbb, dwell_values)
end

function _validate_dwell_time(value)
    value isa Real && !isnan(value) && value >= 0 || throw(ArgumentError(
        "dwell_time values must be nonnegative real numbers",
    ))
    Float64(value)
end

function _dwell_time_values(value, free_pools, bound_pools)
    values = if value isa PoolSpecificValues
        value isa PoolSpecificValues{Float64, SymmetricPoolPairKey} || throw(ArgumentError(
            "dwell_time must use symmetric pool-pair values",
        ))
        deepcopy(value)
    elseif isnothing(value)
        PoolSpecificValues{Float64, SymmetricPoolPairKey}(nothing)
    elseif value isa Number
        PoolSpecificValues{Float64, SymmetricPoolPairKey}(_validate_dwell_time(value))
    else
        matrix = Matrix{Float64}(value)
        size(matrix) == (length(free_pools), length(bound_pools)) || throw(ArgumentError(
            "dwell_time must have size ($(length(free_pools)), $(length(bound_pools))), got $(size(matrix))",
        ))
        all(x -> !isnan(x) && x >= 0, matrix) || throw(ArgumentError(
            "dwell_time values must be nonnegative",
        ))
        matrix_values = PoolSpecificValues{Float64, SymmetricPoolPairKey}(nothing)
        for i in eachindex(free_pools), j in eachindex(bound_pools)
            matrix_values[(free_pools[i], bound_pools[j])] = matrix[i, j]
        end
        matrix_values
    end

    free_names = Set(pool.name for pool in free_pools)
    bound_names = Set(pool.name for pool in bound_pools)
    values.default === nothing || _validate_dwell_time(values.default)
    for (pair, pair_value) in values.overrides
        ((pair[1] in free_names && pair[2] in bound_names) ||
         (pair[2] in free_names && pair[1] in bound_names)) || throw(ArgumentError(
            "dwell_time pair $pair must contain one free and one bound pool",
        ))
        pair_value === nothing || _validate_dwell_time(pair_value)
    end
    values
end

function _dwell_time_matrix(values, free_pools, bound_pools, fallback)
    matrix = Matrix{Float64}(undef, length(free_pools), length(bound_pools))
    for i in eachindex(free_pools), j in eachindex(bound_pools)
        value = pool_value(values, (free_pools[i], bound_pools[j]))
        matrix[i, j] = isnothing(value) ? fallback : _validate_dwell_time(value)
    end
    matrix
end

function _validate_pool(pool::FreePool)
    values = (pool.volume_density, pool.R1, pool.R2, pool.off_resonance,
              pool.surface_relaxivity)
    all(value -> isnothing(value) || isfinite(value), values) ||
        throw(ArgumentError("properties of free pool $(pool.name) must be finite when specified"))
    (isnothing(pool.volume_density) || pool.volume_density >= 0) || throw(ArgumentError(
        "volume density of free pool $(pool.name) must be nonnegative when specified",
    ))
    all(value -> isnothing(value) || value >= 0., (pool.R1, pool.R2)) ||
        throw(ArgumentError("R1 and R2 of free pool $(pool.name) must be nonnegative"))
    (isnothing(pool.surface_relaxivity) || pool.surface_relaxivity >= 0.) || throw(ArgumentError(
        "surface relaxivity of free pool $(pool.name) must be nonnegative when specified",
    ))
    (isnothing(pool.permeability) || pool.permeability >= 0.) || throw(ArgumentError(
        "permeability of free pool $(pool.name) must be nonnegative when specified",
    ))
    if !isnothing(pool.diffusivity)
        isfinite(pool.diffusivity) && pool.diffusivity >= 0 || throw(ArgumentError(
            "diffusivity of free pool $(pool.name) must be finite and nonnegative",
        ))
    end
    nothing
end

function _validate_pool(pool::BoundPool)
    values = (pool.surface_density, pool.R1, pool.R2, pool.off_resonance)
    all(value -> isnothing(value) || isfinite(value), values) ||
        throw(ArgumentError("properties of bound pool $(pool.name) must be finite when specified"))
    (isnothing(pool.surface_density) || pool.surface_density >= 0) || throw(ArgumentError(
        "surface density of bound pool $(pool.name) must be nonnegative when specified",
    ))
    all(value -> isnothing(value) || value >= 0., (pool.R1, pool.R2)) ||
        throw(ArgumentError("R1 and R2 of bound pool $(pool.name) must be nonnegative"))
    nothing
end

"""
    fix_pools(pools::MolecularPools; diffusivity=3., R1=0., R2=0.,
              off_resonance=0., dwell_time=0., surface_relaxivity=0.,
              permeability=0., surface_density=0.)

Validate and convert mutable pool definitions into immutable tuples suitable for
use in a simulation. Any value not specified for an individual pool is filled
from the corresponding simulation-wide default.
"""
function fix_pools(
    pools::MolecularPools;
    diffusivity=3.,
    R1=0.,
    R2=0.,
    off_resonance=0.,
    dwell_time=0.,
    surface_relaxivity=0.,
    permeability=0.,
    surface_density=0.,
)
    diffusivity = Float64(diffusivity)
    R1 = Float64(R1)
    R2 = Float64(R2)
    off_resonance = Float64(off_resonance)
    dwell_time = Float64(dwell_time)
    surface_relaxivity = Float64(surface_relaxivity)
    permeability = Float64(permeability)
    surface_density = Float64(surface_density)
    all(isfinite, (diffusivity, R1, R2, off_resonance, surface_relaxivity, surface_density)) ||
        throw(ArgumentError("simulation fallback values must be finite"))
    all(>=(0.), (diffusivity, R1, R2, surface_relaxivity, surface_density)) ||
        throw(ArgumentError("simulation fallback rates, densities, and diffusivity must be nonnegative"))
    (!isnan(dwell_time) && dwell_time >= 0.) || throw(ArgumentError(
        "simulation fallback dwell time must be nonnegative",
    ))
    (!isnan(permeability) && permeability >= 0.) || throw(ArgumentError(
        "simulation fallback permeability must be nonnegative",
    ))
    names = [pool.name for pool in (pools.free..., pools.bound...)]
    length(unique(names)) == length(names) || throw(ArgumentError(
        "pool names must be unique across free and bound pools",
    ))
    foreach(_validate_pool, pools.free)
    foreach(_validate_pool, pools.bound)
    nfree, nbound = length(pools.free), length(pools.bound)
    kff = _exchange_matrix(pools.free_exchange, pools.free, "free_exchange")
    kbb = _exchange_matrix(pools.bound_exchange, pools.bound, "bound_exchange")
    dwell_times = _dwell_time_matrix(pools.dwell_time, pools.free, pools.bound, dwell_time)
    free = Tuple(
        FixedFreePool{index, nfree, nbound}(
            pool.name,
            something(pool.diffusivity, diffusivity),
            something(pool.volume_density, 1.),
            something(pool.R1, R1),
            something(pool.R2, R2),
            something(pool.off_resonance, off_resonance),
            SVector{nbound, Float64}(dwell_times[index, :]),
            SVector{nfree, Float64}(kff[index, :]),
            something(pool.surface_relaxivity, surface_relaxivity),
            something(pool.permeability, permeability),
        )
        for (index, pool) in enumerate(pools.free)
    )
    bound = Tuple(
        FixedBoundPool{index, nfree, nbound}(
            pool.name,
            0.,
            something(pool.surface_density, surface_density),
            something(pool.R1, R1),
            something(pool.R2, R2),
            something(pool.off_resonance, off_resonance),
            SVector{nfree, Float64}(dwell_times[:, index]),
            SVector{nbound, Float64}(kbb[index, :]),
        )
        for (index, pool) in enumerate(pools.bound)
    )
    fixed_free_exchange = _tuple_matrix(kff)
    fixed_bound_exchange = _tuple_matrix(kbb)
    fixed_dwell_time = _tuple_matrix(dwell_times)
    pool_types = Tuple(typeof(pool) for pool in (free..., bound...))
    pool_union = isempty(pool_types) ? Nothing : Core.apply_type(Union, pool_types...)
    FixedMolecularPools{typeof(free), typeof(bound), typeof(fixed_free_exchange),
                        typeof(fixed_bound_exchange), typeof(fixed_dwell_time),
                        pool_union}(
        free, bound, fixed_free_exchange, fixed_bound_exchange,
        fixed_dwell_time,
    )
end

_tuple_matrix(matrix::Matrix) = Tuple(Tuple(row) for row in eachrow(matrix))

"""Immutable tuple-backed pool data stored by the simulation."""
struct FixedMolecularPools{F, B, FF, BB, FB, U}
    free::F
    bound::B
    free_exchange::FF
    bound_exchange::BB
    dwell_time::FB
end

pool_state_type(::FixedMolecularPools{F, B, FF, BB, FB, U}) where {F, B, FF, BB, FB, U} = U

end
