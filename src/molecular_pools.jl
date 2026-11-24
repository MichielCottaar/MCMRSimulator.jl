"""
    MolecularPoolsConfig

User-facing molecular-pool definitions and their immutable, simulation-ready
representation. Pool objects are mutable so their defaults can be edited before
constructing a [`Simulation`](@ref).
"""
module MolecularPoolsConfig

import LinearAlgebra: diag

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
    FreePool(name; diffusivity=nothing, density=nothing, R1=nothing, R2=nothing, off_resonance=nothing)

Define a free molecular pool. `name` is a unique `Symbol` within a
[`MolecularPools`](@ref) configuration. `diffusivity=nothing` means use the
simulation's global diffusivity; otherwise it is an absolute diffusivity in
μm²/ms. An unspecified density uses the reference free-water density; otherwise
it is relative to that reference.
Unspecified MRI properties inherit the corresponding global simulation value;
explicit values, including zero, replace it.
"""
mutable struct FreePool
    name::Symbol
    diffusivity::Union{Nothing, Float64}
    density::Union{Nothing, Float64}
    R1::Union{Nothing, Float64}
    R2::Union{Nothing, Float64}
    off_resonance::Union{Nothing, Float64}
end

_optional_float(value) = isnothing(value) ? nothing : Float64(value)

function FreePool(
    name::Symbol;
    diffusivity=nothing,
    density=nothing,
    R1=nothing,
    R2=nothing,
    off_resonance=nothing,
)
    FreePool(name, isnothing(diffusivity) ? nothing : Float64(diffusivity),
             _optional_float(density), _optional_float(R1), _optional_float(R2),
             _optional_float(off_resonance))
end
FreePool(name::AbstractString; kwargs...) = FreePool(Symbol(name); kwargs...)

"""
    BoundPool(name; density=nothing, R1=nothing, R2=nothing, off_resonance=nothing)

Define a bound molecular pool. Bound pools have zero diffusivity. `density` is
the surface density in μm relative to the reference free-water density. When
unspecified, it inherits the global `Simulation.surface_density` value.
Unspecified MRI properties inherit the corresponding global simulation value;
explicit values, including zero, replace it.
"""
mutable struct BoundPool
    name::Symbol
    density::Union{Nothing, Float64}
    R1::Union{Nothing, Float64}
    R2::Union{Nothing, Float64}
    off_resonance::Union{Nothing, Float64}
end

function BoundPool(
    name::Symbol;
    density=nothing,
    R1=nothing,
    R2=nothing,
    off_resonance=nothing,
)
    BoundPool(name, _optional_float(density), _optional_float(R1), _optional_float(R2),
              _optional_float(off_resonance))
end
BoundPool(name::AbstractString; kwargs...) = BoundPool(Symbol(name); kwargs...)

"""Common parent for fixed pools; `I` is the pool's local index."""
abstract type FixedPool{I} end

"""Immutable free-pool data whose local index is encoded in its type."""
struct FixedFreePool{I} <: FixedPool{I}
    name::Symbol
    diffusivity::Union{Nothing, Float64}
    density::Union{Nothing, Float64}
    R1::Union{Nothing, Float64}
    R2::Union{Nothing, Float64}
    off_resonance::Union{Nothing, Float64}
end

"""Immutable bound-pool data whose local index is encoded in its type."""
struct FixedBoundPool{I} <: FixedPool{I}
    name::Symbol
    density::Union{Nothing, Float64}
    R1::Union{Nothing, Float64}
    R2::Union{Nothing, Float64}
    off_resonance::Union{Nothing, Float64}
end

"""
    MolecularPools(; free=[FreePool(:water)], bound=[BoundPool(:bound)],
        free_exchange=0., bound_exchange=0., free_bound_exchange=nothing,
        permeability=0.)

Mutable collection of named molecular pools. `free_exchange` and
`bound_exchange` are pool-pair values with a scalar default (zero by default)
and symmetric pair-specific overrides, set using `pools.free_exchange[(a, b)]`.
For compatibility, square symmetric matrices can also be supplied at
construction; rows and columns follow the corresponding pool order.
`free_bound_exchange` is currently a matrix with free pools in rows and bound
pools in columns. `permeability` is a scalar broadcast to all free pools or one
value per free pool.
"""
mutable struct MolecularPools
    free::Vector{FreePool}
    bound::Vector{BoundPool}
    free_exchange::PoolSpecificValues{Float64, SymmetricPoolPairKey}
    bound_exchange::PoolSpecificValues{Float64, SymmetricPoolPairKey}
    free_bound_exchange::Matrix{Float64}
    permeability::Vector{Float64}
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

function MolecularPools(; free=[FreePool(:water)], bound=[BoundPool(:bound)],
                        free_exchange=0., bound_exchange=0.,
                        free_bound_exchange=nothing, permeability=0.)
    free_pools = FreePool[free...]
    bound_pools = BoundPool[bound...]
    names = [pool.name for pool in (free_pools..., bound_pools...)]
    length(unique(names)) == length(names) || throw(ArgumentError(
        "pool names must be unique across free and bound pools",
    ))

    nfree, nbound = length(free_pools), length(bound_pools)
    kff = _exchange_values(free_exchange, free_pools, "free_exchange")
    kbb = _exchange_values(bound_exchange, bound_pools, "bound_exchange")
    kfb = _exchange_matrix(free_bound_exchange, nfree, nbound, "free_bound_exchange")
    permeabilities = permeability isa Number ? fill(Float64(permeability), nfree) : Float64.(permeability)
    length(permeabilities) == nfree || throw(ArgumentError(
        "permeability must be a scalar or have one value per free pool ($nfree)",
    ))
    all(x -> !isnan(x) && x >= 0, permeabilities) || throw(ArgumentError(
        "permeability values must be nonnegative",
    ))
    MolecularPools(free_pools, bound_pools, kff, kbb, kfb, permeabilities)
end

function _validate_pool(pool::FreePool)
    values = (pool.density, pool.R1, pool.R2, pool.off_resonance)
    all(value -> isnothing(value) || isfinite(value), values) ||
        throw(ArgumentError("properties of free pool $(pool.name) must be finite when specified"))
    (isnothing(pool.density) || pool.density >= 0) || throw(ArgumentError(
        "density of free pool $(pool.name) must be nonnegative when specified",
    ))
    all(value -> isnothing(value) || value >= 0., (pool.R1, pool.R2)) ||
        throw(ArgumentError("R1 and R2 of free pool $(pool.name) must be nonnegative"))
    if !isnothing(pool.diffusivity)
        isfinite(pool.diffusivity) && pool.diffusivity >= 0 || throw(ArgumentError(
            "diffusivity of free pool $(pool.name) must be finite and nonnegative",
        ))
    end
    nothing
end

function _validate_pool(pool::BoundPool)
    values = (pool.density, pool.R1, pool.R2, pool.off_resonance)
    all(value -> isnothing(value) || isfinite(value), values) ||
        throw(ArgumentError("properties of bound pool $(pool.name) must be finite when specified"))
    (isnothing(pool.density) || pool.density >= 0) || throw(ArgumentError(
        "density of bound pool $(pool.name) must be nonnegative when specified",
    ))
    all(value -> isnothing(value) || value >= 0., (pool.R1, pool.R2)) ||
        throw(ArgumentError("R1 and R2 of bound pool $(pool.name) must be nonnegative"))
    nothing
end

"""
    fix_pools(pools::MolecularPools)

Validate and convert mutable pool definitions into immutable tuples suitable for
use in a simulation. Unspecified pool values remain unspecified so they can
inherit the appropriate simulation-wide defaults.
"""
function fix_pools(pools::MolecularPools)
    names = [pool.name for pool in (pools.free..., pools.bound...)]
    length(unique(names)) == length(names) || throw(ArgumentError(
        "pool names must be unique across free and bound pools",
    ))
    foreach(_validate_pool, pools.free)
    foreach(_validate_pool, pools.bound)
    nfree, nbound = length(pools.free), length(pools.bound)
    kff = _exchange_matrix(pools.free_exchange, pools.free, "free_exchange")
    kbb = _exchange_matrix(pools.bound_exchange, pools.bound, "bound_exchange")
    kfb = _exchange_matrix(pools.free_bound_exchange, nfree, nbound, "free_bound_exchange")
    length(pools.permeability) == nfree || throw(ArgumentError(
        "permeability must have one value per free pool ($nfree)",
    ))
    all(x -> !isnan(x) && x >= 0, pools.permeability) || throw(ArgumentError(
        "permeability values must be nonnegative",
    ))

    free = Tuple(FixedFreePool{index}(pool.name,
        pool.diffusivity, pool.density,
        pool.R1, pool.R2, pool.off_resonance) for (index, pool) in enumerate(pools.free))
    bound = Tuple(FixedBoundPool{index}(pool.name, pool.density, pool.R1, pool.R2,
                                       pool.off_resonance) for (index, pool) in enumerate(pools.bound))
    fixed_free_exchange = _tuple_matrix(kff)
    fixed_bound_exchange = _tuple_matrix(kbb)
    fixed_free_bound_exchange = _tuple_matrix(kfb)
    fixed_permeability = Tuple(pools.permeability)
    pool_types = Tuple(typeof(pool) for pool in (free..., bound...))
    pool_union = isempty(pool_types) ? Nothing : Core.apply_type(Union, pool_types...)
    FixedMolecularPools{typeof(free), typeof(bound), typeof(fixed_free_exchange),
                        typeof(fixed_bound_exchange), typeof(fixed_free_bound_exchange),
                        typeof(fixed_permeability), pool_union}(
        free, bound, fixed_free_exchange, fixed_bound_exchange,
        fixed_free_bound_exchange, fixed_permeability,
    )
end

_tuple_matrix(matrix::Matrix) = Tuple(Tuple(row) for row in eachrow(matrix))

"""Immutable tuple-backed pool data stored by the simulation."""
struct FixedMolecularPools{F, B, FF, BB, FB, P, U}
    free::F
    bound::B
    free_exchange::FF
    bound_exchange::BB
    free_bound_exchange::FB
    permeability::P
end

pool_state_type(::FixedMolecularPools{F, B, FF, BB, FB, P, U}) where {F, B, FF, BB, FB, P, U} = U

end
