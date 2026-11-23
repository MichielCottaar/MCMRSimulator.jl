"""
    MolecularPoolsConfig

User-facing molecular-pool definitions and their immutable, simulation-ready
representation. Pool objects are mutable so their defaults can be edited before
constructing a [`Simulation`](@ref).
"""
module MolecularPoolsConfig

import LinearAlgebra: diag

export FreePool, BoundPool, MolecularPools, FixedFreePool, FixedBoundPool,
    FixedMolecularPools, fix_pools

"""
    FreePool(name; diffusivity=nothing, density=1., R1=0., R2=0., off_resonance=0.)

Define a free molecular pool. `name` is a unique `Symbol` within a
[`MolecularPools`](@ref) configuration. `diffusivity=nothing` means use the
simulation's global diffusivity; otherwise it is an absolute diffusivity in
μm²/ms. Densities are relative to the reference free-water density.
"""
mutable struct FreePool
    name::Symbol
    diffusivity::Union{Nothing, Float64}
    density::Float64
    R1::Float64
    R2::Float64
    off_resonance::Float64
end

function FreePool(name::Symbol; diffusivity=nothing, density=1., R1=0., R2=0., off_resonance=0.)
    FreePool(name, isnothing(diffusivity) ? nothing : Float64(diffusivity),
             Float64(density), Float64(R1), Float64(R2), Float64(off_resonance))
end
FreePool(name::AbstractString; kwargs...) = FreePool(Symbol(name); kwargs...)

"""
    BoundPool(name; density=0., R1=0., R2=0., off_resonance=0.)

Define a bound molecular pool. Bound pools have zero diffusivity. `density` is
the surface density in μm relative to the reference free-water density.
"""
mutable struct BoundPool
    name::Symbol
    density::Float64
    R1::Float64
    R2::Float64
    off_resonance::Float64
end

function BoundPool(name::Symbol; density=0., R1=0., R2=0., off_resonance=0.)
    BoundPool(name, Float64(density), Float64(R1), Float64(R2), Float64(off_resonance))
end
BoundPool(name::AbstractString; kwargs...) = BoundPool(Symbol(name); kwargs...)

"""Immutable, concrete free-pool data used by a simulation."""
struct FixedFreePool
    name::Symbol
    diffusivity::Float64
    density::Float64
    R1::Float64
    R2::Float64
    off_resonance::Float64
end

"""Immutable, concrete bound-pool data used by a simulation."""
struct FixedBoundPool
    name::Symbol
    density::Float64
    R1::Float64
    R2::Float64
    off_resonance::Float64
end

"""
    MolecularPools(; free=[FreePool(:water)], bound=BoundPool[],
        free_exchange=nothing, bound_exchange=nothing, free_bound_exchange=nothing,
        permeability=0.)

Mutable collection of named molecular pools. Exchange matrices contain the
symmetric pair coefficients `kᵢⱼ`; rows and columns follow the corresponding
pool order. The free-bound matrix has free pools in rows and bound pools in
columns. `permeability` is a scalar broadcast to all free pools or one value per
free pool.
"""
mutable struct MolecularPools
    free::Vector{FreePool}
    bound::Vector{BoundPool}
    free_exchange::Matrix{Float64}
    bound_exchange::Matrix{Float64}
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

function MolecularPools(; free=[FreePool(:water)], bound=BoundPool[],
                        free_exchange=nothing, bound_exchange=nothing,
                        free_bound_exchange=nothing, permeability=0.)
    free_pools = FreePool[free...]
    bound_pools = BoundPool[bound...]
    names = [pool.name for pool in (free_pools..., bound_pools...)]
    length(unique(names)) == length(names) || throw(ArgumentError(
        "pool names must be unique across free and bound pools",
    ))

    nfree, nbound = length(free_pools), length(bound_pools)
    kff = _exchange_matrix(free_exchange, nfree, nfree, "free_exchange"; symmetric=true)
    kbb = _exchange_matrix(bound_exchange, nbound, nbound, "bound_exchange"; symmetric=true)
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
    all(isfinite, values) || throw(ArgumentError("properties of free pool $(pool.name) must be finite"))
    pool.density >= 0 || throw(ArgumentError("density of free pool $(pool.name) must be nonnegative"))
    all(>=(0.), (pool.R1, pool.R2)) || throw(ArgumentError("R1 and R2 of free pool $(pool.name) must be nonnegative"))
    if !isnothing(pool.diffusivity)
        isfinite(pool.diffusivity) && pool.diffusivity >= 0 || throw(ArgumentError(
            "diffusivity of free pool $(pool.name) must be finite and nonnegative",
        ))
    end
    nothing
end

function _validate_pool(pool::BoundPool)
    values = (pool.density, pool.R1, pool.R2, pool.off_resonance)
    all(isfinite, values) || throw(ArgumentError("properties of bound pool $(pool.name) must be finite"))
    pool.density >= 0 || throw(ArgumentError("density of bound pool $(pool.name) must be nonnegative"))
    all(>=(0.), (pool.R1, pool.R2)) || throw(ArgumentError("R1 and R2 of bound pool $(pool.name) must be nonnegative"))
    nothing
end

"""
    fix_pools(pools::MolecularPools; diffusivity=3.)

Validate and convert mutable pool definitions into immutable tuples suitable for
use in a simulation. Unspecified free-pool diffusivities use `diffusivity`.
"""
function fix_pools(pools::MolecularPools; diffusivity=3.)
    isfinite(diffusivity) && diffusivity >= 0 || throw(ArgumentError(
        "global diffusivity must be finite and nonnegative",
    ))
    names = [pool.name for pool in (pools.free..., pools.bound...)]
    length(unique(names)) == length(names) || throw(ArgumentError(
        "pool names must be unique across free and bound pools",
    ))
    foreach(_validate_pool, pools.free)
    foreach(_validate_pool, pools.bound)
    nfree, nbound = length(pools.free), length(pools.bound)
    kff = _exchange_matrix(pools.free_exchange, nfree, nfree, "free_exchange"; symmetric=true)
    kbb = _exchange_matrix(pools.bound_exchange, nbound, nbound, "bound_exchange"; symmetric=true)
    kfb = _exchange_matrix(pools.free_bound_exchange, nfree, nbound, "free_bound_exchange")
    length(pools.permeability) == nfree || throw(ArgumentError(
        "permeability must have one value per free pool ($nfree)",
    ))
    all(x -> !isnan(x) && x >= 0, pools.permeability) || throw(ArgumentError(
        "permeability values must be nonnegative",
    ))

    free = Tuple(FixedFreePool(pool.name,
        something(pool.diffusivity, Float64(diffusivity)), pool.density,
        pool.R1, pool.R2, pool.off_resonance) for pool in pools.free)
    bound = Tuple(FixedBoundPool(pool.name, pool.density, pool.R1, pool.R2,
                                 pool.off_resonance) for pool in pools.bound)
    FixedMolecularPools(free, bound, _tuple_matrix(kff), _tuple_matrix(kbb),
                        _tuple_matrix(kfb), Tuple(pools.permeability))
end

_tuple_matrix(matrix::Matrix) = Tuple(Tuple(row) for row in eachrow(matrix))

"""Immutable tuple-backed pool data stored by the simulation."""
struct FixedMolecularPools{F, B, FF, BB, FB, P}
    free::F
    bound::B
    free_exchange::FF
    bound_exchange::BB
    free_bound_exchange::FB
    permeability::P
end

end
