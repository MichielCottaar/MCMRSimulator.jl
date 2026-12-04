"""
Support for selecting a subset of the total signal.

Types:
- [`Subset`](@ref)

Functions:
- [`get_subset`](@ref)
"""
module Subsets
import ..Spins: Snapshot, Spin
import ..Simulations: Simulation, isinside, stuck
import ..Properties: FixedFreePool, FixedBoundPool, pool_index

_arguments = """
- `geometry`: user geometry or view that is a subset of the geometry supplied to the simulation (default: the full simulation geometry).
- `bound`: set to true to return only spins bound to a selected obstruction, to false to return spins not bound to one (default: whether spins are bound is not relevant).
- `pool`: select spins assigned to a specific pool by name or named pool object (default: no pool filtering). Cannot be combined with `bound`.
- `inside`: set to true to return spins inside at least one obstruction in `geometry`, or false to return spins outside all its obstructions (default: whether spins are inside is not relevant). An integer selects spins inside exactly that many obstructions in `geometry`.
"""

_pool_name(geometry, pool::FixedFreePool) =
    geometry.free_parameter_tables.pool_names[pool_index(pool)]
_pool_name(geometry, pool::FixedBoundPool) =
    geometry.bound_parameter_tables.pool_names[pool_index(pool)]

"""
    Subset(; geometry=nothing, bound=nothing, pool=nothing, inside=nothing)

This creates a helper object to extract a subset of a [`Snapshot`](@ref) from the total snapshot.
It defines which spins should be kept.
This definition is determined by:
$(_arguments)
"""
struct Subset
    geometry
    bound::Union{Nothing, Bool}
    pool::Union{Nothing, Symbol}
    inside::Union{Nothing, Bool, Int}

    function Subset(; geometry=nothing, bound=nothing, pool=nothing, inside=nothing)
        !isnothing(bound) && !isnothing(pool) && throw(ArgumentError(
            "`bound` and `pool` cannot be specified together in a Subset",
        ))
        new(geometry, bound, isnothing(pool) ? nothing : Symbol(pool), inside)
    end
end

Subset(geometry, bound, inside) = Subset(; geometry, bound, inside)

"""
    get_subset(snapshot, simulation, subset)
    get_subset(snapshot, simulation; geometry=nothing, bound=nothing, pool=nothing, inside=nothing)

Returns a subset of the [`Snapshot`](@ref) from the [`Simulation`](@ref) that obeys some specific properties.
These properties can be either defined by a [`Subset`](@ref) object or a set of keyword arguments.

These keyword arguments are:
$(_arguments)
"""
get_subset(spins::AbstractVector{<:Spin}, args...; kwargs...) = get_subset(Snapshot(spins), args...; kwargs...).spins

get_subset(snapshot::Snapshot, simulation::Simulation; kwargs...) =
    get_subset(snapshot, simulation, Subset(; kwargs...))

function get_subset(snapshot::Snapshot, simulation::Simulation, subset::Subset)
    if !isnothing(subset.pool)
        configured_pools = (
            simulation.geometry.free_parameter_tables.pool_names...,
            simulation.geometry.bound_parameter_tables.pool_names...,
        )
        subset.pool in configured_pools || throw(ArgumentError(
            "pool $(subset.pool) is not configured in this simulation",
        ))
    end
    if isnothing(subset.bound) && isnothing(subset.pool) && isnothing(subset.inside)
        return snapshot
    end

    include = ones(Bool, length(snapshot))
    if !isnothing(subset.bound)
        bound = isnothing(subset.geometry) ?
            stuck(simulation, snapshot) :
            stuck(simulation, subset.geometry, snapshot)
        include .&= (bound .== subset.bound)
    end
    if !isnothing(subset.pool)
        include .&= [
            !isnothing(spin.pool) &&
                _pool_name(simulation.geometry, spin.pool) === subset.pool
            for spin in snapshot
        ]
    end
    if !isnothing(subset.inside)
        number_inside = isnothing(subset.geometry) ?
            isinside(simulation, snapshot) :
            isinside(simulation, subset.geometry, snapshot)
        if subset.inside isa Bool
            include .&= ((number_inside .> 0) .== subset.inside)
        else
            include .&= (number_inside .== subset.inside)
        end
    end
    return snapshot[include]
end


end
