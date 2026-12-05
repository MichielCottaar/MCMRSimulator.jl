"""
Support for selecting a subset of the total signal.

Types:
- [`Subset`](@ref)

Functions:
- [`get_subset`](@ref)
"""
module Subsets
import ..Spins: Snapshot, Spin
import ..Simulations: Simulation, isinside, stuck, inside_labels, bound_label
import ..Properties: FixedFreePool, FixedBoundPool, pool_index

_arguments = """
- `geometry`: user geometry or view that is a subset of the geometry supplied to the simulation (default: the full simulation geometry).
- `bound`: set to true to return only spins bound to a selected obstruction, or false to return only free spins. A named tuple selects bound spins whose surface matches the supplied `cell`, `compartment`, `layer`, and/or `inner` criteria.
- `pool`: select spins assigned to a specific pool by name or named pool object (default: no pool filtering). Cannot be combined with `bound`.
- `inside`: without volume-label selectors, set to true to return spins inside at least one obstruction in `geometry`, or false to return spins outside all its obstructions. An integer selects spins inside exactly that many obstructions. With volume-label selectors, true (or the default) selects spins inside a matching volume and false selects spins not inside a matching volume.
- `cell`, `compartment`, `layer`: select spins by the labels of a containing volume. If any are supplied, spins must be inside a matching volume unless `inside=false`.
- `label_scope`: `:primary` matches only the primary containing volume; `:any` matches any enclosing volume (default: `:primary`).
"""

_pool_name(geometry, pool::FixedFreePool) =
    geometry.free_parameter_tables.pool_names[pool_index(pool)]
_pool_name(geometry, pool::FixedBoundPool) =
    geometry.bound_parameter_tables.pool_names[pool_index(pool)]

"""
    Subset(; geometry=nothing, bound=nothing, pool=nothing, inside=nothing,
        cell=nothing, compartment=nothing, layer=nothing, label_scope=:primary)

This creates a helper object to extract a subset of a [`Snapshot`](@ref) from the total snapshot.
It defines which spins should be kept.
This definition is determined by:
$(_arguments)
"""
struct Subset
    geometry
    bound
    pool::Union{Nothing, Symbol}
    inside::Union{Nothing, Bool, Int}
    cell
    compartment
    layer
    label_scope::Symbol

    function Subset(;
        geometry=nothing, bound=nothing, pool=nothing, inside=nothing,
        cell=nothing, compartment=nothing, layer=nothing, label_scope=:primary,
    )
        !isnothing(bound) && !isnothing(pool) && throw(ArgumentError(
            "`bound` and `pool` cannot be specified together in a Subset",
        ))
        if bound isa NamedTuple
            invalid = setdiff(collect(keys(bound)), [:cell, :compartment, :layer, :inner])
            isempty(invalid) || throw(ArgumentError(
                "unsupported bound surface criteria: $(join(string.(invalid), ", "))",
            ))
            hasproperty(bound, :inner) && !(bound.inner isa Bool) &&
                throw(ArgumentError("bound inner criterion must be Bool"))
            for key in (:cell, :compartment, :layer)
                hasproperty(bound, key) &&
                    !(getproperty(bound, key) isa Union{Symbol, Integer, Nothing}) &&
                    throw(ArgumentError("bound $key criterion must be a label value"))
            end
        elseif !isnothing(bound) && !(bound isa Bool)
            throw(ArgumentError("bound must be Bool or a named tuple of surface criteria"))
        end
        label_scope in (:primary, :any) || throw(ArgumentError(
            "label_scope must be :primary or :any",
        ))
        new(
            geometry, bound, isnothing(pool) ? nothing : Symbol(pool), inside,
            cell, compartment, layer, label_scope,
        )
    end
end

Subset(geometry, bound, inside) = Subset(; geometry, bound, inside)

"""
    get_subset(snapshot, simulation, subset)
    get_subset(snapshot, simulation; geometry=nothing, bound=nothing, pool=nothing, inside=nothing, cell=nothing, compartment=nothing, layer=nothing, label_scope=:primary)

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
    has_volume_label = !isnothing(subset.cell) ||
        !isnothing(subset.compartment) || !isnothing(subset.layer)
    if isnothing(subset.bound) && isnothing(subset.pool) &&
       isnothing(subset.inside) && !has_volume_label
        return snapshot
    end

    include = ones(Bool, length(snapshot))
    if !isnothing(subset.bound)
        bound_state = isnothing(subset.geometry) ?
            stuck(simulation, snapshot) :
            stuck(simulation, subset.geometry, snapshot)
        if subset.bound isa Bool
            include .&= (bound_state .== subset.bound)
        else
            include .&= bound_state
            include .&= [
                _matches_bound_surface(spin, simulation, subset.bound)
                for spin in snapshot
            ]
        end
    end
    if !isnothing(subset.pool)
        include .&= [
            !isnothing(spin.pool) &&
                _pool_name(simulation.geometry, spin.pool) === subset.pool
            for spin in snapshot
        ]
    end
    if !isnothing(subset.inside) &&
       (!has_volume_label ||
        (subset.inside isa Integer && !(subset.inside isa Bool)))
        number_inside = isnothing(subset.geometry) ?
            isinside(simulation, snapshot) :
            isinside(simulation, subset.geometry, snapshot)
        if subset.inside isa Bool
            include .&= ((number_inside .> 0) .== subset.inside)
        else
            include .&= (number_inside .== subset.inside)
        end
    end
    if has_volume_label
        include .&= [
            _matches_volume_label(
                inside_labels(spin, simulation), subset,
            )
            for spin in snapshot
        ]
    end
    return snapshot[include]
end

function _matches_labels(labels, criteria)
    all(key -> getproperty(labels, key) == getproperty(criteria, key), keys(criteria))
end

function _matches_bound_surface(spin, simulation, criteria::NamedTuple)
    labels = bound_label(spin, simulation)
    isnothing(labels) && return false
    all(keys(criteria)) do key
        if key === :inner
            spin.reflection.intersection.inside == criteria.inner
        else
            getproperty(labels, key) == getproperty(criteria, key)
        end
    end
end

function _matches_volume_label(labels, subset)
    criteria = merge(
        isnothing(subset.cell) ? NamedTuple() : (; cell=subset.cell),
        isnothing(subset.compartment) ? NamedTuple() :
            (; compartment=subset.compartment),
        isnothing(subset.layer) ? NamedTuple() : (; layer=subset.layer),
    )
    isempty(keys(criteria)) && return true
    candidates = subset.label_scope === :primary ? Iterators.take(labels, 1) : labels
    matches = any(label -> _matches_labels(label, criteria), candidates)
    subset.inside === false ? !matches : matches
end


end
