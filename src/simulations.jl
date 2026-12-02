"""
Defines the main [`Simulation`](@ref) object.
"""
module Simulations
import StaticArrays: SVector, SizedVector
import ..Geometries: ObstructionGroup, fix
import ..Geometries: BoundingBox, BoundingBoxNotSupported
import ..Geometries.Internal: FixedGeometry, IsInside, susceptibility_off_resonance, isinside_fixed, all_geometry_ids, inside_cache_type, sorted_property_indices, surface_label, volume_labels, inside_labels, bound_label
import ..Reflections: previous_hit
import ..Spins: Spin, Snapshot, SpinOrientation, UserGeometry, isinside, static_vector_type, stuck, spin_type
import ..Methods: get_time
import ..TimeSteps: TimeStep
import ..SequenceParts: SequenceWaveform, MultSequencePart, parts
import ..Properties: Property, GlobalProperties


"""
    Simulation(
        sequences; geometry=[], properties=nothing, diffusivity=3.,
        R1=0, T1=Inf, R2=0, T2=Inf, off_resonance=0, MT_fraction=0, permeability=0,, 
        timestep=<default parameters>,
    )

Defines the setup of the simulation and stores the output of the run.

# Argument
## General parameters:
- `sequences`: One or more sequences. During the spin random walk the simulation will keep track of the spin magnetisations for all of the provided sequences. Sequences can be filenames of `pulseq` files or `KomaMRIFiles.Sequence` objects.
- `geometry`: Set of obstructions, which can be used to restrict the diffusion, produce off-resonance fields, alter the local T1/T2 relaxation, and as sources of magnetisation transfer.
- `properties`: optional [`GlobalProperties`](@ref) containing the global MRI and collision properties and free/bound pool axes. If omitted, one is created from the MRI and collision keywords. Supply either `properties` or those keywords, not both.
- `diffusivity`: Fallback rate of the random motion in μm²/ms for free pools that do not specify their own value (default: 3). Within the geometry this can be reduced by setting `relative_diffusivity`.
- `verbose`: set to false to silence descriptions of the simulation parameters (default: true).
- `debug`: set to true to collect diagnostics from debug-enabled intersection grids (default: false).

## MRI properties
These parameters determine the evolution and relaxation of the spin magnetisation.
- `R1`/`T1`: sets the longitudinal relaxation rate (R1 in kHz) or relaxation time (T1=1/R1 in ms). This determines how fast the longitudinal magnetisation returns to its equilibrium value of 1.
- `R2`/`T2`: sets the transverse relaxation rate (R2 in kHz) or relaxation time (T2=1/R2 in ms). This determines how fast the transverse magnetisation is lost.
- `off_resonance`: Size of the off-resonance field in this voxel in kHz.
These MRI properties can be overridden by entries in `properties`.

## Collision parameters
These parameters determine how parameters behave when hitting the `geometry`.
They can be overridden by entries in `properties`.
- `MT_fraction`: the fraction of magnetisation transfered between the obstruction and the water spin at each collision.
- `permeability`: the rate of spins passing through the surface in arbitrary units (set to infinity for fully permeable surface).
- `surface_density`: Density of spins stuck on the surface relative to the volume density of hte free water.
- `dwell_time`: Typical time that spins will stay at the surface after getting stuck.
Note that `MT_fraction` and `permeability` are internally adjusted to make their effect independent of the timestep.

## Timestep parameters
`timestep` controls the timepoints at which the simulation is evaluated. 
By default, the maximum allowable timestep will be determined by the geometry and biophysical parameters as described in [`MCMRSimulator.TimeStep`](@ref MCMRSimulator.TimeSteps.TimeStep).
That documentation also describes how to adjust these settings.
The timestep can also be set to a number to ignore any of these parameters.
Note that a too large timestep will lead to inaccurate results.

# Running the simulation
To run a [`Snapshot`](@ref) of spins through the simulations you can use one of the following functions:
- `evolve`: evolves the spins in the snapshot until a single given time and returns that state in a new [`Snapshot`](@ref).
- `readout`: evolves the spins to particular times in each TR and return the total signal at that time (or a [`Snapshot`](@ref)).
"""
struct Simulation{N, NG, G<:FixedGeometry}
    # N sequences, datatype T
    sequences :: Vector{SequenceWaveform}
    geometry :: G
    timestep :: TimeStep
    flatten::Bool
    verbose::Bool
    function Simulation(
        sequences::Vector,
        geometry::FixedGeometry,
        timestep::TimeStep,
        flatten::Bool,
        verbose::Bool
    )
        sequence_waveforms = SequenceWaveform.(sequences)
        nseq = length(sequence_waveforms)
        new{nseq, length(geometry), typeof(geometry)}(
            sequence_waveforms,
            geometry,
            timestep,
            flatten,
            verbose,
        )
    end
end


spin_type(simulation::Simulation{N}, nsequences::Integer=N) where {N} =
    spin_type(simulation.geometry, Val(nsequences))
spin_type(simulation::Simulation, nsequences::Val) = spin_type(simulation.geometry, nsequences)

function _inside_state(simulation::Simulation, spin::Spin)
    if !isnothing(spin.property_indices)
        IsInside(spin.isinside, spin.property_indices)
    elseif !isnothing(spin.isinside)
        IsInside(
            spin.isinside,
            sorted_property_indices(simulation.geometry, spin.isinside),
        )
    else
        isinside_fixed(
            simulation.geometry,
            spin.position,
            previous_hit(spin.reflection),
        )
    end
end

function isinside(simulation::Simulation, spin::Spin)
    length(_inside_state(simulation, spin).property_indices)
end

function isinside(simulation::Simulation, geometry::UserGeometry, spin::Spin)
    inside_property_indices = _inside_state(simulation, spin).property_indices
    geometry_ids = all_geometry_ids(geometry)
    sum(
        !isempty(intersect(geometry_ids, all_geometry_ids(simulation.geometry, property_index)))
        for property_index in inside_property_indices;
        init=0,
    )
end

isinside(simulation::Simulation, snapshot::Snapshot) = [
    isinside(simulation, spin) for spin in snapshot
]

"""
    surface_label(spin::Spin, simulation::Simulation)
    surface_label(snapshot::Snapshot, simulation::Simulation)

Return the label of the surface a bound spin is attached to, or `nothing` if the
spin is not bound or that surface has no label. For a snapshot, return one value
per spin.
"""
function surface_label(spin::Spin, simulation::Simulation)
    stuck(spin) || return nothing
    collision = previous_hit(spin.reflection)
    isnothing(collision) ? nothing : surface_label(simulation.geometry, collision)
end

surface_label(snapshot::Snapshot, simulation::Simulation) =
    [surface_label(spin, simulation) for spin in snapshot]

"""
    volume_labels(spin::Spin, simulation::Simulation)
    volume_labels(snapshot::Snapshot, simulation::Simulation)

Return the set of non-`nothing` labels for the volumes containing a spin. For a
snapshot, return one set per spin.
"""
function volume_labels(spin::Spin, simulation::Simulation)
    volume_labels(simulation.geometry, _inside_state(simulation, spin))
end

volume_labels(snapshot::Snapshot, simulation::Simulation) =
    [volume_labels(spin, simulation) for spin in snapshot]

inside_labels(spin::Spin, simulation::Simulation) =
    inside_labels(simulation.geometry, _inside_state(simulation, spin))

inside_labels(snapshot::Snapshot, simulation::Simulation) =
    [inside_labels(spin, simulation) for spin in snapshot]

function bound_label(spin::Spin, simulation::Simulation)
    stuck(spin) || return nothing
    collision = previous_hit(spin.reflection)
    isnothing(collision) ? nothing : bound_label(simulation.geometry, collision)
end

bound_label(snapshot::Snapshot, simulation::Simulation) =
    [bound_label(spin, simulation) for spin in snapshot]

isinside(simulation::Simulation, geometry::UserGeometry, snapshot::Snapshot) = [
    isinside(simulation, geometry, spin) for spin in snapshot
]

stuck(simulation::Simulation, spin::Spin) = stuck(spin)

function stuck(simulation::Simulation, geometry::UserGeometry, spin::Spin)
    stuck(spin) || return false
    intersection = previous_hit(spin.reflection)
    isnothing(intersection) && return false
    !isempty(intersect(
        all_geometry_ids(geometry),
        all_geometry_ids(simulation.geometry, intersection.property_indices),
    ))
end

stuck(simulation::Simulation, snapshot::Snapshot) = [
    stuck(simulation, spin) for spin in snapshot
]

stuck(simulation::Simulation, geometry::UserGeometry, snapshot::Snapshot) = [
    stuck(simulation, geometry, spin) for spin in snapshot
]

function Simulation(
    sequences;
    diffusivity=nothing,
    geometry=[],
    properties::Union{Nothing, GlobalProperties}=nothing,
    permeability=nothing,
    surface_density=nothing,
    dwell_time=nothing,
    surface_relaxivity=nothing,
    R1=nothing,
    R2=nothing,
    off_resonance=nothing,
    verbose=true,
    debug=false,
    timestep=(),
)
    property_keywords = (;
        diffusivity, permeability, surface_density, dwell_time,
        surface_relaxivity, R1, R2, off_resonance,
    )
    if isnothing(properties)
        properties = GlobalProperties()
        properties.diffusivity = something(diffusivity, 3.)
        properties.permeability = something(permeability, 0.)
        properties.surface_density = something(surface_density, 0.)
        properties.dwell_time = something(dwell_time, 0.)
        properties.surface_relaxivity = something(surface_relaxivity, 0.)
        properties.R1 = something(R1, 0.)
        properties.R2 = something(R2, 0.)
        properties.off_resonance = something(off_resonance, 0.)
    else
        supplied_keywords = Symbol[
            name for (name, value) in pairs(property_keywords) if !isnothing(value)
        ]
        isempty(supplied_keywords) || throw(ArgumentError(
            "`properties` cannot be supplied together with MRI/collision property keywords: " *
            join(string.(supplied_keywords), ", "),
        ))
    end

    flatten = !isa(sequences, AbstractVector)
    if flatten
        sequences = [sequences]
    end
    geometry = fix(geometry, properties; debug)

    maximum_pool_diffusivity = maximum(
        (pool.diffusivity for pool in geometry.molecular_pools.free);
        init=0.,
    )
    if iszero(maximum_pool_diffusivity) && !isempty(geometry.molecular_pools.free) && length(geometry) > 0
        @warn "Restrictive geometry will have no effect, because the diffusivity is set at zero"
    end
    timestep = timestep isa Number ? TimeStep(timestep, Inf) : TimeStep(; verbose=verbose, geometry=geometry, timestep...)
    return Simulation(
        sequences, 
        geometry,
        timestep,
        flatten,
        verbose,
    )
end

function Base.show(io::IO, sim::Simulation{N}) where {N}
    seq_text = sim.flatten ? "single sequence" : "$N sequences"
    pool_diffusivities = map(pool -> pool.diffusivity, sim.geometry.molecular_pools.free)
    diffusivity_text = isempty(pool_diffusivities) ? "none" :
        length(pool_diffusivities) == 1 ? repr(first(pool_diffusivities), context=io) :
        repr(pool_diffusivities, context=io)
    print(io, "Simulation($seq_text, ")
    show(io, sim.geometry)
    print(io, ", D=$(diffusivity_text)um^2/ms")
    print(io, ", $(n_timesteps(sim)) time steps)")
end

"""
    n_timesteps(simulation; readout_times=nothing, start_time=0., nTR=nothing, skip_TR=nothing)

Return the number of timesteps in the simulation's readout schedule as an `Int`.

The timestep count is determined using the same sequence, timestep, and readout
scheduling options as [`readout`](@ref MCMRSimulator.Evolve.readout). `start_time` is the time of the snapshot
from which the simulation starts and defaults to zero.
"""
function n_timesteps(simulation::Simulation; readout_times=nothing, start_time=0., nTR=nothing, skip_TR=nothing)
    return length(parts(
        simulation.sequences,
        start_time,
        simulation.timestep;
        readouts=readout_times,
        nTR=nTR,
        skip_TR=skip_TR,
    ))
end

function _default_bounding_box(simulation::Simulation)
    try
        return BoundingBox(simulation.geometry)
    catch error
        error isa BoundingBoxNotSupported || rethrow()
        return BoundingBox(500)
    end
end

function Snapshot(nspins::Integer, simulation::Simulation{N}, bounding_box=nothing; kwargs...) where {N}
    bounding_box = isnothing(bounding_box) ? _default_bounding_box(simulation) : bounding_box
    Snapshot(nspins, bounding_box, simulation.geometry; nsequences=N, kwargs...)
end
function _constrain_snapshot(snapshot::Snapshot{N}, simulation::Simulation) where {N}
    S = spin_type(simulation, Val(N))
    inside_type = inside_cache_type(simulation.geometry)
    spins = map(snapshot.spins) do spin
        previous = previous_hit(spin.reflection)
        inside = if isnothing(previous) && !isnothing(spin.isinside)
            inside_type(spin.isinside)
        else
            inside_type(isinside_fixed(simulation.geometry, spin.position, previous).inside_of)
        end
        pool = spin.pool
        if isnothing(pool)
            pools = simulation.geometry.molecular_pools
            pool = if stuck(spin)
                isempty(pools.bound) && throw(ArgumentError(
                    "Cannot constrain a bound spin without a configured bound pool",
                ))
                first(pools.bound)
            else
                isempty(pools.free) && throw(ArgumentError(
                    "Cannot constrain a free spin without a configured free pool",
                ))
                first(pools.free)
            end
        end
        S(
            spin.position,
            deepcopy(spin.orientations),
            deepcopy(spin.reflection),
            spin.rng,
            inside,
            spin.status,
            sorted_property_indices(simulation.geometry, inside),
            pool,
        )
    end
    Snapshot(spins, snapshot.time)
end

_to_snapshot(spins::Int, simulation::Simulation, bounding_box) =
    _to_snapshot(Snapshot(spins, simulation, bounding_box), simulation, bounding_box)
_to_snapshot(spins::AbstractVector{<:Real}, simulation::Simulation, bounding_box) = _to_snapshot(Spin(position=spins), simulation, bounding_box)
_to_snapshot(spins::AbstractVector{<:AbstractVector{<:Real}}, simulation::Simulation, bounding_box) = _to_snapshot([Spin(position=pos) for pos in spins], simulation, bounding_box)
function _to_snapshot(spins::AbstractMatrix{<:Real}, simulation::Simulation, bounding_box) 
    if size(spins, 2) != 3
        spins = transpose(spins)
    end
    @assert size(spins, 2) == 3
    _to_snapshot([spins[i, :] for i in 1:size(spins, 1)], simulation, bounding_box)
end
_to_snapshot(spins::Spin, simulation::Simulation, bounding_box) = _to_snapshot([spins], simulation, bounding_box)
_to_snapshot(spins::AbstractVector{<:Spin}, simulation::Simulation, bounding_box) = _to_snapshot(Snapshot(spins), simulation, bounding_box)
function _to_snapshot(spins::Snapshot{1}, simulation::Simulation{nseq}, bounding_box) where {nseq}
    snapshot = nseq == 1 ? deepcopy(spins) : Snapshot(spins, nseq)
    _constrain_snapshot(snapshot, simulation)
end
function _to_snapshot(spins::Snapshot{N}, simulation::Simulation{N}, bounding_box) where {N}
    _constrain_snapshot(deepcopy(spins), simulation)
end

produces_off_resonance(sim::Simulation) = produces_off_resonance(sim.geometry)


function (prop::Property{name})(simulation::Simulation, spin::Spin) where {name}
    isnothing(spin.pool) && throw(ArgumentError(
        "spin must be assigned a fixed pool before querying a simulation property",
    ))
    previous = previous_hit(spin.reflection)
    inside = isnothing(spin.isinside) || isnothing(spin.property_indices) ?
        isinside_fixed(simulation.geometry, spin.position, previous) :
        IsInside(spin.isinside, spin.property_indices)
    collision = stuck(spin) ? previous : nothing
    prop(spin.pool, simulation.geometry, inside, collision)
end

function (prop::Property{name})(simulation::Simulation, position::AbstractVector{<:Real}) where {name}
    isempty(simulation.geometry.molecular_pools.free) && throw(ArgumentError(
        "A free pool is required to evaluate a property at a position",
    ))
    pool = first(simulation.geometry.molecular_pools.free)
    fixed_position = SVector{3, Float64}(position)
    inside = isinside_fixed(simulation.geometry, fixed_position)
    prop(pool, simulation.geometry, inside)
end

"""
    susceptibility_off_resonance(simulation, spin)

Computes the susceptibility off-resonance caused by all susceptibility sources in the [`Simulation`](@ref) affecting the [`Spin`](@ref)

The field is computed in ppm. Knowledge of the scanner `B0` is needed to convert it into KHz.
"""
susceptibility_off_resonance(simulation::Simulation, spin::Spin) =
    susceptibility_off_resonance(
        simulation,
        spin.position,
        stuck(spin) ? previous_hit(spin.reflection) : nothing,
        isnothing(spin.isinside) ? nothing : Internal.IsInside(spin.isinside, spin.property_indices),
    )
susceptibility_off_resonance(
    simulation::Simulation,
    position::AbstractVector,
    previous_hit=nothing,
    isinside=nothing,
) = susceptibility_off_resonance(
    simulation.geometry, SVector{3, Float64}(position), previous_hit, isinside,
)
function susceptibility_off_resonance(
    simulation::Simulation,
    old_pos::AbstractVector,
    new_pos::AbstractVector,
    previous_hit=nothing,
    isinside=nothing,
)
    along_tract = rand()
    susceptibility_off_resonance(
        simulation.geometry,
        SVector{3, Float64}(along_tract * old_pos .+ (1 - along_tract) .* new_pos),
        previous_hit,
        isinside,
    )
end


end
