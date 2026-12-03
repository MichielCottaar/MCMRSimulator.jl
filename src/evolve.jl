"""
Defines the functions that run the actual simulation:
- [`readout`](@ref): get total signal or [`Snapshot`](@ref) at any `MRIBuilder.ADC` objects in the sequences.
- [`evolve`](@ref): Return a single [`Snapshot`](@ref) with the state of the simulation at a given time. This snapshot can be used as initialisation for further runs.

All of these functions call `evolve_to_time` under the hood to actually run the simulation.
"""
module Evolve
import StaticArrays: SVector, MVector
import LinearAlgebra: norm, ⋅
import Rotations
import ..SequenceParts: SequencePart, MultSequencePart, InstantSequencePart, get_readouts, IndexedReadout, empty_sequence, GradientEvent, PulseEvent, parts, repetition_time
import ..Methods: get_time
import ..Spins: @spin_rng, Spin, Snapshot, stuck, SpinOrientationSum, get_sequence, orientation, SpinOrientation, static_vector_type, isinside
import ..Simulations: Simulation, _to_snapshot, spin_type
import ..Relax: relax!
import ..Properties: diffusivity, volume_density, surface_density,
    dwell_time_from_free, dwell_time_from_bound, surface_relaxivity, permeability,
    free_exchange, bound_exchange
import ..Subsets: Subset, get_subset
import ..Reflections: Reflection, possible_reflection_types, previous_hit, direction
import ..Properties: FixedPool, FixedFreePool, FixedBoundPool
import ..Geometries.Internal: Intersection, detect_intersection, permeability_probability,
    FixedGeometry, to_inside_index, is_liminal, tortuosity_transform, IsInside,
    stick_rate_coefficient, iter_pools
import ..Geometries.Internal: update_property_indices!

function _update_isinside!(spin::Spin, reflection::Reflection, geometry::FixedGeometry)
    isnothing(spin.isinside) && return
    indices = to_inside_index(geometry.geometry, reflection.intersection.indices)
    isnothing(indices) && return
    existing = findfirst(isequal(indices), spin.isinside)
    if reflection.inside
        isnothing(existing) && push!(spin.isinside, indices)
    elseif !isnothing(existing)
        deleteat!(spin.isinside, existing)
    end
    sort!(spin.isinside)
    if !isnothing(spin.property_indices)
        update_property_indices!(spin.property_indices, geometry, spin.isinside)
    end
end

"""
Supertype for any Readout accumulator.
"""
abstract type ReadoutAccumulator end
abstract type SingleAccumulator <: ReadoutAccumulator end

"""
    TotalSignalAccumulator(readout_time)

Accumulator used to store the total signal.

The actual state of the `Snapshot` is discarded (unlike [`SnapshotAccumulator`](@ref)),
which can be used by setting `return_snapshot=true` in [`readout`](@ref).

After the simulation a [`SpinOrientationSum`](@ref) will be returned.
"""
struct TotalSignalAccumulator <: SingleAccumulator
    nspins :: Ref{Int}
    invalid_spins :: Dict{Symbol, Int}
    as_vector :: MVector{3, Float64}
    means :: MVector{3, Float64}
    m2 :: MVector{3, Float64}
    nwrite :: Ref{Int}
    TotalSignalAccumulator(time::Number) = new(
        Ref(0),
        Dict{Symbol, Int}(),
        zero(MVector{3, Float64}),
        zero(MVector{3, Float64}),
        zero(MVector{3, Float64}),
        Ref(0)
    )
end

"""
    SnapshotAccumulator(readout_time)

Accumulator used to store the full spin state.

This uses a lot of memory.
If you are just interested in the total signal use [`TotalSignalAccumulator`](@ref) instead
by setting `return_snapshot=false` in [`readout`](@ref).

After the simulation a [`Snapshot`](@ref) will be returned.
"""
struct SnapshotAccumulator{N, S<:Spin{N}} <: SingleAccumulator
    spins :: Vector{Vector{S}}
    time :: Float64
    nwrite :: Ref{Int}
    function SnapshotAccumulator{N}(time::Number, spin_type::Type{S}) where {N, S<:Spin{N}}
        return new{N, S}(
            Vector{S}[],
            Float64(time),
            Ref(0)
        )
    end
end

"""
    FillerAccumulator()

An accumulator that will be used to fill any gaps in the regular grid of the readout accumulation.

After the simulation `nothing` is returned.
"""
struct FillerAccumulator <: SingleAccumulator
end

"""
    GridAccumulator(simulation, start_time; kwargs...)

Creates a grid of accumulators to readout the results of the `simulation` starting at `start_time` ms.

Keywords match the relevant ones described in [`readout`](@ref).

# Properties
- `grid`: 4-dimensional grid of [`SingleAccumulator`](@ref) objects. Each dimension corresponds to a possible dimension of the [`readout`](@ref) output, namely:
    1. multiple sequences
    2. multiple readouts in single repetition time (TR)
    3. subsequent sequence repetitions
    4. individual subsets (see [`Subset`](@ref))
- `flatten`: length-4 vector of booleans indicating which dimensions should be kept when producing the output from [`readout`](@ref).
"""
struct GridAccumulator{T<:SingleAccumulator, S<:Simulation}
    grid :: Array{T, 4}
    subsets :: Vector{Subset}
    simulation :: S
    flatten :: SVector{4, Bool}
    last_readout :: Tuple{Int, Int, Int}
    first_TR :: Int
    invalid_spins :: Vector{Spin}
end

function GridAccumulator(simulation::Simulation{N}, start_time::Number; noflatten=false, subset=Subset(), return_snapshot=false, readouts=nothing, nTR=nothing, kwargs...) where {N}
    flatten_subset = subset isa Subset
    if flatten_subset
        subset = [subset]
    end

    if iszero(N)
        if isnothing(readouts)
            error("Should set `readouts` explicitly when running a simulation with 0 sequences.")
        end
        if !return_snapshot
            error("`return_snapshot` should be set to true when running a simulation with 0 sequences")
        end
        flatten_readouts = readouts isa Number
        use_readouts = flatten_readouts ? [readouts] : readouts
        S = spin_type(simulation, Val(0))

        grid = Array{SnapshotAccumulator{0}}(undef, 1, length(readouts), 1, length(subset))
        for i_r in 1:length(use_readouts)
            for i_s in 1:length(subset)
                grid[1, i_r, 1, i_s] = SnapshotAccumulator{0}(use_readouts[i_r], S)
            end
        end
        to_flatten = SVector{4, Bool}(
            noflatten ? 
            (false, false, false, false) :
            (
                true,
                flatten_readouts,
                true,
                flatten_subset,
            )
        )
        return GridAccumulator(
            grid,
            subset,
            simulation,
            to_flatten,
            (1, argmax(use_readouts), 1),
            0,
            Spin[],
        )
    end

    actual_readouts = [get_readouts(seq, start_time; readouts=readouts, nTR=nTR, kwargs...)[2] for seq in simulation.sequences]

    if any(iszero.(length.(actual_readouts)))
        error("No readouts scheduled for at least one of the sequences.")
    end
    flat_readouts = vcat(actual_readouts...)

    nreadouts = maximum(flat_readouts) do ro
        ro.readout
    end
    flatten_readouts = (
        isnothing(readouts) ?
        nreadouts == 1 :
        readouts isa Number
    )

    first_TR = minimum(flat_readouts) do ro
        ro.TR
    end - 1

    grid_size = (
        N,
        nreadouts,
        maximum(flat_readouts) do ro
            ro.TR
        end - first_TR,
        length(subset)
    )

    as_dict = Dict(
        (sequence, ro.readout, ro.TR) => ro
        for sequence in 1:N for ro in actual_readouts[sequence]
    )
    S = return_snapshot ? spin_type(simulation, Val(1)) : nothing
    acc_type = return_snapshot ?
        SnapshotAccumulator{1, S} :
        TotalSignalAccumulator

    grid = Array{SingleAccumulator}(undef, grid_size...)
    for index in eachindex(IndexCartesian(), grid)
        i_seq, i_readout, i_TR, _ = Tuple(index)
        if (i_seq, i_readout, i_TR + first_TR) in keys(as_dict)
            time = as_dict[(i_seq, i_readout, i_TR + first_TR)].time
            grid[index] = return_snapshot ?
                SnapshotAccumulator{1}(time, S) :
                TotalSignalAccumulator(time)
        else
            grid[index] = FillerAccumulator()
        end
    end
    if !any(isa.(grid, FillerAccumulator))
        grid = Array{acc_type}(grid)
    end
    to_flatten = SVector{4, Bool}(
        noflatten ? 
        (false, false, false, false) :
        (
            simulation.flatten,
            flatten_readouts,
            isnothing(nTR),
            flatten_subset,
        )
    )


    max_readout_time = maximum(flat_readouts) do ro
        ro.time
    end
    last_readout = [key for (key, value) in pairs(as_dict) if value.time == max_readout_time][1]
    return GridAccumulator(
        grid,
        subset,
        simulation,
        to_flatten,
        last_readout,
        first_TR,
        Spin[],
    )
end

"""
    readout!(single_accumulator, spins)

Adds the `spins` to the readout of `single_accumulator`
"""
function readout!(acc::TotalSignalAccumulator, spins::Vector{<:Spin{1}})
    for spin in spins
        if spin.status != :valid
            acc.invalid_spins[spin.status] = get(acc.invalid_spins, spin.status, 0) + 1
            continue
        end
        value = orientation(spin)
        n = acc.nspins[] + 1
        delta = value .- acc.means
        acc.means .+= delta ./ n
        acc.m2 .+= delta .* (value .- acc.means)
        acc.as_vector .+= value
        acc.nspins[] = n
    end
    acc.nwrite[] += 1
end

function readout!(acc::SnapshotAccumulator{N}, spins::Vector{<:Spin{N}}) where {N}
    push!(acc.spins, deepcopy(spins))
    acc.nwrite[] += 1
end

readout!(::FillerAccumulator, spins::Vector{<:Spin{1}}) = nothing

"""
    readout!(grid_accumulator, spins, index_sequence, readout)

Adds the `spins` to the accumulators corresponding to each subset for given sequence and readout.

Returns true if this is the last readout that needs to be considered in the simulation.
"""
function readout!(acc::GridAccumulator, spins::Vector{<:Spin{N}}, index_sequence::Int, readout::IndexedReadout) where {N}
    @assert N <= 1
    if readout.TR <= acc.first_TR
        return false
    end
    for (index_subset, subset) in enumerate(acc.subsets)
        use_spins = get_subset(spins, acc.simulation, subset)
        full_index = CartesianIndex(
            index_sequence,
            readout.readout,
            readout.TR - acc.first_TR,
            index_subset
        )
        readout!(acc.grid[full_index], use_spins)
    end
    return (index_sequence, readout.readout, readout.TR) == acc.last_readout
end


"""
    has_nwrite(accumulator, target)

Returns true if the number of times that each of the accumulators has been written matches `target`.
"""
has_nwrite(acc::SingleAccumulator, nwrite::Int) = acc.nwrite[] == nwrite
has_nwrite(acc::GridAccumulator, nwrite::Int) = all(has_nwrite.(acc.grid, nwrite))
has_nwrite(::FillerAccumulator, nwrite::Int) = true

"""
    fix_accumulator(single_accumulator)

Return the accumulated readout results as a `SpinOrientationSum` or `Snapshot`.
"""
function fix_accumulator(acc::TotalSignalAccumulator; min_spins=0)
    return SpinOrientationSum(
        SpinOrientation(acc.as_vector),
        acc.nspins[],
        inv.(inverse_snr(acc, Int(min_spins))),
        copy(acc.invalid_spins),
    )
end

function standard_error(acc::TotalSignalAccumulator)
    n = acc.nspins[]
    n < 2 && return fill(Inf, 3)
    return sqrt.(max.(zero(Float64), acc.m2 ./ (n - 1) .* n))
end

function inverse_snr(acc::TotalSignalAccumulator, min_spins::Int)
    signal = acc.as_vector
    uncertainty = standard_error(acc)
    transverse_norm = hypot(signal[1], signal[2])
    transverse = if iszero(transverse_norm)
        all(iszero, uncertainty[1:2]) && acc.nspins[] >= min_spins ? zeros(2) : fill(Inf, 2)
    else
        uncertainty[1:2] ./ transverse_norm
    end
    longitudinal = iszero(acc.nspins[]) ? Inf : uncertainty[3] / acc.nspins[]
    return SVector(transverse[1], transverse[2], longitudinal)
end

function converged(acc::TotalSignalAccumulator, target_snr::Float64, min_spins::Int)
    return all(inverse_snr(acc, min_spins) .<= 1 / target_snr)
end

fix_accumulator(acc::SnapshotAccumulator) = Snapshot(vcat(acc.spins...), acc.time)
fix_accumulator(::FillerAccumulator) = nothing

"""
    fix_accumulator(grid_accumulator)

Return the accumulated readout results as an array.
"""
function fix_accumulator(acc::GridAccumulator; min_spins=0)
    warn_invalid_spins(acc.invalid_spins)
    full_grid = map(acc.grid) do cell
        if cell isa TotalSignalAccumulator
            fix_accumulator(cell; min_spins=min_spins)
        else
            fix_accumulator(cell)
        end
    end
    indices = map(acc.flatten) do flatten
        flatten ? 1 : (:)
    end
    return full_grid[indices...]
end

function warn_invalid_spins(spins::AbstractVector{<:Spin})
    isempty(spins) && return
    groups = Dict{Symbol, Vector{Spin}}()
    for spin in spins
        push!(get!(() -> Spin[], groups, spin.status), spin)
    end
    lines = ["There were $(length(spins)) invalid spins."]
    for status in sort!(collect(keys(groups)))
        group = groups[status]
        push!(lines, "- $(length(group)) spins with status $(repr(status)): $(repr(group; context=:limit => true))")
    end
    if haskey(groups, :stuck)
        push!(lines, "Spins with status :stuck bounced 1000000 times in a single step. This is likely caused by overlapping geometries at the positions where the spins got stuck, which is not robustly supported at present.")
    end
    @warn join(lines, "\n")
end

function fix_statistics(acc::GridAccumulator, target_snr::Float64, min_spins::Int)
    full_grid = map(acc.grid) do cell
        if cell isa TotalSignalAccumulator
            (
                standard_error=standard_error(cell),
                snr=inv.(inverse_snr(cell, min_spins)),
                nspins=cell.nspins[],
                invalid_spins=copy(cell.invalid_spins),
            )
        else
            nothing
        end
    end
    indices = map(acc.flatten) do flatten
        flatten ? 1 : (:)
    end
    return full_grid[indices...]
end

function converged(acc::GridAccumulator, target_snr::Float64, min_spins::Int)
    return all(acc.grid) do cell
        cell isa FillerAccumulator || converged(cell, target_snr, min_spins)
    end
end


"""
    readout(simulation; target_snr, readout_times=nothing, batch_size=1000, max_spins=nothing)
    readout(spins, simulation[, readout_times]; bounding_box=<geometry bounds>, skip_TR=0, nTR=1, return_snapshot=false, subset=<all>)

Evolves a set of spins through the [`Simulation`](@ref).
Returns the total signal or a full [`Snapshot`](@ref) at every readout time in the simulated sequences over one or more repetition times (TRs).

For signal simulations, the adaptive form using `target_snr` is recommended. It
simulates independent batches until every signal component, readout, and subset
reaches the target SNR. `max_spins` is unlimited by default. Each batch contributes
to every subset.

# Positional arguments:
- `spins`: Number of spins to simulate or an already existing [`Snapshot`](@ref).
- `simulation`: [`Simulation`](@ref) object defining the environment, scanner, and sequence(s).
- `times` (optional): time of the readouts relative to the start of the TR (in ms). If not provided, the times of any `MRIBuilder.ADC` objects in the sequence will be used (see [`get_readouts`](@ref) for details).

# Keyword arguments:
- `bounding_box`: size of the voxel in which the spins are initiated in um. For non-repeating geometries, the finite geometry bounding box is used by default; otherwise the default is 1000, corresponding to a 1x1x1 mm box centered on zero. Can be set to a [`BoundingBox`](@ref MCMRSimulator.Geometries.BoundingBoxes.BoundingBox) object for more control.
- `skip_TR`: Number of repetition times to skip before starting the readout. 
    Even if set to zero (the default), the simulator will still skip the current TR before starting the readout 
    if the starting snapshot is from a time past one of the sequence readouts.
    See [`get_readouts`](@ref) for details.
- `nTR`: number of TRs for which to store the output. See [`get_readouts`](@ref) for details.
- `return_snapshot`: set to true to output the state of all the spins as a [`Snapshot`](@ref) at each readout instead of a [`SpinOrientationSum`](@ref) with the total signal. This will only work for non-adaptive simulations with a fixed initial snapshot or number of spins.
- `subset`: Return the signal/snapshot for a subset of all spins. Can be set to a single or a vector of [`Subset`](@ref) objects. If set to a vector, this will add an attional dimension to the output.
- `target_snr`: target signal-to-noise ratio for adaptive readout. This is required when calling `readout` with only a [`Simulation`](@ref).
- `batch_size`: number of spins simulated between adaptive convergence checks.
- `max_spins`: optional maximum number of accepted spins in adaptive mode.
- `filter`: an optional [`Subset`](@ref) used to select spins before they are simulated in adaptive mode.
- `return_statistics`: when true in adaptive mode, also return standard errors, SNRs, sample counts, and convergence flags.

# Returns
The function returns an up to 3-dimensional (KxLxMxN) array, with the following dimensions:
- `K`: the number of sequences. This dimension is not included if the simulation only contains a single sequencen (and this single sequence is not passed into the [`Simulation`](@ref) as a vector).
- `L`: the number of readout times with a single TR. This dimension is skipped if the `readout_times` is set to a scalar number. This dimension might contain `nothing`s for sequences that contain fewer `Readout.ADC` objects than the maximum (`M`).
- `M`: the number of TRs (controlled by the `nTR` keyword). If `nTR` is not explicitly set by the user, this dimension is skipped.
- `N`: the number of subsets (controlled by the `subset` keyword). If `subset` is set to a single value (<all> by default), this dimension is skipped.
By default each element of this matrix is either a [`SpinOrientationSum`](@ref) with the total signal and the achieved SNR.
If `return_snapshot=true` is set, each element is the full [`Snapshot`](@ref) instead.
"""
readout(spins, simulation::Simulation, new_readout_times=nothing; bounding_box=nothing, kwargs...) = readout_internal(_to_snapshot(spins, simulation, bounding_box), simulation, new_readout_times; kwargs...)

"""
    readout(simulation; target_snr, readout_times=nothing, batch_size=1000, max_spins=nothing, return_statistics=false, filter=nothing)

Adaptively simulates independent batches of spins until the requested target SNR is
reached for every signal component and subset. Each batch contributes to every
subset before convergence is checked. Set `max_spins` to limit the total number of
accepted spins; it is unlimited by default. A zero transverse signal is accepted after at
least `target_snr^2` spins have contributed to that subset. If a finite
`max_spins` limit is reached without convergence, a warning is emitted.

Set `return_statistics=true` to return the signal together with standard errors,
SNRs, and spin counts.
"""
function readout(simulation::Simulation; target_snr, readout_times=nothing, batch_size=1000, max_spins=nothing, return_statistics=false, bounding_box=nothing, filter=nothing, kwargs...)
    iszero(length(simulation.sequences)) && error("Adaptive readout requires at least one sequence.")
    target_snr > 0 || error("`target_snr` should be positive.")
    batch_size > 0 || error("`batch_size` should be positive.")
    isnothing(filter) || filter isa Subset || error("`filter` should be a Subset or nothing.")
    min_spins = ceil(Int, target_snr^2)
    if !isnothing(max_spins)
        max_spins > 0 || error("`max_spins` should be positive.")
    end

    return_snapshot = get(kwargs, :return_snapshot, false)
    return_snapshot && error("Adaptive readout cannot return snapshots.")
    accumulator = GridAccumulator(simulation, 0.; readouts=readout_times, return_snapshot=false, kwargs...)
    nspins = 0
    while isnothing(max_spins) || nspins < max_spins
        nrun = isnothing(max_spins) ? batch_size : min(batch_size, max_spins - nspins)
        snapshot = _to_snapshot(nrun, simulation, bounding_box)
        if !isnothing(filter)
            snapshot = get_subset(snapshot, simulation, filter)
        end
        if !isempty(snapshot)
            run_readout!(snapshot, simulation, accumulator; readouts=readout_times, kwargs...)
            nspins += length(snapshot)
        end
        if converged(accumulator, Float64(target_snr), Int(min_spins))
            break
        end
    end
    if !converged(accumulator, Float64(target_snr), Int(min_spins))
        @warn "Adaptive readout did not reach target SNR $(target_snr) after $(nspins) spins."
    end
    result = fix_accumulator(accumulator; min_spins=min_spins)
    return return_statistics ? (signal=result, statistics=fix_statistics(accumulator, Float64(target_snr), Int(min_spins))) : result
end

function readout_internal(snapshot::Snapshot{N}, simulation::Simulation{N}, new_readout_times=nothing; return_snapshot=false, kwargs...) where {N}
    if :readouts in keys(kwargs)
        error("readout timings should be set as the 3rd positional argument, not a keyword argument.")
    end
    accumulator = GridAccumulator(simulation, snapshot.time; readouts=new_readout_times, return_snapshot=return_snapshot, kwargs...)
    run_readout!(snapshot, simulation, accumulator; readouts=new_readout_times, kwargs...)
    return fix_accumulator(accumulator)
end


function readout_internal(snapshot::Snapshot{0}, simulation::Simulation{0}, new_readout_times=nothing; kwargs...)
    if :readouts in keys(kwargs)
        error("readout timings should be set as the 3rd positional argument, not a keyword argument.")
    end
    sim_1 = Simulation([empty_sequence()], simulation.geometry, simulation.timestep, true, simulation.verbose)
    snapshot_1 = _to_snapshot(Snapshot(snapshot, 1), sim_1, 500)
    return Snapshot(readout_internal(snapshot_1, sim_1, new_readout_times; kwargs...), 0)
end


# Special case when `spins` is an integer value
# Only run a limited number of spins at a time to save memory
function readout(spins::Integer, simulation::Simulation{N}, new_readout_times=nothing; bounding_box=nothing, return_snapshot=false, kwargs...) where {N}
    if :readouts in keys(kwargs)
        error("readout timings should be set as the 3rd positional argument, not a keyword argument.")
    end
    if iszero(N)
        if !return_snapshot
            error("`return_snapshot` should be set to true when running a simulation with 0 sequences")
        end
        result = readout(spins, Simulation([empty_sequence()], simulation.geometry, simulation.timestep, true, simulation.verbose), new_readout_times; bounding_box=bounding_box, return_snapshot=return_snapshot, kwargs...)
        return Snapshot(result, 0)
    else
        total_magnetisations = spins * N
        nruns = Int(div(total_magnetisations, 1e7, RoundUp))
        if nruns > spins
            nruns = spins
        end
        if simulation.verbose && nruns > 1
            @info "The $spins simulated spins will be split over $nruns independent runs to save memory."
        end
    end

    nspins_min = Int(div(spins, nruns, RoundDown))
    nruns_extra = spins - nspins_min * nruns

    accumulator = GridAccumulator(simulation, 0.; readouts=new_readout_times, return_snapshot=return_snapshot, kwargs...)
    for nspins_run in [
        fill(nspins_min + 1, nruns_extra)...,
        fill(nspins_min, nruns - nruns_extra)...
    ]
        run_readout!(_to_snapshot(nspins_run, simulation, bounding_box), simulation, accumulator; readouts=new_readout_times, kwargs...)
    end
    return fix_accumulator(accumulator)
end

B0(seq) = 3.

"""
    run_readout!(snapshot, simulation, accumulators; kwargs...)

Runs the simulation starting from `snapshot` and filling the `accumulators`.
"""
function run_readout!(snapshot::Snapshot{N}, simulation::Simulation{N}, accumulator::GridAccumulator; kwargs...) where {N}
    @assert N > 0
    B0s = map(B0, simulation.sequences)
    for part in parts(simulation.sequences, snapshot.time, simulation.timestep; kwargs...)
        if process_sequence_step!(snapshot.spins, simulation, part, B0s, accumulator)
            append!(accumulator.invalid_spins, filter(spin -> spin.status != :valid, snapshot.spins))
            return
        end
    end
    error("Simulation ended before all readout accumulators were filled.")
end



"""
    evolve(snapshot, simulation[, new_time]; bounding_box=<geometry bounds>)

Evolves the [`Snapshot`](@ref) through the [`Simulation`](@ref) to a new time.
Returns a [`Snapshot`](@ref) at the new time, which can be used as a basis for further simulation.
"""
function evolve(spins, simulation::Simulation{N}, new_time; TR=nothing, bounding_box=nothing) where {N}
    snapshot = _to_snapshot(spins, simulation, bounding_box)
    if isnothing(TR)
        if snapshot.time > new_time
            error("Cannot evolve snapshot back in time.")
        end
        res = readout_internal(snapshot, simulation, new_time, return_snapshot=true)
    else
        if iszero(N)
            error("Cannot set `TR` in evolve without having a sequence in simulation.")
        end
        rep_time = repetition_time(simulation.sequences[1])
        if !all(repetition_time(s) ≈ rep_time for s in simulation.sequences)
            error("Cannot evolve snapshot for multiple repetition times, because the simulation contains sequences with different TRs. Please set a `new_time` explicitly.")
        end
        if new_time > rep_time
            if isapprox(new_time, rep_time, rtol=1e-3)
                new_time = rep_time
            else
                error("When evolving to a time within a given `TR`, the time cannot be greater than the sequence repetition time.")
            end
        end
        current_TR = get_readouts(simulation.sequences[1], snapshot.time; readouts=new_time, skip_TR=0)[2][1].TR
        res = readout_internal(snapshot, simulation, new_time; skip_TR=TR - current_TR, return_snapshot=true)
    end
    if simulation.flatten || iszero(N)
        return res
    end
    @assert size(res) == (N, )
    S = spin_type(simulation, Val(N))
    spins = S[
        S(
            res[1].spins[index].position,
            SVector{N, SpinOrientation}([
                r.spins[index].orientations[1]
                for r in res
            ]),
            res[1].spins[index].reflection,
            res[1].spins[index].rng,
            deepcopy(res[1].spins[index].isinside),
            res[1].spins[index].status,
            deepcopy(res[1].spins[index].property_indices),
            res[1].spins[index].pool,
        )
        for index in 1:length(snapshot.spins)
    ]
    return Snapshot(
        spins,
        res[1].time
    )
end

function process_sequence_step!(spins, simulation, sequence_part::MultSequencePart, B0s, accumulator) 
    draw_step!(spins, simulation, sequence_part, B0s)
    return apply_instants!(spins, sequence_part.instants, accumulator)
end

"""
    draw_step!(spin(s), simulation, mult_sequence_part, B0s)

Updates the spin based on a random movement through the given geometry for a given `timestep`:
- draws the next location of the particle after `timestep` using its free-pool diffusivity.
  This displacement will take into account the obstructions in `simulation.geometry`.
- The spin orientation will be affected by relaxation (see [`relax!`](@ref)) and potentially by magnetisation transfer during collisions.
"""
function draw_step!(spins::Vector{<:Spin{N}}, simulation::Simulation{N}, sequence_part::MultSequencePart{N}, B0s::AbstractVector{Float64}) where {N}
    Threads.@threads for spin in spins
        draw_step!(spin, simulation, sequence_part, B0s)
    end
end


function draw_step!(spin::Spin{N}, simulation::Simulation{N}, parts::MultSequencePart{N}, B0s::AbstractVector{Float64}, test_new_pos=nothing) where {N}
    spin.status == :valid || return
    pool = spin.pool
    isnothing(pool) && throw(ArgumentError(
        "spin must be assigned a fixed pool before it can be evolved",
    ))
    draw_step!(spin, pool, simulation, parts, B0s, test_new_pos)
end

function draw_step!(spin::Spin{N}, pool::P, simulation::Simulation{N}, parts::MultSequencePart{N}, B0s::AbstractVector{Float64}, test_new_pos=nothing) where {N, P<:FixedPool}
    spin.status == :valid || return
    history = isnothing(test_new_pos) ? nothing : [spin.position]
    iszero(parts.duration) && return history
    @spin_rng spin begin
        _start_step!(spin, pool, simulation, parts, B0s, test_new_pos, history)
    end
    isnothing(history) || push!(history, spin.position)
    history
end

_local_diffusivity(simulation, inside, pool::FixedFreePool) =
    diffusivity(pool, simulation.geometry, inside)

function _start_step!(spin, pool::FixedFreePool, simulation, parts, B0s, test_new_pos, history)
    inside = IsInside(spin.isinside, spin.property_indices)
    diffusivity = _local_diffusivity(simulation, inside, pool)
    new_pos = if isnothing(test_new_pos)
        displacement = tortuosity_transform(simulation.geometry, inside) *
            (randn(SVector{3, Float64}) .* sqrt(2 * diffusivity * parts.duration))
        spin.position + displacement
    else
        SVector{3, Float64}(test_new_pos)
    end
    distance = norm(new_pos - spin.position)
    ratio = iszero(distance) ? 0. : distance / sqrt(2 * diffusivity * parts.duration)
    _advance_free!(spin, pool, inside, nothing, nothing, simulation, parts, B0s,
                   new_pos, ratio, diffusivity, 0., 1000000, history)
end

function _start_step!(spin, pool::FixedBoundPool, simulation, parts, B0s, test_new_pos, history)
    _advance_bound!(spin, pool, spin.reflection, simulation, parts, B0s, 0., 1000000, history)
end

function _advance_bound!(spin, pool::P, reflection::R, simulation, parts, B0s,
                         fraction, budget, history) where {P<:FixedBoundPool, R<:Reflection}
    budget <= 0 && return _exhaust_step!(spin)
    inside = IsInside(spin.isinside, spin.property_indices)
    dwell_times = dwell_time_from_bound(
        pool, simulation.geometry, inside, previous_hit(reflection),
    )
    residence = _bound_residence_time(dwell_times) / parts.duration
    bound_pools = iter_pools(Val(:bound), simulation.geometry)
    exchange_rates = bound_exchange(pool, simulation.geometry, inside, previous_hit(reflection)) .*
        map(bound_pool -> surface_density(
            bound_pool, simulation.geometry, inside, previous_hit(reflection),
        ), bound_pools)
    exchange_fraction = _exchange_time(exchange_rates) / parts.duration
    if exchange_fraction < residence && fraction + exchange_fraction < 1
        next_fraction = fraction + exchange_fraction
        relax!(spin, pool, reflection.inside, simulation, parts, fraction, next_fraction, B0s)
        next_pool = bound_pools[_select_rate_channel(exchange_rates)]
        spin.pool = next_pool
        return _advance_bound!(spin, next_pool, reflection, simulation, parts, B0s,
                               next_fraction, budget - 1, history)
    end
    relax!(spin, pool, reflection.inside, simulation, parts, fraction,
           min(1., fraction + residence), B0s)
    fraction += residence
    fraction >= 1 && return nothing
    free_pool_index = _select_release_pool(dwell_times)
    free_pool = iter_pools(Val(:free), simulation.geometry)[free_pool_index]
    spin.pool = free_pool
    spin.reflection = nothing
    inside = IsInside(spin.isinside, spin.property_indices)
    diffusivity = _local_diffusivity(simulation, inside, free_pool)
    new_pos = spin.position + direction(reflection, (1 - fraction) * parts.duration, diffusivity)
    _advance_free!(spin, free_pool, inside, reflection, previous_hit(reflection),
                   simulation, parts, B0s, new_pos, reflection.ratio_displaced,
                   diffusivity, fraction, budget, history)
end

_exhaust_step!(spin) = (spin.status = :stuck; nothing)

"""Draw a same-family exchange time without consuming randomness for zero rates."""
function _exchange_time(rates)
    total_rate = sum(rates)
    iszero(total_rate) ? Inf : -log(rand()) / total_rate
end

"""Sample exponential release time from the competing free-pool channels."""
function _bound_residence_time(dwell_times)
    isempty(dwell_times) && return Inf
    any(iszero, dwell_times) && return 0.
    total_rate = sum(dwell_time -> isinf(dwell_time) ? 0. : inv(dwell_time), dwell_times)
    iszero(total_rate) && return Inf
    -log(rand()) / total_rate
end

"""Select a channel in proportion to its positive rate, ignoring zero-rate pools."""
function _select_rate_channel(rates)
    isempty(rates) && throw(ArgumentError("cannot select from an empty set of rates"))
    all(rate -> rate >= 0 && !isnan(rate), rates) || throw(ArgumentError(
        "channel rates must be nonnegative and not NaN",
    ))
    max_rate = maximum(rates)
    iszero(max_rate) && throw(ArgumentError("cannot select a channel when all rates are zero"))
    if isinf(max_rate)
        infinite_channels = findall(isinf, rates)
        return length(infinite_channels) == 1 ? only(infinite_channels) : rand(infinite_channels)
    end
    total_rate = sum(rates)
    threshold = rand() * total_rate
    cumulative = 0.
    for (channel, channel_rate) in enumerate(rates)
        cumulative += channel_rate
        threshold < cumulative && return channel
    end
    error("failed to select a positive-rate channel")
end

function _select_release_pool(dwell_times)
    rates = map(dwell_times) do dwell_time
        iszero(dwell_time) ? Inf : isinf(dwell_time) ? 0. : inv(dwell_time)
    end
    _select_rate_channel(rates)
end

# The first collision specializes the loop on its concrete reflection type.
# Subsequent collisions stay iterative unless that type actually changes.
function _advance_free!(spin, pool::P, inside::I, reflection::R, phit::H,
                        simulation, parts, B0s, new_pos, ratio, diffusivity,
                        fraction, budget, history) where {P<:FixedFreePool, I, R, H}
    while budget > 0
        collision = detect_intersection(simulation.geometry, spin.position, new_pos, phit, spin.isinside)
        free_pools = iter_pools(Val(:free), simulation.geometry)
        exchange_rates = free_exchange(pool, simulation.geometry, inside) .*
            map(free_pool -> volume_density(free_pool, simulation.geometry, inside), free_pools)
        exchange_fraction = _exchange_time(exchange_rates) / parts.duration
        collision_fraction = isnothing(collision) ? 1. :
            fraction + (1 - fraction) * max(prevfloat(collision.distance), 0.)
        if fraction + exchange_fraction < collision_fraction
            next_fraction = fraction + exchange_fraction
            distance_fraction = exchange_fraction / (1 - fraction)
            exchange_pos = spin.position + distance_fraction * (new_pos - spin.position)
            relax!(spin, pool, exchange_pos, simulation, parts, fraction, next_fraction, B0s)
            displacement = new_pos - spin.position
            displacement_norm = norm(displacement)
            checkpoint = Reflection{Nothing}(
                nothing, false,
                iszero(displacement_norm) ? zero(displacement) : displacement / displacement_norm,
                ratio,
                (isnothing(reflection) ? 0. : reflection.diffusivity_time_moved) +
                    diffusivity * exchange_fraction * parts.duration,
                (isnothing(reflection) ? 0. : reflection.distance_moved) +
                    norm(exchange_pos - spin.position),
            )
            spin.position = exchange_pos
            isnothing(history) || push!(history, exchange_pos)
            next_pool = free_pools[_select_rate_channel(exchange_rates)]
            spin.pool = next_pool
            next_diffusivity = _local_diffusivity(simulation, inside, next_pool)
            next_pos = iszero(displacement_norm) ? exchange_pos +
                tortuosity_transform(simulation.geometry, inside) *
                (randn(SVector{3, Float64}) .* sqrt(2 * next_diffusivity *
                    (1 - next_fraction) * parts.duration)) :
                exchange_pos + direction(checkpoint, (1 - next_fraction) * parts.duration, next_diffusivity)
            next_ratio = iszero(displacement_norm) && next_diffusivity > 0 ?
                norm(next_pos - exchange_pos) / sqrt(2 * next_diffusivity *
                    (1 - next_fraction) * parts.duration) : ratio
            if iszero(displacement_norm)
                next_displacement = next_pos - exchange_pos
                next_norm = norm(next_displacement)
                checkpoint = Reflection{Nothing}(
                    nothing, false,
                    iszero(next_norm) ? zero(next_displacement) : next_displacement / next_norm,
                    next_ratio, 0., 0.,
                )
            end
            return _advance_free!(spin, next_pool, inside, checkpoint, phit,
                simulation, parts, B0s, next_pos, next_ratio, next_diffusivity,
                next_fraction, budget - 1, history)
        end
        if isnothing(collision)
            relax!(spin, pool, new_pos, simulation, parts, fraction, 1., B0s)
            spin.position = new_pos
            return nothing
        end
        distance = max(prevfloat(collision.distance), 0.)
        next_fraction = fraction + (1 - fraction) * distance
        collision_pos = map((p1, p2) -> distance * p1 + (1 - distance) * p2, new_pos, spin.position)
        relax!(spin, pool, collision_pos, simulation, parts, fraction, next_fraction, B0s)
        next_reflection = _process_collision!(spin, pool, inside, reflection, collision,
            simulation, parts.duration, new_pos, ratio, diffusivity, fraction, distance)
        next_inside = IsInside(spin.isinside, spin.property_indices)
        next_diffusivity = _local_diffusivity(simulation, next_inside, pool)
        spin.position = collision_pos
        isnothing(history) || push!(history, collision_pos)
        budget -= 1
        bound_pool = _adsorbed_pool(pool, next_inside, collision, simulation,
                                   parts.duration, next_diffusivity)
        if !isnothing(bound_pool)
            spin.reflection = next_reflection
            spin.pool = bound_pool
            # Binding consumes this collision iteration; release uses the next.
            return _advance_bound!(spin, bound_pool, next_reflection, simulation,
                                    parts, B0s, next_fraction, budget, history)
        end
        next_pos = spin.position + direction(next_reflection,
            (1 - next_fraction) * parts.duration, next_diffusivity)
        next_hit = previous_hit(next_reflection)
        if isnothing(phit)
            # continue the loop after the first step with previous hits/reflections type correctly set for this geometry
            return _advance_free!(spin, pool, next_inside, next_reflection, next_hit,
                simulation, parts, B0s, next_pos, ratio, next_diffusivity,
                next_fraction, budget, history)
        end
        reflection = next_reflection
        inside = next_inside
        phit = next_hit
        new_pos = next_pos
        diffusivity = next_diffusivity
        fraction = next_fraction
    end
    _exhaust_step!(spin)
end

function _process_collision!(spin, pool::P, inside::I, reflection::R, collision::C,
    simulation, timestep, new_pos, ratio, diffusivity, fraction, distance
) where {P<:FixedFreePool, I, R, C<:Intersection}
    relaxation = surface_relaxivity(pool, simulation.geometry, inside, collision)
    if !iszero(relaxation)
        attenuation = exp(-sqrt(timestep) * relaxation)
        for orientation in spin.orientations
            orientation.transverse *= attenuation
        end
    end
    surface_permeability = permeability(pool, simulation.geometry, inside, collision)
    probability = permeability_probability(
        simulation.geometry, collision, inside, timestep, pool, surface_permeability,
    )
    passes = isone(probability) || !(iszero(probability) || rand() > probability)
    moved = isnothing(reflection) ? 0. : reflection.diffusivity_time_moved
    moved += diffusivity * (1 - fraction) * distance * timestep
    path = norm(new_pos - spin.position) * distance
    path += isnothing(reflection) ? 0. : reflection.distance_moved
    next_reflection = Reflection(collision, new_pos - spin.position, ratio, moved, path, passes;
        ignore_reflection=is_liminal(simulation.geometry) && isempty(spin.isinside))
    passes && _update_isinside!(spin, next_reflection, simulation.geometry)
    next_reflection
end

function _adsorbed_pool(pool::P, inside::I, collision::C, simulation, timestep, diffusivity
) where {P<:FixedFreePool, I, C<:Intersection}
    bound_pools = iter_pools(Val(:bound), simulation.geometry)
    isempty(bound_pools) && return nothing
    dwell_times = dwell_time_from_free(pool, simulation.geometry, inside, collision)
    local_volume_density = volume_density(pool, simulation.geometry, inside)
    rates = map(enumerate(bound_pools)) do (index, bound_pool)
        density = surface_density(bound_pool, simulation.geometry, inside, collision)
        stick_rate_coefficient(
            density, dwell_times[index], diffusivity, local_volume_density,
        )
    end
    total_rate = sum(rates)
    iszero(total_rate) && return nothing
    probability = -expm1(-total_rate * sqrt(timestep))
    probability > 1 && throw(ArgumentError(
        "Magnetisation-transfer sticking probability exceeds 1; " *
        "the timestep is too large to model magnetisation transfer accurately.",
    ))
    rand() < probability || return nothing
    bound_pools[_select_rate_channel(rates)]
end

"""
    apply_instants!(spins, instants, accumulator)

Apply a set of `N` instants to a vector of spins for each of the `N` sequences being simulated.

Each instant can be:
- `nothing`: do nothing
- `MRIBuilder.Components.PulseEvent`: apply RF pulse rotation
- `MRIBuilder.Components.GradientEvent`: add phase corresponding to gradient
- `IndexedReadout`: add the current snapshot to `accumulator`

Returns `true` if this is the final readout and we should stop.
"""
apply_instants!(spins::Vector{<:Spin{N}}, instants::InstantSequencePart{N}, accumulator::GridAccumulator) where {N} = apply_instants!(spins, instants.instants, accumulator)
function apply_instants!(spins::Vector{<:Spin{N}}, instants::AbstractVector, accumulator::GridAccumulator) where {N}
    final = false
    for i in 1:N
        final |= apply_instants!(spins, i, instants[i], accumulator)
    end
    return final
end

apply_instants!(spins::Vector{<:Spin{N}}, instants::AbstractVector{NTuple{0}}, _::GridAccumulator) where {N} = false
apply_instants!(spins::Vector{<:Spin}, index::Int, ::NTuple{0}, _) = false
apply_instants!(spins::Vector{<:Spin}, index::Int, instants::NTuple{1}, accumulator) = apply_instants!(spins, index, instants[1], accumulator)
function apply_instants!(spins::Vector{<:Spin}, index::Int, instants::Tuple, accumulator)
    final = false
    for instant in instants
        final |= apply_instants!(spins, index, instant, accumulator)
    end
    return final
end

function apply_instants!(spins::Vector{<:Spin}, index::Int, grad::GradientEvent, _)
    Threads.@threads for spin in spins
        new_phase = rad2deg(spin.position ⋅ grad.qvec)
        spin.orientations[index].phase += new_phase
    end
    return false
end

function apply_instants!(spins::Vector{<:Spin}, index::Int, readout::IndexedReadout, accumulator::GridAccumulator)
    readout!(accumulator, get_sequence.(spins, index), index, readout)
end

function apply_instants!(spins::Vector{<:Spin{1}}, index::Int, readout::IndexedReadout, accumulator::GridAccumulator)
    readout!(accumulator, spins, index, readout)
end

function apply_instants!(spins::Vector{<:Spin}, index::Int, pulse::PulseEvent, _)
    rotation = Rotations.RotationVec(
        deg2rad(pulse.flip_angle) * cosd(pulse.phase),
        deg2rad(pulse.flip_angle) * sind(pulse.phase),
        0.
    )
    Threads.@threads for spin in spins
        orient = spin.orientations[index]
        new_orient = SpinOrientation(rotation * orientation(orient))
        orient.longitudinal = new_orient.longitudinal
        orient.transverse = new_orient.transverse
        orient.phase = new_orient.phase
    end
    return false
end

end
