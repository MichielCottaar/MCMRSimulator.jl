"""
This package supports the running of MR Monte Carlo simulations.

In these simulations hundreds of thousands or millions of [`Spin`](@ref) particles randomly diffuse through some tissue microstructure.
At each timepoint these spins are represented as a [`Snapshot`](@ref) object.
The spin diffusion is constrained by an [`ObstructionGroup`](@ref) (represented internally as [`FixedGeometry`](@ref))
The spins of these particles will be evolved based on the Bloch equations with the field strength and relaxation rates set by the local geometry
and the effect of one or more `MRIBuilder.Sequence` objects.
All these variables are combined into a single [`Simulation`](@ref) object. 
See [`Simulation`](@ref) for how to run the simulation.

Plotting support for the sequence and resulting signal is also available based on [Makie.jl](https://makie.juliaplots.org/stable/).
"""
module MCMRSimulator
include("constants.jl")
include("debug_counters.jl")
include("scanners.jl")
include("methods.jl")
include("properties.jl")
include("geometries/geometries.jl")
include("molecular_pools.jl")
include("reflections.jl")
include("spins.jl")
include("timesteps.jl")
include("pulseq/pulseq.jl")
include("sequence_parts.jl")
include("simulations.jl")
include("relax.jl")
include("subsets.jl")
include("evolve.jl")
include("plot.jl")
include("cli/cli.jl")

import Compat: @compat

import .Constants: gyromagnetic_ratio
@compat public gyromagnetic_ratio

import .DebugCounters: report
@compat public report

import .Scanners: Scanner, B0, gradient_strength, slew_rate, Default_Scanner, Siemens_Prisma, Siemens_Terra, Siemens_Connectom, Siemens_Connectom_v2
export Scanner, Default_Scanner, Siemens_Prisma, Siemens_Terra, Siemens_Connectom, Siemens_Connectom_v2
@compat public B0, gradient_strength, slew_rate

import .Methods: get_time, get_rotation
export get_time
@compat public get_rotation

import .Spins: position, longitudinal, transverse, phase, Spin, Snapshot, SpinOrientation, SpinOrientationSum, isinside, stuck, stuck_to, orientation, snr, FixedXoshiro, get_sequence, spin_sampling
export position, longitudinal, transverse, phase, Spin, Snapshot, spin_sampling, isinside, stuck, stuck_to, orientation, snr, get_sequence
import .Simulations: surface_label, volume_labels
export surface_label, volume_labels
@compat public SpinOrientation, SpinOrientationSum, FixedXoshiro

import .TimeSteps: TimeStep
@compat public TimeStep

import .Pulseq: read_pulseq, write_pulseq
export read_pulseq, write_pulseq

import .SequenceParts: get_readouts, IndexedReadout, parts, PulseEvent, GradientEvent
@compat public get_readouts, parts

import .Simulations: Simulation, susceptibility_off_resonance, n_timesteps
export Simulation
@compat public susceptibility_off_resonance

import .DebugCounters
export DebugCounters

import .Subsets: Subset, get_subset
export Subset
@compat public get_subset

import .Evolve: evolve, readout
export evolve, readout, n_timesteps

import .CLI: run_main
@compat public run_main

import .Geometries: 
    ObstructionGroup, IndexedObstruction,
    Annulus, Annuli,
    Cylinder, Cylinders,
    Wall, Walls,
    Sphere, Spheres,
    FiniteCylinder, FiniteCylinders,
    Ring, BendyCylinder,
    Triangle, Mesh, nvolumes,
    load_mesh, SWCFile, SWCNode, read_swc, read_swc_raw, fix, fix_susceptibility,
    random_positions_radii, write_geometry, read_geometry_json, read_geometry, read_caterpillar, LiminalGeometry
export Annuli, Cylinders, Walls, Spheres, FiniteCylinders, Mesh, load_mesh, read_swc, read_swc_raw, random_positions_radii, BendyCylinder, write_geometry, read_geometry_json, read_geometry, read_caterpillar, LiminalGeometry
@compat public ObstructionGroup, IndexedObstruction, Annulus, Cylinder, Wall, Sphere, FiniteCylinder, Ring, Triangle, nvolumes, fix_susceptibility, fix, SWCFile, SWCNode 

import .Geometries: BoundingBox, BoundingBoxNotSupported
import .Geometries.Internal: FixedGeometry, volume, surface, inverse_mean_free_path
export BoundingBox, BoundingBoxNotSupported
@compat public FixedGeometry, volume, surface, inverse_mean_free_path

import .Properties: Property, R1, R2, off_resonance, diffusivity, volume_density,
    surface_density, dwell_time_from_free, dwell_time_from_bound, free_exchange, bound_exchange,
    permeability, surface_relaxivity, GlobalProperties
export Property, R1, R2, off_resonance, diffusivity, volume_density,
    surface_density, dwell_time_from_free, dwell_time_from_bound, free_exchange, bound_exchange,
    permeability, surface_relaxivity, GlobalProperties

import .MolecularPoolsConfig: FreePool, BoundPool, MolecularPools, FixedMolecularPools
import .Properties: FixedPool, FixedFreePool, FixedBoundPool
export FreePool, BoundPool, MolecularPools
@compat public FixedPool, FixedFreePool, FixedBoundPool, FixedMolecularPools

import .Plot: PlotPlane, plot_snapshot, plot_geometry, plot_trajectory, simulator_movie, plot_off_resonance, plot_sequence
export PlotPlane, plot_snapshot, plot_geometry, plot_trajectory, simulator_movie, plot_off_resonance, plot_sequence

import .Plot: plot_snapshot!, plot_geometry!, plot_trajectory!, plot_off_resonance!
export plot_snapshot!, plot_geometry!, plot_trajectory!, plot_off_resonance!

end
