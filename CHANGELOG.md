# Changelog
All notable changes to MCMRSimulator.jl will be documented here.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).
## [Unreleased]
### Added
- Multiple free and bound molecular pools are now supported through `MolecularPools`. Each pool can have its own T1, T2, and diffusivity (for free pools). Bound pools are always at the surface; use free pools with zero diffusivity for stationary pools anywhere else.
### Changed
- Rather than accepting any geometry, `Subset` is now limited to subsets of the simulated geometry. This ensures accuracy of the returned subsets.
- For bound pools the MRI property values (`R1`, `R2`, and `off_resonance`) now include the contributions from enclosing volumes in addition to the contribution from the surface itself.
- Standardized property names across pools and geometry: `volume_density`, `surface_density`, and `surface_relaxivity`; directional dwell-time lookups are now `dwell_time_from_free` and `dwell_time_from_bound`.
- `surface_density` is now defined per side of a surface. A single global value therefore samples twice as many surface spins as before. It can be set separately for the inner and outer surface using the `inside` flag in `GlobalProperties`; the coefficient for transfer into a bound state at a collision has also been doubled to remain consistent with this definition.
- `Annuli` inner volumes now obey the same additive behaviour for MRI properties as any other volume, i.e., setting `Annuli(..., R1_outer_volume=0.1, R1_inner_volume=0.2)` will now lead the effective `R1` inside the inner cylinder to be `0.3` as it is also inside the outer cylinder. The new recommended way to set the inner versus outer properties is using the `layer=1` for the inner cylinder and `layer=2` for the outer annulus using the new `GlobalProperties` interface.
## [v1.2.0]
### Added
- 2D plotting support using a `PlotPlane` is added for `BendyCylinder`, meshes and spheres (and any future objects that can be converted into a mesh).
- Adaptive signal readout using `target_snr`, with optional `batch_size` and `max_spins` controls.
- Per-component, per-subset SNR and standard-error information for accumulated signal readouts.
- `mean=true` support for `longitudinal`, `transverse`, and `orientation`.
- `susceptiblity` option added for `Spheres`. The magnetic susceptiblity is assumed to be uniform throughout the sphere.
- `FiniteCylinders` geometry support for representing connected SWC nodes with spherical endpoints and finite cylindrical connections.
- SWC files now load as connected sphere-and-cylinder geometries by default; `swc_as_spheres=true` remains available for sphere-only loading.
- Pre-filtering support for adaptive readouts using `filter=Subset(...)`.
- CLI `--filter-inside` option for adaptive simulations.
- Liminal geometries for statistically modeling packed cell populations without explicitly solving a global packing problem. They can be created in Julia using `LiminalGeometry` and from the CLI using `mcmr geometry create liminal <output_file> --extracellular-fraction <value> --geometry ...`.
- CATERPillar geometry loading through `read_caterpillar` and `read_geometry`, including conversion of CATERPillar's overlapping sphere output into inner and outer sphere groups for myelinated cells. Magnetic susceptibility of imported myelin is not currently supported.

### Changed
- Grids are now used to partition the geometry by default. This limits the number of obstructions a spin needs to check during each step to just those that are actually close by (i.e., within the same grid element). Disable this gridding by setting `geometry.grid_resolution=inf`.
- CLI signal output now reports per-spin magnetisation values and includes component SNR information.
- Fixed-spin and adaptive total-signal readouts now expose SNR information through `SpinOrientationSum.snr`.
- `--target-snr` and `--Nspins` are mutually exclusive; `--max-spins` is the adaptive upper-bound option.
- Adaptive readout emits a warning when a finite `max_spins` limit is reached before the target SNR.
- The default spin-sampling bounding box now uses the bounds of finite, non-repeating geometries. Empty, repeating, and unbounded geometries continue to use the default 1 mm^3 box.
- Adaptive `max_spins` now counts accepted spins after pre-filtering.
- Stuck spins no longer cause an error to be raised. Instead, the number of stuck spins is reported in a warning and the remaining spins are still used to compute the signal. If the number of stuck spins is large, the resulting signal may be unreliable.

### Optimisation
- Each `Grid` cell now directly stores the relevant piece of the geometry. This greatly reduces the need for multiple memory lookups giving a significant boost to simulating small geometries.
- Collision detection algorithm has been sped up, especially for small geometries
- Whether spins are inside/outside of a specific geometry is now cached.
- Fixed a type instability, which caused the code to slow down when simulating more than ~100 sequences.
- Sequences are now pre-loaded and only split lazily into individual timesteps. This greatly reduces the memory pressure, especially for simulations with small timesteps.

## [v1.1.0]
`v1.1.0` requires Julia 1.12 or later! This is a big change from `v1.0.0` which only supports Julia 1.11.
### Added
- `Spheres` now has an `overlapping` property, which if set to `true` will freely allow spins to pass between overlapping spheres, even if the permeability is not 1.
- `read_swc` has been added to read an SWC file as a sequence of overlapping spheres. Cylindrical connections between the spheres will be added at a later date.
- Pulseq support was expanded substantially: more complete parsing, timing validation, extension handling, and `write_pulseq` filename support.
- `read_pulseq(...; TR=...)` now accepts an explicit TR override.
- Plotting support was kept in-package and updated across geometry, snapshot, trajectory, off-resonance, and sequence diagrams.
### Changed
- This package no longer depends on MRIBuilder to load, run, or plot sequences and now uses a local `read_pulseq` / plotting APIs. MRIBuilder sequences are still supported.
- The CLI app install workflow now follows the new Julia standard: `pkg> app add MCMRSimulator`. This will install the `mcmr` tool in `~/.julia/bin`. Please ensure that is in your PATH.
- The CLI now uses the updated interface and no longer exposes `--bvec`/`--bvecs`.
- The syntax `Spheres(..., R2_inside=0.1)` will now increase the `R2` within the spheres by 0.1 irrespective of how many spheres it is in. This is different from the old behaviour, where the `R2` was raised by 0.1 for each sphere you are in. Use `Spheres(..., R2_inside=fill(0.1, #number of spheres))` to get the old behaviour. The same is true for `R1_inside` and `off_resonance_inside`.

## [v1.0.0]
### Fixed
- Fixed spurious zeroes in susceptibility calculations for spins outside of a non-repeating geometry.
- `tortuosity` parameter in timestep is now correctly spelled (i.e., no longer `turtoisity`)
- Plotting improvements: `plot_geometry(mesh)` has been fixed; documentation for plotting functions looks better now; switched to updated `@recipe` syntax in `Makie.jl`.
### Optimisations
- `readout` is now roughly 5 times faster if return_snapshot=true is set.
## [v0.11.0]
### Added
- Meshes are automatically split into individual components (based on connectivity). The R1/R2/off-resonance can be set individually within each of these components. The component index of each element can be overwritten using `mesh.component = [...]`.
- The `Subset(inside=...)` can now be set to an integer value in addition to `true` or `false`. If set to an integer value the result will only include spins inside exactly that number of obstructions, rather than within any number of obstructions (which is used when `inside=true`).
- The results of multiple subsets (i.e., `SpinOrientationSum` objects) can now be added together. This makes it easier to compute the signal over multiple subsets of the data.
### Changed
- Particles within multiple compartments will now get the R1, R2, and off-resonance contribution from all of them.
- `permeability` is now given as a rate of particles passing through the surface rather than a probability. Set to infinity rather than 1 to get a fully permeable surface.
- `surface_relaxivity` keyword changed to `surface_relaxation`
- `surface_relaxation` parameters now describes an actual rate (after timestep adjustment) and is only applied to the transverse component.
- The simulated sequences will no longer repeat if `nTR` or `skip_TR` are not set in the call to `readout` (or `TR` in the call to `evolve`).
- `evolve` now requires a target time to be set explicitly (i.e., it no longer automatically evolves for 1 TR).
### Fixed
- The off-resonance field generated by a mesh has been fixed.
- The application of finite RF pulses to spins that undergo collisions has been fixed.
- The off-resonance field for a specific step is now correctly calculated at a random position between the step start and end rather than always halfway.
- The timestep now correctly takes into account the permeability.
- Instantaneous readouts and pulses/gradients will now play out in the correct order, even if there is no waiting time in between.
### Optimisations
- A refactoring of the grid overlaying the obstructions has led to a large speedup in the code (due to more efficient memory access).
- Grid resolution is set to a better default.
- Off-resonance field from distant sources is precomputed onto the grid. Only the contribution from local sources is explicitly summed.
- Support for large number of sequences has been greatly sped up.
## [v0.10.0]
### Changed
- **Major**: the sequence generation, I/O, and plotting has now been moved to its own package: [`MRIBuilder.jl`](https://git.fmrib.ox.ac.uk/ndcn0236/mribuilder.jl).
- `random_positions_radii` now has an additional step of repulsion between the cylinders/spheres. This ensures a much smoother density distribution in the output.
- The default variance of the distribution used to generate the radii of the cylinders/spheres in `random_positions_radii` has been decreased from 1 to 0.1 um^2.
- The plotting in MCMRSimulator has been refactored:
    - `plot_sequence` has been moved to `MRIBuilder.jl` and now produces an actual sequence diagram
    - More keywords can be passed on to `plot_geometry`, `plot_off_resonance`, `plot_snapshot`, and `plot_trajectory`. The documentation of these functions now reflects these new keywords.
    - The plotting library `Makie` is now an optional dependency. This greatly speeds up loading time, if plotting is not required.
    - `plot_geometry3d`, `plot_trajectory3d`, and `plot_snapshot3d` have been removed. Use `plot_geometry`, `plot_trajectory`, and `plot_snapshot` (or just `plot`) instead.
    - Plotting of individual snapshots can now be done using `Makie.plot([plot_plane, ]snapshot)`. You can decide whether to plot the spins as points (default), dyads (set `kind=:dyad`), or the total magnetisation as an image (set `kind=:image`). The length of the dyads is set using the `lengthscale` keyword (as in `Makie.arrows`), instead of the `dyadlength` keyword (as previous).
## [v0.9.0]
### Added
- Text files can be used to set geometry positions/radii/etc from the command line.
- New obstruction type: `BendyCylinder`. This cylinder can follow an arbitrary path (defined using splines) and vary in diameter.
- 3D plotting for meshes (and `BendyCylinder`) is now available. Just call `plot(mesh)` or `plot_geometry3d(mesh)`.
### Changed
- Multiple values passed on the `mcmr geometry` on the command line should now be separated by commas and semi-colons rather than spaces
- The `save_memory` option has been removed from meshes, because it did not work properly.
### Fixed
- Fixed occasional leakage through `Walls` that are exactly at the edge of a grid cell or repeat.
- Creation of large meshes has been sped up (and no longer leads to `StackOverflow` errors for very large meshes).
- Off-resonance fields generated from meshes are now correctly modelled using magnetic dipoles rather than magnetic monopoles.
- Size calculation of meshes has been fixed (used in the calculation of the maximum timestep).
- Determining the inside of meshes has been fixed.
- Fixed printing of arrays of `Snapshot`.
### Changed
- CSV output files now contain the name of the sequence file (CLI)
## [v0.8.0]
### Added
- New `mcmr run --bvecs` flag and `rotate_bvecs` function that apply a rotation to all diffusion-weighted gradeints in an MRI sequences
- New `mcmr sequence <name> --scanner` flag to select one of the predefined scanners.
### Changed
- Crusher gradients have been added to the pre-defined sequences (`gradient_echo`, `spin_echo`, and `dwi`).
- For a 3D geometry (i.e., mesh or spheres) if the orientation is set as a vector, this vector represents the new orientation of the geometry x-axis (previously it was the z-axis).
### Fixed
- Greatly speed up generation of Snapshots for simulations with large voxels.
- Playing out the sequence occassionally broke down after multiple repetition times. This has been fixed.
- The `--seed` flag is now actually used in `mcmr run` and also available in `mcmr create-random`
- Fixed an issue that caused `mcmr create-random` to crash
## [v0.7.1]
### Fixed
- Fix parsing of `position` flag in CLI.
- Remove `--init` flag from `mcmr run`, because it has not been implemented yet
## [v0.7.0]
### Added
- New command line interface. See the tutorial in the documentation on how to use it.
- `isinside` now works for meshes. This can be used to filter intra- or extra-cellular water as well as to set a different T1/T2/off-resonance in the intra-cellular space.
- Off-resonance fields can now be calculated for meshes. Set `myelin=true` for the mesh to enable this.
- `split_mesh` function that splits a mesh into connected components (and fixes the mesh normals)
### Changed
- Default diffusivity changed from 0 to 3 um^2/ms
- Replaced `readout`, `trajectory`, and `signal` with a single, improved `readout` function. This new function can:
    - return the total signal or snapshots using on `return_snapshot` keyword
    - either return the signal at the `Readout` objects in the sequence or at any times set when calling the `readout` function
    - allow the signal to equilibriate for multiple repetition times before returning an output (using the new `skip_TR` keyword)
    - return the signal for multiple repetition times (using the new `nTR` keyword)
    - This does not affect the `evolve` function, which has not been changed.
- It is made easier to select a specific subset of spins using `get_subset` or by providing one or more `Subset` objects to the `readout` function.
- Geometries are now mutable.
- The `R1`, `R2`, and `off-resonance` values set by the geometry (inside or stuck) are now added to the global values, rather than replacing them.
- Geometries are now generated by calling their plural type (e.g., `Spheres`, `Annuli`, `Mesh`). Geometries can no longer be generated individually using the singular type (e.g., `Sphere`, `Annulus`) or using a lower-case constructor (e.g., `spheres`, `annuli`). The interface of the plural type closely matches that of the constructors, except for:
    - The "MT_fraction" keyword has been renamed "surface_relaxivity".
    - The "positions" keyword in the geometry constructors (e.g., `Walls` or `Annuli`) is now renamed to "position".
    - The radii of `Cylinders` and `Spheres` are now set using the "radius" keyword rather than as positional arguments.
    - The inner and outer radii of `Annuli` are now set using the "inner" and "outer" keywords rather than as positional arguments.
### Fixed
- Fixed the calculation of the off-resonance fields of annuli and cylinders for oblique magnetic field orientations.
- `random_positions_radii` now accepts a variance of zero.
- Sequence plots now work even for zero-amplitude instant gradients or RF pulses.
### Refactor
- The code is now split up into many Julia modules with each file corresponding to a module. This should not affect the package user.
- The geometry module has been rewritten to separate the user interface for setting/updating the geometry from the internal representation of that geometry. This change meant the internal representation could be optimised for running speed. There are some minor changes in the rewrite (see "Changed" above).
- The collision properties (`permeability`, `surface_density`, `dwell_time`, and `surface_relaxivity`) are no longer stored globally in the simulation. Instead, they are integrated into the fixed geometry object.
## [v0.6.0]
### Added
- Spins getting stuck on the surface. The rate of spins getting stuck is controlled by setting the surface density of stuck spins (relative to volume density) and the dwell time of those spins. This could represent surface tension or magnetisation transfer. Stuck spins can be given different MRI relaxation properties. During `Snapshot` initialisation the correct fraction of spins will be initialised as being stuck on the surface if a `Simulation` object is provided. If a `Snapshot` is generated by giving the number of required spins to `readout`, `evolve`, `trajectory`, or `signal`, stuck spins will always be initialised.
- A new sequence builder paradigm using sequence `BuildingBlock` objects as explained in the "Sequence" section in the tutorial.
- New `gradient_echo` and `spin_echo` functions
- v1.4.0 of the `pulseq` sequence is now supported
### Changed
- The spelling of `read_pulseseq` has been corrected to `read_pulseq`.
- `Sequence` constructor now expected all sequence components (pulses, gradients, and readouts) to be passed on as a vector to a single `components` flag rather than separate `pulses` and `gradients` flags.
### Fixed
- A `DomainError` is now thrown when obstructions are cut off by the repeats.
- The example `Scanner` objects were created with the wrong units. Their maximum gradient strengths and slew rates have now been fixed.
- Fixed gradient strengths and RF pulse phases read from `pulseq` sequence files
## [v0.5.0]
### Added
- Finite RF pulses (`RFPulse`) to more realistically model the effect of these pulses.
- Hierchical properties: MRI relaxation parameters and collision parameters (e.g., permeability) can now set at both the global level and for each obstruction.
- Sequences can now be read from the pulseq format (http://pulseq.github.io/) using `read_pulseq`.
- `run_tests.sh` function which will run the tests and produce a coverage that can be visualised in VS Code by the Coverage Gutters plugin.
### Changed
- Timestep calculation has been simplified to only three parts (see `TimeController` or `propose_times` for details), namely (1) Geometry size scale, (2) Gradient size (whether internal due to myelin/iron off-resonance fields or external), and (3) RF pulse maximum rotation. These can be controlled using:
    - `maximum_timestep`: overrides the maximum timestep set by the geometry size scale and the internal gradient size
    - `gradient_size`: sets the error allowed when evaluating the phase evolution due to internal or external gradients (default: 1 degree). This sets an additional constraint on top of the `maximum_timestep` while there are strong gradients.
    - `rf_rotation`: maximum rotation due to RF pulses that can occur in a single timestep (defualt: 1 degree). This will shorten the timestep while RF pulses are active.
- Made units consistent with angles (i.e., phases and flip angles) in degrees, off-resonance fields in kHz, and gradients in kHz/um.
- `random_positions_radii` now allows a minimum and maximum radius to be set. The minimum radius is set to 0.1 by default.
- `time` function has been renamed `get_time`, so as not to conflict with `Base.time`
- Refactored the `Sequence` interface:
    - `RFPulse` -> `InstantRFPulse` (`RFPulse` now refers to finite RF pulses discussed above)
    - `SequenceComponent` -> `InstantComponent` (`Readout` is no longer a sub-type of this abstract type)
- Relaxation parameters can now be set as relaxation times (T1/T2) in addition to as relaxation rates (R1/R2)
- You will no longer have to iterate over sequences in the output of `signal` and `readout` if the simulation is created with a singular sequence object (e.g., `Simulation(sequence, ...)`). Note that this will not affect simulations with a vector of sequence objects, even if the length of that vector is one (e.g., `Simulation([sequence])`).
- Pretty printing for simulations, sequences, spins, and snapshots is much improved.
- Spin magnetisations are now updated between collisions during the movement rather than only between timesteps.

### Fixed
- In the `readout` output, snapshots were included multiple times for the same timepoint if the same readout time was present across the sequences. This has now been fixed, so that for each sequence there will only be a single snapshot per readout time.
- The `nsequenes` flag in the `Spin` constructor now works.
## [v0.4.0]
### Added
- Support for arbitrary gradient durations and diffusion times in `dwi` thanks to Zhiyu
- Flexible timesteps that dynamically adjust to the sequence(s)
- Obstacles can now be made permeable using the `permeablity` keyword.
### Fixed
- Magnetisation transfer rate is now corrected for the dependence of the collision rate on the timestep
- Running `signal` for a `Simulation` with multiple sequences used to crash. This has now been fixed
- Fix bouncing between repeating walls (used to get escapees)
### Documentation
- Expanded README intro
- Added citation instructions


[Unreleased]: https://git.fmrib.ox.ac.uk/ndcn0236/MCMRSimulator.jl/-/compare/v1.2.0...main
[v1.1.0]: https://git.fmrib.ox.ac.uk/ndcn0236/MCMRSimulator.jl/-/compare/v1.1.0...v1.2.0
[v1.1.0]: https://git.fmrib.ox.ac.uk/ndcn0236/MCMRSimulator.jl/-/compare/v1.0.0...v1.1.0
[v1.0.0]: https://git.fmrib.ox.ac.uk/ndcn0236/MCMRSimulator.jl/-/compare/v0.11.0...v1.0.0
[v0.11.0]: https://git.fmrib.ox.ac.uk/ndcn0236/MCMRSimulator.jl/-/compare/v0.10.0...v0.11.0
[v0.10.0]: https://git.fmrib.ox.ac.uk/ndcn0236/MCMRSimulator.jl/-/compare/v0.9.0...v0.10.0
[v0.9.0]: https://git.fmrib.ox.ac.uk/ndcn0236/MCMRSimulator.jl/-/compare/v0.8.0...v0.9.0
[v0.8.0]: https://git.fmrib.ox.ac.uk/ndcn0236/MCMRSimulator.jl/-/compare/v0.7.1...v0.8.0
[v0.7.1]: https://git.fmrib.ox.ac.uk/ndcn0236/MCMRSimulator.jl/-/compare/v0.7.0...v0.7.1
[v0.7.0]: https://git.fmrib.ox.ac.uk/ndcn0236/MCMRSimulator.jl/-/compare/v0.6.0...v0.7.0
[v0.6.0]: https://git.fmrib.ox.ac.uk/ndcn0236/MCMRSimulator.jl/-/compare/v0.5.0...v0.6.0
[v0.5.0]: https://git.fmrib.ox.ac.uk/ndcn0236/MCMRSimulator.jl/-/compare/v0.4.0...v0.5.0
[v0.4.0]: https://git.fmrib.ox.ac.uk/ndcn0236/MCMRSimulator.jl/-/compare/v0.3.0...v0.4.0
