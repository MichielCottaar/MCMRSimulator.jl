# [Simulation properties](@id properties)
How the spins behave is determined by the tissue [geometry](@ref geometry), the applied MRI sequences, and user-provided flags determining how the spin magnetisation evolves. Here we discuss how the spin magnetisation evolution can be affected by these user-provided flags.

For example, one such flag is the `diffusivity`, which can be set as a keyword argument while generating the [`Simulation`](@ref).
## MRI properties
MRI properties determine the spin evolution for free and stuck particles. They include:
- the longitudinal relaxation rate `R1`
- the transverse relaxation rate `R2`
- the global `off_resonance` field (i.e., any off-resonance not caused by the sequence or the geometry magnetic susceptibility)
At the [`Simulation`](@ref) level these parameters can be set by supplying the `R1`, `R2`, or `off_resonance` flags (see [`MCMRSimulator.GlobalProperties`](@ref)), such as:
```julia
simulation = Simulation(sequences, R2=1/80)
```
These MRI properties can be locally altered when defining the [geometry](@ref geometry). The global value is the baseline unless the spin's molecular pool defines its own value, in which case the pool value replaces the global one. Geometry values are additional contributions to that baseline:

- **Volume contributions apply to both free and bound pools.** Each volume containing the spin contributes its value. If volumes overlap, all their contributions are added.
- **Surface contributions apply while a spin is bound to that surface.** The contribution from the surface is added to the baseline and to the contributions from any volumes containing the binding location.

For example, with global `R1=1`, `R1_inside=2`, and `R1_surface=4`, a free spin outside the geometry has `R1=1`; a free spin inside has `R1=3`; a bound spin outside has `R1=5`; and a bound spin inside has `R1=7`. If the spin is inside multiple volumes, it receives the `R1_inside` contribution from each one. A pool-specific geometry value replaces the general value for that particular geometry contribution; it does not remove contributions from other geometries. If a pool defines its own `R1`, that value replaces the simulation's global `R1`, and the applicable geometry contributions are then added to it.

For the off-resonance field there might also be a contribution from the magnetic susceptibility of any [`Cylinders`](@ref), [`Annuli`](@ref), or [`Mesh`](@ref).

## Diffusivity and density
For a free pool, a specified pool diffusivity replaces the global `Simulation` diffusivity; if it is unspecified, the global value is used. The local `relative_diffusivity` values then multiply this baseline. A bound pool does not diffuse, so its diffusivity is always zero.

Free-pool density is relative to the reference free-water density. Geometry `volume_density` values multiply the pool density, with one contribution from each volume containing the spin.

Surface density keeps its absolute-value fallback behavior. For a bound pool at a surface, the selected value is the first one specified in this order: a pool-specific value on that surface, a general value on that surface, the pool's `BoundPool.density`, or the global `Simulation.surface_density` (zero by default). An explicit zero is a value, not a request to fall back.

There is a subtle difference between setting these parameters for a whole group of spheres at once (`Spheres(..., R2_inside=0.1)`) or for each sphere individually (`Spheres(..., R2_inside=[0.1, 0.1, 0.1])`). The former will increase the `R2` within the whole `Spheres` object uniformly by 0.1. The latter will raise the `R2` within each sphere by 0.1. This means that in the latter case, if the spin is within multiple spheres, it will receive a contribution from each one.

If not set at the global or local level, there will be no longitudinal or transverse relaxation and there will be no off-resonance field.

From the command line interface, the global parameters are set during the `mcmr run` command using `--diffusivity`, `--R1`, and `--R2` keywords.
Local parameters will already have been set at an earlier stage during the creation of the geometry using `mcmr geometry create/create-random`.

## Collision properties
Collision properties determine the behaviour of spins at the time of a collision. Like MRI properties they can be set at the global level (while creating [`Simulation`](@ref)) or overwritten at the local level ([geometry](@ref geometry)). There are four such properties:
- [`MCMRSimulator.surface_relaxation`](@ref): the rate with which transverse signal is lost at every collision. This rate is multiplied by the square root of the timestep to ensure the actual attenuation is timestep-indeptendent.
- [`MCMRSimulator.permeability`](@ref): the rate of spins passing through the surface (arbitrary units). Set to infinity for a purely permeable surface and to zero for an impermeable surface (default). If the spins do not pass through, they will undergo regular reflection (or get stuck, see below). Like `MT_fraction` it will be adjusted to take into account the timestep.
- [`MCMRSimulator.surface_density`](@ref) and [`MCMRSimulator.dwell_time`](@ref): These control the density and dwell time of spins on the surface. Depending on the MRI properties assigned to these stuck particles (see above), these stuck particles can be used to represent water stuck at the membranes due to surface tension or spins in the membrane itself (which is in exchange with the free water through magnetisation transfer).
