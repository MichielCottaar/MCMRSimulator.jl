# [Simulation properties](@id properties)
How the spins behave is determined by the tissue [geometry](@ref geometry), the applied MRI sequences, and user-provided flags determining how the spin magnetisation evolves. Here we discuss how the spin magnetisation evolution can be affected by these user-provided flags.

Generally, properties can be set globally or be assigned to specific molecular pools or individual cells or even parts of a cell.

## Molecular pools
Simulations can contain multiple free and bound molecular pools, each with its own density and MRI properties. Define them with [`MolecularPools`](@ref), then pass the configuration to [`Simulation`](@ref) using `molecular_pools`:

```julia
pools = MolecularPools(
    free=(
        water=(volume_density=1.0, R2=1/80),
        metabolite=(volume_density=0.2, R2=1/40),
    ),
    bound=(
        membrane=(surface_density=0.5, R2=1/20),
    ),
)
simulation = Simulation(sequence; molecular_pools=pools)
```

The named-tuple keys define pool names, and each nested named tuple sets that pool's properties. The [`FreePool`](@ref) and [`BoundPool`](@ref) documentation describes the available properties; see [`MolecularPools`](@ref) for exchange and pool-configuration details. Bound pools are always at the surface; use free pools with zero diffusivity for stationary pools anywhere else.

## MRI properties
MRI properties determine the spin evolution for free and stuck particles. They include:
- the longitudinal relaxation rate `R1`
- the transverse relaxation rate `R2`
- the global `off_resonance` field (i.e., any off-resonance not caused by the sequence or the geometry magnetic susceptibility)
At the [`Simulation`](@ref) level these parameters can be set by supplying the `R1`, `R2`, or `off_resonance` flags, such as:
```julia
simulation = Simulation(sequences, R2=1/80)
```
These MRI properties can be locally altered when defining the [geometry](@ref geometry). The global value is the baseline unless the spin's molecular pool defines its own value, in which case the pool value replaces the global one. Geometry values are additional contributions to that baseline:

- **Volume contributions apply to both free and bound pools.** Each volume containing the spin contributes its value. If volumes overlap, all their contributions are added. This contribution will be added to free and bound pools.
- **Surface contributions apply while a spin is bound to that surface.** The contribution from the surface is added to the baseline and to the contributions from any volumes containing the binding location. This contribution will only be added to bound pools.

For example, with global `R1=1`, `R1_inside=2`, and `R1_surface=4`, a free spin outside the geometry has `R1=1`; a free spin inside has `R1=3`; a bound spin outside has `R1=5`; and a bound spin inside has `R1=7`. If the spin is inside multiple volumes, it receives the `R1_inside` contribution from each one. A pool-specific geometry value replaces the general value for that particular geometry contribution; it does not remove contributions from other geometries. If a pool defines its own `R1`, that value replaces the simulation's global `R1`, and the applicable geometry contributions are then added to it.

There is a subtle difference between setting these parameters for a whole group of spheres at once (`Spheres(..., R2_inside=0.1)`) or for each sphere individually (`Spheres(..., R2_inside=[0.1, 0.1, 0.1])`). The former will increase the `R2` within the whole `Spheres` object uniformly by 0.1. The latter will raise the `R2` within each sphere by 0.1. This means that in the latter case, if the spin is within multiple spheres, it will receive a contribution from each one.

For the off-resonance field there might also be a contribution from the magnetic susceptibility of any [`Cylinders`](@ref), [`Annuli`](@ref), or [`Mesh`](@ref) and a contribution from the scanner gradients.

The default values of `R1`, `R2`, and `off-resonance` are zero. So, if not explicitly set at the global or local level, there will be no intrinsic longitudinal or transverse relaxation and there will be no off-resonance field.

## Diffusivity and density
For a free pool, a specified pool diffusivity replaces the global `Simulation` diffusivity; if it is unspecified, the global value is used. The local `relative_diffusivity` values then multiply this baseline. A bound pool does not diffuse, so its diffusivity is always zero.

Both volume and surface densities are defined with resepect to some arbitarary threshold, which in effect gets set when the user defines the number of spins to simulate at a later stage.
When the `volume_density` is set for individual free pools, this is in reference to that threshold.
Geometry `volume_density` values multiply the pool density, with one contribution from each volume containing the spin.

`surface_density` for bound pools is defined relative to this same threshold and
applies independently to each side of the surface. A single global value is
therefore used on both sides.
A crucial difference is that if this is set at the geometry level, this will override any global value set.
By default, the `surface_density` is zero, so it should be set explicitly for a bound pool to actually contribute any spins.

From the command line interface, the global parameters are set during the `mcmr run` command using `--diffusivity`, `--R1`, and `--R2` keywords.
Local parameters will already have been set at an earlier stage during the creation of the geometry using `mcmr geometry create/create-random`.

## Collision properties
Collision properties determine the behaviour of spins at the time of a collision. Like MRI properties they can be set at the global level (while creating [`Simulation`](@ref)) or overwritten at the local level ([geometry](@ref geometry)). There are four such properties:
- `surface_relaxivity` sets the transverse signal loss at each collision for a free pool.
- `permeability` sets the rate of spins passing through the surface (arbitrary units); it can also be set per free pool. Set it to infinity for a fully permeable surface and zero for an impermeable surface. If spins do not pass through, they undergo regular reflection or may get stuck. Its effect is adjusted for the timestep.

## Exchange parameters
- `surface_density` sets the fallback density of stuck spins per surface side; a bound pool can supply its own `surface_density`. `dwell_time` supplies the fallback residence time, with pool-pair values available in `MolecularPools.dwell_time`; `dwell_time_from_free` and `dwell_time_from_bound` provide the corresponding destination-ordered values for each source pool. These settings can represent water temporarily stuck at membranes or spins in a membrane pool that exchanges with free water.
