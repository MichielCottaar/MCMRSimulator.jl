# [Simulation properties](@id properties)

MRI, diffusion, and collision properties determine how spins evolve in a
simulation. The recommended way to configure them is to label the
[geometry](@ref geometry) with cell and compartment names, and use
[`GlobalProperties`](@ref) to assign values to those labels and to molecular
pools. Geometry describes where the labels apply; `GlobalProperties` describes
the properties associated with them.

## Label the geometry

Set `cell` and `compartment` when constructing a geometry. A group can share a
cell label while its individual obstructions have different compartment labels:

```julia
using MCMRSimulator

geometry = Spheres(
    radius=[1.0, 0.5],
    position=[[0.0, 0.0, 0.0], [3.0, 0.0, 0.0]],
    cell=:neuron,
    compartment=[:soma, :axon],
)
```

Labels are symbols; `nothing` denotes an unlabelled cell or compartment. All
labels used in a geometry must be present on the corresponding
`GlobalProperties` axis, even if no property is assigned specifically to that
label. The default cell axis has no named cells. The default compartment axis
includes common names such as `:soma` and `:axon`; pass an explicit list when
using other names.

## Configure properties for labels

Declare the label axes, select values by label and pool, then pass the
configuration to `Simulation`:

```julia
properties = GlobalProperties(
    cell=[:neuron],
    compartment=[:soma, :axon],
)

properties.R1[pool=:water, cell=:neuron, compartment=:soma] = 1 / 1000
properties.R1[pool=:water, cell=:neuron, compartment=:axon] = 1 / 800
properties.diffusivity[pool=:water, compartment=:axon] = 1.5
properties.R2[pool=:water] = 1 / 80

simulation = Simulation([], geometry=geometry, properties=properties)
```

The example uses the default free pool `:water`. Selectors restrict an
assignment to the specified axis values; omitted axes are broadcast over.
For volume properties, an assignment with no `cell`, `compartment`, or `layer`
selector affects both intracellular and extracellular values. A spatial
selector restricts it to intracellular values. Use `extracellular=true` to
assign the extracellular value separately:

```julia
properties.R1[pool=:water, extracellular=true] = 1 / 1200
```

The selected global volume value comes from the spin's primary volume. 
The concept of "primary volume" is designed to assign values for spins within multiple enclosing volumes.
The volumes are given precendence based on the order with which the labels are provided to the `GlobalProperties` constructor.
So, for `GlobalProperties(compartment=[:soma, :axon])`, a spin inside both the soma and axon will get the parameters associated with the soma.
A spin outside the geometry uses the extracellular value. For details of selectors and assignment, see [`GlobalProperties`](@ref).

When passing `properties` to `Simulation`, set MRI and collision properties on
that object rather than also supplying property keywords to `Simulation`.
For a simple simulation without label-specific settings, property keywords
such as `Simulation([], geometry=geometry, R2=1/80)` are also available.

## Layers and surface sides

`Annuli` have two labeled layers: `layer=1` selects the inner cylinder and
`layer=2` selects the surrounding annulus. Set both labels on the geometry and
choose their values on `GlobalProperties`:

```julia
axon = Annuli(inner=0.5, outer=1.0, cell=:neuron, compartment=:axon)
properties.R1[pool=:water, cell=:neuron, compartment=:axon, layer=1] = 1 / 800
properties.R1[pool=:water, cell=:neuron, compartment=:axon, layer=2] = 1 / 400
simulation = Simulation([], geometry=axon, properties=properties)
```

Layer 1 is the innermost layer. The default `max_layer=2` flag to `GlobalProperties`
includes only layers 1 and 2; increase it when additional layers are needed.

Surface properties can be set separately to the inside or outside surface using
the `inside` flag. Without that selector, assignments apply to both sides. For example:

```julia
properties.surface_density[pool=:membrane, compartment=:axon, inside=true] = 0.5
properties.surface_density[pool=:membrane, compartment=:axon, inside=false] = 0.2
```

## Molecular pools

Define free and bound pool names on `GlobalProperties` and select each pool
when setting its values:

```julia
properties = GlobalProperties(free=[:water, :metabolite], bound=[:membrane])
properties.diffusivity[pool=:water] = 3.0
properties.R2[pool=:metabolite] = 1 / 40
properties.volume_density[pool=:metabolite] = 0.2
properties.surface_density[pool=:membrane] = 0.5
properties.dwell_time[pool=:membrane, target_pool=:water] = 0.4
```

Free pools diffuse in volumes; bound pools reside on surfaces. Use a free pool
with zero diffusivity for a stationary pool in a volume. The default pools are
`:water` and `:membrane`.

## Available properties

Key properties include:

- `R1`, `R2`, and `off_resonance` for magnetisation evolution. Off-resonance can
  also arise from geometry susceptibility and scanner gradients.
- `diffusivity` and `volume_density` for free pools.
- `surface_density` for bound pools, and `dwell_time` for exchange between a bound
  pool and a free pool. Surface density defaults to zero. It is defined relative to the same arbitrary density scale as `volume_density`.
- `permeability` and `surface_relaxivity` for collisions. Zero permeability
  gives an impermeable surface; infinity gives a fully permeable surface.
  Permeability is the same on both sides of the surface (i.e., it cannot be set using the `inside=true/false` keyword).
- `free_exchange` and `bound_exchange` for exchange within the respective
  pool family.

The default `R1`, `R2`, and `off_resonance` values are zero, diffusivity is
`3.0`, and volume density is `1.0`. See [`GlobalProperties`](@ref) for the
available axes and property assignments.

## Advanced: properties on individual obstructions

For configurations that cannot conveniently be expressed with labels, some
properties can also be set directly on a geometry, either for a whole group or
per obstruction. For example, `Spheres(radius=[1., 2.], R2_inside=[0.1, 0.2])`
sets distinct local contributions for two spheres. These local settings have
their own combination rules to deal with overlapping volumes
and are best reserved for advanced configurations.
See the [geometry documentation](@ref geometry) for geometry constructors.
