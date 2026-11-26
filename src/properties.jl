"""
Basic interface for setting the simulation properties

For the main interface see [`Simulation`](@ref MCMRSimulator.Simulations.Simulation).
"""
module Properties

import StaticArrays: SVector

"""
    {property}(fixed_pool)

Returns the default value of the property for the given pool.

    {property}(fixed_pool, fixed_geometry, isinside)

Returns the property value for the volumes containing the spin, combined with
the pool's default value according to the property's accumulation rule.

    {property}(fixed_pool, fixed_geometry, isinside, collision; hit_gap=false)

Returns the property value for the spin at the surface represented by
`collision`. Properties that accumulate across volumes include those volume
contributions as well. Set `hit_gap=true` when the collision is with a gap.

    {property}(simulation, spin)

Returns the property value for the spin in its current simulation state. This is
a convenient interface; internal code should use one of the specialized forms
above.

Replace `{property}` in these signatures with a property token such as `R1`,
`diffusivity`, or `surface_density`.
"""
struct Property{name} end

"""
    accumulate_volume(property) -> +/*/nothing

How this property accumulates its value across multiple enclosing volumes.

Returns nothing if enclosing volumes should be ignored.
"""
function accumulate_volume end

"""
    is_volume_property(property) -> bool

Whether the property is defined within a volume.
"""
function is_volume_property end

"""
    is_surface_property(property) -> bool

Whether the property is defined on the surface.
"""
function is_surface_property end

"""
    for_bound_pool(property) -> bool

Whether the property is defined for the bound pool
"""
function for_bound_pool end

"""
    for_free_pool(property) -> bool

Whether the property is defined for the free pool
"""
function for_free_pool end


for (name, accumulator, volume_property, free_pool, surface_property, bound_pool) in [
        (:R1, (+), true, true, true, true),
        (:R2, (+), true, true, true, true),
        (:off_resonance, (+), true, true, true, true),
        (:dwell_time_from_free, nothing, false, true, true, false),
        (:dwell_time_from_bound, nothing, false, false, true, true),
        (:free_exchange, (+), true, true, false, false),
        (:bound_exchange, nothing, false, false, true, true),
        (:diffusivity, (*), true, true, false, false),
        (:volume_density, (*), true, true, false, false),
        (:surface_density, nothing, false, false, true, true),
        (:permeability, nothing, false, true, true, false),
        (:surface_relaxivity, nothing, false, true, true, false),
]
    if volume_property && isnothing(accumulator)
        error("Volume properties need to define how they accumulate across volumes")
    end
    @eval const $name = Property{$(QuoteNode(name))}()
    @eval accumulate_volume(::Property{$(QuoteNode(name))}) = $accumulator
    @eval is_surface_property(::Property{$(QuoteNode(name))}) = $surface_property
    @eval is_volume_property(::Property{$(QuoteNode(name))}) = $volume_property
    @eval for_bound_pool(::Property{$(QuoteNode(name))}) = $bound_pool
    @eval for_free_pool(::Property{$(QuoteNode(name))}) = $free_pool
end

"""
    gap_value(property, pool)
    gap_value(property, N_free, N_bound)

Returns the property value for gaps.
"""
gap_value(::Property, ::Val{Nf}, ::Val{Nb}) where {Nf, Nb} = 0.
gap_value(::Property{:permeability}, ::Val{Nf}, ::Val{Nb}) where {Nf, Nb} = Inf
gap_value(::Property{:dwell_time_from_free}, ::Val{Nf}, ::Val{Nb}) where {Nf, Nb} =
    zero(SVector{Nb, Float64})
gap_value(::Property{:dwell_time_from_bound}, ::Val{Nf}, ::Val{Nb}) where {Nf, Nb} =
    zero(SVector{Nf, Float64})
gap_value(::Property{:free_exchange}, ::Val{Nf}, ::Val{Nb}) where {Nf, Nb} =
    zero(SVector{Nf, Float64})
gap_value(::Property{:bound_exchange}, ::Val{Nf}, ::Val{Nb}) where {Nf, Nb} =
    zero(SVector{Nb, Float64})



end
