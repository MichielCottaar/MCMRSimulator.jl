"""
Basic interface for setting the simulation properties

For the main interface see [`Simulation`](@ref MCMRSimulator.Simulations.Simulation).
"""
module Properties

import ..Geometries.Internal
import ..Geometries.Internal: stick_rate_coefficient
import ..MolecularPoolsConfig: FixedFreePool, FixedBoundPool, FixedPool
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
        (:dwell_time_free, nothing, false, true, true, false),
        (:dwell_time_bound, nothing, false, false, true, true),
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

Returns the property value for gaps.
"""
gap_value(::Property, ::FixedPool) = 0.
gap_value(::Property{:permeability}, ::FixedPool) = Inf
gap_value(::Property{:dwell_time_free}, ::FixedPool{I, Nf, Nb}) where {I, Nf, Nb} = zero(SVector{Nb, Float64})
gap_value(::Property{:dwell_time_bound}, ::FixedPool{I, Nf, Nb}) where {I, Nf, Nb} = zero(SVector{Nf, Float64})
gap_value(::Property{:free_exchange}, ::FixedPool{I, Nf, Nb}) where {I, Nf, Nb} = zero(SVector{Nf, Float64})
gap_value(::Property{:bound_exchange}, ::FixedPool{I, Nf, Nb}) where {I, Nf, Nb} = zero(SVector{Nb, Float64})


function (prop::Property{name})(pool::FixedFreePool) where {name}
    if !for_free_pool(prop)
        error("Property $(name) not defined for free water pool $(pool.name).")
    end
    return getproperty(pool, name)
end

function (prop::Property{name})(pool::FixedBoundPool) where {name}
    name === :diffusivity && return 0.
    if !for_bound_pool(prop)
        error("Property $(name) not defined for bound water pool $(pool.name).")
    end
    return getproperty(pool, name)
end

(::Property{:diffusivity})(pool::FixedBoundPool, geometry, isinside, collision=nothing; hit_gap=false) = 0.

function (prop::Property{name})(pool::FixedPool, geometry, isinside, collision=nothing; hit_gap=false) where {name}
    retrieve_surface = !isnothing(collision)
    if !retrieve_surface && !is_volume_property(prop)
        error("Cannot retreive surface property $name without providing the collision with a surface element.")
    end
    if retrieve_surface && !is_surface_property(prop)
        error("Cannot retreive volume property $name when a collision has been provided.")
    end
    if retrieve_surface && pool isa FixedFreePool && for_bound_pool(prop) && for_free_pool(prop)
        error("Surface MRI properties for bound pools cannot be queried with a free pool collision.")
    end

    if hit_gap
        if !is_surface_property(prop)
            error("Cannot retreive volume property $name for a gap")
        end
        return gap_value(prop, pool)
    end

    base = prop(pool)

    accumulator = accumulate_volume(prop)
    volume_name = name === :diffusivity ? :relative_diffusivity : name
    after_volume = if isnothing(accumulator)
        base
    else
        accumulator(base, Internal.accumulate_value(
            accumulator, getfield(geometry.volume, volume_name), geometry, isinside, pool,
        ))
    end
    if !retrieve_surface
        return after_volume
    end
    surface_name = name === :surface_density ? :density :
        name === :surface_relaxivity ? :surface_relaxation :
        name === :dwell_time_free ? :dwell_time_from_free :
        name === :dwell_time_bound ? :dwell_time_from_bound : name
    surface_value = Internal.get_value(getfield(geometry.surface, surface_name), collision, pool)
    if isnothing(accumulator)
        return surface_value
    else
        return accumulator(after_volume, surface_value)
    end
end


"""
    stick_probability(surface_density, dwell_time, diffusivity, timestep[, volume_density=1.])

Computes the probability of a spin getting stuck at the surface given
a [`surface_density`](@ref) and [`dwell_time`](@ref)
as well as the local diffusivity (in um^2/ms), timestep (in ms), and local
volume density relative to extracellular water. The local volume density
defaults to one.
"""
function stick_probability(
    surface_density::Number,
    dwell_time::Number,
    diffusivity::Number,
    timestep::Number,
    volume_density::Number=1.,
)
    coefficient = stick_rate_coefficient(
        surface_density, dwell_time, diffusivity, volume_density,
    )
    probability = -expm1(-coefficient * sqrt(timestep))
    probability > 1 && throw(ArgumentError(
        "Magnetisation-transfer sticking probability exceeds 1; " *
        "the timestep is too large to model magnetisation transfer accurately.",
    ))
    probability
end
end
