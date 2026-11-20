"""
Basic interface for setting the simulation properties

For the main interface see [`Simulation`](@ref MCMRSimulator.Simulations.Simulation).

Types:
- [`MCMRSimulator.GlobalProperties`](@ref MCMRSimulator.Properties.GlobalProperties)

Methods:
- `R1`
- `R2`
- `off_resonance`
- `stick_probability`
"""
module Properties

import StaticArrays: SVector
import ..Geometries.Internal: FixedGeometry, R1, R2, off_resonance

"""
    GlobalProperties(; R1=0, R2=0, off_resonance=0)

Stores global MRI and collision properties.
"""
struct GlobalProperties
    R1 :: Float64
    R2 :: Float64
    off_resonance :: Float64
end

function GlobalProperties(; R1=0, R2=0, off_resonance=0) 
    GlobalProperties(R1, R2, off_resonance)
end

for symbol in propertynames(GlobalProperties())
    @eval begin
        $symbol(global_properties::GlobalProperties) = getproperty(global_properties, $(QuoteNode(symbol)))
    end
end

for symbol in (:R1, :R2, :off_resonance)
    @eval begin
        function $symbol(
            position::AbstractVector{<:Number},
            geometry::FixedGeometry,
            global_properties::GlobalProperties=GlobalProperties(),
            intersection=nothing,
        )
            $symbol(global_properties) + $symbol(
                geometry,
                SVector{3, Float64}(position),
                intersection,
            )
        end
    end
end

function Base.show(io::IO, prop::GlobalProperties)
    print(io, "GlobalProperties(")
    for (func, units) in [
        (R1, "kHz"),
        (R2, "kHz"),
        (off_resonance, "kHz"),
    ]
        value = func(prop)
        if !iszero(value) && !isinf(value) && !isnan(value)
            print(io, "$(nameof(func))=$(value)$(units), ")
        end
    end
    print(io, ")")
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
    if iszero(surface_density)
        return 0.
    elseif isinf(dwell_time)
        return 0.
    elseif iszero(diffusivity) || iszero(volume_density)
        throw(ArgumentError(
            "Cannot balance magnetisation transfer with positive surface density, finite dwell time, " *
            "and zero free-pool diffusivity or volume density.",
        ))
    elseif iszero(dwell_time)
        error("Cannot have a dwell time of zero for any surface containing bound spins.")
    else
        exponent = sqrt(π * timestep / diffusivity) * surface_density / (2 * dwell_time * volume_density)
        probability = -expm1(-exponent)
        probability > 1 && throw(ArgumentError(
            "Magnetisation-transfer sticking probability exceeds 1; " *
            "the timestep is too large to model magnetisation transfer accurately.",
        ))
        return probability
    end
end
end
