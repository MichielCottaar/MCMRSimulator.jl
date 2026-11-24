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
import ..Geometries.Internal: FixedGeometry, R1, R2, off_resonance, stick_rate_coefficient
import ..MolecularPoolsConfig: FixedPool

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
            global_properties::GlobalProperties,
            intersection,
            pool::P,
        ) where {P<:FixedPool}
            (isnothing(pool.$symbol) ? $symbol(global_properties) : pool.$symbol) + $symbol(
                geometry,
                SVector{3, Float64}(position),
                pool,
                intersection,
            )
        end

        function $symbol(
            position::AbstractVector{<:Number},
            geometry::FixedGeometry,
            global_properties::GlobalProperties=GlobalProperties(),
            intersection=nothing,
        )
            isempty(geometry.molecular_pools.free) && throw(ArgumentError(
                "A free pool is required to evaluate a property at a position",
            ))
            $symbol(position, geometry, global_properties, intersection,
                    first(geometry.molecular_pools.free))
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
