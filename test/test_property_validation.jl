module TestPropertyValidation

using Test
using StaticArrays: SVector
import MCMRSimulator as mr
import MCMRSimulator.Properties: valid_value, ALL_PROPERTIES, build_global_parameter_tables

@testset "Shared property value validation" begin
    for property in values(ALL_PROPERTIES)
        @test valid_value(property, nothing)
        @test valid_value(property, [nothing])
    end
    for property in (mr.diffusivity, mr.volume_density)
        for value in (0., 1., nothing)
            @test valid_value(property, value)
        end
        @test valid_value(property, Union{Nothing, Float64}[0., nothing, 2.])
        @test valid_value(property, SVector(0., 2.))
        for value in (-1., Inf, -Inf, NaN)
            @test !valid_value(property, value)
            @test !valid_value(property, [1., value])
        end
    end
    @test valid_value(mr.off_resonance, -1.)
    @test valid_value(mr.permeability, Inf)
    @test valid_value(mr.dwell_time_from_free, SVector(Inf, 2.))

    pools = (; free=[:water], bound=[:membrane])
    labels = [(nothing, nothing, nothing)]
    @testset "Local and global $(name)" for (name, field) in
            ((:diffusivity, :relative_diffusivity), (:volume_density, :volume_density))
        for value in (-1., Inf, -Inf, NaN)
            for local_value in (value, [1., value])
                group = mr.Spheres(number=2, radius=1.)
                setproperty!(group, field, local_value)
                @test_throws ArgumentError mr.Geometries.Fix.FixProperties.fix_properties(group, pools)
            end
            group = mr.Spheres(radius=1.)
            getproperty(group, field)[:water] = value
            @test_throws ArgumentError mr.Geometries.Fix.FixProperties.fix_properties(group, pools)

            for selectors in ((; extracellular=true), (; cell=nothing))
                globals = mr.GlobalProperties()
                setindex!(getproperty(globals, name), value; selectors...)
                @test_throws ArgumentError build_global_parameter_tables(globals, labels, labels)
            end
        end
    end
    @test build_global_parameter_tables(mr.GlobalProperties(), labels, labels) isa NamedTuple
end

end
