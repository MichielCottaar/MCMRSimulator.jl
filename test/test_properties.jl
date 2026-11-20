module TestProperties

using Test
using StaticArrays: SVector
import MCMRSimulator as mr
import MCMRSimulator.Geometries.Fix: fix
import MCMRSimulator.Geometries.Internal: IsInside, isinside_fixed, relative_diffusivity, volume_density
import MCMRSimulator.Geometries.Internal.Properties: get_value

@testset "Volume factors" begin
    origin = SVector(0., 0., 0.)
    outside = SVector(3., 0., 0.)
    for (field, lookup) in ((:relative_diffusivity, relative_diffusivity), (:volume_density, volume_density))
        @testset "$field" begin
            @test lookup(fix([]), origin) == 1.
            @test lookup(fix(mr.Walls()), origin) == 1.
            for constructor in (mr.Spheres, mr.Cylinders)
                @test lookup(fix(constructor(radius=1.)), origin) == 1.
                geometry = constructor(; radius=1., field => 0.3)
                fixed = fix(geometry)
                @test lookup(fixed, origin) == 0.3
                @test lookup(fixed, outside) == 1.
                @test lookup(fixed, isinside_fixed(fixed, origin)) == 0.3
                @test lookup(fixed, IsInside(())) == 1.

                for invalid in (-1., Inf, -Inf, NaN, [0.5, Inf])
                    invalid_geometry = constructor(; radius=1., field => invalid)
                    @test_throws ArgumentError fix(invalid_geometry)
                end
                for invalid in (-1., Inf, -Inf, NaN)
                    setproperty!(geometry, field, invalid)
                    @test_throws ArgumentError fix(geometry)
                    setproperty!(geometry, field, 0.3)
                    setindex!(getproperty(geometry, field), invalid, 1)
                    @test_throws ArgumentError fix(geometry)
                    setproperty!(geometry[1], field, 0.3)
                    setproperty!(geometry[1], field, invalid)
                    @test_throws ArgumentError fix(geometry)
                end
                setproperty!(geometry, field, 0.3)
                @test lookup(fix(geometry), origin) == 0.3
                setproperty!(geometry, field, 0.)
                @test lookup(fix(geometry), origin) == 0.
                setproperty!(geometry, field, 2.)
                @test lookup(fix(geometry), origin) == 2.
            end

            @testset "Overlap and shared values" begin
                shared = mr.Spheres(; radius=1., position=[[0., 0., 0.], [0.5, 0., 0.]], field => 0.5)
                individual = mr.Spheres(; radius=1., position=[[0., 0., 0.], [0.5, 0., 0.]], field => [0.5, 0.2])
                @test lookup(fix(shared), origin) == 0.5
                @test lookup(fix(individual), origin) ≈ 0.1
                @test lookup(fix(individual), SVector(-0.75, 0., 0.)) == 0.5
                @test lookup(fix([shared, mr.Cylinders(; radius=1., field => 0.4)]), origin) ≈ 0.2
                @test lookup(fix(shared[2:2]), origin) == 0.5
                @test lookup(fix(individual[2:2]), origin) == 0.2
                getproperty(individual[2:2], field)[1] = 0.4
                @test lookup(fix(individual), origin) ≈ 0.2

                # Fixing also validates values written directly to backing arrays.
                getproperty(individual, field).value[1] = NaN
                @test_throws ArgumentError fix(individual)
            end

            @testset "Annulus corrections" begin
                inner_field = Symbol(field, :_inner_volume)
                outer_field = Symbol(field, :_outer_volume)
                shell = SVector(0.75, 0., 0.)
                for (inner, outer) in ((0.2, 0.5), (2., 0.5), (0., 0.5), (0., 0.))
                    geometry = mr.Annuli(; inner=0.5, outer=1., inner_field => inner, outer_field => outer)
                    fixed = fix(geometry)
                    @test lookup(fixed, origin) ≈ inner
                    @test lookup(fixed, shell) == outer
                    @test lookup(fixed, outside) == 1.
                    correction = first(get_value(getproperty(fixed.volume, field), (1,)))
                    @test correction == (iszero(outer) ? 1. : inner / outer)
                end
                @test_throws ArgumentError fix(mr.Annuli(; inner=0.5, outer=1., inner_field => 1., outer_field => 0.))
                @test_throws ArgumentError fix(mr.Annuli(; inner=0.5, outer=1., inner_field => [0., 1.], outer_field => 0.))

                # Exercise scalar/vector broadcasting in both directions.
                for (inner, outer, expected) in (([0.2, 0.4], 0.5, [0.2, 0.4]), (0.2, [0.5, 0.8], [0.2, 0.2]))
                    geometry = mr.Annuli(; inner=0.5, outer=1., position=[[0., 0.], [4., 0.]], inner_field => inner, outer_field => outer)
                    fixed = fix(geometry)
                    @test lookup(fixed, origin) ≈ expected[1]
                    @test lookup(fixed, SVector(4., 0., 0.)) ≈ expected[2]
                end
            end
        end
    end

    @testset "Serialization and legacy defaults" begin
        geometry = mr.Spheres(radius=[1., 2.], relative_diffusivity=[0., 0.5], volume_density=2.)
        io = IOBuffer()
        mr.write_geometry(io, geometry)
        seekstart(io)
        restored = mr.read_geometry_json(io)
        @test restored.relative_diffusivity.value == [0., 0.5]
        @test restored.volume_density.value == 2.
        legacy = mr.read_geometry_json("{\"type\":\"Spheres\",\"radius\":1}")
        @test legacy.relative_diffusivity.value == 1.
        @test legacy.volume_density.value == 1.
    end
end

end
