@testset "test_hierarchical_mri.jl" begin
    function property_at(property, geometry, position)
        simulation = mr.Simulation(
            [], geometry=geometry, diffusivity=1., R2=1., off_resonance=1., verbose=false,
        )
        property(simulation, position)
    end

    for (obstruction, pos_in, pos_out) in [
        (mr.Spheres(radius=1., R1_inside=0.1, R2_inside=0.5, off_resonance_inside=0.1), [0., 0, 0], [1, 2, 1.]),
        (mr.Spheres(radius=1., R1_inside=0.1, R2_inside=0.5, repeats=(5, 5, 5), off_resonance_inside=0.1), [5., 5, 0], [1, 2, 1.]),
        (mr.Cylinders(radius=1., R1_inside=0.1, R2_inside=0.5, off_resonance_inside=0.1), [0., 0, 0], [1, 2, 1.]),
    ]
        @testset "Test correct values in $(typeof(obstruction))" begin
            @test mr.isinside(obstruction, pos_in) > 0
            @test mr.isinside(obstruction, pos_out) == 0
            @test property_at(mr.R1, obstruction, pos_in) == 0.1
            @test property_at(mr.R2, obstruction, pos_in) == 1.5
            @test property_at(mr.off_resonance, obstruction, pos_in) == 1.1
            @test iszero(property_at(mr.R1, obstruction, pos_out))
            @test property_at(mr.R2, obstruction, pos_out) == 1.
            @test property_at(mr.off_resonance, obstruction, pos_out) == 1.
        end
        @testset "Test simulation in $(typeof(obstruction))" begin
            sequence = mr.read_pulseq(joinpath(@__DIR__, "pulseq", "gradient_echo_TE_100.seq"))
            sim = mr.Simulation(sequence, R2=1., geometry=obstruction, diffusivity=1.)
            snap = mr.evolve([pos_in, pos_out], sim, 10.)
            within = snap[1].orientations[1]
            @test mr.transverse(within) ≈ exp(-15.)
            @test mr.longitudinal(within) ≈ 1 - exp(-1.)
            outside = snap[2].orientations[1]
            @test mr.transverse(outside) ≈ exp(-10.)
            @test abs(mr.longitudinal(outside)) < 1e-8
        end
    end

    @testset "repeating sphere vector property lookup" begin
        geometry = mr.Spheres(
            radius=1.,
            repeats=[2, 2, 2],
            R1_inside=[0.5],
        )
        @test property_at(mr.R1, geometry, [2., 2, 0]) == 0.5
    end

    @testset "Test correct values in annuli" begin
        geometry = mr.Annuli(
            inner=0.5,
            outer=1.,
            R1_inner_volume=0.1,
            R1_outer_volume=0.2,
            R2_outer_volume=10.,
            off_resonance_inner_volume=0.1,
            off_resonance_outer_volume=0.2,
        )
        inner = SVector{3}([0., 0., 0.])
        outer = SVector{3}([0.7, 0., 0.])
        outside = SVector{3}([1.2, 0., 0.])
        @test property_at(mr.R1, geometry, inner) ≈ 0.3
        @test property_at(mr.R1, geometry, outer) == 0.2
        @test iszero(property_at(mr.R1, geometry, outside))

        @test property_at(mr.R2, geometry, inner) == 11.
        @test property_at(mr.R2, geometry, outer) == 11.
        @test property_at(mr.R2, geometry, outside) == 1.

        @test property_at(mr.off_resonance, geometry, inner) == 1.3
        @test property_at(mr.off_resonance, geometry, outer) == 1.2
        @test property_at(mr.off_resonance, geometry, outside) == 1.
    end
    @testset "Test length of inside geometry" begin
        geometry = mr.Annuli(inner=0.5, outer=1., R1_outer_volume=0.2)
        simulation = mr.Simulation([], geometry=geometry, diffusivity=3.)
        @test length(simulation.geometry) == 1
        @test mr.isinside(geometry, SVector(0., 0., 0.)) == 2
        @test mr.isinside(geometry, SVector(0.75, 0., 0.)) == 1
        @test mr.isinside(geometry, SVector(1.5, 0., 0.)) == 0
        @test_throws MethodError mr.isinside(simulation.geometry, SVector(0., 0., 0.))

        geometry = mr.Annuli(inner=0.5, outer=1.)
        simulation = mr.Simulation([], geometry=geometry, diffusivity=3.)
        @test length(simulation.geometry) == 1
        @test mr.isinside(geometry, SVector(0., 0., 0.)) == 2
        @test mr.isinside(geometry, SVector(0.75, 0., 0.)) == 1
        @test mr.isinside(geometry, SVector(1.5, 0., 0.)) == 0

        geometry = mr.Annuli(inner=0.5, outer=1., R1_inner_volume=0.2)
        simulation = mr.Simulation([], geometry=geometry, diffusivity=3.)
        @test length(simulation.geometry) == 1
        @test mr.isinside(geometry, SVector(0., 0., 0.)) == 2
        @test mr.isinside(geometry, SVector(0.75, 0., 0.)) == 1
        @test mr.isinside(geometry, SVector(1.5, 0., 0.)) == 0
    end
end
