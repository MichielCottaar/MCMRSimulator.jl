@testset "test_permeability.jl" begin
    @testset "Directional permeability uses the hit volume factor" begin
        internal = mr.Geometries.Internal
        theta = 0.1
        timestep = 0.01
        geometry = mr.fix(mr.Spheres(
            radius=1.,
            relative_diffusivity=4.,
            volume_density=9.,
            permeability=theta,
        ))
        outside_position = SVector(2., 0., 0.)
        inside_position = SVector(0., 0., 0.)
        outside = internal.isinside_fixed(geometry, outside_position)
        inside = internal.isinside_fixed(geometry, inside_position)
        enter = internal.detect_intersection(geometry, outside_position, inside_position)
        leave = internal.detect_intersection(geometry, inside_position, outside_position)
        activity_ratio = 9 * sqrt(4.)

        uniform = mr.fix(mr.Spheres(radius=1., permeability=theta))
        uniform_enter = internal.permeability_probability(
            uniform,
            internal.detect_intersection(uniform, outside_position, inside_position),
            internal.isinside_fixed(uniform, outside_position),
            timestep,
        )

        enter_probability = internal.permeability_probability(geometry, enter, outside, timestep)
        leave_probability = internal.permeability_probability(geometry, leave, inside, timestep)
        @test enter_probability ≈ uniform_enter * sqrt(activity_ratio)
        @test leave_probability ≈ uniform_enter / sqrt(activity_ratio)
        @test enter_probability / leave_probability ≈ activity_ratio
    end

    @testset "Permeability probability limits" begin
        internal = mr.Geometries.Internal
        outside_position = SVector(2., 0., 0.)
        inside_position = SVector(0., 0., 0.)
        timestep = 0.1

        perfectly_permeable = mr.fix(mr.Spheres(
            radius=1., relative_diffusivity=2., permeability=Inf,
        ))
        enter = internal.detect_intersection(
            perfectly_permeable, outside_position, inside_position,
        )
        outside = internal.isinside_fixed(perfectly_permeable, outside_position)
        @test_throws ArgumentError internal.permeability_probability(
            perfectly_permeable, enter, outside, timestep,
        )

        too_permeable = mr.fix(mr.Spheres(
            radius=1., relative_diffusivity=4., volume_density=9., permeability=5.,
        ))
        enter = internal.detect_intersection(too_permeable, outside_position, inside_position)
        outside = internal.isinside_fixed(too_permeable, outside_position)
        @test_throws ArgumentError internal.permeability_probability(
            too_permeable, enter, outside, 10.,
        )

        zero_density = mr.fix(mr.Spheres(
            radius=1., volume_density=0., permeability=0.1,
        ))
        enter = internal.detect_intersection(zero_density, outside_position, inside_position)
        outside = internal.isinside_fixed(zero_density, outside_position)
        @test_throws ArgumentError internal.permeability_probability(
            zero_density, enter, outside, timestep,
        )
        impermeable = mr.fix(mr.Spheres(radius=1., volume_density=0., permeability=0.))
        enter = internal.detect_intersection(impermeable, outside_position, inside_position)
        outside = internal.isinside_fixed(impermeable, outside_position)
        @test internal.permeability_probability(impermeable, enter, outside, timestep) == 0.
    end

    for set_global in (false, true)
        @testset "Test single sphere for set_global=$set_global" begin
            Random.seed!(1234)
            snapshot = mr.Snapshot(zeros(100000, 3))

            function new_pos(permeability; kwargs...)
                if set_global
                    sphere = mr.Spheres(radius=1.)
                    simulation = mr.Simulation([], geometry=sphere, diffusivity=1., permeability=permeability; timestep=(size_scale=1e5, kwargs...))
                else
                    sphere = mr.Spheres(radius=1., permeability=permeability)
                    simulation = mr.Simulation([], geometry=sphere, diffusivity=1.; timestep=(size_scale=1e5, kwargs...))
                end
                mr.position.(mr.evolve(snapshot, simulation, 10.))
            end
            init_pos = new_pos(0)
            @test maximum(norm.(init_pos)) < 1.
            snapshot = mr.Snapshot(init_pos)

            pos = new_pos(Inf)
            @test maximum(norm.(pos)) > 1.
            for dim in 1:3
                @test std([a[dim] for a in (pos .- init_pos)]) ≈ sqrt(20.) rtol=0.1
            end

            for permeability in [0.1, 1.]
                pos = new_pos(permeability)
                @test maximum(norm.(pos)) > 1.
                for dim in 1:3
                    @test std([a[dim] for a in (pos .- init_pos)]) < sqrt(20.)
                end

                pos2 = new_pos(permeability, permeability=0.05)
                for dim in 1:3
                    @test std([a[dim] for a in (pos .- init_pos)]) ≈ std([a[dim] for a in (pos2 .- init_pos)]) rtol=0.1
                end
            end
        end
        @testset "Test repeating wall for set_global=$set_global" begin
            Random.seed!(1234)
            snapshot = mr.Snapshot(zeros(10000, 3))

            function new_pos(permeability; timestep=0.1)
                if set_global
                    walls = mr.Walls(position=0.5, repeats=1)
                    simulation = mr.Simulation([], geometry=walls, diffusivity=10., timestep=timestep, permeability=permeability)
                else
                    walls = mr.Walls(position=0.5, permeability=permeability, repeats=1)
                    simulation = mr.Simulation([], geometry=walls, diffusivity=10., timestep=timestep)
                end
                [p[1] for p in mr.position.(mr.evolve(snapshot, simulation, 10.))]
            end
            pos = new_pos(0)
            @test maximum(abs.(pos)) < 0.5

            pos = new_pos(Inf)
            @test maximum(abs.(pos)) > 0.5
            @test std(pos) ≈ sqrt(200.) rtol=0.1

            for permeability in [0.1, 0.5, 0.8]
                pos = new_pos(permeability, timestep=0.01)
                @test maximum(abs.(pos)) > 0.5
                @test std(pos) < sqrt(200.)

                pos2 = new_pos(permeability, timestep=0.1)
                @test std(pos) ≈ std(pos2) rtol=0.1
            end
        end
    end
end
