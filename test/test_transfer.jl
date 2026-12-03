@testset "test_transfer.jl" begin
@testset "Sticking rate coefficient uses local free-pool properties" begin
    surface_density = 0.7
    dwell_time = 0.4
    global_diffusivity = 1.2
    relative_diffusivity = 0.25
    local_diffusivity = global_diffusivity * relative_diffusivity
    local_volume_density = 2.5
    expected = surface_density * sqrt(π) /
        (dwell_time * local_volume_density * sqrt(local_diffusivity))
    @test mr.Geometries.Internal.stick_rate_coefficient(
        surface_density,
        dwell_time,
        local_diffusivity,
        local_volume_density,
    ) ≈ expected

    unit_density_expected = surface_density * sqrt(π) /
        (dwell_time * sqrt(global_diffusivity))
    @test mr.Geometries.Internal.stick_rate_coefficient(
        surface_density, dwell_time, global_diffusivity, 1.,
    ) ≈ unit_density_expected

    @test mr.Geometries.Internal.stick_rate_coefficient(0., 1., 0., 0.) == 0.
    @test mr.Geometries.Internal.stick_rate_coefficient(1., Inf, 0., 0.) == 0.
    @test_throws ArgumentError mr.Geometries.Internal.stick_rate_coefficient(1., 1., 0., 1.)
    @test_throws ArgumentError mr.Geometries.Internal.stick_rate_coefficient(1., 1., 1., 0.)
    @test_throws ErrorException mr.Geometries.Internal.stick_rate_coefficient(1., 0., 1., 1.)
end

@testset "Infinite-dwell pools do not perturb existing exchange" begin
    properties = mr.GlobalProperties(free=[:free], bound=[:bound])
    properties.surface_density[pool=:bound, extracellular=true] = 1.
    properties.dwell_time[
        pool=:bound, target_pool=:free, extracellular=true,
    ] = 0.5
    extended_properties = mr.GlobalProperties(
        free=[:free], bound=[:bound, :dormant],
    )
    extended_properties.surface_density[pool=:bound, extracellular=true] = 1.
    extended_properties.surface_density[pool=:dormant, extracellular=true] = 10.
    extended_properties.dwell_time[
        pool=:bound, target_pool=:free, extracellular=true,
    ] = 0.5
    extended_properties.dwell_time[
        pool=:dormant, target_pool=:free, extracellular=true,
    ] = Inf
    geometry = mr.Spheres(radius=1.)
    legacy_geometry = mr.fix(geometry, properties; diffusivity=1.)
    extended_geometry = mr.fix(geometry, extended_properties; diffusivity=1.)

    function sample_collision(fixed_geometry)
        positions, intersections = mr.Geometries.Internal.random_surface_positions(
            fixed_geometry,
            mr.FixedBoundPool{1}(),
            mr.BoundingBox(2.),
            5.,
        )
        position, intersection = first(zip(positions, intersections))
        inside = mr.Geometries.Internal.isinside_fixed(
            fixed_geometry, position, intersection,
        )
        inside, intersection
    end
    legacy_inside, legacy_collision = sample_collision(legacy_geometry)
    extended_inside, extended_collision = sample_collision(extended_geometry)

    legacy_free = mr.FixedFreePool{1}()
    extended_free = mr.FixedFreePool{1}()
    legacy_simulation = (geometry=legacy_geometry,)
    extended_simulation = (geometry=extended_geometry,)
    for seed in 1:10
        Random.seed!(seed)
        legacy_choice = mr.Evolve._adsorbed_pool(
            legacy_free, legacy_inside, legacy_collision, legacy_simulation, 0.1, 1.,
        )
        legacy_next_random = rand()

        Random.seed!(seed)
        extended_choice = mr.Evolve._adsorbed_pool(
            extended_free, extended_inside, extended_collision, extended_simulation, 0.1, 1.,
        )
        extended_next_random = rand()

        @test typeof(legacy_choice) == typeof(extended_choice)
        @test legacy_next_random == extended_next_random
        if !isnothing(extended_choice)
            @test extended_choice isa mr.FixedBoundPool{1}
        end
    end

    evolve = mr.Evolve
    Random.seed!(1234)
    legacy_residence = evolve._bound_residence_time([0.5])
    legacy_next_random = rand()
    Random.seed!(1234)
    extended_residence = evolve._bound_residence_time([0.5, Inf])
    extended_next_random = rand()
    @test legacy_residence ≈ extended_residence
    @test legacy_next_random == extended_next_random
    @test evolve._select_release_pool([0.5, Inf]) == 1
    @test evolve._select_rate_channel([2., 0.]) == 1
    @test_throws ArgumentError evolve._select_rate_channel(Float64[])
    @test_throws ArgumentError evolve._select_rate_channel([0., 0.])
    @test_throws ArgumentError evolve._select_rate_channel([1., NaN])

    Random.seed!(4567)
    release_to_first = count(_ -> evolve._select_release_pool([1., 3.]) == 1, 1:10_000)
    @test release_to_first / 10_000 ≈ 0.75 atol=0.02
end

@testset "Generate stuck particles" begin
    nspins = Int(1e5)
    @testset "Particles on repeating wall" begin
        geometry = mr.Walls(repeats=1., rotation=[1, 1, 0])
        s = mr.Simulation([], geometry=geometry, surface_density=1, dwell_time=1, diffusivity=1)
        all_spins = mr.Snapshot(nspins, s, 5.)
        @test !any([mr.isinside(geometry, p) > 0 for p in all_spins])
        free_spins = filter(s->!mr.stuck(s), [all_spins...])
        for dim in 1:3
            arr = [mr.position(s)[dim] for s in free_spins]
            @test mean(arr) ≈ 0 atol=0.1
            @test maximum(abs.(arr)) < 5
            @test maximum(abs.(arr)) > 4.9
        end

        stuck_spins = filter(mr.stuck, [all_spins...])
        @test length(stuck_spins) ≈ 2nspins / 3 rtol=0.1
        (x, y, z) = [[mr.position(s)[dim] for s in stuck_spins] for dim in 1:3]
        for arr in (x, y, z)
            @test mean(arr) ≈ 0 atol=0.1
            @test maximum(abs.(arr)) < 5
            @test maximum(abs.(arr)) > 4.9
        end
        limited_dim = (x + y) / sqrt(2)
        @test maximum(limited_dim) ≈ 7
        @test minimum(limited_dim) ≈ -7
    end
    @testset "Particles on two annuli" begin
        geometry = mr.Annuli(inner=0.4, outer=0.6, position=[[0, 0], [1, 1]], surface_density_inner=1, surface_density_outer=2, dwell_time_inner=1, dwell_time_outer=1)
        s = mr.Simulation([], geometry=geometry, diffusivity=1.)
        all_spins = mr.Snapshot(nspins, s, 2)
        stuck_spins = filter(mr.stuck, all_spins)

        relative_to_free = 2 * 2π * (0.4 + 0.6 * 2) * 2 / 4^2  # both surface sides * surface_density * #annuli / volume
        fraction_stuck = relative_to_free / (1 + relative_to_free)
        @test fraction_stuck ≈ length(stuck_spins) / nspins rtol=0.1

        (x, y, z) = [[mr.position(s)[dim] for s in stuck_spins] for dim in 1:3]

        # analyse annulus at origin
        radius = @. sqrt(x^2 + y^2)
        inner_cylinder = radius .< 0.5
        @test sum(inner_cylinder) / nspins ≈ fraction_stuck * 0.4 / 1.6 / 2 rtol=0.1
        @test all(radius[inner_cylinder] .≈ 0.4)
        @test mean([mr.isinside(geometry, p) for p in stuck_spins[inner_cylinder]]) ≈ 1.5 rtol=0.1
        outer_cylinder = 0.5 .< radius .< 0.7
        @test sum(outer_cylinder) / nspins ≈ fraction_stuck * 1.2 / 1.6 / 2 rtol=0.1
        @test all(radius[outer_cylinder] .≈ 0.6)
        @test mean([mr.isinside(geometry, p) for p in stuck_spins[outer_cylinder]]) ≈ 0.5 rtol=0.1

        # same for shifted annulus
        radius = @. sqrt((x - 1)^2 + (y - 1)^2)
        inner_cylinder = radius .< 0.5
        @test sum(inner_cylinder) / nspins ≈ fraction_stuck * 0.4 / 1.6 / 2 rtol=0.1
        @test all(radius[inner_cylinder] .≈ 0.4)
        @test mean([mr.isinside(geometry, p) for p in stuck_spins[inner_cylinder]]) ≈ 1.5 rtol=0.1
        outer_cylinder = 0.5 .< radius .< 0.7
        @test sum(outer_cylinder) / nspins ≈ fraction_stuck * 1.2 / 1.6 / 2 rtol=0.1
        @test all(radius[outer_cylinder] .≈ 0.6)
        @test mean([mr.isinside(geometry, p) for p in stuck_spins[outer_cylinder]]) ≈ 0.5 rtol=0.1
    end
    @testset "Correct number of stuck particles for long timesteps" begin
        Random.seed!(1234)
        geometry = mr.Walls(repeats=1, surface_density=0.5, dwell_time=1.)
        sim = mr.Simulation([], diffusivity=3., geometry=geometry, timestep=(size_scale=Inf, ))
        nspins = 10000
        snapshot = mr.evolve(nspins, sim, 0)
        fraction_stuck = sum(mr.stuck.(snapshot)) / nspins
        @test fraction_stuck ≈ 1//2 rtol=0.05
        snapshot2 = mr.evolve(snapshot, sim, 300)
        fraction_stuck = sum(mr.stuck.(snapshot2)) / nspins
        @test fraction_stuck ≈ 1//2 rtol=0.07
        displacement = mr.position.(snapshot2) .- mr.position.(snapshot)
        for dim in (2, 3)
            @test var([d[dim] for d in displacement]) / (2 * 300) ≈ 2//3 * 3 rtol=0.05  # spends 2/3rd of time as free spin
        end
    end
    @testset "Particles on two repeating cylinders" begin
        geometry = mr.Cylinders(radius=0.6, position=[[0, 0], [1, 1]], repeats=[2, 2], surface_density=[1, 2])
        s = mr.Simulation([], geometry=geometry, diffusivity=1, dwell_time=1)
    
        all_spins = mr.Snapshot(nspins, s, 1)
        stuck_spins = filter(mr.stuck, all_spins)

        relative_to_free = 2 * 2π * 0.6 * (1 + 2) / 2^2  # both surface sides * surface_density / volume
        fraction_stuck = relative_to_free / (1 + relative_to_free)
        @test fraction_stuck ≈ length(stuck_spins) / nspins rtol=0.1

        (x, y, z) = [[mr.position(s)[dim] for s in stuck_spins] for dim in 1:3]
        radius = @. sqrt(x^2 + y^2)
        origin_cylinder = radius .< 0.7
        @test all(radius[origin_cylinder] .≈ 0.6)
        @test sum(origin_cylinder) / nspins ≈ fraction_stuck / 3 rtol=0.1
        @test mean([mr.isinside(geometry, p) for p in stuck_spins[origin_cylinder]]) ≈ 0.5 rtol=0.1

        shifted_cylinder = radius .> 0.7
        other_radius = @. sqrt((abs(x) - 1)^2 + (abs(y) - 1)^2)
        @test all(other_radius[shifted_cylinder] .≈ 0.6)
        @test sum(shifted_cylinder) / nspins ≈ fraction_stuck * 2 / 3 rtol=0.1
        @test mean([mr.isinside(geometry, p) for p in stuck_spins[shifted_cylinder]]) ≈ 0.5 rtol=0.1
    end
end
@testset "Test simplified magnetisation transfer" begin
    @testset "Test signal loss between two walls" begin
        "Fraction of axons hitting the wall"
        frachit(x) = ((1 - erf(x)) + (1 - exp(-x*x)) / (sqrt(π) * x)) / 2
        frachit(wall_dist, diffusivity, timestep) = frachit(wall_dist / (2 * sqrt(diffusivity * timestep)))

        function test_MT_walls(wall_dist, diffusivity; nspins=100000, transfer=0.5)
            Random.seed!(1234)
            geometry = mr.Walls(surface_relaxivity=-log(1-transfer))
            spins = [mr.Spin(position=Random.rand(3) .* wall_dist) for _ in 1:nspins]
            sequence = mr.read_pulseq(joinpath(@__DIR__, "pulseq", "gradient_echo_TE_100000.seq"))
            simulation = mr.Simulation(sequence, geometry=geometry, diffusivity=diffusivity, timestep=1.)
            signal = mr.readout(spins, simulation, 1.)
            fhit = frachit(wall_dist, diffusivity, 1.)
            @test transfer * fhit ≈ (1 - mr.transverse(signal) / nspins) rtol=0.1
        end
        test_MT_walls(2., 3.; transfer=0.5)
        test_MT_walls(2., 3.; transfer=0.1)
        test_MT_walls(10., 3.; transfer=0.5)
        test_MT_walls(10., 1.; transfer=0.5)
    end
    @testset "Test that surface relaxation does not depend on timestep" begin
        Random.seed!(1234)
        geometry = mr.Walls(repeats=1, surface_relaxivity=0.1)
        sequence = mr.read_pulseq(joinpath(@__DIR__, "pulseq", "gradient_echo_TE_100000.seq"))

        reference = nothing
        for ts_weight in (1e-4, 3e-3, 1e-2)
            simulation = mr.Simulation(sequence, geometry=geometry, diffusivity=1., timestep=(surface_relaxation=ts_weight, size_scale=Inf))
            timestep = simulation.timestep.max_timestep
            signal = mean([mr.transverse(mr.evolve(10000, simulation, 3.)) for _ in 1:Int(div(timestep, 0.01, RoundUp))]) / 10000
            if isnothing(reference)
                reference = signal
            else
                @test log(reference) ≈ log(signal) rtol=0.05
            end
        end
    end
end
@testset "Test realistic magnetisation transfer" begin
    @testset "Particles getting stuck reduces diffusivity" begin
        geometry = mr.Walls(repeats=1)
        nspins = Int(1e3)
        for density in (0, 0.5, 1, 2)
            @testset "Density = $density" begin
                Random.seed!(1234)
                simulation = mr.Simulation([], geometry=geometry, diffusivity=1, surface_density=density, dwell_time=0.5)
                snap1 = mr.evolve(nspins, simulation, 0)
                snap2 = mr.evolve(snap1, simulation, 10)
                displacement = mr.position.(snap2) .- mr.position.(snap1)

                effective_density = 2density
                fraction_stuck = effective_density / (1 + effective_density)
                @test var(map(d->d[2], displacement)) ≈ (1 - fraction_stuck) * 20 rtol=0.1
                @test var(map(d->d[3], displacement)) ≈ (1 - fraction_stuck) * 20 rtol=0.1
                @test all(map(d->(abs(d[1]) <= 1.00001), displacement))
                @test sum(mr.stuck.(snap1)) ≈ fraction_stuck * nspins rtol=0.1
                @test sum(mr.stuck.(snap2)) ≈ fraction_stuck * nspins rtol=0.1

                @test all(mr.isinside(geometry, snap1) .== mr.isinside(geometry, snap2))
            end
        end
    end
    @testset "Setting surface MRI properties" begin
        Random.seed!(1234)
        geometry = mr.Walls(repeats=1, R2_surface=1e6)
        init = mr.Snapshot(10000)
        seq = mr.read_pulseq(joinpath(@__DIR__, "pulseq", "gradient_echo_TE_1000.seq"))
        for density in (0, 0.5, 1)
            for dwell_time in (1, 2)
                @testset "Density = $density; dwell_time = $dwell_time" begin
                    simulation = mr.Simulation(seq, geometry=geometry, diffusivity=2, surface_density=density, dwell_time=dwell_time)
                    effective_density = 2density
                    fraction_stuck = effective_density / (1 + effective_density)
                    release_rate = fraction_stuck / dwell_time
                    collision_rate = release_rate / (1 - fraction_stuck)
                    log_signal = log(mr.transverse(mr.readout(init, simulation, 3)) / length(init))
                    @test log_signal ≈ -collision_rate * 3 rtol=0.1
                end
            end
        end
    end
    @testset "Surface density of overlapping spheres" begin
        for overlapping in (true, false)
            @testset "Overlapping = $overlapping" begin
                Random.seed!(1234)
                geometry = mr.Spheres(radius=1., position=[[0, 0, 0], [0.5, 0, 0]], overlapping=overlapping, surface_density=1., dwell_time=1.)
                s = mr.Simulation([], geometry=geometry)
                snap = mr.Snapshot(100000, s, 1.5)

                surface_area = if overlapping
                    5π
                else
                    8π
                end
                fraction_stuck = (2surface_area) / (2surface_area + 3^3)
                @test sum(mr.stuck.(snap)) / length(snap) ≈ fraction_stuck rtol=0.02
            end
        end
    end
end
end
