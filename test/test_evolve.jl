@testset "test_evolve.jl" begin
    @testset "Two-pool T2 decay" begin
        short_R2, long_R2 = 0.1, 0.02
        short_density, long_density = 1., 3.
        echo_times = [1., 3., 6., 10.]
        sequence = build_sequence([
            mr.SequenceParts.PulseEvent(flip_angle=90., phase=0.),
            1., :readout, 2., :readout, 3., :readout, 4., :readout,
        ])
        nspins = 10000

        function t2_signal(exchange_rate)
            properties = mr.GlobalProperties(
                free=[:short, :long], bound=Symbol[],
            )
            properties.volume_density[pool=:short, extracellular=true] = short_density
            properties.volume_density[pool=:long, extracellular=true] = long_density
            properties.R2[pool=:short, extracellular=true] = short_R2
            properties.R2[pool=:long, extracellular=true] = long_R2
            properties.free_exchange[
                pool=:short, target_pool=:long, extracellular=true,
            ] = exchange_rate
            properties.free_exchange[
                pool=:long, target_pool=:short, extracellular=true,
            ] = exchange_rate
            properties.diffusivity = 0.
            simulation = mr.Simulation(sequence; properties, timestep=0.1, verbose=false)
            mr.transverse.(mr.readout(
                nspins, simulation; bounding_box=mr.BoundingBox(2.),
            )) ./ nspins
        end

        Random.seed!(6524)
        no_exchange = t2_signal(0.)
        no_exchange_expected = (
            short_density .* exp.(-short_R2 .* echo_times) .+
            long_density .* exp.(-long_R2 .* echo_times)
        ) ./ (short_density + long_density)
        @test no_exchange ≈ no_exchange_expected atol=0.012

        Random.seed!(6525)
        fast_exchange = t2_signal(20.)
        effective_R2 = (
            short_density * short_R2 + long_density * long_R2
        ) / (short_density + long_density)
        fast_exchange_expected = exp.(-effective_R2 .* echo_times)
        @test fast_exchange ≈ fast_exchange_expected atol=0.015
    end

@testset "Pool MRI values override simulation defaults" begin
        properties = mr.GlobalProperties(free=[:water], bound=Symbol[])
        properties.R1[pool=:water, extracellular=true] = 0.3
        properties.diffusivity = 0.
        geometry = mr.Geometries.Fix.fix([], properties)
        simulation = mr.Simulation(
            build_sequence(1.0); geometry, verbose=false,
        )
        initial = mr.Spin(position=[0., 0., 0.], nsequences=1, longitudinal=0.)
        evolved = only(mr.evolve(initial, simulation, 1.0))
        @test mr.longitudinal(evolved) ≈ 1 - exp(-0.3)
end

    @testset "Simulation accepts global pool properties" begin
    properties = mr.GlobalProperties(free=[:water, :slow], bound=[:membrane])
    properties.diffusivity[pool=:water, extracellular=true] = 3.
    properties.diffusivity[pool=:slow, extracellular=true] = 0.5
    properties.surface_density[pool=:membrane, extracellular=true] = 2.
    properties.dwell_time = 1.
    simulation = mr.Simulation(
        [], geometry=mr.Spheres(radius=1.), properties=properties,
        verbose=false,
    )
    @test simulation.geometry.free_parameter_tables.pool_names == (:water, :slow)
    @test simulation.geometry.bound_parameter_tables.pool_names == (:membrane,)
    @test mr.diffusivity(mr.FixedFreePool{1}(), simulation.geometry, mr.Geometries.Internal.IsInside(nothing)) == 3.
    @test mr.diffusivity(mr.FixedFreePool{2}(), simulation.geometry, mr.Geometries.Internal.IsInside(nothing)) == 0.5
    @test mr.surface_density(
        mr.FixedBoundPool{1}(), simulation.geometry, mr.Geometries.Internal.IsInside(nothing),
    ) == 2.
    @test !hasproperty(simulation, :diffusivity)

    @test mr.Simulation([], geometry=simulation.geometry, verbose=false).geometry === simulation.geometry
    @test_throws ArgumentError mr.Simulation(
        [], geometry=simulation.geometry, properties=properties, verbose=false,
    )
end

@testset "Local diffusivity scales free displacement" begin
        nspins = 3000
        duration = 0.2
        global_diffusivity = 1.5
        initial_positions = fill(SVector(0., 0., 0.), nspins)

        function mean_squared_displacement(relative_diffusivity)
            geometry = mr.Spheres(radius=10., relative_diffusivity=relative_diffusivity)
            simulation = mr.Simulation(
                [], geometry=geometry, diffusivity=global_diffusivity, timestep=duration,
            )
            initial = mr.Snapshot(initial_positions)
            evolved = mr.evolve(initial, simulation, duration)
            mean(
                sum(abs2, final - start)
                for (start, final) in zip(initial_positions, mr.position.(evolved))
            )
        end

        Random.seed!(1245)
        full_diffusion = mean_squared_displacement(1.)
        Random.seed!(1245)
        reduced_diffusion = mean_squared_displacement(0.25)
        @test reduced_diffusion ≈ 0.25 * full_diffusion rtol=0.08
        @test mean_squared_displacement(0.) == 0.
    end

    @testset "Pool diffusivity overrides global diffusivity multiplicatively" begin
        nspins = 1000
        duration = 0.2
        positions = fill(SVector(0., 0., 0.), nspins)

        function pool_mean_squared_displacement(global_diffusivity, pool_diffusivity, relative_diffusivity)
            properties = mr.GlobalProperties(free=[:water], bound=Symbol[])
            properties.diffusivity[pool=:water, extracellular=true] =
                something(pool_diffusivity, global_diffusivity)
            fixed_geometry = mr.Geometries.Fix.fix(
                mr.Spheres(radius=10., relative_diffusivity=relative_diffusivity), properties,
            )
            simulation = mr.Simulation(
                [], geometry=fixed_geometry, timestep=duration, verbose=false,
            )
            Random.seed!(9182)
            evolved = mr.evolve(mr.Snapshot(positions), simulation, duration)
            mean(
                sum(abs2, final - initial)
                for (initial, final) in zip(positions, mr.position.(evolved))
            )
        end

        inherited = pool_mean_squared_displacement(0.5, nothing, 1.)
        overridden = pool_mean_squared_displacement(0.5, 2., 0.25)
        @test overridden ≈ inherited rtol=0.08
    end

    @testset "Reflection uses accumulated diffusivity-time" begin
        internal = mr.Geometries.Internal
        collision = internal.Intersection(
            0., (), (), SVector(1., 0., 0.), true, false,
        )
        reflection = mr.Reflections.Reflection(
            collision, SVector(1., 0., 0.), 2., 0.3, 0.1, true,
        )
        displacement = mr.Reflections.direction(reflection, 0.5, 0.4)
        expected_distance = 2 * sqrt(2 * (0.3 + 0.4 * 0.5)) - 0.1
        @test norm(displacement) ≈ expected_distance
        @test reflection.diffusivity_time_moved == 0.3
    end

    @testset "Spin status is retained when copied" begin
        spin = mr.Spin(status=:stuck)
        @test mr.Spin().status == :valid
        @test deepcopy(spin).status == :stuck
        @test mr.Spin(spin, 2).status == :stuck
        @test mr.get_sequence(mr.Spin(spin, 2), 1).status == :stuck
        @test deepcopy(mr.Snapshot([spin])).spins[1].status == :stuck
    end

    @testset "Spin pool identity is preserved and constrained" begin
        fixed = mr.fix(mr.Spheres(radius=1.))
        free_pool = mr.FixedFreePool{1}()
        bound_pool = mr.FixedBoundPool{1}()
        @test isnothing(mr.Spin().pool)

        spin = mr.Spin(nsequences=0, pool=free_pool)
        @test deepcopy(spin).pool === free_pool
        @test mr.Spin(spin, 1).pool === free_pool
        @test mr.get_sequence(mr.Spin(spin, 1), 1).pool === free_pool

        simulation = mr.Simulation([], geometry=fixed, diffusivity=1., verbose=false)
        @test !hasproperty(simulation, :diffusivity)
        unconstrained = mr.Spin(nsequences=0, position=[0., 0., 0.])
        constrained_free = only(mr.Simulations._constrain_snapshot(
            mr.Snapshot([unconstrained]), simulation,
        ))
        @test constrained_free.pool === free_pool

        constrained_bound = only(mr.Simulations._constrain_snapshot(
            mr.Snapshot([mr.Spin(nsequences=0, pool=bound_pool)]), simulation,
        ))
        @test constrained_bound.pool === bound_pool
        @test fieldtype(typeof(constrained_free), :pool) ==
            Union{typeof(free_pool), typeof(bound_pool)}
        @test fieldtype(typeof(mr.Spin()), :pool) === Nothing

        parts = mr.SequenceParts.MultSequencePart(
            0.1,
            mr.SequenceParts.SequencePart[],
            mr.SequenceParts.InstantSequencePart{SVector{0}}([]),
        )
        B0s = SVector{0, Float64}()
        binding_simulation = mr.Simulation(
            [], geometry=mr.Walls(position=0.), diffusivity=1.,
            surface_density=1e6, dwell_time=1e4, verbose=false, timestep=0.1,
        )
        moving_spin = only(mr.Simulations._constrain_snapshot(
            mr.Snapshot([mr.Spin(nsequences=0, position=[-0.1, 0., 0.])]),
            binding_simulation,
        ))
        mr.Evolve.draw_step!(
            moving_spin, binding_simulation, parts, B0s, SVector(0.1, 0., 0.),
        )
        @test moving_spin.pool isa mr.FixedBoundPool{1}

        release_simulation = mr.Simulation(
            [], geometry=mr.Walls(position=0.), diffusivity=1.,
            surface_density=0., dwell_time=1e-8, verbose=false, timestep=0.1,
        )
        mr.Evolve.draw_step!(moving_spin, release_simulation, parts, B0s)
        @test moving_spin.pool isa mr.FixedFreePool{1}
    end

    @testset "Same-family pool exchange" begin
        duration = 0.2
        rate = 3.
        parts = mr.SequenceParts.MultSequencePart(
            duration, mr.SequenceParts.SequencePart[],
            mr.SequenceParts.InstantSequencePart{SVector{0}}([]),
        )
        B0s = SVector{0, Float64}()
        nspins = 4000
        expected_fraction = (1 - exp(-2rate * duration)) / 2
        free_pools = mr.GlobalProperties(free=[:a, :b], bound=Symbol[])
        free_pools.free_exchange[pool=:a, target_pool=:b, extracellular=true] = rate
        free_pools.free_exchange[pool=:b, target_pool=:a, extracellular=true] = rate
        free_geometry = mr.fix([], free_pools)
        free_simulation = mr.Simulation([], geometry=free_geometry, timestep=duration, verbose=false)
        initial_free_pool = mr.FixedFreePool{1}()
        Random.seed!(9821)
        free_spins = mr.Simulations._constrain_snapshot(mr.Snapshot([
            mr.Spin(nsequences=0, pool=initial_free_pool) for _ in 1:nspins
        ]), free_simulation)
        for spin in free_spins
            mr.Evolve.draw_step!(spin, free_simulation, parts, B0s)
        end
        @test count(spin -> spin.pool isa mr.FixedFreePool{2}, free_spins) / nspins ≈ expected_fraction atol=0.025
        @test all(spin -> spin.status === :valid && !mr.stuck(spin), free_spins)
        @test all(spin -> all(isfinite, spin.position), free_spins)

        # Exchange rates are weighted by the target pool's volume density, so
        # the long-time population follows the specified density ratio.
        source_density, target_density = 1., 4.
        unequal_free_pools = mr.GlobalProperties(free=[:a, :b], bound=Symbol[])
        unequal_free_pools.volume_density[pool=:a, extracellular=true] = source_density
        unequal_free_pools.volume_density[pool=:b, extracellular=true] = target_density
        unequal_free_pools.free_exchange[pool=:a, target_pool=:b, extracellular=true] = rate
        unequal_free_pools.free_exchange[pool=:b, target_pool=:a, extracellular=true] = rate
        unequal_free_geometry = mr.fix([], unequal_free_pools)
        unequal_free_simulation = mr.Simulation(
            [], geometry=unequal_free_geometry, timestep=duration, verbose=false,
        )
        source_free_pool = mr.FixedFreePool{1}()
        unequal_free_spins = mr.Simulations._constrain_snapshot(mr.Snapshot([
            mr.Spin(nsequences=0, pool=source_free_pool, rng=mr.FixedXoshiro(seed))
            for seed in 1:nspins
        ]), unequal_free_simulation)
        for spin in unequal_free_spins
            mr.Evolve.draw_step!(spin, unequal_free_simulation, parts, B0s)
        end
        expected_unequal_fraction = target_density / (source_density + target_density) *
            (1 - exp(-rate * (source_density + target_density) * duration))
        @test count(spin -> spin.pool isa mr.FixedFreePool{2}, unequal_free_spins) / nspins ≈
            expected_unequal_fraction atol=0.025

        # With unchanged diffusivity an exchange checkpoint must preserve the
        # original movement direction and sampled endpoint.
        target = SVector(0.4, -0.2, 0.1)
        found_exchange = false
        for seed in 1:20
            spin = only(mr.Simulations._constrain_snapshot(mr.Snapshot([
                mr.Spin(nsequences=0, pool=initial_free_pool, rng=mr.FixedXoshiro(seed)),
            ]), free_simulation))
            history = mr.Evolve.draw_step!(spin, free_simulation, parts, B0s, target)
            @test spin.position ≈ target
            found_exchange |= length(history) > 2
        end
        @test found_exchange

        immobile_properties = mr.GlobalProperties(free=[:a, :b], bound=Symbol[])
        immobile_properties.diffusivity[pool=:a, extracellular=true] = 0.
        immobile_properties.diffusivity[pool=:b, extracellular=true] = 0.
        immobile_properties.free_exchange[pool=:a, target_pool=:b, extracellular=true] = rate
        immobile_properties.free_exchange[pool=:b, target_pool=:a, extracellular=true] = rate
        immobile_geometry = mr.fix([], immobile_properties)
        immobile_simulation = mr.Simulation([], geometry=immobile_geometry, timestep=duration, verbose=false)
        immobile = only(mr.Simulations._constrain_snapshot(mr.Snapshot([
            mr.Spin(nsequences=0, pool=mr.FixedFreePool{1}(), rng=mr.FixedXoshiro(7)),
        ]), immobile_simulation))
        mr.Evolve.draw_step!(immobile, immobile_simulation, parts, B0s)
        @test immobile.position == zero(SVector{3, Float64})
        @test immobile.status === :valid

        bound_pools = mr.GlobalProperties(free=Symbol[], bound=[:a, :b])
        bound_pools.surface_density[pool=:a, extracellular=true] = 1.
        bound_pools.surface_density[pool=:b, extracellular=true] = 1.
        bound_pools.bound_exchange[pool=:a, target_pool=:b, extracellular=true] = rate
        bound_pools.bound_exchange[pool=:b, target_pool=:a, extracellular=true] = rate
        bound_geometry = mr.fix(mr.Spheres(radius=1.), bound_pools)
        bound_simulation = mr.Simulation([], geometry=bound_geometry, timestep=duration, verbose=false)
        samples = mr.spin_sampling(bound_geometry, mr.BoundingBox(2.), 10.)
        initial_bound = first(filter(spin -> spin.pool isa mr.FixedBoundPool{1}, samples))
        bound_spins = [deepcopy(initial_bound) for _ in 1:nspins]
        for spin in bound_spins
            spin.rng = mr.FixedXoshiro()
            mr.Evolve.draw_step!(spin, bound_simulation, parts, B0s)
        end
        @test count(spin -> spin.pool isa mr.FixedBoundPool{2}, bound_spins) / nspins ≈ expected_fraction atol=0.025
        @test all(spin -> spin.position == initial_bound.position && mr.stuck(spin), bound_spins)

        source_surface_density, target_surface_density = 1., 4.
        unequal_bound_pools = mr.GlobalProperties(free=Symbol[], bound=[:a, :b])
        unequal_bound_pools.surface_density[pool=:a, extracellular=true] = source_surface_density
        unequal_bound_pools.surface_density[pool=:b, extracellular=true] = target_surface_density
        unequal_bound_pools.bound_exchange[pool=:a, target_pool=:b, extracellular=true] = rate
        unequal_bound_pools.bound_exchange[pool=:b, target_pool=:a, extracellular=true] = rate
        unequal_bound_geometry = mr.fix(mr.Spheres(radius=1.), unequal_bound_pools)
        unequal_bound_simulation = mr.Simulation(
            [], geometry=unequal_bound_geometry, timestep=duration, verbose=false,
        )
        unequal_bound_samples = mr.spin_sampling(
            unequal_bound_geometry, mr.BoundingBox(2.), 10.,
        )
        initial_unequal_bound = first(filter(
            spin -> spin.pool isa mr.FixedBoundPool{1}, unequal_bound_samples,
        ))
        unequal_bound_spins = [deepcopy(initial_unequal_bound) for _ in 1:nspins]
        for (seed, spin) in enumerate(unequal_bound_spins)
            spin.rng = mr.FixedXoshiro(seed)
            mr.Evolve.draw_step!(spin, unequal_bound_simulation, parts, B0s)
        end
        expected_unequal_bound_fraction = target_surface_density /
            (source_surface_density + target_surface_density) *
            (1 - exp(-rate * (source_surface_density + target_surface_density) * duration))
        @test count(spin -> spin.pool isa mr.FixedBoundPool{2}, unequal_bound_spins) / nspins ≈
            expected_unequal_bound_fraction atol=0.025
        @test all(spin -> spin.position == initial_unequal_bound.position && mr.stuck(spin), unequal_bound_spins)

        Random.seed!(4231)
        @test mr.Evolve._exchange_time(SVector(0., 0.)) == Inf
        next_random = rand()
        Random.seed!(4231)
        @test rand() == next_random
        checkpoint = mr.Reflections.Reflection{Nothing}(nothing, false, SVector(1., 0., 0.), 1., 0.1, 0.1)
        @test !mr.Reflections.has_intersection(checkpoint)
        @test isnothing(mr.Reflections.previous_hit(checkpoint))
    end

    @testset "Multipool equilibrium in repeating walls" begin
        wall_spacing = 2.
        bounding_box = mr.BoundingBox(4.)
        pools = mr.GlobalProperties(
            free=[:free_a, :free_b], bound=[:bound_a, :bound_b],
        )
        pools.volume_density[pool=:free_a, extracellular=true] = 0.8
        pools.volume_density[pool=:free_b, extracellular=true] = 1.9
        pools.surface_density[pool=:bound_a, extracellular=true] = 1.3
        pools.surface_density[pool=:bound_b, extracellular=true] = 2.7
        pools.free_exchange[pool=:free_a, target_pool=:free_b, extracellular=true] = 0.4
        pools.free_exchange[pool=:free_b, target_pool=:free_a, extracellular=true] = 0.4
        pools.bound_exchange[pool=:bound_a, target_pool=:bound_b, extracellular=true] = 0.3
        pools.bound_exchange[pool=:bound_b, target_pool=:bound_a, extracellular=true] = 0.3
        for bound_name in (:bound_a, :bound_b), free_name in (:free_a, :free_b)
            pools.dwell_time[
                pool=bound_name, target_pool=free_name, extracellular=true,
            ] = 0.6
        end
        simulation = mr.Simulation(
            [], geometry=mr.Walls(position=-1., repeats=wall_spacing),
            properties=pools, diffusivity=3.,
            timestep=(transfer=0.1,), verbose=false,
        )

        # One wall plane per period gives S/V = 1 / wall_spacing. The pool
        # populations therefore scale as rho for free pools and sigma * S/V
        # for bound pools.
        surface_to_volume = 1 / wall_spacing
        equilibrium_weights = Dict(
            :free_a => 0.8,
            :free_b => 1.9,
            :bound_a => 1.3 * surface_to_volume,
            :bound_b => 2.7 * surface_to_volume,
        )
        total_weight = sum(values(equilibrium_weights))
        equilibrium_fractions = Dict(
            name => weight / total_weight for (name, weight) in equilibrium_weights
        )

        Random.seed!(7031)
        nspins = 4000
        sampled = mr.Snapshot(nspins, simulation, bounding_box)
        pool_token(name) = name === :free_a ? mr.FixedFreePool{1}() :
            name === :free_b ? mr.FixedFreePool{2}() :
            name === :bound_a ? mr.FixedBoundPool{1}() : mr.FixedBoundPool{2}()
        fraction_by_pool(snapshot, name) =
            count(spin -> spin.pool == pool_token(name), snapshot) / length(snapshot)

        for name in keys(equilibrium_fractions)
            @test fraction_by_pool(sampled, name) ≈ equilibrium_fractions[name] atol=0.025
        end

        evolved = mr.evolve(sampled, simulation, 20.)
        @test any(
            initial.pool != final.pool
            for (initial, final) in zip(sampled, evolved)
        )
        for name in keys(equilibrium_fractions)
            @test fraction_by_pool(evolved, name) ≈ equilibrium_fractions[name] atol=0.025
        end
    end

    @testset "Sorted property-index cache" begin
        internal = mr.Geometries.Internal
        geometry = mr.Spheres(
            radius=[1.2, 1.2], position=[[0., 0., 0.], [0., 0., 0.]],
            repeats=[2., 4., 4.], overlapping=true,
            R1_inside=[0.1, 0.2], R2_inside=0.4, off_resonance_inside=[0.5, 0.6],
        )
        simulation = mr.Simulation(build_sequence(1.0); geometry, diffusivity=0.)
        initial = mr.Spin(position=[1., 0., 0.], longitudinal=0., transverse=1.)
        spin = only(mr.Simulations._constrain_snapshot(mr.Snapshot([initial]), simulation))
        fixed = simulation.geometry
        mapped = [internal.to_property_index(fixed.geometry, index) for index in spin.isinside]
        @test !issorted(mapped)
        @test spin.property_indices == sort(mapped)
        @test length(spin.property_indices) == 4
        @test isconcretetype(eltype(spin.property_indices))
        inside = internal.IsInside(spin.isinside, spin.property_indices)
        pool = mr.FixedFreePool{1}()
        @test mr.R1(pool, fixed, inside) ≈ 0.3
        @test mr.R2(pool, fixed, inside) ≈ 0.4
        @test mr.off_resonance(pool, fixed, inside) ≈ 1.1
        @test internal.isinside_fixed(fixed, spin.position).property_indices == spin.property_indices

        for copied in (deepcopy(spin), mr.Spin(spin, 2), mr.get_sequence(spin, 1))
            @test copied.property_indices == spin.property_indices
            @test copied.property_indices !== spin.property_indices
            @test copied.isinside !== spin.isinside
        end
        evolved = only(mr.evolve(initial, simulation, 1.0))
        @test mr.longitudinal(evolved) ≈ 1 - exp(-0.3)
        @test mr.transverse(evolved) ≈ exp(-0.4)

        cache = spin.property_indices
        index = first(spin.isinside)
        collision = internal.Intersection(
            0., index, internal.to_property_index(fixed.geometry, index),
            SVector(1., 0., 0.), false, false,
        )
        for hit in (collision, internal.flip(collision))
            reflection = mr.Reflections.Reflection(hit, SVector(1., 0., 0.), 1., 0., 0.)
            mr.Evolve._update_isinside!(spin, reflection, fixed)
            @test spin.property_indices === cache
            @test (index in spin.isinside) == hit.inside
            @test spin.property_indices == sort([
                internal.to_property_index(fixed.geometry, path) for path in spin.isinside
            ])
            @test mr.R1(pool, fixed, internal.IsInside(spin.isinside, cache)) ≈ 0.3
        end
        @test length(spin.property_indices) == 4
    end

    @testset "Empty environment and sequence" begin
        empty_sequence = build_sequence(2.8)
        simulation = mr.Simulation(empty_sequence)
        snaps = mr.readout(zeros(3), simulation, 0:0.5:2.8, return_snapshot=true)
        time = 0.
        for snap in snaps
            @test snap.time == time
            time += 0.5
            @test mr.orientation(snap) == SA[0., 0., 1.]
            @test mr.longitudinal(snap) == 1.
            @test mr.transverse(snap) == 0.
        end
        @test length(snaps) == 6

        simulation = mr.Simulation(empty_sequence)
        snaps= mr.readout([mr.Spin(), mr.Spin()], simulation, 0:0.5:2.8, return_snapshot=true)
        time = 0.
        for snap in snaps
            @test snap.time == time
            time += 0.5
            @test mr.orientation(snap) == SA[0., 0., 2.]
            @test mr.longitudinal(snap) == 2.
            @test mr.transverse(snap) == 0.
        end
        @test length(snaps) == 6
    end
    @testset "Gradient echo sequence" begin
        simulation = mr.Simulation(mr.read_pulseq(joinpath(@__DIR__, "pulseq", "gradient_echo_TE_2.8.seq")))
        snaps = mr.readout(zeros(3), simulation, 0:0.5:2.8)
        @test mr.orientation(snaps[1]) ≈ SA[0., 0., 1.]
        for snap in snaps[2:end]
            @test mr.orientation(snap) ≈ SA[0., -1., 0.]
        end
        @test length(snaps) == 6
    end
    @testset "Ensure data is stored at requested time" begin
        empty_sequence = build_sequence(2.8)
        simulation = mr.Simulation(empty_sequence)

        snaps = mr.evolve(mr.Spin(), simulation, 2.3)
        @test mr.get_time(snaps) == 2.3

        snaps = mr.evolve(snaps, simulation, 3.4)
        @test mr.get_time(snaps) == 3.4

        @test_throws ErrorException mr.evolve(snaps, simulation, 0.1)

        snaps = mr.evolve(mr.Spin(), simulation, 0.)
        @test mr.get_time(snaps) == 0.

        snaps = mr.evolve(mr.Spin(), simulation, 0., TR=2)
        @test mr.get_time(snaps) == 2.8

        snaps = mr.evolve(snaps, simulation, 0.5, TR=3)
        @test mr.get_time(snaps) == 6.1

        @test_throws ErrorException mr.evolve(snaps, simulation, 0.1)

        @test_throws MethodError mr.evolve(snaps, simulation)
    end
    @testset "Basic diffusion has no effect in constant fields" begin
        sequence = mr.read_pulseq(joinpath(@__DIR__, "pulseq", "gradient_echo_TE_2.seq"))
        no_diff = mr.Simulation([sequence], diffusivity=0., R2=0.3)
        with_diff = mr.Simulation([sequence], diffusivity=1., R2=0.3)
        spin_no_diff = mr.evolve(mr.Spin(), no_diff, 2.).spins[1]
        spin_with_diff = mr.evolve(mr.Spin(), with_diff, 2.).spins[1]
        @test spin_no_diff.position == SA[0, 0, 0]
        @test spin_with_diff.position != SA[0, 0, 0]
        @test mr.orientation.(spin_with_diff.orientations) == mr.orientation.(spin_no_diff.orientations)
        @test mr.transverse(spin_no_diff) ≈ exp(-0.6)
        @test abs(mr.longitudinal(spin_no_diff)) < Float64(1e-6)
    end
    @testset "Basic diffusion run within sphere" begin
        sequence = mr.read_pulseq(joinpath(@__DIR__, "pulseq", "gradient_echo_TE_20.seq"))
        sphere = mr.Spheres(radius=1.)
        Random.seed!(12)
        diff = mr.Simulation(sequence, diffusivity=2., geometry=sphere)
        snaps = mr.readout([mr.Spin(), mr.Spin()], diff, 0:5:mr.SequenceParts.repetition_time(sequence), return_snapshot=true)
        @test size(snaps) == (5, )
        for snap in snaps
            @test length(snap.spins) == 2
            for spin in snap.spins
                @test norm(spin.position) < 1.
                @test length(spin.orientations) == 1
            end
        end
    end
    @testset "Liminal extracellular encounters" begin
        geometry = mr.fix(mr.LiminalGeometry(
            geometries=[(1., mr.Spheres(radius=1., permeability=Inf))],
            extracellular_fraction=0.2,
        ))
        internal = mr.Geometries.Internal
        Random.seed!(1234)
        collision = internal.detect_intersection(
            geometry,
            SA[0., 0., 0.],
            SA[10., 0., 0.],
        )
        @test collision !== nothing
        @test 0 < collision.distance < 1
        @test !collision.inside

        simulation = mr.Simulation([], geometry=geometry, diffusivity=0.1, timestep=0.2)
        sampling = mr.spin_sampling(geometry, mr.BoundingBox(2.), 1.)
        @test any(isempty, getfield.(sampling, :isinside))
        @test any(!isempty, getfield.(sampling, :isinside))
        snapshot = mr.Snapshot(sampling, 0.)
        evolved = mr.evolve(snapshot, simulation, 0.2)
        @test length(evolved.spins) == length(snapshot.spins)
    end
    @testset "Liminal sampling with rotated cylinders" begin
        Random.seed!(1234)
        extracellular_fraction = 0.25
        geometry = mr.LiminalGeometry(
            geometries=[(
                1.,
                mr.Cylinders(
                    radius=0.5,
                    rotation=:x,
                    surface_density=0.,
                ),
            )],
            extracellular_fraction=extracellular_fraction,
        )
        simulation = mr.Simulation([], geometry=geometry)
        snapshot = mr.Snapshot(20_000, simulation, mr.BoundingBox(2.))
        inside = count(!isempty, getfield.(snapshot.spins, :isinside))
        outside = length(snapshot) - inside

        @test inside / length(snapshot) ≈ 1 - extracellular_fraction rtol=0.05
        @test outside / length(snapshot) ≈ extracellular_fraction rtol=0.05
    end
    @testset "Liminal surface sampling with rotated cylinders" begin
        Random.seed!(1234)
        nspins = 20_000
        extracellular_fraction = 0.25
        radius = 0.5
        geometry = mr.LiminalGeometry(
            geometries=[(
                1.,
                mr.Cylinders(
                    radius=radius,
                    rotation=:x,
                    surface_density=1.,
                ),
            )],
            extracellular_fraction=extracellular_fraction,
        )
        simulation = mr.Simulation([], geometry=geometry, dwell_time=1.)
        snapshot = mr.Snapshot(nspins, simulation, mr.BoundingBox(2.))

        denominator = 1 + (1 - extracellular_fraction) * 2 / radius
        expected_free_inside = nspins * (1 - extracellular_fraction) / denominator
        expected_free_outside = nspins * extracellular_fraction / denominator
        expected_bound_inside = nspins * (1 - extracellular_fraction) / radius / denominator
        expected_bound_outside = expected_bound_inside

        free_inside = count(
            spin -> isnothing(spin.reflection) && !isempty(spin.isinside), snapshot,
        )
        free_outside = count(
            spin -> isnothing(spin.reflection) && isempty(spin.isinside), snapshot,
        )
        bound_inside = count(
            spin -> !isnothing(spin.reflection) && spin.reflection.intersection.inside,
            snapshot,
        )
        bound_outside = count(
            spin -> !isnothing(spin.reflection) && !spin.reflection.intersection.inside,
            snapshot,
        )

        @test free_inside ≈ expected_free_inside rtol=0.1
        @test free_outside ≈ expected_free_outside rtol=0.1
        @test bound_inside ≈ expected_bound_inside rtol=0.1
        @test bound_outside ≈ expected_bound_outside rtol=0.1
    end
    @testset "Liminal surface sampling with spheres" begin
        Random.seed!(1234)
        nspins = 20_000
        extracellular_fraction = 0.25
        radius = 0.5
        geometry = mr.LiminalGeometry(
            geometries=[(
                1.,
                mr.Spheres(
                    radius=radius,
                    surface_density=1.,
                ),
            )],
            extracellular_fraction=extracellular_fraction,
        )
        simulation = mr.Simulation([], geometry=geometry, dwell_time=1.)
        snapshot = mr.Snapshot(nspins, simulation, mr.BoundingBox(2.))

        denominator = 1 + (1 - extracellular_fraction) * 3 / radius
        expected_free_inside = nspins * (1 - extracellular_fraction) / denominator
        expected_free_outside = nspins * extracellular_fraction / denominator
        expected_bound_inside = nspins * (1 - extracellular_fraction) * 3 /
            (2 * radius) / denominator
        expected_bound_outside = expected_bound_inside

        free_inside = count(
            spin -> isnothing(spin.reflection) && !isempty(spin.isinside), snapshot,
        )
        free_outside = count(
            spin -> isnothing(spin.reflection) && isempty(spin.isinside), snapshot,
        )
        bound_inside = count(
            spin -> !isnothing(spin.reflection) && spin.reflection.intersection.inside,
            snapshot,
        )
        bound_outside = count(
            spin -> !isnothing(spin.reflection) && !spin.reflection.intersection.inside,
            snapshot,
        )

        @test free_inside ≈ expected_free_inside rtol=0.1
        @test free_outside ≈ expected_free_outside rtol=0.1
        @test bound_inside ≈ expected_bound_inside rtol=0.1
        @test bound_outside ≈ expected_bound_outside rtol=0.1
    end
    @testset "Liminal extracellular fraction endpoints" begin
        internal = mr.Geometries.Internal
        child = mr.Spheres(radius=1., permeability=Inf)

        no_extracellular = mr.fix(mr.LiminalGeometry(
            geometries=[(1., child)],
            extracellular_fraction=0.,
        ))
        @test internal.inverse_mean_free_path(
            no_extracellular.geometry, SA[1., 0., 0.],
        ) == Inf
        zero_distance_collision = internal.detect_intersection(
            no_extracellular,
            SA[0., 0., 0.],
            SA[10., 0., 0.],
        )
        @test zero_distance_collision !== nothing
        @test zero_distance_collision.distance == 0.

        no_extracellular_simulation = mr.Simulation(
            [], geometry=no_extracellular, diffusivity=0.1, timestep=0.2,
        )
        Random.seed!(1234)
        no_extracellular_snapshot = mr.Snapshot(100, no_extracellular_simulation)
        for spin in no_extracellular_snapshot.spins
            @test !isempty(spin.isinside)
        end
        for time in 0.2:0.2:1.0
            no_extracellular_snapshot = mr.evolve(
                no_extracellular_snapshot, no_extracellular_simulation, time,
            )
            @test all(!isempty(spin.isinside) for spin in no_extracellular_snapshot.spins)
        end

        all_extracellular = mr.fix(mr.LiminalGeometry(
            geometries=[(1., child)],
            extracellular_fraction=1.,
        ))
        @test internal.inverse_mean_free_path(
            all_extracellular.geometry, SA[1., 0., 0.],
        ) == 0.
        @test internal.detect_intersection(
            all_extracellular,
            SA[0., 0., 0.],
            SA[10., 0., 0.],
        ) === nothing

        all_extracellular_simulation = mr.Simulation(
            [], geometry=all_extracellular, diffusivity=0.1, timestep=0.2,
        )
        free_simulation = mr.Simulation([], diffusivity=0.1, timestep=0.2)
        Random.seed!(4321)
        all_extracellular_snapshot = mr.Snapshot(100, all_extracellular_simulation)
        @test all(isempty(spin.isinside) for spin in all_extracellular_snapshot.spins)
        Random.seed!(5678)
        liminal_evolved = mr.evolve(
            all_extracellular_snapshot, all_extracellular_simulation, 1.0,
        )
        Random.seed!(5678)
        free_evolved = mr.evolve(all_extracellular_snapshot, free_simulation, 1.0)
        @test all(isempty(spin.isinside) for spin in liminal_evolved.spins)
        @test mr.position.(liminal_evolved.spins) ≈ mr.position.(free_evolved.spins)
    end
    @testset "Fallback bounding box for unsupported geometry" begin
        liminal = mr.fix(mr.LiminalGeometry(
            geometries=[(1., mr.Spheres(radius=1.))],
            extracellular_fraction=0.2,
        ))
        simulation = mr.Simulation([], geometry=liminal, diffusivity=0.)
        snapshot = mr.Snapshot(1000, simulation)
        @test length(snapshot) == 1000
        @test all(
            all(position .>= -500.) && all(position .<= 500.)
            for position in mr.position.(snapshot)
        )
    end
    @testset "Liminal compartment density remains stable" begin
        f_extra = 0.2
        number_fraction = 1.
        radius = 1.
        geometry = mr.LiminalGeometry(
            geometries=[(1., mr.Spheres(radius=radius, permeability=Inf))],
            extracellular_fraction=f_extra,
        )
        simulation = mr.Simulation([], geometry=geometry, diffusivity=0.1, timestep=0.2)
        Random.seed!(4321)
        snapshot = mr.Snapshot(1000, simulation)

        function compartment_counts(snapshot)
            counts = zeros(Int, 2)
            for spin in snapshot.spins
                isempty(spin.isinside) ?
                    (counts[1] += 1) : (counts[first(spin.isinside)[1][1] + 1] += 1)
            end
            counts
        end

        compartment_history = Vector{Vector{Int}}()
        push!(compartment_history, compartment_counts(snapshot))
        for time in 1:6
            snapshot = mr.evolve(snapshot, simulation, time * 0.2)
            push!(compartment_history, compartment_counts(snapshot))
        end
        mean_counts = vec(mean(reduce(hcat, compartment_history), dims=2))
        expected = [
            f_extra * length(snapshot),
            (1 - f_extra) * number_fraction * length(snapshot),
        ]
        @test mean_counts ≈ expected rtol=0.2
    end
    @testset "Liminal compartment density remains stable with tortuosity" begin
        f_extra = 0.2
        for child in (
            mr.Spheres(radius=1., permeability=Inf),
            mr.Cylinders(radius=1., permeability=Inf),
        )
            geometry = mr.LiminalGeometry(
                geometries=[(1., child)],
                extracellular_fraction=f_extra,
                tortuosity_strength=0.5,
            )
            simulation = mr.Simulation([], geometry=geometry, diffusivity=0.1, timestep=0.2)
            Random.seed!(4321)
            snapshot = mr.Snapshot(1000, simulation)

            tortuous_compartment_counts(snapshot) = begin
                counts = zeros(Int, 2)
                for spin in snapshot.spins
                    isempty(spin.isinside) ?
                        (counts[1] += 1) : (counts[first(spin.isinside)[1][1] + 1] += 1)
                end
                counts
            end

            compartment_history = Vector{Vector{Int}}()
            push!(compartment_history, tortuous_compartment_counts(snapshot))
            for time in 1:6
                snapshot = mr.evolve(snapshot, simulation, time * 0.2)
                push!(compartment_history, tortuous_compartment_counts(snapshot))
            end
            mean_counts = vec(mean(reduce(hcat, compartment_history), dims=2))
            expected = [f_extra * length(snapshot), (1 - f_extra) * length(snapshot)]
            @test mean_counts ≈ expected rtol=0.2
        end
    end
    @testset "Pure extracellular liminal space has free diffusion" begin
        nspins = 5000
        geometry = mr.LiminalGeometry(
            geometries=[(1., mr.Spheres(radius=1., permeability=1.))],
            extracellular_fraction=1.,
            tortuosity_strength=0.5,
        )
        tortuous_simulation = mr.Simulation([], geometry=geometry, diffusivity=0.1, timestep=0.2)
        free_simulation = mr.Simulation([], diffusivity=0.1, timestep=0.2)
        Random.seed!(4321)
        initial = mr.Snapshot(nspins, tortuous_simulation, mr.BoundingBox(2.))
        initial_positions = mr.position.(initial.spins)
        Random.seed!(5678)
        tortuous = mr.evolve(deepcopy(initial), tortuous_simulation, 1.0)
        Random.seed!(5678)
        free = mr.evolve(deepcopy(initial), free_simulation, 1.0)
        tortuous_msd = mean(
            sum(abs2, position - initial_position)
            for (position, initial_position) in zip(mr.position.(tortuous.spins), initial_positions)
        )
        free_msd = mean(
            sum(abs2, position - initial_position)
            for (position, initial_position) in zip(mr.position.(free.spins), initial_positions)
        )
        @test tortuous_msd ≈ free_msd
    end
    @testset "Impermeable cylindrical tortuosity" begin
        diffusivity = 0.1
        duration = 0.2
        tortuosity_strength = 0.5
        geometry = mr.LiminalGeometry(
            geometries=[(1., mr.Cylinders(radius=0.5, permeability=0.))],
            extracellular_fraction=0.5,
            tortuosity_strength=tortuosity_strength,
        )
        simulation = mr.Simulation([], geometry=geometry, diffusivity=diffusivity, timestep=duration)
        Random.seed!(4321)
        initial = mr.Snapshot(20_000, simulation, mr.BoundingBox(2.))
        initial_positions = mr.position.(initial.spins)
        evolved = mr.evolve(initial, simulation, duration)
        msd = [
            mean(
                (position[axis] - initial_position[axis])^2
                for (position, initial_position) in zip(mr.position.(evolved.spins), initial_positions)
            )
            for axis in 1:3
        ]
        expected = 2 * diffusivity * duration .* [
            1 - tortuosity_strength * (1 - 0.5) / 2,
            1 - tortuosity_strength * (1 - 0.5) / 2,
            1.,
        ]
        @test msd[1:2] ≈ expected[1:2] rtol=0.1
        @test msd[3] ≈ expected[3] rtol=0.05
    end
    @testset "Run simulation with multiple sequences at once" begin
        sequences = [
            build_sequence([mr.PulseEvent(flip_angle=0, phase=0.), 2., :readout, 1.]),
            build_sequence([mr.PulseEvent(flip_angle=90, phase=0.), 2., :readout, 1.]),
            build_sequence([mr.PulseEvent(flip_angle=90, phase=0.), 1., :readout, 1.])
        ]
        all_snaps = mr.Simulation(sequences, diffusivity=1., R2=1.)

        readouts = mr.readout(mr.Spin(), all_snaps)
        @test size(readouts) == (3,)

        # check relaxation
        @test mr.transverse(readouts[1]) ≈ 0. atol=1e-12
        @test mr.transverse(readouts[2]) ≈ exp(-2.)
        @test mr.transverse(readouts[3]) ≈ exp(-1.)
        @test mr.longitudinal(readouts[1]) ≈ 1.
        @test mr.longitudinal(readouts[2]) ≈ 0. atol=1e-12
        @test mr.longitudinal(readouts[3]) ≈ 0. atol=1e-12
    end

    @testset "Test readout identification" begin
        seq = build_sequence([
            mr.PulseEvent(flip_angle=0, phase=0.), 
            2., 
            :readout, 
            1.,
            :readout, 
            1.
        ])
        @test mr.get_readouts(seq, 0.) == (false, [
            mr.IndexedReadout(2., 0, 1),
            mr.IndexedReadout(3., 0, 2)
        ])
        @test mr.get_readouts(seq, 2.) == (false, [
            mr.IndexedReadout(2., 0, 1),
            mr.IndexedReadout(3., 0, 2)
        ])
        @test mr.get_readouts(seq, 2., readouts=[20., 1., 3., 2.]) == (false, [
            mr.IndexedReadout(2., 0, 4),
            mr.IndexedReadout(3., 0, 3),
            mr.IndexedReadout(20., 0, 1)
        ])
        @test mr.get_readouts(seq, 0., nTR=2) == (true, [
            mr.IndexedReadout(2., 1, 1),
            mr.IndexedReadout(3., 1, 2),
            mr.IndexedReadout(6., 2, 1),
            mr.IndexedReadout(7., 2, 2),
        ])
        @test mr.get_readouts(seq, 1., nTR=2) == (true, [
            mr.IndexedReadout(2., 1, 1),
            mr.IndexedReadout(3., 1, 2),
            mr.IndexedReadout(6., 2, 1),
            mr.IndexedReadout(7., 2, 2),
        ])
        @test mr.get_readouts(seq, 0., skip_TR=1) == (true, [
            mr.IndexedReadout(6., 2, 1),
            mr.IndexedReadout(7., 2, 2),
        ])
        @test mr.get_readouts(seq, 2.5, skip_TR=0) == (true, [
            mr.IndexedReadout(6., 2, 1),
            mr.IndexedReadout(7., 2, 2),
        ])
        @test mr.get_readouts(seq, 2., skip_TR=0) == (true, [
            mr.IndexedReadout(6., 2, 1),
            mr.IndexedReadout(7., 2, 2),
        ])

        @test_throws ErrorException mr.get_readouts(seq, 2., skip_TR=0, readouts=[2., 30])
        
        @test mr.get_readouts(seq, 2., skip_TR=0, readouts=[2., 4.00001]) == (true, [
            mr.IndexedReadout(6., 2, 1),
            mr.IndexedReadout(8., 2, 2),
        ])
    end

end
