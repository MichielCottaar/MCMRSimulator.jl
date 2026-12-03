
@testset "test_various.jl" begin
@test length(detect_ambiguities(mr)) == 0

@testset "Invalid spin accumulation" begin
    spins = [mr.Spin(longitudinal=1.), mr.Spin(longitudinal=3.),
             mr.Spin(longitudinal=100., status=:stuck),
             mr.Spin(longitudinal=200., status=:other)]
    snapshot = mr.Snapshot(spins)
    result = mr.SpinOrientationSum(snapshot)
    @test length(result) == 2
    @test mr.orientation(snapshot) == SA[0., 0., 4.]
    @test mr.orientation(snapshot; mean=true) == SA[0., 0., 2.]
    @test mr.longitudinal(snapshot; mean=true) == 2.
    @test result.invalid_spins == Dict(:stuck => 1, :other => 1)
    combined = result + result
    @test combined.nspins == 4
    @test mr.longitudinal(combined) == 8.
    @test combined.invalid_spins == Dict(:stuck => 2, :other => 2)
    @test result.invalid_spins[:stuck] == 1

    acc = mr.Evolve.TotalSignalAccumulator(0.)
    mr.Evolve.readout!(acc, spins)
    first_result = mr.Evolve.fix_accumulator(acc)
    @test first_result.nspins == 2
    @test first_result.invalid_spins == result.invalid_spins
    @test mr.Evolve.standard_error(acc)[3] ≈ 2.
    mr.Evolve.readout!(acc, spins)
    @test mr.Evolve.fix_accumulator(acc).invalid_spins == combined.invalid_spins
    @test first_result.invalid_spins == result.invalid_spins

    invalid = mr.Snapshot(spins[3:4])
    @test mr.SpinOrientationSum(invalid).nspins == 0
    @test mr.orientation(invalid; mean=true) == zeros(3)

    sequence = build_sequence(1.)
    simulation = mr.Simulation(sequence; geometry=mr.Spheres(radius=1.), diffusivity=0.)
    subset_spins = [mr.Spin(position=[0., 0., 0.]),
                    mr.Spin(position=[0., 0., 0.], status=:stuck),
                    mr.Spin(position=[2., 0., 0.], status=:other)]
    results = @test_logs (:warn, r"(?s)There were 2 invalid spins.*1 spins with status :other:.*position=.*1 spins with status :stuck:.*position=") mr.readout(subset_spins, simulation, [0., 1.];
        subset=[mr.Subset(), mr.Subset(inside=true), mr.Subset(inside=false)])
    for time in 1:2
        @test results[time, 1].nspins == 1
        @test results[time, 1].invalid_spins == Dict(:stuck => 1, :other => 1)
        @test results[time, 2].invalid_spins == Dict(:stuck => 1)
        @test results[time, 3].nspins == 0
        @test results[time, 3].invalid_spins == Dict(:other => 1)
    end
    @test_logs mr.readout(subset_spins[1:1], simulation, 0.)

    grid = mr.Evolve.GridAccumulator(simulation, 0.; readouts=0.)
    for _ in 1:2
        batch = mr.Simulations._to_snapshot(subset_spins, simulation, nothing)
        @test_logs mr.Evolve.run_readout!(batch, simulation, grid; readouts=0.)
    end
    @test_logs (:warn, r"(?s)There were 4 invalid spins.*2 spins with status :other:.*2 spins with status :stuck:") mr.Evolve.fix_accumulator(grid)

    many_spins = [mr.Spin(status=:stuck) for _ in 1:100]
    expected = "There were 100 invalid spins.\n- 100 spins with status :stuck: " *
        repr(mr.Spin[many_spins...]; context=:limit => true) *
        "\nSpins with status :stuck bounced 1000000 times in a single step. This is likely caused by overlapping geometries at the positions where the spins got stuck, which is not robustly supported at present."
    @test_logs (:warn, expected) mr.Evolve.warn_invalid_spins(many_spins)
    other_spins = mr.Spin[mr.Spin(status=:other)]
    @test_logs (:warn, "There were 1 invalid spins.\n- 1 spins with status :other: " *
        repr(other_spins; context=:limit => true)) mr.Evolve.warn_invalid_spins(other_spins)
end

@testset "Adaptive readout" begin
    Random.seed!(1234)
    sequence = build_sequence([0., :readout])
    simulation = mr.Simulation(sequence; diffusivity=0.)

    accumulator = mr.Evolve.TotalSignalAccumulator(0.)
    spins = [mr.Spin(longitudinal=value) for value in (1., 3.)]
    mr.Evolve.readout!(accumulator, spins)
    @test accumulator.nspins[] == 2
    @test mr.Evolve.standard_error(accumulator)[3] ≈ 2.
    fixed_signal = mr.Evolve.fix_accumulator(accumulator)
    @test fixed_signal.snr[3] ≈ 1.
    @test mr.longitudinal(fixed_signal; mean=true) ≈ 2.
    @test mr.orientation(fixed_signal; mean=true) ≈ [0., 0., 2.]

    result = mr.readout(
        simulation;
        target_snr=1,
        batch_size=10,
        max_spins=20,
        return_statistics=true,
        subset=[mr.Subset(), mr.Subset(inside=false)],
    )
    @test result.statistics[1].nspins == 10
    @test result.statistics[2].nspins == 10
    @test result.signal[1].snr == result.statistics[1].snr
    @test result.signal[2].snr == result.statistics[2].snr
    @test !(:converged in propertynames(result.statistics[1]))

    filtered = mr.readout(
        simulation;
        target_snr=100,
        batch_size=10,
        max_spins=20,
        return_statistics=true,
        filter=mr.Subset(inside=false),
    )
    @test filtered.statistics.nspins == 20

    @test_logs (:warn, r"Adaptive readout did not reach target SNR") mr.readout(
        simulation;
        target_snr=100,
        batch_size=1,
        max_spins=1,
    )
end

@testset "Adaptive readout with diffusion" begin
    Random.seed!(1234)
    sequence = mr.read_pulseq(joinpath(@__DIR__, "pulseq", "dwi_te_80_bval_0.3_gradient_δ_10_Δ_30.0.seq"))
    spheres = mr.Spheres(radius=1., repeats=(2, 2, 2))
    simulation = mr.Simulation(sequence, geometry=spheres, timestep=1.)

    inside = mr.readout(
        simulation;
        target_snr=100,
        return_statistics=true,
        batch_size=100,
        subset=[mr.Subset(inside=true)],
    )
    outside = mr.readout(
        simulation;
        target_snr=100,
        return_statistics=true,
        batch_size=100,
        subset=[mr.Subset(inside=false)],
    )

    inside_statistics = inside.statistics[1]
    outside_statistics = outside.statistics[1]
    @test inside_statistics.nspins < 100
    @test outside_statistics.nspins > 100
    @test all(inside_statistics.snr .>= 100)
    @test all(outside_statistics.snr .>= 100)
    @test length(inside.signal[1]) == inside_statistics.nspins
    @test length(outside.signal[1]) == outside_statistics.nspins
end

@testset "Cached inside state" begin
    Random.seed!(1234)
    geometry = mr.Spheres(radius=1., repeats=(2, 2, 2))
    simulation = mr.Simulation(
        [],
        geometry=geometry,
        permeability=Inf,
        diffusivity=3.,
        timestep=1.,
    )
    initial = mr.Snapshot(100, 3.)
    @test all(isempty(spin.isinside) for spin in initial)

    final = mr.evolve(initial, simulation, 100.)
    for spin in final
        fresh = mr.Geometries.Internal.isinside_fixed(
            simulation.geometry,
            spin.position,
            mr.Reflections.previous_hit(spin.reflection),
        ).inside_of
        @test sort(copy(spin.isinside)) == sort(copy(fresh))
    end
end

@testset "Pulseq repetition time override" begin
    filename = joinpath(@__DIR__, "pulseq", "dwi_te_80_bval_2.seq")
    sequence = mr.read_pulseq(filename; TR=300)
    @test sequence.TR == 0.3
    @test mr.SequenceParts.SequenceWaveform(sequence).TR == 0.3
    @test mr.read_pulseq(filename).TR === nothing
    @test_throws ErrorException mr.read_pulseq(filename; TR=10)
end

@testset "Draw random positions and radii" begin
    Random.seed!(1234)
    pos, rad = mr.random_positions_radii([20., 20.], 0.7, 2; variance=0.01)
    n_too_close = 0
    for i in 1:length(pos)
        for j in i+1:length(pos)
            dist = norm(@. mod(pos[i] - pos[j] + 15, 30) - 15)
            if dist < (rad[i] + rad[j])
                n_too_close += 1
            end
        end
    end
    @test n_too_close == 0
end
@testset "Spin conversions" begin
    vec = SA[1, 0, 0]
    @test mr.SpinOrientation(vec).longitudinal ≈ 0.
    @test mr.SpinOrientation(vec).transverse ≈ 1.
    @test mr.phase(mr.SpinOrientation(vec)) ≈ 0.
    @test mr.orientation(mr.SpinOrientation(vec)) ≈ vec

    vec = SA[0, 1, 1]
    @test mr.SpinOrientation(vec).longitudinal ≈ 1.
    @test mr.SpinOrientation(vec).transverse ≈ 1.
    @test mr.phase(mr.SpinOrientation(vec)) ≈ 90.
    @test mr.orientation(mr.SpinOrientation(vec)) ≈ vec

    vec = SA[1, 1, 2]
    @test mr.SpinOrientation(vec).longitudinal ≈ 2.
    @test mr.SpinOrientation(vec).transverse ≈ sqrt(2)
    @test mr.phase(mr.SpinOrientation(vec)) ≈ 45.
    @test mr.orientation(mr.SpinOrientation(vec)) ≈ vec
end
@testset "Apply Sequence components" begin
    @testset "0 degree flip angle pulses should do nothing" begin
        for pulse_phase in (-90, -45, 0., 30., 90., 180, 22.123789)
            pulse = mr.PulseEvent(0., 0.)
            for spin_phase in (-90, -45, 0., 30., 90., 170, 22.123789)
                spin = mr.Spin(phase=spin_phase, transverse=1.)
                mr.Evolve.apply_instants!([spin], 1, pulse, nothing)
                @test mr.phase(spin) ≈ spin_phase
                @test mr.longitudinal(spin) ≈ 1.
                @test mr.transverse(spin) ≈ 1.
            end
        end
    end
    @testset "180 degree pulses should flip longitudinal" begin
        for pulse_phase in (-90, -45, 0., 30., 90., 180, 22.123789)
            pulse = mr.PulseEvent(180., pulse_phase)
            spin = mr.Spin()
            @test mr.longitudinal(spin) == 1.
            mr.Evolve.apply_instants!([spin], 1, pulse, nothing)
            @test mr.longitudinal(spin) ≈ -1.
        end
    end
    @testset "90 degree pulses should eliminate longitudinal" begin
        for pulse_phase in (-90, -45, 0., 30., 90., 180, 22.123789)
            pulse = mr.PulseEvent(90., pulse_phase)
            spin = mr.Spin()
            @test mr.longitudinal(spin) == 1.
            mr.Evolve.apply_instants!([spin], 1, pulse, nothing)
            @test mr.longitudinal(spin) ≈ 0. atol=1e-7
        end
    end
    @testset "Spins with same phase as pulse are unaffected by pulse" begin
        for pulse_phase in (-90, -45, 0., 30., 90., 170, 22.123789)
            for flip_angle in (10, 90, 120, 180)
                pulse = mr.PulseEvent(flip_angle, pulse_phase)

                spin = mr.Spin(longitudinal=0., transverse=1., phase=pulse_phase)
                mr.Evolve.apply_instants!([spin], 1, pulse, nothing)
                @test mr.longitudinal(spin) ≈ zero(Float64) atol=1e-7
                @test mr.transverse(spin) ≈ one(Float64)
                @test mr.phase(spin) ≈ Float64(pulse_phase)
            end
        end
    end
    @testset "180 pulses flips phase around axis" begin
        for spin_phase in (0., 22., 30., 80.)
            pulse = mr.PulseEvent(180, 0.)

            spin = mr.Spin(longitudinal=0., transverse=1., phase=spin_phase)
            mr.Evolve.apply_instants!([spin], 1, pulse, nothing)
            @test mr.longitudinal(spin) ≈ 0. atol=1e-7
            @test mr.transverse(spin) ≈ 1.
            @test mr.phase(spin) ≈ -spin_phase
        end
        for pulse_phase in (0., 22., 30., 80.)
            pulse = mr.PulseEvent(180, pulse_phase)

            spin = mr.Spin(longitudinal=0., transverse=1., phase=0.)
            mr.Evolve.apply_instants!([spin], 1, pulse, nothing)
            @test mr.longitudinal(spin) ≈ 0. atol=1e-7
            @test mr.transverse(spin) ≈ 1.
            @test mr.phase(spin) ≈ 2 * pulse_phase
        end
    end
    @testset "90 pulses flips longitudinal spin into transverse plane" begin
        for pulse_phase in (0., 22., 30., 80.)
            pulse = mr.PulseEvent(90, pulse_phase)
            spin = mr.Spin()
            mr.Evolve.apply_instants!([spin], 1, pulse, nothing)
            @test mr.longitudinal(spin) ≈ 0. atol=1e-7
            @test mr.transverse(spin) ≈ 1.
            @test mr.phase(spin) ≈ pulse_phase - 90
        end
    end
    @testset "90 pulses flips transverse spin into longitudinal plane" begin
        for pulse_phase in (0., 22., 30., 80.)
            pulse = mr.PulseEvent(90, pulse_phase)
            spin_phase = (pulse_phase - 90)
            spin = mr.Spin(longitudinal=0., transverse=1., phase=spin_phase)
            mr.Evolve.apply_instants!([spin], 1, pulse, nothing)
            @test mr.longitudinal(spin) ≈ -1.
            @test mr.transverse(spin) ≈ 0. atol=1e-7
        end
    end
    @testset "Gradient should do nothing at origin" begin
        spin = mr.Spin(position=[0, 2, 2], transverse=1., phase=90.)
        @test mr.phase(spin) ≈ Float64(90.)
        mr.Evolve.apply_instants!([spin], 1, mr.GradientEvent([4, 0, 0]), nothing)
        @test mr.phase(spin) ≈ Float64(90.)
    end
    @testset "Test instant gradient effect away from origin" begin
        spin = mr.Spin(position=[2, 2, 2], transverse=1., phase=90.)
        @test mr.phase(spin) ≈ Float64(90.)
        mr.Evolve.apply_instants!([spin], 1, mr.GradientEvent([0.01, 0, 0]), nothing)
        @test mr.phase(spin) ≈ Float64(90. + 0.02 * 360 / 2π)
    end
end
@testset "Random generator number control" begin
    @testset "FixedXoshiro interface" begin
        rng = mr.FixedXoshiro()
        copy!(Random.TaskLocalRNG(), rng)
        a = randn(2)
        copy!(Random.TaskLocalRNG(), rng)
        @test randn(2) == a
    end
    @testset "FixedXoshiro predictability" begin
        Random.seed!(1234)
        rng = mr.FixedXoshiro()
        Random.seed!(1234)
        rng2 = mr.FixedXoshiro()
        @test rng == rng2
    end
    @testset "Reproducible evolution" begin
        spin = mr.Spin()
        env = mr.Simulation([], diffusivity=3.)
        t1 = mr.readout(spin, env, 1:5, return_snapshot=true)
        t2 = mr.readout(spin, env, 1:5, return_snapshot=true)
        @test all(@. mr.position(t1) == mr.position(t2))
        get_rng(snapshot) = snapshot.spins[1].rng
        @test all(@. get_rng(t1) == get_rng(t2))
    end
end
@testset "Test readout formats" begin
    Random.seed!(1234)
    sequence = mr.read_pulseq(joinpath(@__DIR__, "pulseq", "gradient_echo_TE_1000.seq"))
    seq = build_sequence([10., :readout, 20., :readout, 70])
    sim_empty = mr.Simulation([])
    sim_flat = mr.Simulation(seq)
    sim_single = mr.Simulation([seq])
    sim_double = mr.Simulation([seq, seq])

    @testset "Test readout function output" begin
        times = 1:0.1:10
        Nt = length(times)
        for (sim, shape) in [
            (sim_flat, ()),
            (sim_single, (1, )),
            (sim_double, (2, )),
        ]
            @test size(mr.readout(10, sim, times, return_snapshot=true)) == (shape..., Nt)
            @test size(mr.readout(10, sim, times, return_snapshot=true, nTR=1)) == (shape..., Nt, 1)
            @test size(mr.readout(10, sim, times, return_snapshot=true, nTR=2)) == (shape..., Nt, 2)
            @test size(mr.readout(10, sim, return_snapshot=true)) == (shape..., 2)
            @test size(mr.readout(10, sim, nTR=1)) == (shape..., 2, 1)
            @test size(mr.readout(10, sim, nTR=2)) == (shape..., 2, 2)
            @test all(mr.longitudinal.(mr.readout(10, sim, times)) .≈ 10.)
        end

        @test_throws ErrorException mr.readout(100, sim_empty)
        @test_throws ErrorException mr.readout(100, sim_empty, return_snapshot=true)
        @test_throws ErrorException mr.readout(100, sim_empty, times)
        @test size(mr.readout(100, sim_empty, times, return_snapshot=true)) == (Nt, )
        @test_throws ErrorException mr.readout(100, sim_empty, times, return_snapshot=true, nTR=1)
        @test_throws ErrorException mr.readout(100, sim_empty, times, return_snapshot=true, nTR=2)

        @test size(mr.readout(100, sim_flat)) == (2, )
        for (time, snapshot) in zip((10., 30.), mr.readout(100, sim_flat, return_snapshot=true))
            @test length(snapshot) == 100
            @test time == mr.get_time(snapshot)
            @test mr.longitudinal(snapshot) ≈ 100.
        end
        @test size(mr.readout(100, sim_single)) == (1, 2)
        @test size(mr.readout(100, sim_double)) == (2, 2)
        for sim in (sim_single, sim_double)
            @test length(sim.sequences) == size(mr.readout(100, sim))[1]
            for r in eachrow(mr.readout(100, sim, return_snapshot=true))
                @test length(r) == 2
                for (time, snapshot) in zip((10., 30.), r)
                    @test length(snapshot) == 100
                    @test time == mr.get_time(snapshot)
                    @test mr.longitudinal(snapshot) ≈ 100.
                end
            end
        end
    end
end

@testset "Test simulation pretty printing" begin
    sequences = [
        mr.read_pulseq(joinpath(@__DIR__, "pulseq", "dwi_te_80_bval_1.seq")),
        mr.read_pulseq(joinpath(@__DIR__, "pulseq", "dwi_te_80_bval_2.seq")),
    ]
    sim = mr.Simulation(sequences, geometry=mr.Spheres(radius=[1, 2.], repeats=[5, 5, 5]), R1=0.1, surface_relaxivity=0.3)
    @test repr(sim, context=:compact => true) == "Simulation(2 sequences, fixed(Repeat{Grid{GeometryVector{Round{3}}}}), D=3.0um^2/ms, 8005 time steps)"
end

@testset "Base.show for simulations with geometry" begin
    sim = mr.Simulation([], geometry=mr.Spheres(radius=[1., 2.]))
    @test sprint(show, sim) isa String
    @test contains(sprint(show, sim), "fixed(Grid{GeometryVector{Round{3}}})")
end

@testset "Physical geometry type display" begin
    internal = mr.Geometries.Internal
    @test sprint(show, internal.PhysicalGeometries.BaseObstructions.BaseObstruction) == "BaseObstruction"
    @test sprint(show, internal.PhysicalGeometries.BaseObstructions.BaseObstruction{3}) == "BaseObstruction{3}"
    @test sprint(show, internal.PhysicalGeometries.Groups.GeometryVector) == "GeometryVector"
    @test sprint(show, internal.PhysicalGeometries.Groups.GeometryTuple) == "GeometryTuple"
    @test sprint(show, internal.PhysicalGeometries.Transformations.Transformation) == "Transformation"
    liminal = internal.PhysicalGeometries.LiminalGeometries
    @test sprint(show, liminal.FixedLiminalGeometry) == "FixedLiminalGeometry"
    concrete_liminal = Core.apply_type(
        liminal.FixedLiminalGeometry,
        Core.apply_type(
            Union,
            internal.PhysicalGeometries.BaseObstructions.Sphere,
            internal.PhysicalGeometries.BaseObstructions.FiniteCylinder,
        ),
        Tuple{},
    )
    @test sprint(show, concrete_liminal) == "FixedLiminalGeometry{FiniteCylinder{3}, Round{3}}"

    show_type(geometry) = sprint(show, typeof(mr.fix(geometry).geometry))

    @test show_type(mr.Spheres(radius=[1., 2.])) == "Grid{GeometryVector{Round{3}}}"
    @test show_type(mr.Spheres(
        radius=[1., 2.],
        position=[[0, 0, 0], [1, 1, 1]],
        repeats=[5, 5, 5],
    )) == "Repeat{Grid{GeometryVector{Shift{Round{3}}}}}"
    @test show_type(mr.Spheres(radius=1., size_scale=2.)) ==
        "SizeScaleOverride{Grid{GeometryVector{Round{3}}}}"
    @test show_type([mr.Spheres(radius=1.), mr.Cylinders(radius=0.5)]) ==
        "GeometryTuple{Grid{GeometryVector{Round{3}}}, Rotate{Grid{GeometryVector{Round{2}}}}}"
end

@testset "Test size scale calculations" begin
    size_scale(g) = mr.Geometries.Internal.size_scale(mr.fix(g))

    @test isinf(size_scale(mr.Walls(position=0)))
    @test isinf(size_scale(mr.Walls(position=[0, 2])))
    @test size_scale(mr.Walls(repeats=5)) == 5.
    @test size_scale(mr.Walls(position=[0, 2], repeats=5)) == 5.
    @test size_scale(mr.Walls(position=[0, 4], repeats=5)) == 5.

    @test size_scale(mr.Cylinders(radius=[0.3, 0.8], repeats=[2, 3])) == 0.3
    @test size_scale(mr.Spheres(radius=[0.3, 0.8])) == 0.3
    @test size_scale(mr.Annuli(inner=[0.5, 0.7], outer=[0.6, 0.9])) ≈ 0.1
    @test size_scale(mr.Annuli(inner=[0.5, 0.7], outer=[0.6, 0.9], size_scale=2.)) == 2.
end

@testset "Test geometry JSON I/O" begin
    for geometry in (
        mr.Cylinders(radius=[0.7, 0.8]),
        mr.Annuli(inner=0.2, outer=0.4, repeats=[2, 3], rotation=:y),
        mr.Walls(position=[1, 2, 3, 4, 5]),
        mr.Spheres(radius=[0.2, 0.4, 0.8], R1_inside=1., R2_inside=[2., 2.3, 3.4]),
        mr.Mesh(triangles=[[1, 2, 3], [2, 1, 3]], vertices=[[0, 0, 0], [1, 1, 1], [2, 0, 3]])
    )
        io = IOBuffer()
        mr.write_geometry(io, geometry)
        s = String(take!(io))
        group = mr.read_geometry_json(s)
        @test group.n_obstructions == geometry.n_obstructions
        for (key, field_value) in group.field_values
            @test all(field_value.value .== getproperty(geometry, key).value)
        end

        io = IOBuffer()
        mr.write_geometry(io, [geometry])
        s = String(take!(io))
        groups = mr.read_geometry_json(s)
        @test length(groups) == 1
        group = groups[1]
        @test group.n_obstructions == geometry.n_obstructions
        for (key, field_value) in group.field_values
            @test all(field_value.value .== getproperty(geometry, key).value)
        end
    end
end

@testset "Test splitting RF pulse application" begin
    # relevant for collisions
    props = (R1=0., R2=0., off_resonance=0.)
    cp = mr.SequenceParts.ConstantPulse(1., 0., 2.)

    orient_single = mr.SpinOrientation([0., 0., 1.])
    orient_dual = mr.SpinOrientation([0., 0., 1.])
    mr.Relax.apply_pulse!(orient_single, cp, props, 0.1, 0., 1., 0., Val(1))

    mr.Relax.apply_pulse!(orient_dual, cp, props, 0.1, 0., 0.3, 0., Val(1))
    mr.Relax.apply_pulse!(orient_dual, cp, props, 0.1, 0.3, 1., 0., Val(1))
    @test orient_single.longitudinal ≈ orient_dual.longitudinal
    @test orient_single.transverse ≈ orient_dual.transverse
    @test orient_single.phase ≈ orient_dual.phase

    orient_many = mr.SpinOrientation([0., 0., 1.])
    mr.Relax.apply_pulse!(orient_many, cp, props, 0.1, 0., 1., 0., Val(10))
    @test orient_single.longitudinal ≈ orient_many.longitudinal
    @test orient_single.transverse ≈ orient_many.transverse
    @test orient_single.phase ≈ orient_many.phase
end

@testset "Obstruction geometry identities" begin
    geometry_ids = mr.Geometries.User.Obstructions.ObstructionGroups.geometry_id
    all_geometry_ids = mr.Geometries.Internal.all_geometry_ids

    group = mr.Spheres(radius=[1., 2.])
    @test geometry_ids(group) == objectid(group.field_values)
    @test geometry_ids(group[1]) == (geometry_ids(group), 1)
    @test geometry_ids(group[1]) == geometry_ids(group[1])
    @test geometry_ids(group[1]) != geometry_ids(group[2])
    @test_throws Exception getproperty(group[1], :group)
    @test all_geometry_ids(group) == Set([geometry_ids(group[1]), geometry_ids(group[2])])
    @test all_geometry_ids(group[2]) == Set([geometry_ids(group[2])])
    @test all_geometry_ids(group[1:2]) == all_geometry_ids(group)

    copied_group = deepcopy(group)
    @test geometry_ids(copied_group) != geometry_ids(group)
    @test geometry_ids(copied_group[1]) == (geometry_ids(copied_group), 1)

    fixed_group = mr.fix(group)
    fixed_geometry_id = mr.Geometries.Internal.geometry_id
    fixed_geometry_ids = mr.Geometries.Internal.all_geometry_ids
    @test fixed_geometry_id(fixed_group, (1,)) == geometry_ids(group[1])
    @test fixed_geometry_id(fixed_group, (2,)) == geometry_ids(group[2])
    @test fixed_geometry_ids(fixed_group, (1,)) == Set([geometry_ids(group[1])])
    @test fixed_geometry_ids(fixed_group, ()) == all_geometry_ids(group)
    @test_throws ArgumentError fixed_geometry_ids(fixed_group, (3,))

    fixed_obstruction = mr.fix(group[2])
    @test fixed_geometry_id(fixed_obstruction, (1,)) == geometry_ids(group[2])

    other_group = mr.Cylinders(radius=1.)
    expected_ids = Set([geometry_ids(group[2]), geometry_ids(other_group[1])])
    @test all_geometry_ids((group[2], other_group)) == expected_ids
    @test all_geometry_ids([group[2], other_group]) == expected_ids
    @test all_geometry_ids(mr.LiminalGeometry(
        geometries=[(1., group[2]), (1., other_group)],
        extracellular_fraction=0.2,
    )) == expected_ids

    fixed_collection = mr.fix([group, other_group])
    @test fixed_geometry_id(fixed_collection, (1, 2)) == geometry_ids(group[2])
    @test fixed_geometry_id(fixed_collection, (2, 1)) == geometry_ids(other_group[1])
    @test fixed_geometry_ids(fixed_collection, (1,)) == all_geometry_ids(group)
    @test fixed_geometry_ids(fixed_collection, [(1, 1), (2, 1)]) ==
        Set([geometry_ids(group[1]), geometry_ids(other_group[1])])

    mesh = mr.Mesh(
        vertices=[
            [0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.],
            [3., 0., 0.], [4., 0., 0.], [3., 1., 0.], [3., 0., 1.],
        ],
        triangles=[
            [1, 2, 3], [1, 2, 4], [1, 3, 4],
            [5, 6, 7], [5, 6, 8], [5, 7, 8],
        ],
        components=[1, 1, 1, 2, 2, 2],
    )
    fixed_mesh = mr.fix(mesh)
    @test fixed_geometry_ids(fixed_mesh, (1,)) == Set(geometry_ids(mesh[index]) for index in 1:3)
    @test fixed_geometry_ids(fixed_mesh, (2,)) == Set(geometry_ids(mesh[index]) for index in 4:6)
    @test fixed_geometry_ids(fixed_mesh, (1, 1)) == Set([geometry_ids(mesh[1])])

    view_group = mr.Spheres(radius=[1., 2., 3., 4.])
    selected = view_group[2:3]
    @test length(selected) == 2
    @test selected.n_obstructions == 2
    @test geometry_ids(selected[1]) == geometry_ids(view_group[2])
    selected.radius = [20., 30.]
    @test view_group.radius.value == [1., 20., 30., 4.]
    selected.radius.value[1] = 25.
    @test view_group.radius.value == [1., 25., 30., 4.]
    selected.radius[2] = 35.
    @test view_group.radius.value == [1., 25., 35., 4.]
    selected.radius[1:2] = [26., 36.]
    @test view_group.radius.value == [1., 26., 36., 4.]

    nested = view_group[[4, 2]][2:2]
    @test geometry_ids(nested[1]) == geometry_ids(view_group[2])
    fixed_selected = mr.fix(selected)
    @test fixed_geometry_id(fixed_selected, (1,)) == geometry_ids(view_group[2])
    @test fixed_geometry_id(fixed_selected, (2,)) == geometry_ids(view_group[3])
    @test isempty(mr.fix(view_group[1:0]).geometry)
end

end
