@testset "Obstruction cell and compartment" begin
    properties = mr.GlobalProperties(
        cell=[:neuron],
        compartment=[:axon, :myelin_layer, :custom_8, :custom_9, :soma],
    )
    spheres = mr.Spheres(radius=1.0, number=2)
    @test isnothing(spheres.cell.value)
    @test isnothing(spheres.compartment.value)
    spheres.cell = :neuron
    spheres.compartment = [:axon, :myelin_layer]
    @test spheres.cell.value === :neuron
    @test spheres.compartment.value == [:axon, :myelin_layer]
    @test_throws ArgumentError (spheres.cell = 5)
    @test_throws ErrorException (spheres.compartment = [:axon])
    fixed_spheres = mr.Geometries.fix(spheres, properties)
    @test getfield.(fixed_spheres.volume.compartment.properties, :value) ==
          [:axon, :myelin_layer]

    optional_spheres = mr.Spheres(
        radius=1.0, number=2,
        compartment=[:axon, nothing],
    )
    fixed_optional_spheres = mr.Geometries.fix(optional_spheres, properties)
    @test getfield.(fixed_optional_spheres.surface.compartment.properties, :value) ==
          Union{Nothing, Symbol}[:axon, nothing]
    @test getfield.(fixed_optional_spheres.volume.compartment.properties, :value) ==
          Union{Nothing, Symbol}[:axon, nothing]

    annuli = mr.Annuli(
        inner=0.5, outer=1.0,
        compartment=:axon,
        cell=:neuron,
    )
    @test annuli.compartment.value === :axon
    @test annuli.cell.value === :neuron

    fixed = mr.Geometries.fix(annuli, properties)
    @test fixed.volume.cell.value === :neuron
    @test fixed.surface.compartment.properties[1].value === :axon
    @test fixed.surface.compartment.properties[2].value === :axon
    @test fixed.volume.compartment.properties[1].value === :axon

    finite_cylinders = mr.FiniteCylinders(
        position=[[0, 0, 0], [1, 0, 0]],
        radius=[0.2, 0.2],
        connected_to=[0, 1],
        compartment=[:custom_8, :custom_9],
    )
    fixed_finite_cylinders = mr.Geometries.fix(finite_cylinders, properties)
    @test getfield.(fixed_finite_cylinders.volume.compartment.properties[1].properties, :value) ==
          [:custom_8, :custom_9]
    @test getfield.(fixed_finite_cylinders.volume.compartment.properties[2].properties, :value) ==
          [:custom_9]

    mesh = mr.Mesh(
        vertices=[[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]],
        triangles=[[1, 2, 3], [1, 3, 4]],
        number=2,
        compartment=[:axon, :soma],
    )
    fixed_mesh = mr.Geometries.fix(mesh, properties)
    triangle_labels = only(fixed_mesh.surface.compartment.properties).properties
    @test getfield.(triangle_labels, :value) == [:axon, :soma]
    @test getfield.(fixed_mesh.volume.compartment.properties, :value) ==
          [:axon, :soma]

    sim = mr.Simulation([], geometry=spheres, properties=properties, verbose=false)
    @test mr.volume_labels(mr.Spin(position=[0.0, 0.0, 0.0]), sim) == Set([:axon, :myelin_layer])
    @test mr.volume_labels(mr.Spin(position=[2.0, 0.0, 0.0]), sim) == Set{Symbol}()
    snapshot = mr.Snapshot([[0.0, 0.0, 0.0], [2.0, 0.0, 0.0]])
    @test mr.volume_labels(snapshot, sim) == [Set([:axon, :myelin_layer]), Set{Symbol}()]
    @test mr.surface_label(mr.Spin(position=[0.0, 0.0, 0.0]), sim) === nothing

    fixed_collision_geometry = sim.geometry
    collision = mr.Geometries.Internal.detect_intersection(
        fixed_collision_geometry,
        SVector(2.0, 0.0, 0.0),
        SVector(0.0, 0.0, 0.0),
    )
    reflection = mr.Reflections.Reflection(
        collision, SVector(-1.0, 0.0, 0.0), 1.0, 0.0, 0.0,
    )
    bound_spin = mr.Spin([1.0, 0.0, 0.0], [mr.SpinOrientation()], reflection)
    @test mr.surface_label(bound_spin, sim) === :axon
    @test mr.surface_label(mr.Snapshot([bound_spin]), sim) == [:axon]
end
