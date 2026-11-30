@testset "Obstruction labels" begin
    parsed_labels = mr.CLI.Geometry.ArgParse.parse_item(
        mr.CLI.Geometry.FieldParser{Symbol},
        "axon:myelin_layer",
    )
    @test parsed_labels.value == [:axon, :myelin_layer]

    spheres = mr.Spheres(radius=1.0, number=2)
    @test isnothing(spheres.label_surface.value)
    @test isnothing(spheres.label_inside.value)
    spheres.label_surface = [:axon, :myelin_layer]
    spheres.label_inside = [:soma, :custom_9]
    @test spheres.label_surface.value == [:axon, :myelin_layer]
    @test spheres.label_inside.value == [:soma, :custom_9]
    @test_throws ArgumentError (spheres.label_surface = 5)
    @test_throws ErrorException (spheres.label_surface = [:axon])
    fixed_spheres = mr.Geometries.fix(spheres)
    @test getfield.(fixed_spheres.volume.label.properties, :value) == [:soma, :custom_9]

    optional_spheres = mr.Spheres(
        radius=1.0, number=2,
        label_surface=[:axon, nothing],
        label_inside=nothing,
    )
    fixed_optional_spheres = mr.Geometries.fix(optional_spheres)
    @test getfield.(fixed_optional_spheres.surface.label.properties, :value) ==
          Union{Nothing, Symbol}[:axon, nothing]
    @test fixed_optional_spheres.volume.label.value === nothing

    annuli = mr.Annuli(
        inner=0.5, outer=1.0,
        label_inner_surface=:axon, label_outer_surface=:custom_9,
        label_inner_volume=:soma,
    )
    @test annuli.label_inner_surface.value === :axon
    @test annuli.label_outer_surface.value === :custom_9
    @test annuli.label_inner_volume.value === :soma
    @test isnothing(annuli.label_outer_volume.value)

    fixed = mr.Geometries.fix(annuli)
    @test fixed.surface.label.properties[1].value === :axon
    @test fixed.surface.label.properties[2].value === :custom_9
    @test fixed.volume.label.properties[1].value === :soma
    @test isnothing(fixed.volume.label.properties[2].value)

    finite_cylinders = mr.FiniteCylinders(
        position=[[0, 0, 0], [1, 0, 0]],
        radius=[0.2, 0.2],
        connected_to=[0, 1],
        label_surface=[:custom_8, :custom_9],
        label_inside=[:soma, :axon],
    )
    fixed_finite_cylinders = mr.Geometries.fix(finite_cylinders)
    @test getfield.(fixed_finite_cylinders.volume.label.properties[1].properties, :value) ==
          [:soma, :axon]
    @test getfield.(fixed_finite_cylinders.volume.label.properties[2].properties, :value) ==
          [:axon]

    mesh = mr.Mesh(
        vertices=[[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]],
        triangles=[[1, 2, 3], [1, 3, 4]],
        number=2,
        label_surface=[:axon, :soma],
        label_inside=:custom_8,
    )
    fixed_mesh = mr.Geometries.fix(mesh)
    triangle_labels = only(fixed_mesh.surface.label.properties).properties
    @test getfield.(triangle_labels, :value) == [:axon, :soma]
    @test fixed_mesh.volume.label.value === :custom_8

    sim = mr.Simulation([], geometry=spheres, verbose=false)
    @test mr.volume_labels(mr.Spin(position=[0.0, 0.0, 0.0]), sim) == Set([:soma, :custom_9])
    @test mr.volume_labels(mr.Spin(position=[2.0, 0.0, 0.0]), sim) == Set{Symbol}()
    snapshot = mr.Snapshot([[0.0, 0.0, 0.0], [2.0, 0.0, 0.0]])
    @test mr.volume_labels(snapshot, sim) == [Set([:soma, :custom_9]), Set{Symbol}()]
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
