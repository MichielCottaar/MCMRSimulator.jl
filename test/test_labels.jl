@testset "Obstruction labels" begin
    labels = mr.Geometries.User.Obstructions.ObstructionLabels

    @test labels.obstruction_label(0) === :undefined
    @test labels.obstruction_label(1) === :soma
    @test labels.obstruction_label(7) === :glia_processes
    @test labels.obstruction_label(8) === :custom_8
    @test labels.obstruction_label(:axon) === :axon
    @test labels.obstruction_label("axon") === :axon
    @test labels.obstruction_label(:custom_100) === :custom_100

    @test labels.swc_type_id(:undefined) == 0
    @test labels.swc_type_id(:axon) == 2
    @test labels.swc_type_id(:custom) == 5
    @test labels.swc_type_id(:custom_8) == 8
    @test isnothing(labels.swc_type_id(:myelin))
    @test labels.is_obstruction_label(:custom_8)
    @test !labels.is_obstruction_label(:custom_7)
    parsed_labels = mr.CLI.Geometry.ArgParse.parse_item(
        mr.CLI.Geometry.FieldParser{Symbol},
        "axon:custom_8",
    )
    @test parsed_labels.value == [:axon, :custom_8]

    @test_throws ArgumentError labels.obstruction_label(-1)
    @test_throws ArgumentError labels.obstruction_label(:myelin)
    @test_throws ArgumentError labels.obstruction_label(:custom_7)
    @test labels.obstruction_label("axon") === :axon

    spheres = mr.Spheres(radius=1.0, number=2)
    @test spheres.label_surface.value === :undefined
    @test spheres.label_inside.value === :undefined
    spheres.label_surface = [:axon, :custom_8]
    spheres.label_inside = [:soma, :custom_9]
    @test spheres.label_surface.value == [:axon, :custom_8]
    @test spheres.label_inside.value == [:soma, :custom_9]
    @test_throws ArgumentError (spheres.label_surface = [:axon, :myelin])
    @test_throws ArgumentError (spheres.label_surface = :custom_7)
    @test_throws ErrorException (spheres.label_surface = [:axon])
    fixed_spheres = mr.Geometries.fix(spheres)
    @test getfield.(fixed_spheres.volume.label.properties, :value) == [:soma, :custom_9]

    annuli = mr.Annuli(
        inner=0.5, outer=1.0,
        label_inner_surface=:axon, label_outer_surface=:custom_9,
        label_inner_volume=:soma, label_outer_volume=:basal_dendrite,
    )
    @test annuli.label_inner_surface.value === :axon
    @test annuli.label_outer_surface.value === :custom_9
    @test annuli.label_inner_volume.value === :soma
    @test annuli.label_outer_volume.value === :basal_dendrite

    fixed = mr.Geometries.fix(annuli)
    @test fixed.surface.label.properties[1].value === :axon
    @test fixed.surface.label.properties[2].value === :custom_9
    @test fixed.volume.label.properties[1].value === :soma
    @test fixed.volume.label.properties[2].value === :basal_dendrite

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
end
