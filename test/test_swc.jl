@testset "test_swc.jl" begin
    @testset "reading an SWC file" begin
        swc_text = """
        # source: example
        # coordinate: micrometers

        1 1 0.0 1.0 2.0 3.0 -1
        2 3 1e0 2e0 3e0 0.5 1
        3 4 2.0 3.0 4.0 0.25 1
        # end of example
        """

        swc = mr.read_swc_raw(IOBuffer(swc_text))
        @test swc isa mr.SWCFile
        @test swc.header == ["# source: example", "# coordinate: micrometers"]
        @test swc.footer == ["# end of example"]
        @test length(swc.nodes) == 3
        @test swc.nodes[1] == mr.SWCNode(1, 1, [0., 1., 2.], 3., -1)
        @test swc.nodes[2].position == [1., 2., 3.]
        @test swc.nodes[2].radius == 0.5
        @test swc.nodes[3].parent_id == 1

        finite_cylinders = mr.read_geometry(IOBuffer(swc_text); format=:swc)
        @test finite_cylinders isa mr.FiniteCylinders
        @test length(finite_cylinders) == 3
        @test finite_cylinders[1].position == [0., 1., 2.]
        @test finite_cylinders[2].radius == 0.5
        @test finite_cylinders[1].connected_to == 0
        @test finite_cylinders[2].connected_to == 1
        @test finite_cylinders.label_surface.value ==
              [:soma, :basal_dendrite, :apical_dendrite]
        @test finite_cylinders.label_inside.value ==
              [:soma, :basal_dendrite, :apical_dendrite]
        @test mr.read_geometry(IOBuffer(swc_text)) isa mr.FiniteCylinders
        spheres_only = mr.read_geometry(IOBuffer(swc_text); format=:swc, swc_as_spheres=true)
        @test spheres_only isa mr.Spheres
        @test length(spheres_only) == 3
        @test spheres_only.label_surface.value == finite_cylinders.label_surface.value
        @test spheres_only.label_inside.value == finite_cylinders.label_inside.value

        overridden_labels = mr.read_swc(
            IOBuffer(swc_text);
            label_surface=:custom_surface,
        )
        @test overridden_labels.label_surface.value === :custom_surface
        @test overridden_labels.label_inside.value == finite_cylinders.label_inside.value

        custom_types = mr.read_swc(
            IOBuffer(join(("$(index) $(index - 1) $(index) 0 0 1 $(index == 1 ? -1 : 1)"
                           for index in 1:9), "\n")),
        )
        @test custom_types.label_surface.value == [
            nothing, :soma, :axon, :basal_dendrite, :apical_dendrite,
            :custom, :neurite, :process, :custom_8,
        ]
        @test custom_types.label_inside.value == custom_types.label_surface.value

        ply_text = """
        ply
        format ascii 1.0
        element vertex 3
        property float x
        property float y
        property float z
        element face 1
        property list uchar int vertex_indices
        end_header
        0 0 0
        1 0 0
        0 1 0
        3 0 1 2
        """
        mesh = mr.read_geometry(IOBuffer(ply_text); format=:ply)
        @test mesh isa mr.Mesh
        @test length(mesh.vertices.value) == 3
        @test length(mesh.triangles) == 1
        @test mr.read_geometry(IOBuffer(ply_text)) isa mr.Mesh

        @test_throws ArgumentError mr.read_swc(IOBuffer("1 1 0 0 0 1 0\n"))
        @test_throws ArgumentError mr.read_swc(IOBuffer("1 1 0 0 0 1 -1\n2 3 0 0 0\n"))
        @test_throws ArgumentError mr.read_swc(IOBuffer("1 1 0 0 0 1 -1\n2 3 0 0 0 1 3\n"))
        @test_throws ArgumentError mr.read_swc(IOBuffer("1 1 0 0 0 -1 -1\n"))
        @test_throws ArgumentError mr.read_swc(IOBuffer("1 1 0 0 0 1 -1\n1 3 0 0 0 1 1\n"))
        @test_throws ArgumentError mr.read_swc(IOBuffer("1 1 0 0 0 1 -1\n2 3 0 0 0 1 -1\n"))
        @test_throws ArgumentError mr.read_swc(IOBuffer("# header only\n"))

        filename = tempname()
        try
            open(filename, "w") do io
                write(io, swc_text)
            end
            loaded = mr.read_swc_raw(filename)
            @test loaded.header == swc.header
            @test loaded.nodes == swc.nodes
            @test loaded.footer == swc.footer
        finally
            rm(filename; force=true)
        end
    end

    @testset "reading liminal geometry files" begin
        mktempdir() do directory
            sphere_file = joinpath(directory, "sphere.json")
            swc_file = joinpath(directory, "cell.swc")
            liminal_file = joinpath(directory, "cells.txt")
            mr.write_geometry(sphere_file, mr.Spheres(radius=1.0))
            open(swc_file, "w") do io
                write(io, "1 1 0.0 0.0 0.0 1.0 -1\n")
            end
            open(liminal_file, "w") do io
                write(io, "liminal 0.2\n0.25 sphere.json\n0.75 cell.swc\n")
            end

            geometry = mr.read_geometry(liminal_file)
            @test geometry isa mr.LiminalGeometry
            @test geometry.extracellular_fraction == 0.2
            @test first.(geometry.geometries) == [0.25, 0.75]
            @test geometry.geometries[1][2] isa mr.Spheres
            @test geometry.geometries[2][2] isa mr.FiniteCylinders

            malformed_files = [
                "0.2\n1 sphere.json\n",
                "liminal nope\n1 sphere.json\n",
                "liminal 0.2\n1\n",
                "liminal 0.2\n1 missing.json\n",
            ]
            for (index, contents) in enumerate(malformed_files)
                malformed = joinpath(directory, "malformed_$index.txt")
                open(malformed, "w") do io
                    write(io, contents)
                end
                @test_throws ArgumentError mr.read_geometry(malformed)
            end
        end
    end

    @testset "reading CATERPillar geometry files" begin
        filename = joinpath(@__DIR__, "geometries", "caterpillar.csv")
        geometries = mr.read_caterpillar(filename)
        @test length(geometries) == 5
        @test all(geometry.overlapping.value for geometry in geometries)
        @test length.(geometries) == [2, 3, 3, 1, 1]

        @test geometries[1].radius.value == [1., 1.]
        @test geometries[2].radius.value == [0.8, 0.8, 0.7]
        @test geometries[3].radius.value[1] == 1.
        @test geometries[3].radius.value[2] == 0.8 + sqrt(eps(Float64))
        @test geometries[3].radius.value[3] == 0.9

        contents = read(filename, String)
        @test mr.read_geometry(IOBuffer(contents)) isa Vector{<:mr.Spheres}
        explicit = mr.read_geometry(IOBuffer(contents); format=:caterpillar)
        @test length(explicit) == length(geometries)
        @test_throws ArgumentError mr.read_caterpillar(
            IOBuffer(replace(contents, "inner_radius outer_radius" => "inner_radius")),
        )

        with_parent = """
        cell_type cell_id component component_id parent_component_id X Y Z inner_radius outer_radius
        axon 0 axon 0 -1 0.0 0.0 0.0 1.0 1.0
        axon 0 axon 1 0 0.0 0.0 1.5 1.0 1.0
        axon 1 axon 0 -1 5.0 0.0 0.0 0.8 1.0
        axon 1 axon 1 0 5.0 0.0 1.5 0.8 0.8
        axon 1 axon 1 0 5.0 0.0 3.0 0.7 0.9
        glial_cell 0 soma 0 -1 10.0 0.0 0.0 2.0 2.0
        unlisted_type 7 branch 3 -1 12.0 0.0 0.0 0.5 0.5
        """
        parent_geometries = mr.read_caterpillar(IOBuffer(with_parent))
        @test length(parent_geometries) == length(geometries)
        @test all(parent_geometries[i].position.value == geometries[i].position.value for i in eachindex(geometries))
        @test all(parent_geometries[i].radius.value == geometries[i].radius.value for i in eachindex(geometries))
        @test all(g.overlapping.value for g in parent_geometries)
        @test mr.read_geometry(IOBuffer(with_parent)) isa Vector{<:mr.Spheres}
        @test length(mr.read_geometry(IOBuffer(with_parent); format=:caterpillar)) == length(geometries)
        @test_throws ArgumentError mr.read_caterpillar(IOBuffer(replace(with_parent, "-1 0.0" => "nope 0.0")))
        @test_throws ArgumentError mr.read_caterpillar(IOBuffer(replace(with_parent, "-1 0.0 0.0 0.0 1.0 1.0" => "-1 0.0 0.0 0.0 1.0")))
        @test_throws ArgumentError mr.read_caterpillar(IOBuffer(replace(with_parent, "0.0 0.0 0.0 1.0 1.0" => "bad 0.0 0.0 1.0 1.0")))

        separate_cells = """
        cell_type cell_id component component_id X Y Z inner_radius outer_radius
        axon 3 axon 0 0.0 0.0 0.0 1.0 1.0
        axon 4 axon 0 5.0 0.0 0.0 2.0 2.0
        """
        separate_geometries = mr.read_caterpillar(IOBuffer(separate_cells))
        @test length(separate_geometries) == 2
        @test length.(separate_geometries) == [1, 1]
        @test [only(g.position.value) for g in separate_geometries] == [[0., 0., 0.], [5., 0., 0.]]
        @test [only(g.radius.value) for g in separate_geometries] == [1., 2.]
    end

    @testset "reading connected SWC geometry" begin
        connected = mr.read_swc(joinpath(@__DIR__, "geometries", "cylinder.swc"), R2_inside=0.1)

        @test connected isa mr.FiniteCylinders
        @test count(==(0), connected.connected_to.value) == 1
        @test count(!=(0), connected.connected_to.value) == length(connected) - 1

        spheres = mr.read_swc(
            joinpath(@__DIR__, "geometries", "cylinder.swc"),
            R2_inside=0.1,
            swc_as_spheres=true,
        )

        seq = mr.read_pulseq(joinpath(@__DIR__, "pulseq", "gradient_echo_TE_20.seq"))

        sim = mr.Simulation(seq, geometry=spheres, diffusivity=0.5)
        snap = mr.readout(zeros(3, 300) .+ [60, 20, 20], sim, return_snapshot=true)
        @test snap.time ≈ 20.
        @test all(mr.isinside(spheres, snap) .> 0)
        @test all(mr.transverse.(snap) .≈ exp(-0.1 * 20.))

        
        snap_out = mr.readout(zeros(3, 300) .+ [58, 20, 20], sim, return_snapshot=true)
        @test snap_out.time ≈ 20.
        @test all(mr.isinside(spheres, snap_out) .== 0)
        @test all(mr.transverse.(snap_out) .≈ 1.)

    end

    @testset "diffusion through connected SWC branches" begin
        swc_text = """
        # id type x y z radius parent
        1 1 -20 0 0 10 -1
        2 3 20 0 0 10 1
        3 3 20 40 0 10 2
        4 3 20 -40 0 10 2
        """
        geometry = mr.read_swc(IOBuffer(swc_text))
        simulation = mr.Simulation([], geometry=geometry, diffusivity=3., timestep=1.)
        initial = mr.Snapshot(fill([0., 0., 0.], 1000))

        @test all(mr.isinside(geometry, initial) .> 0)

        Random.seed!(1234)
        final = mr.readout(initial, simulation, 100, return_snapshot=true)
        final_positions = mr.position.(final)
        @test any(position[2] > 15 for position in final_positions)
        @test any(position[2] < -15 for position in final_positions)
        @test all(mr.isinside(geometry, final) .> 0)
    end
end
