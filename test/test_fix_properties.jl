const FP = mr.Geometries.Fix.FixProperties
const GP = mr.Geometries.Internal.Properties

@testset "Generic geometry property conversion" begin
    pools = (; free=[:water, :solute], bound=[:membrane, :protein])
    group = mr.Spheres(number=2, radius=1., R1_inside=2.,
                       R2_inside=[3., 4.], relative_diffusivity=[0.5, 0.8])
    group.free_exchange[(:water, :solute)] = [5., 6.]
    group.dwell_time[(:water, :membrane)] = 7.
    fixed = FP.fix_properties(group, pools)

    @test fixed.volume.R1 isa GP.GeometryLeafProperties{Float64}
    @test fixed.volume.R1.value == 2.
    @test fixed.volume.R2 isa GP.GeometryVectorProperties
    @test [leaf.value for leaf in fixed.volume.R2.properties] == [3., 4.]
    @test [leaf.value for leaf in fixed.volume.relative_diffusivity.properties] == [0.5, 0.8]
    @test !hasproperty(fixed.volume, :free_index)
    @test fixed.surface.permeability isa GP.GeometryLeafProperties{Float64}
    @test fixed.surface.permeability.value === nothing

    water = GP.select_pool_tree(fixed.volume.free_exchange, mr.FixedFreePool{1}())
    @test water isa GP.GeometryVectorProperties
    @test water.properties[1].value == SVector(0., 5.)
    @test water.properties[2].value == SVector(0., 6.)
    @test eltype(water) == SVector{2, Union{Nothing, Float64}}
    dwell = GP.select_pool_tree(fixed.surface.dwell_time_from_free, mr.FixedFreePool{1}())
    @test dwell isa GP.GeometryLeafProperties
    @test isequal(dwell.value, SVector{2, Union{Nothing, Float64}}(7., nothing))

    @testset "Properties are selected by registry metadata" begin
        for (domain, converted) in ((:volume, fixed.volume), (:surface, fixed.surface))
            for (_, property) in FP._domain_properties(domain)
                @test hasproperty(converted, mr.Properties.geometry_property_name(property))
            end
        end
    end

    @testset "Geometry regions share the conversion loop" begin
        for shape in (mr.Cylinders(radius=1.), mr.Walls(),
                      mr.Annuli(inner=0.5, outer=1.))
            converted = FP.fix_properties(shape, pools)
            @test hasproperty(converted.volume, :R1)
            @test hasproperty(converted.surface, :R1)
        end
        annuli = mr.Annuli(inner=0.5, outer=1., R1_inner_volume=2., R1_outer_volume=3.)
        converted = FP.fix_properties(annuli, pools)
        @test converted.volume.R1 isa GP.GeometryTupleProperties
        @test map(leaf -> leaf.value, converted.volume.R1.properties) == (2., 3.)

        finite = mr.FiniteCylinders(
            position=[[0., 0., 0.], [0., 0., 1.]], radius=1.,
            connected_to=[0, 1], R1_inside=[4., 5.],
        )
        converted = FP.fix_properties(finite, pools)
        @test converted.volume.R1 isa GP.GeometryTupleProperties
        @test [leaf.value for leaf in converted.volume.R1.properties[1].properties] == [4., 5.]
        @test [leaf.value for leaf in converted.volume.R1.properties[2].properties] == [5.]

        mesh = mr.Mesh(
            vertices=[[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]],
            triangles=[[1, 2, 3], [1, 2, 4], [1, 3, 4], [2, 3, 4]],
            R1_surface=[1., 2., 3., 4.],
        )
        converted = FP.fix_properties(mesh, pools)
        @test converted.surface.R1 isa GP.GeometryVectorProperties
        @test [leaf.value for leaf in only(converted.surface.R1.properties).properties] == [1., 2., 3., 4.]
    end

    @testset "Global indexing is separate from conversion" begin
        globals = mr.GlobalProperties(free=pools.free, bound=pools.bound)
        labels = [(nothing, nothing, nothing)]
        tables = mr.Properties.build_global_parameter_tables(globals, labels, labels)
        indices = FP.global_property_indices(group, tables)
        @test hasproperty(indices.volume, :free_index)
        @test hasproperty(indices.surface, :bound_indices)
        @test !hasproperty(indices.volume, :R1)
        fixed_geometry = mr.fix(group, globals)
        @test fixed_geometry.volume.R1.value == 2.
    end

    @testset "Pool-specific values only reference included pools" begin
        invalid_cases = (
            (mr.Spheres(radius=1.), :R1_inside, :absent),
            (mr.Spheres(radius=1.), :relative_diffusivity, :membrane),
            (mr.Spheres(radius=1.), :free_exchange, (:water, :absent)),
            (mr.Spheres(radius=1.), :free_exchange, (:water, :membrane)),
            (mr.Spheres(radius=1.), :bound_exchange, (:membrane, :absent)),
            (mr.Spheres(radius=1.), :dwell_time, (:water, :absent)),
            (mr.Spheres(radius=1.), :dwell_time, (:water, :solute)),
        )
        for (geometry, field, key) in invalid_cases
            getproperty(geometry, field)[key] = 1.
            @test_throws ArgumentError FP.fix_properties(geometry, pools)
        end

        valid = mr.Spheres(radius=1.)
        valid.R1_inside[:water] = 1.
        valid.free_exchange[(:water, :solute)] = 2.
        valid.bound_exchange[(:protein, :membrane)] = 3.
        valid.dwell_time[(:protein, :water)] = 4.
        @test FP.fix_properties(valid, pools) isa NamedTuple

        surface_mri = mr.Walls()
        surface_mri.R1_surface[:water] = 1.
        @test_throws ArgumentError FP.fix_properties(surface_mri, pools)
    end
end
