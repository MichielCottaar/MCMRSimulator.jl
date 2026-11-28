const FixBaseGeometry = mr.Geometries.Fix.FixBaseGeometry
const FixTransformations = mr.Geometries.Fix.FixTransformations
const FixProperties = mr.Geometries.Fix.FixProperties
const BaseObstructions = mr.Geometries.Internal.PhysicalGeometries.BaseObstructions
const Groups = mr.Geometries.Internal.PhysicalGeometries.Groups
const Meshes = mr.Geometries.Internal.PhysicalGeometries.Meshes
const Repeats = mr.Geometries.Internal.PhysicalGeometries.Repeats
const Transparent = mr.Geometries.Internal.PhysicalGeometries.Transparent
const SizeScaleOverride = mr.Geometries.Internal.SizeScaleOverride
const Transformations = mr.Geometries.Internal.PhysicalGeometries.Transformations
const Properties = mr.Geometries.Internal.Properties
const size_scale = mr.Geometries.Internal.size_scale
const fix_test_pool = mr.MolecularPoolsConfig.fix_pools(mr.MolecularPools()).free[1]
get_value(properties, index) = Properties.get_value(properties, index, fix_test_pool)
const fix = mr.Geometries.Fix.fix

@testset "Fix base geometry" begin
    @test FixBaseGeometry.fix_base_geometry(mr.Walls(position=0.0)) == [BaseObstructions.InfiniteWall()]
    @test FixBaseGeometry.fix_base_geometry(mr.Cylinders(radius=[1.0, 2.0])) == [
        BaseObstructions.InfiniteCylinder(1.0),
        BaseObstructions.InfiniteCylinder(2.0),
    ]
    @test FixBaseGeometry.fix_base_geometry(mr.Spheres(radius=[1.0, 2.0])) == [
        BaseObstructions.Sphere(1.0),
        BaseObstructions.Sphere(2.0),
    ]

    inner, outer = FixBaseGeometry.fix_base_geometry(mr.Annuli(inner=1.0, outer=2.0))
    @test inner == [BaseObstructions.InfiniteCylinder(1.0)]
    @test outer == [BaseObstructions.InfiniteCylinder(2.0)]

    finite_cylinders = mr.FiniteCylinders(
        position=[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]],
        radius=[1.0, 0.5],
        connected_to=[0, 1],
    )
    endpoint_geometry, cylinder_geometry = FixBaseGeometry.fix_base_geometry(finite_cylinders)
    @test length(endpoint_geometry) == 2
    @test endpoint_geometry[1].geometry == BaseObstructions.Sphere(1.0)
    @test length(cylinder_geometry) == 1
    @test cylinder_geometry[1].radius_first == 0.5
    @test cylinder_geometry[1].radius_second == 1.0

    fixed_finite_cylinders = fix(finite_cylinders)
    @test fixed_finite_cylinders.geometry isa Transparent
    @test fixed_finite_cylinders.geometry.geometry isa mr.Geometries.Internal.PhysicalGeometries.Grids.Grid
    @test fixed_finite_cylinders.geometry.geometry.geometry isa Groups.GeometryTuple

    cylinder_only = mr.FiniteCylinders(
        position=[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]],
        radius=[1.0, 0.5],
        connected_to=[0, 1],
        use_spherical_endpoint=[false, false],
    )
    fixed_cylinder_only = fix(cylinder_only)
    @test fixed_cylinder_only.geometry.geometry isa mr.Geometries.Internal.PhysicalGeometries.Grids.Grid
    @test fixed_cylinder_only.geometry.geometry.geometry isa Groups.GeometryVector

    mesh = mr.Mesh(
        vertices=[
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [3.0, 0.0, 0.0],
            [4.0, 0.0, 0.0],
            [3.0, 1.0, 0.0],
            [3.0, 0.0, 1.0],
        ],
        triangles=[
            [1, 2, 3], [1, 2, 4], [1, 3, 4],
            [5, 6, 7], [5, 6, 8], [5, 7, 8],
        ],
    )
    mesh_geometry = FixBaseGeometry.fix_base_geometry(mesh)
    @test length(mesh_geometry) == 2
    @test all(mesh_part isa Meshes.Mesh for mesh_part in mesh_geometry)
    @test all(length(mesh_part.indices) == 4 for mesh_part in mesh_geometry)

    positioned = FixTransformations.fix_transformations(
        mr.Cylinders(radius=[1.0, 1.0], position=[[0.0, 0.0], [2.0, 0.0]]),
        FixBaseGeometry.fix_base_geometry(mr.Cylinders(radius=[1.0, 1.0], position=[[0.0, 0.0], [2.0, 0.0]])),
    )
    @test positioned isa Transformations.Rotate{3, 2}
    @test positioned.geometry isa mr.Geometries.Internal.PhysicalGeometries.Grids.Grid
    @test positioned.geometry.geometry.geometries[2].shift == SVector(2.0, 0.0)

    global_position_group = mr.Spheres(radius=1.0, position=[1.0, 2.0, 3.0])
    globally_positioned = FixTransformations.fix_transformations(
        global_position_group,
        FixBaseGeometry.fix_base_geometry(global_position_group),
    )
    @test globally_positioned isa Transformations.Shift
    @test globally_positioned.shift == SVector(1.0, 2.0, 3.0)

    grid_group = mr.Spheres(radius=1.0, grid_resolution=1.0)
    gridded = FixTransformations.fix_transformations(
        grid_group,
        FixBaseGeometry.fix_base_geometry(grid_group),
    )
    @test gridded isa mr.Geometries.Internal.PhysicalGeometries.Grids.Grid
    @test gridded.geometry isa Groups.GeometryVector
    debug_gridded = FixTransformations.fix_transformations(
        grid_group,
        FixBaseGeometry.fix_base_geometry(grid_group);
        debug=true,
    )
    @test mr.DebugCounters.debug_mode(debug_gridded)
    @test !mr.DebugCounters.debug_mode(gridded)

    ungridded_group = mr.Spheres(radius=1.0, grid_resolution=Inf)
    ungridded = FixTransformations.fix_transformations(
        ungridded_group,
        FixBaseGeometry.fix_base_geometry(ungridded_group),
    )
    @test ungridded isa Groups.GeometryVector

    repeated_group = mr.Spheres(radius=1.0, repeats=[4.0, 4.0, 4.0])
    repeated = FixTransformations.fix_transformations(
        repeated_group,
        FixBaseGeometry.fix_base_geometry(repeated_group),
    )
    @test repeated isa Repeats.Repeat

    rotated_group = mr.Cylinders(radius=1.0, rotation=:x)
    rotated = FixTransformations.fix_transformations(
        rotated_group,
        FixBaseGeometry.fix_base_geometry(rotated_group),
    )
    @test rotated isa Transformations.Rotate{3, 2}

    annulus_group = mr.Annuli(inner=1.0, outer=2.0, position=[0.0, 1.0])
    annulus_transformed = FixTransformations.fix_transformations(
        annulus_group,
        FixBaseGeometry.fix_base_geometry(annulus_group),
    )
    @test annulus_transformed isa Transformations.Rotate{3, 2}
    @test annulus_transformed.geometry isa Transformations.Shift{2}
    @test annulus_transformed.geometry.geometry isa Groups.GeometryTuple
    @test annulus_transformed.geometry.shift == SVector(0.0, 1.0)

    cylinders = mr.Cylinders(
        radius=[1.0, 2.0],
        R1_inside=[1.0, 2.0],
        R2_inside=3.0,
        off_resonance_inside=4.0,
        R1_surface=5.0,
        permeability_surface=[6.0, 7.0],
    )
    default_molecular_pools = mr.MolecularPoolsConfig.fix_pools(
        mr.MolecularPools(); dwell_time=8.0, surface_relaxivity=9.0,
        surface_density=10.0,
    )
    cylinder_properties = FixProperties.fix_properties(
        cylinders,
        default_molecular_pools;
        dwell_time=8.0,
        surface_relaxivity=9.0,
        surface_density=10.0,
    )
    @test cylinder_properties.volume.R1 isa Properties.GeometryVectorProperties
    @test get_value(cylinder_properties.volume.R1, (2,)) == (2.0, (2,))
    @test get_value(cylinder_properties.volume.R2, (1,)) == (3.0, ())
    @test get_value(cylinder_properties.surface.permeability, (2,)) == (7.0, (2,))
    @test get_value(cylinder_properties.surface.dwell_time_from_free, (1,)) ==
        (SVector(8.0), ())
    @test get_value(cylinder_properties.surface.surface_relaxivity, (1,)) == (9.0, ())
    @test get_value(cylinder_properties.surface.surface_density, (1,)) == (10.0, ())

    wall_properties = FixProperties.fix_properties(
        mr.Walls(position=0.0, R1_surface=2.0), default_molecular_pools,
    )
    @test get_value(wall_properties.volume.R1, (1,)) == (0.0, ())
    @test get_value(wall_properties.surface.R1, (1,)) == (2.0, ())

    annulus_properties = FixProperties.fix_properties(mr.Annuli(
        inner=1.0,
        outer=2.0,
        R1_inner_volume=1.0,
        R1_outer_volume=2.0,
        permeability_inner=3.0,
        permeability_outer=4.0,
    ), default_molecular_pools)
    @test annulus_properties.volume.R1 isa Properties.GeometryTupleProperties
    @test get_value(annulus_properties.volume.R1, (1, 1)) == (-1.0, (1,))
    @test get_value(annulus_properties.volume.R1, (2, 1)) == (2.0, (2,))
    @test get_value(annulus_properties.surface.permeability, (1, 1)) == (3.0, (1,))
    @test get_value(annulus_properties.surface.permeability, (2, 1)) == (4.0, (2,))
end

@testset "Fix dispatcher" begin
    swc_geometry = mr.read_geometry(joinpath(@__DIR__, "geometries", "cylinder.swc"))
    @test fix([swc_geometry, swc_geometry]) isa mr.Geometries.Fix.FixedGeometry

    group = mr.Spheres(
        radius=1.0,
        R1_inside=2.0,
        permeability_surface=3.0,
    )
    fixed = fix(group; dwell_time=4.0, surface_relaxivity=5.0, surface_density=6.0)
    @test fixed isa mr.Geometries.Fix.FixedGeometry
    @test fixed.volume.R1.value == 2.0
    @test fixed.surface.permeability.value == 3.0
    @test fixed.surface.dwell_time_from_free.value == SVector(4.0)
    @test fixed.surface.surface_relaxivity.value == 5.0
    @test fixed.surface.surface_density.value == 6.0
    @test fix(fixed) === fixed

    grid_group = mr.Spheres(radius=1.0, grid_resolution=0.5)
    fixed_grid = fix(grid_group; debug=true)
    @test fixed_grid.geometry isa mr.Geometries.Internal.PhysicalGeometries.Grids.Grid
    @test mr.DebugCounters.debug_mode(fixed_grid.geometry)
    @test !mr.DebugCounters.debug_mode(fix(grid_group).geometry)
    simulation = mr.Simulation([], geometry=grid_group, debug=true)
    @test mr.DebugCounters.debug_mode(simulation.geometry.geometry)
    default_simulation = mr.Simulation([], geometry=grid_group)
    @test !mr.DebugCounters.debug_mode(default_simulation.geometry.geometry)

    @test_throws ArgumentError fix(fixed_grid; debug=true)
    @test_throws ArgumentError mr.Simulation([], geometry=fixed_grid, debug=true)
    @test_throws ArgumentError fix([fixed_grid]; debug=true)
    fixed_liminal = mr.LiminalGeometry(
        geometries=[(1.0, fixed_grid)],
        extracellular_fraction=0.2,
    )
    @test_throws ArgumentError fix(fixed_liminal; debug=true)

    combined = fix([mr.Walls(position=0.0), group])
    @test combined.geometry isa mr.Geometries.Internal.PhysicalGeometries.Groups.GeometryTuple
    @test combined.volume.R1 isa Properties.GeometryTupleProperties
    @test combined.surface.surface_density isa Properties.GeometryTupleProperties

    homogeneous = fix([mr.Walls(position=1.0), mr.Walls(position=2.0)])
    @test homogeneous.geometry isa Transformations.Rotate

    @test fix([]).geometry isa mr.Geometries.Internal.PhysicalGeometries.Groups.GeometryTuple
    fallback_fixed = fix(group; R1=1.0, R2=2.0, off_resonance=3.0)
    @test first(fallback_fixed.molecular_pools.free).R1 == 1.0
    @test first(fallback_fixed.molecular_pools.free).R2 == 2.0
    @test first(fallback_fixed.molecular_pools.free).off_resonance == 3.0
    @test_throws MethodError fix(group; surface_relaxation=1.0)

    mesh = mr.Mesh(
        vertices=[
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [3.0, 0.0, 0.0],
            [4.0, 0.0, 0.0],
            [3.0, 1.0, 0.0],
            [3.0, 0.0, 1.0],
        ],
        triangles=[
            [1, 2, 3], [1, 2, 4], [1, 3, 4],
            [5, 6, 7], [5, 6, 8], [5, 7, 8],
        ],
        components=[1, 1, 1, 2, 2, 2],
        R1_inside=2.0,
        permeability_surface=[3.0, 4.0, 5.0, 6.0, 7.0, 8.0],
    )
    fixed_mesh = fix(mesh; dwell_time=4.0, surface_relaxivity=5.0, surface_density=6.0)
    @test fixed_mesh.geometry isa mr.Geometries.Internal.PhysicalGeometries.Grids.Grid
    @test first(fixed_mesh.geometry.geometry.geometries) isa Meshes.Mesh
    @test fixed_mesh.volume.R1.value == 2.0
    @test get_value(fixed_mesh.surface.permeability, (1, 2))[1] == 4.0
    @test get_value(fixed_mesh.surface.permeability, (2, 1))[1] == 6.0
    @test get_value(fixed_mesh.surface.dwell_time_from_free, (2, 2))[1] == SVector(4.0)
    @test get_value(fixed_mesh.surface.surface_relaxivity, (1, 2))[1] == 5.0
    @test get_value(fixed_mesh.surface.surface_density, (2, 2))[1] == 6.0

    mesh.size_scale = 0.25
    fixed_mesh_override = fix(mesh)
    @test fixed_mesh_override.geometry isa SizeScaleOverride
    @test size_scale(fixed_mesh_override) == 0.25

    bendy_cylinder = mr.BendyCylinder(
        control_point=[[0.0, 0.0, 0.0], [0.0, 0.0, 1.0]],
        radius=[1.0, 1.0],
        repeats=[2.0, 2.0, 2.0],
        closed=[0, 0, 1],
        spline_order=2,
        nsamples=8,
    )
    fixed_bendy_cylinder = fix(bendy_cylinder)
    @test fixed_bendy_cylinder.geometry isa Repeats.Repeat
    @test first(fixed_bendy_cylinder.geometry.geometry.geometry.geometries) isa Meshes.Mesh
end
