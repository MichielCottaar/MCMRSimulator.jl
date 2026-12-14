module TestProperties

using Test
using StaticArrays: SVector
import Random
import MCMRSimulator as mr
import MCMRSimulator.Geometries.Fix: fix
import MCMRSimulator.Geometries.Internal:
    IsInside, isinside_fixed, maximum_diffusivity
import MCMRSimulator.Geometries.Internal.Properties:
    GeometryLeafProperties, GeometryVectorProperties, GeometryTupleProperties,
    GeometryPoolProperties, additional_product_factor,
    select_pool_tree
import MCMRSimulator.Geometries.Internal: inside_sampling, volume_sampling
import MCMRSimulator.Geometries.Internal.InternalBoundingBoxes: InternalBoundingBox
import MCMRSimulator.Geometries.User.Obstructions.Fields: value_for_pool
import MCMRSimulator.Geometries.Internal.Properties: GeometryPoolProperties
const property_test_pool = mr.FixedFreePool{1}()

@testset "Fixed pool indices" begin
    @test mr.pool_index(mr.FixedFreePool{1}()) == 1
    @test mr.pool_index(mr.FixedFreePool{2}()) == 2
    @test mr.pool_index(mr.FixedBoundPool{1}()) == 1
    @test mr.pool_index(mr.FixedBoundPool{2}()) == 2
end

@testset "Family-wide geometry property lookup" begin
    properties = GeometryPoolProperties(
        (GeometryLeafProperties(0.3), GeometryLeafProperties(0.7));
        family=:free,
    )
    values, consumed = mr.Geometries.Internal.Properties.get_value(
        properties, (), Val(:free),
    )
    @test values == SVector(0.3, 0.7)
    @test consumed == ((1, 2), ((), ()))

    nested = GeometryPoolProperties((properties, properties); family=:free)
    @test_throws ArgumentError mr.Geometries.Internal.Properties.get_value(
        nested, (), Val(:free),
    )
end

@testset "Accumulation preserves source and target pool axes" begin
    optional_vector(values...) =
        SVector{2, Union{Nothing, Float64}}(values)
    pool_properties = GeometryPoolProperties(
        (
            GeometryLeafProperties(optional_vector(2., nothing)),
            GeometryLeafProperties(optional_vector(nothing, 3.)),
        );
        family=:free,
    )
    properties = GeometryTupleProperties((
        pool_properties,
        GeometryLeafProperties(optional_vector(5., 7.)),
    ))
    initial = SVector(SVector(11., 13.), SVector(17., 19.))
    result = mr.Geometries.Internal.Properties.prod_values(
        properties, ((1,), (2,)), Val(:free); initial,
    )
    @test result == SVector(SVector(110., 91.), SVector(85., 399.))
end

get_value(properties, index) = mr.Geometries.Internal.Properties.get_value(properties, index, property_test_pool)
inside_for_property(geometry, state) = state isa IsInside ? state :
    isinside_fixed(geometry, SVector{3, Float64}(state))
relative_diffusivity(geometry, state, pool) =
    mr.diffusivity(pool, geometry, inside_for_property(geometry, state)) /
        geometry.free_parameter_tables.extracellular[typeof(pool).parameters[1]].diffusivity
volume_density(geometry, state, pool) =
    mr.volume_density(pool, geometry, inside_for_property(geometry, state))

@testset "Global properties" begin
    props = mr.GlobalProperties(
        free=[:water],
        bound=[:membrane],
        cell=[:astrocyte, :neuron],
        compartment=[:axon],
    )
    @test props.axes.free == (:water,)
    @test props.axes.bound == (:membrane,)
    @test props.axes.cell == (:astrocyte, :neuron, nothing)
    @test props.axes.compartment[end] === nothing
    @test props.axes.layer == (1, 2, nothing)
    @test !hasproperty(props.axes, :inner)
    @test mr.GlobalProperties(max_layer=4).axes.layer == (1, 2, 3, 4, nothing)
    @test props.diffusivity[
        pool=:water, cell=:neuron, compartment=:axon, layer=1,
    ] == 3.
    @test props.volume_density[
        pool=:water, cell=:neuron, compartment=:axon, layer=1,
    ] == 1.
    @test props.dwell_time[
        pool=:membrane, target_pool=:water, cell=:neuron,
        compartment=:axon, layer=1, inner=false,
    ] == Inf
    @test_throws ArgumentError mr.GlobalProperties(max_layer=0)
    @test_throws ArgumentError mr.GlobalProperties(max_layer=1.5)
    @test_throws ArgumentError mr.GlobalProperties(max_layer=true)

    configured = mr.GlobalProperties(
        free=[:water], bound=[:membrane], cell=[:neuron],
        compartment=[:axon], max_layer=1,
        R1_inside=0.11, R1_surface=0.22,
        diffusivity=4., volume_density=0.7, dwell_time=2.,
    )
    @test configured.R1[
        pool=:water, cell=:neuron, compartment=:axon, layer=1,
    ] == 0.11
    @test all(==(0.11), configured.R1[pool=:water, extracellular=true])
    @test configured.R1[
        pool=:water, cell=:neuron, compartment=:axon, layer=1, inner=false,
    ] == 0.22
    @test configured.R1[
        pool=:water, cell=:neuron, compartment=:axon, layer=1, inner=true,
    ] == 0.22
    @test configured.diffusivity[
        pool=:water, cell=:neuron, compartment=:axon, layer=1,
    ] == 4.
    @test configured.volume_density[
        pool=:water, cell=:neuron, compartment=:axon, layer=1,
    ] == 0.7
    @test configured.dwell_time[
        pool=:membrane, target_pool=:water, cell=:neuron,
        compartment=:axon, layer=1, inner=false,
    ] == 2.
    @test_throws ArgumentError mr.GlobalProperties(unknown_property=1.)

    props.R1[cell=:neuron, pool=:water] = 0.3
    @test props.R1[
        pool=:water, cell=:neuron, compartment=:axon, layer=1,
    ] == 0.3
    @test props.R1[
        pool=:water, cell=:astrocyte, compartment=:axon, layer=1,
    ] == 0.
    props.R1[pool=:membrane, cell=:neuron] = 0.8
    @test props.R1[
        pool=:membrane, cell=:neuron, compartment=:axon, layer=2,
    ] == 0.8
    props.R1[cell=:neuron, pool=:water, inner=true] = 0.6
    @test props.R1[
        pool=:water, cell=:neuron, compartment=:axon, layer=1, inner=true,
    ] == 0.6
    @test props.R1[
        pool=:water, cell=:neuron, compartment=:axon, layer=1, inner=false,
    ] == 0.3

    props.R2 = 0.1
    props[compartment=:axon] += (R1=0.1, R2=0.4)
    @test props.R1[
        pool=:water, cell=:neuron, compartment=:axon, layer=2,
    ] ≈ 0.4
    @test props.R1[
        pool=:water, cell=:neuron, compartment=:axon, layer=2, inner=true,
    ] ≈ 0.7
    @test props.R2[
        pool=:water, cell=nothing, compartment=:axon, layer=2,
    ] ≈ 0.5

    props[compartment=nothing] = (diffusivity=2.,)
    @test props.diffusivity[
        pool=:water, cell=nothing, compartment=nothing, layer=2,
    ] == 2.
    props.permeability[pool=:water, cell=:neuron] = 0.8
    @test all(==(0.8), props.permeability[
        pool=:water, cell=:neuron, compartment=:axon, layer=2,
    ])
    @test_throws ArgumentError (
        props.permeability[inner=true, pool=:water, cell=:neuron] = 0.8
    )
    @test props.permeability[
        pool=:water, cell=:neuron, compartment=:axon, layer=2, inner=false,
    ] == 0.8
    @test_throws ArgumentError (
        props[inner=false] = (permeability=0.8,)
    )
    @test_throws ArgumentError (props.diffusivity[inner=true] = 1.)
    props.R2[pool=:water] += 0.2
    @test props.R2[pool=:water].extracellular ≈ 0.3
    @test props.R2[
        pool=:water, cell=:neuron, compartment=:axon, layer=2,
    ] ≈ 0.7
    props.R2[pool=:water] = (
        intracellular=0.4,
        extracellular=0.3,
    )
    @test props.R2[pool=:water, extracellular=true] ≈ 0.3
    @test all(
        ==(0.4),
        props.R2[pool=:water, extracellular=false],
    )
    props.R2 = 0.2
    @test all(==(0.2), props.R2[extracellular=true])
    props.R2[pool=:membrane, extracellular=true] = 0.7
    @test props.R2[pool=:membrane, extracellular=true] == 0.7

    props.free_exchange[
        pool=:water, target_pool=:water, cell=:neuron, compartment=:axon,
        layer=2,
    ] = 0.4
    @test props.free_exchange[
        pool=:water, target_pool=:water, cell=:neuron, compartment=:axon,
        layer=2,
    ] == 0.4
    exchange_properties = mr.GlobalProperties(
        free=[:water, :csf],
        bound=[:membrane],
        cell=[:neuron],
        compartment=[:axon],
        max_layer=1,
    )
    exchange_properties.free_exchange[
        pool=:water, target_pool=:csf,
    ] = (
        intracellular=0.6,
        extracellular=0.8,
    )
    @test exchange_properties.free_exchange[
        pool=:water, target_pool=:csf, extracellular=true,
    ] == 0.8
    @test all(
        ==(0.6),
        exchange_properties.free_exchange[
            pool=:water, target_pool=:csf, extracellular=false,
        ],
    )
    @test exchange_properties.free_exchange[
        pool=:water, target_pool=:csf,
    ].extracellular == 0.8
    props.bound_exchange[
        pool=:membrane, target_pool=:membrane, cell=:neuron,
        compartment=:axon, layer=2, inner=true,
    ] = 0.5
    @test props.bound_exchange[
        pool=:membrane, target_pool=:membrane, cell=:neuron,
        compartment=:axon, layer=2, inner=true,
    ] == 0.5
    props.dwell_time[
        pool=:membrane, target_pool=:water, cell=:neuron,
        compartment=:axon, layer=2, inner=false,
    ] = 0.6
    props.dwell_time[
        pool=:membrane, target_pool=:water, cell=:neuron,
        compartment=:axon, layer=2, inner=true,
    ] = 0.7
    @test props.dwell_time[
        pool=:membrane, target_pool=:water, cell=:neuron,
        compartment=:axon, layer=2, inner=false,
    ] == 0.6
    @test props.dwell_time[
        pool=:membrane, target_pool=:water, cell=:neuron,
        compartment=:axon, layer=2, inner=true,
    ] == 0.7
    @test_throws ArgumentError (
        props.free_exchange[pool=:membrane, target_pool=:water] = 1.
    )
    @test_throws ArgumentError (
        props.bound_exchange[pool=:water, target_pool=:membrane] = 1.
    )
    @test_throws ArgumentError (
        props.dwell_time[pool=:water, target_pool=:membrane] = 1.
    )
    @test_throws ArgumentError (
        props.R1[target_pool=:water] = 1.
    )
    @test_throws ArgumentError (
        props.permeability[pool=:membrane] = 1.
    )
    @test_throws ArgumentError (
        props.surface_density[pool=:membrane, extracellular=true] = 1.
    )
    @test_throws ArgumentError (
        props.surface_density[pool=:membrane, extracellular=false]
    )
    @test_throws ArgumentError (
        props.bound_exchange[
            pool=:membrane, target_pool=:membrane, extracellular=true,
        ] = 1.
    )
    @test_throws ArgumentError (
        props.dwell_time[
            pool=:membrane, target_pool=:water, extracellular=true,
        ] = 1.
    )
    props.surface_density[pool=:membrane] = 0.8
    @test all(==(0.8), props.surface_density[pool=:membrane])
    @test_throws ArgumentError (
        props.surface_density[pool=:membrane] = (
            intracellular=0.2, extracellular=0.3,
        )
    )
    @test_throws ArgumentError (
        props.R1[
            pool=:water, cell=:neuron, extracellular=true,
        ] = 1.
    )
    props.R1[pool=:water, extracellular=true] = 0.55
    props.R1[pool=:water, cell=:neuron] = 0.9
    @test props.R1[pool=:water, extracellular=true] == 0.55

    full_display = sprint(show, MIME"text/plain"(), props)
    property_display = sprint(show, MIME"text/plain"(), props.R1)
    selected_display = sprint(show, MIME"text/plain"(), props[cell=:astrocyte])
    selected_property_display =
        sprint(show, MIME"text/plain"(), props[cell=:astrocyte].R1)
    surface_display = sprint(show, MIME"text/plain"(), props[inner=true])
    exchange_display =
        sprint(show, MIME"text/plain"(), props[target_pool=:water])
    @test occursin("R1.volume", full_display)
    @test occursin("GlobalProperties.R1", property_display)
    @test occursin("GlobalProperties(cell=:astrocyte)", selected_display)
    @test occursin("GlobalProperties(cell=:astrocyte).R1", selected_property_display)
    @test occursin("R1.volume", selected_property_display)
    @test !occursin("\n    cell=", selected_property_display)
    @test !occursin("diffusivity", surface_display)
    @test !occursin("R1.volume", surface_display)
    @test !occursin("R1", exchange_display)

    @test_throws ArgumentError mr.GlobalProperties(inner=[false, true])
    @test_throws ArgumentError mr.GlobalProperties(cell=[1])
    @test_throws ArgumentError mr.GlobalProperties(cell=[:neuron, :neuron])
    @test_throws ArgumentError mr.GlobalProperties(compartment=[:axon, "axon"])
    @test_throws ArgumentError mr.GlobalProperties(cell=[nothing])
    @test_throws ArgumentError mr.GlobalProperties(cell=[nothing, nothing])
    @test_throws ArgumentError mr.GlobalProperties(
        free=[:same], bound=[:same],
    )
    @test_throws ArgumentError (props.R1[unknown_axis=:x] = 1.)
end

@testset "Global parameter lookup table construction" begin
    properties = mr.GlobalProperties(
        free=[:water, :csf],
        bound=[:membrane],
        cell=[:neuron],
        compartment=[:axon, :soma],
        max_layer=2,
    )
    properties.R1[
        pool=:water, cell=:neuron, compartment=:axon, layer=1,
    ] = 0.3
    properties.R1[
        pool=:water, cell=:neuron, compartment=:axon, layer=1, inner=true,
    ] = 0.6
    properties.dwell_time[
        pool=:membrane, target_pool=:water, cell=:neuron,
        compartment=:axon, layer=1, inner=false,
    ] = 2.0
    properties.dwell_time[
        pool=:membrane, target_pool=:csf, cell=:neuron,
        compartment=:axon, layer=1, inner=false,
    ] = 3.0
    properties.R1[pool=:water, extracellular=true] = 0.55
    properties.free_exchange[
        pool=:water, target_pool=:csf, extracellular=true,
    ] = 0.12

    tables = mr.Properties.build_global_parameter_tables(
        properties,
        [(:neuron, :axon, 1), (:neuron, :soma, 1)],
        [(:neuron, :axon, 1), (:neuron, :soma, 1)],
    )
    @test tables.free.pool_names == SVector(:water, :csf)
    @test tables.bound.pool_names == SVector(:membrane)
    axon_volume_index = tables.free.volume_indices[(:neuron, :axon, 1)]
    soma_volume_index = tables.free.volume_indices[(:neuron, :soma, 1)]
    @test axon_volume_index != soma_volume_index
    @test tables.free.volume[axon_volume_index][1].R1 == 0.3
    @test tables.free.volume[soma_volume_index][1].R1 == 0.
    @test eltype(tables.free.volume) <: AbstractVector{<:NamedTuple}
    @test isconcretetype(eltype(eltype(tables.free.volume)))
    bound_volume_index = tables.bound.volume_indices[(:neuron, :axon, 1)]
    @test tables.bound.volume[bound_volume_index] isa SVector{1}

    axon_surface_indices = tables.free.surface_indices[(:neuron, :axon, 1)]
    @test axon_surface_indices[1] != axon_surface_indices[2]
    bound_surface_indices = tables.bound.surface_indices[(:neuron, :axon, 1)]
    bound_outside_parameters = tables.bound.surface[bound_surface_indices[1]]
    @test bound_outside_parameters[1].dwell_time_from_bound == [2.0, 3.0]
    @test bound_outside_parameters[1].dwell_time_from_bound isa SVector{2, Float64}
    @test tables.free.extracellular[1].R1 == 0.55
    @test tables.free.extracellular[1].free_exchange[2] == 0.12
    @test tables.bound.extracellular[1].R1 == 0.

    filtered = mr.Properties.build_global_parameter_tables(
        properties,
        [(:neuron, :axon, 1)],
        [(:neuron, :axon, 1)],
    )
    @test !haskey(filtered.free.volume_indices, (nothing, :axon, 1))
    @test !haskey(filtered.free.volume_indices, (:neuron, :axon, nothing))
    @test_throws ArgumentError mr.Properties.build_global_parameter_tables(
        properties, [(:unconfigured, :axon, 1)], [],
    )

    ordered_properties = mr.GlobalProperties(
        free=[:water],
        bound=Symbol[],
        cell=[:neuron],
        compartment=[:axon, :soma, :dendrite],
        max_layer=1,
    )
    ordered_properties.R1[
        pool=:water, cell=:neuron, compartment=:soma, layer=1,
    ] = 1.0
    ordered = mr.Properties.build_global_parameter_tables(
        ordered_properties,
        [
            (:neuron, :axon, 1),
            (:neuron, :soma, 1),
            (:neuron, :dendrite, 1),
        ],
        [],
    )
    @test ordered.free.volume_indices[(:neuron, :axon, 1)] == 1
    @test ordered.free.volume_indices[(:neuron, :soma, 1)] == 2
    @test ordered.free.volume_indices[(:neuron, :dendrite, 1)] == 3
    @test ordered.free.volume[1] == ordered.free.volume[3]
end

@testset "Global parameter tables are fixed with geometry" begin
    properties = mr.GlobalProperties(
        free=[:water],
        bound=[:membrane],
        cell=[:neuron],
        compartment=[:axon],
        max_layer=2,
    )
    properties.diffusivity = 3.
    geometry = mr.Spheres(radius=1., cell=:neuron, compartment=:axon)
    fixed = fix(geometry, properties)

    volume_key = (:neuron, :axon, nothing)
    surface_key = (:neuron, :axon, nothing)
    @test fixed.free_parameter_tables isa mr.Properties.GlobalParameterTables
    @test fixed.bound_parameter_tables isa mr.Properties.GlobalParameterTables
    @test fixed.free_parameter_tables.volume_labels == [volume_key]
    @test first(mr.Geometries.Internal.Properties.get_value(
        fixed.volume.free_index, (), nothing,
    )) == fixed.free_parameter_tables.volume_indices[volume_key]
    @test first(mr.Geometries.Internal.Properties.get_value(
        fixed.volume.bound_index, (), nothing,
    )) == fixed.bound_parameter_tables.volume_indices[volume_key]
    @test first(mr.Geometries.Internal.Properties.get_value(
        fixed.surface.free_indices, (), nothing,
    )) == fixed.free_parameter_tables.surface_indices[surface_key]
    @test first(mr.Geometries.Internal.Properties.get_value(
        fixed.surface.bound_indices, (), nothing,
    )) == fixed.bound_parameter_tables.surface_indices[surface_key]

    annulus = fix(mr.Annuli(inner=0.5, outer=1.), properties)
    @test haskey(annulus.free_parameter_tables.volume_indices, (nothing, nothing, 1))
    @test haskey(annulus.free_parameter_tables.volume_indices, (nothing, nothing, 2))
    @test haskey(annulus.free_parameter_tables.surface_indices, (nothing, nothing, 1))
    @test haskey(annulus.free_parameter_tables.surface_indices, (nothing, nothing, 2))
    annulus_volume_indices = annulus.volume.free_index.properties
    @test first(mr.Geometries.Internal.Properties.get_value(
        annulus_volume_indices[1], (), nothing,
    )) == annulus.free_parameter_tables.volume_indices[(nothing, nothing, 1)]
    @test first(mr.Geometries.Internal.Properties.get_value(
        annulus_volume_indices[2], (), nothing,
    )) == annulus.free_parameter_tables.volume_indices[(nothing, nothing, 2)]

    composite = fix([
        mr.Spheres(radius=1., cell=:neuron, compartment=:axon),
        mr.Spheres(radius=2., cell=:neuron, compartment=:axon),
    ], properties)
    @test composite.volume.free_index isa GeometryTupleProperties
    @test composite.surface.free_indices isa GeometryTupleProperties
    @test composite.free_parameter_tables.volume_labels == [volume_key]
    @test composite.free_parameter_tables === fixed.free_parameter_tables ||
          composite.free_parameter_tables.volume_indices ==
          fixed.free_parameter_tables.volume_indices

    simulation = mr.Simulation(
        [], geometry=geometry, properties=properties, timestep=1.,
    )
    @test simulation.geometry.free_parameter_tables.volume_indices ==
          fixed.free_parameter_tables.volume_indices
    @test !occursin("D=", sprint(show, simulation))
end

@testset "Family-wide property lookup" begin
    properties = mr.GlobalProperties(
        free=[:a, :b], bound=Symbol[],
    )
    properties.volume_density[pool=:a, extracellular=true] = 0.3
    properties.volume_density[pool=:b, extracellular=false] = 0.7
    geometry = fix(mr.Spheres(radius=1.), properties)
    @test mr.volume_density(Val(:free), geometry, IsInside(nothing)) == SVector(0.3, 1.)
    @test mr.volume_density(
        Val(:free), geometry, IsInside((1,), ((1,),)),
    ) == SVector(1., 0.7)
end

@testset "Global parameter tables provide property defaults" begin
    properties = mr.GlobalProperties(
        free=[:water],
        bound=[:membrane],
        cell=[:cell],
        compartment=[:compartment],
    )
    properties.R1[pool=:water, cell=:cell, compartment=:compartment] = 0.4
    properties.R1[pool=:water, extracellular=true] = 0.2
    properties.volume_density[
        pool=:water, cell=:cell, compartment=:compartment,
    ] = 0.8
    properties.volume_density[pool=:water, extracellular=true] = 0.3
    properties.R1[
        pool=:membrane, cell=:cell, compartment=:compartment,
        inner=false,
    ] = 0.6
    properties.R1[
        pool=:membrane, cell=:cell, compartment=:compartment,
        inner=true,
    ] = 0.7
    properties.permeability[
        pool=:water, cell=:cell, compartment=:compartment,
    ] = 0.6
    properties.surface_density[
        pool=:membrane, cell=:cell, compartment=:compartment, inner=false,
    ] = 2.
    properties.surface_density[
        pool=:membrane, cell=:cell, compartment=:compartment, inner=true,
    ] = 3.

    fixed = fix(
        mr.Spheres(radius=1., cell=:cell, compartment=:compartment),
        properties,
    )
    internal = mr.Geometries.Internal
    free_pool = mr.FixedFreePool{1}()
    bound_pool = mr.FixedBoundPool{1}()
    @test internal._maximum_volume_density(fixed, free_pool) == 0.8
    @test !internal._all_volume_densities_one(fixed, free_pool)
    inside = internal.isinside_fixed(fixed, SVector(0., 0., 0.))
    outside = internal.isinside_fixed(fixed, SVector(2., 0., 0.))
    @test mr.R1(free_pool, fixed, inside) == 0.4
    @test mr.R1(free_pool, fixed, outside) == 0.2
    property_index = first(internal.all_property_indices(fixed.geometry))
    @test mr.permeability(free_pool, fixed, property_index; inside=false) == 0.6
    @test mr.permeability(free_pool, fixed, property_index; inside=true) == 0.6
    @test mr.surface_density(
        bound_pool, fixed, property_index; inside=false,
    ) == 2.
    @test mr.surface_density(
        bound_pool, fixed, property_index; inside=true,
    ) == 3.
    sampled_positions, sampled_intersections = internal.random_surface_positions(
        fixed, bound_pool, mr.BoundingBox(2.), 200.,
    )
    @test length(sampled_positions) ≈ 4π * 5. * 200. rtol=0.05
    @test count(intersection -> intersection.inside, sampled_intersections) /
          length(sampled_intersections) ≈ 3 / 5 atol=0.03

    geometry_contribution = fix(
        mr.Spheres(
            radius=1., cell=:cell, compartment=:compartment,
            R1_inside=0.1,
        ),
        properties,
    )
    contribution_inside = internal.isinside_fixed(
        geometry_contribution, SVector(0., 0., 0.),
    )
    @test mr.R1(
        mr.FixedFreePool{1}(),
        geometry_contribution,
        contribution_inside,
    ) == 0.5
    explicit_surface = fix(
        mr.Spheres(
            radius=1., cell=:cell, compartment=:compartment,
            permeability=0.9,
        ),
        properties,
    )
    @test mr.permeability(
        mr.FixedFreePool{1}(),
        explicit_surface,
        first(internal.all_property_indices(explicit_surface.geometry));
        inside=true,
    ) == 0.9
    explicit_surface_collision = internal.Intersection(
        0.5, (1,), (), SVector(1., 0., 0.), true, false,
    )
    @test mr.permeability(
        Val(:free), explicit_surface, inside, explicit_surface_collision,
    ) == SVector(0.9)

    outside_surface = internal.Intersection(
        0.5, (1,), (), SVector(1., 0., 0.), false, false,
    )
    inside_surface = internal.Intersection(
        0.5, (1,), (), SVector(1., 0., 0.), true, false,
    )
    @test mr.R1(bound_pool, fixed, outside, outside_surface) == 0.6
    @test mr.R1(bound_pool, fixed, inside, inside_surface) == 0.7
    @test mr.R1(Val(:bound), fixed, outside, outside_surface) == SVector(0.6)
    @test mr.R1(Val(:bound), fixed, inside, inside_surface) == SVector(0.7)
end

@testset "Volume factors" begin
    origin = SVector(0., 0., 0.)
    outside = SVector(3., 0., 0.)
    for (field, lookup) in ((:relative_diffusivity, relative_diffusivity), (:volume_density, volume_density))
        @testset "$field" begin
            @test lookup(fix([]), origin, property_test_pool) == 1.
            @test lookup(fix(mr.Walls()), origin, property_test_pool) == 1.
            for constructor in (mr.Spheres, mr.Cylinders)
                @test lookup(fix(constructor(radius=1.)), origin, property_test_pool) == 1.
                geometry = constructor(; radius=1., field => 0.3)
                fixed = fix(geometry)
                @test lookup(fixed, origin, property_test_pool) == 0.3
                @test lookup(fixed, outside, property_test_pool) == 1.
                @test lookup(fixed, isinside_fixed(fixed, origin), property_test_pool) == 0.3
                @test lookup(fixed, IsInside(()), property_test_pool) == 1.

                for invalid in (-1., Inf, -Inf, NaN, [0.5, Inf])
                    invalid_geometry = constructor(; radius=1., field => invalid)
                    @test_throws ArgumentError fix(invalid_geometry)
                end
                for invalid in (-1., Inf, -Inf, NaN)
                    setproperty!(geometry, field, invalid)
                    @test_throws ArgumentError fix(geometry)
                    setproperty!(geometry, field, 0.3)
                    setindex!(getproperty(geometry, field), invalid, 1)
                    @test_throws ArgumentError fix(geometry)
                    setproperty!(geometry[1], field, 0.3)
                    setproperty!(geometry[1], field, invalid)
                    @test_throws ArgumentError fix(geometry)
                end
                setproperty!(geometry, field, 0.3)
                @test lookup(fix(geometry), origin, property_test_pool) == 0.3
                setproperty!(geometry, field, 0.)
                @test lookup(fix(geometry), origin, property_test_pool) == 0.
                setproperty!(geometry, field, 2.)
                @test lookup(fix(geometry), origin, property_test_pool) == 2.
            end

            @testset "Overlap and shared values" begin
                shared = mr.Spheres(; radius=1., position=[[0., 0., 0.], [0.5, 0., 0.]], field => 0.5)
                individual = mr.Spheres(; radius=1., position=[[0., 0., 0.], [0.5, 0., 0.]], field => [0.5, 0.2])
                @test lookup(fix(shared), origin, property_test_pool) == 0.5
                @test lookup(fix(individual), origin, property_test_pool) ≈ 0.1
                @test lookup(fix(individual), SVector(-0.75, 0., 0.), property_test_pool) == 0.5
                @test lookup(fix([shared, mr.Cylinders(; radius=1., field => 0.4)]), origin, property_test_pool) ≈ 0.2
                @test lookup(fix(shared[2:2]), origin, property_test_pool) == 0.5
                @test lookup(fix(individual[2:2]), origin, property_test_pool) ≈ 0.2
                getproperty(individual[2:2], field)[1] = 0.4
                @test lookup(fix(individual), origin, property_test_pool) ≈ 0.2

                # Fixing also validates values written directly to backing arrays.
                getproperty(individual, field).value[1] = NaN
                @test_throws ArgumentError fix(individual)
            end

            @testset "Annulus volume factors compose" begin
                inner_field = Symbol(field, :_inner)
                outer_field = Symbol(field, :_outer)
                shell = SVector(0.75, 0., 0.)
                for (inner, outer) in ((0.2, 0.5), (2., 0.5), (0., 0.5), (0., 0.))
                    geometry = mr.Annuli(; inner=0.5, outer=1., inner_field => inner, outer_field => outer)
                    fixed = fix(geometry)
                    @test lookup(fixed, origin, property_test_pool) ≈ inner * outer
                    @test lookup(fixed, shell, property_test_pool) == outer
                    @test lookup(fixed, outside, property_test_pool) == 1.
                end

                # Exercise multiplicative composition and scalar/vector broadcasting.
                for (inner, outer, expected) in (([0.2, 0.4], 0.5, [0.1, 0.2]), (0.2, [0.5, 0.8], [0.1, 0.16]))
                    geometry = mr.Annuli(; inner=0.5, outer=1., position=[[0., 0.], [4., 0.]], inner_field => inner, outer_field => outer)
                    fixed = fix(geometry)
                    @test lookup(fixed, origin, property_test_pool) ≈ expected[1]
                    @test lookup(fixed, SVector(4., 0., 0.), property_test_pool) ≈ expected[2]
                end
            end
        end
    end

    @testset "Serialization and legacy defaults" begin
        geometry = mr.Spheres(radius=[1., 2.], relative_diffusivity=[0., 0.5], volume_density=2.)
        io = IOBuffer()
        mr.write_geometry(io, geometry)
        seekstart(io)
        restored = mr.read_geometry_json(io)
        @test restored.relative_diffusivity.value == [0., 0.5]
        @test restored.volume_density.value == 2.
        legacy = mr.read_geometry_json("{\"type\":\"Spheres\",\"radius\":1}")
        @test legacy.relative_diffusivity.value == 1.
        @test legacy.volume_density.value == 1.
    end

    @testset "Annulus property names avoid duplicate scope words" begin
        annulus = mr.Annuli(
            inner=0.5,
            outer=1.,
            R1_inner_volume=0.1,
            R1_inner_surface=0.2,
            surface_density_inner=3.,
            surface_density_outer=4.,
        )
        keys = propertynames(annulus)
        @test :surface_density_inner in keys
        @test :surface_density_outer in keys
        @test !(:surface_density_inner_surface in keys)
        @test :R1_inner_volume in keys
        @test :R1_inner_surface in keys
        @test annulus.surface_density_inner.value == 3.
        @test annulus.surface_density_outer.value == 4.
        @test annulus.R1_inner_volume.value == 0.1
        @test annulus.R1_inner_surface.value == 0.2
    end

    @testset "Pool-specific geometry field values" begin
        water = :water
        metabolite = :metabolite
        membrane = :membrane
        protein = :protein

        geometry = mr.Spheres(radius=1., R1_inside=1., free_exchange=0.2)
        geometry.R1_inside[water] = 3.
        @test geometry.R1_inside[water] == 3.
        @test geometry.R1_inside[metabolite] == 1.
        @test geometry.free_exchange[(water, metabolite)] == 0.2
        @test_throws ArgumentError geometry.free_exchange[water] = 1.
        @test_throws ArgumentError geometry.R1_inside[(water, metabolite)] = 1.
        @test_throws ArgumentError geometry.radius[water] = 10.

        geometry.relative_diffusivity[water] = 0.4
        geometry.surface_relaxivity[water] = 0.2
        @test geometry.relative_diffusivity[water] == 0.4
        @test geometry.surface_relaxivity[water] == 0.2
        @test_throws ArgumentError geometry.surface_relaxivity[(water, metabolite)] = 0.3

        geometry.free_exchange[(water, metabolite)] = 2.
        geometry.free_exchange[(metabolite, water)] = 4.
        @test geometry.free_exchange[(water, metabolite)] == 4.
        @test geometry.free_exchange[(metabolite, water)] == 4.

        geometry.dwell_time[(water, membrane)] = 1.
        geometry.dwell_time[(membrane, water)] = 2.
        @test geometry.dwell_time[(water, membrane)] == 2.
        @test geometry.dwell_time[(membrane, water)] == 2.

        geometry.bound_exchange[(membrane, protein)] = 5.
        geometry.bound_exchange[(protein, membrane)] = 6.
        @test geometry.bound_exchange[(membrane, protein)] == 6.

        multiple = mr.Spheres(radius=[1., 2.], R1_inside=1.)
        multiple.R1_inside[water] = [2., 3.]
        @test multiple.R1_inside[water] == [2., 3.]
        getproperty(multiple[2:2], :R1_inside)[water] = 4.
        @test multiple.R1_inside[water] == [2., 4.]
        @test multiple.R1_inside[metabolite] == 1.
        materialized = mr.Geometries.User.Obstructions.ObstructionGroups.materialize(multiple[2:2])
        @test materialized.R1_inside[water] == [4.]

        # A pool-specific value for one member takes precedence there and
        # falls back to the group's scalar value for other members.
        scalar_base = mr.Spheres(radius=[1., 2.], R1_inside=1.)
        getproperty(scalar_base[2:2], :R1_inside)[water] = 4.
        scalar_base_field = scalar_base.R1_inside
        @test scalar_base_field.value == 1.
        @test value_for_pool(scalar_base_field, water; obstruction_index=1) == 1.
        @test value_for_pool(scalar_base_field, water; obstruction_index=2) == 4.

        # A scalar pool override applies across a per-member base vector.
        member_base = mr.Spheres(radius=[1., 2.], R1_inside=[1., 2.])
        member_base.R1_inside[water] = 3.
        member_base_field = member_base.R1_inside
        @test value_for_pool(member_base_field, water; obstruction_index=1) == 3.
        @test value_for_pool(member_base_field, water; obstruction_index=2) == 3.
        @test value_for_pool(member_base_field, metabolite; obstruction_index=1) == 1.
        @test value_for_pool(member_base_field, metabolite; obstruction_index=2) == 2.

        # A member-specific pool override falls back to each member's own base.
        member_pool_override = mr.Spheres(radius=[1., 2.], R1_inside=[1., 2.])
        getproperty(member_pool_override[2:2], :R1_inside)[water] = 5.
        member_pool_field = member_pool_override.R1_inside
        @test value_for_pool(member_pool_field, water; obstruction_index=1) == 1.
        @test value_for_pool(member_pool_field, water; obstruction_index=2) == 5.

        # A later member-specific override changes only that member of an
        # existing group-wide pool override.
        member_pool_override.R1_inside[water] = 6.
        getproperty(member_pool_override[2:2], :R1_inside)[water] = 7.
        member_pool_field = member_pool_override.R1_inside
        @test value_for_pool(member_pool_field, water; obstruction_index=1) == 6.
        @test value_for_pool(member_pool_field, water; obstruction_index=2) == 7.

        # Materializing a subset retains both the override and its base fallback.
        materialized_member = mr.Geometries.User.Obstructions.ObstructionGroups.materialize(
            member_pool_override[1:1],
        )
        materialized_field = materialized_member.R1_inside
        @test value_for_pool(materialized_field, water; obstruction_index=1) == 6.
        @test materialized_field.value == [1.]
    end

    @testset "Inside sampling weights overlapping volume densities" begin
        geometry = fix(mr.Spheres(
            radius=1.,
            position=[[0., 0., 0.], [1., 0., 0.]],
            volume_density=[3., 3.],
        ))
        sample_density = 80.
        @test_throws ArgumentError inside_sampling(geometry, sample_density)
        positions, inside_indices = inside_sampling(
            geometry,
            mr.FixedFreePool{1}(),
            sample_density;
            rng=Random.MersenneTwister(817),
        )

        sphere_volume = 4π / 3
        overlap_volume = 5π / 12 # Two unit spheres with centres one unit apart.
        expected_overlap = sample_density * 9 * overlap_volume
        expected_exclusive = sample_density * 3 * (2sphere_volume - 2overlap_volume)
        n_overlap = count(indices -> length(indices) == 2, inside_indices)
        n_exclusive = count(indices -> length(indices) == 1, inside_indices)

        @test n_overlap ≈ expected_overlap rtol=0.08
        @test n_exclusive ≈ expected_exclusive rtol=0.08
        @test length(positions) == n_overlap + n_exclusive
    end

    @testset "Pool-tree selection descends through geometry nodes" begin
        pool_a = mr.FixedBoundPool{1}()
        pool_b = mr.FixedBoundPool{2}()
        tree = GeometryTupleProperties((
            GeometryVectorProperties([
                GeometryPoolProperties((11., 22.); family=:bound),
            ]),
        ))

        selected_a = select_pool_tree(tree, pool_a)
        selected_b = select_pool_tree(tree, pool_b)
        @test selected_a.properties[1].properties[1].value == 11.
        @test selected_b.properties[1].properties[1].value == 22.
        both_tree = GeometryPoolProperties((1., 2., 3.); family=:both, free_count=1)
        @test first(mr.Geometries.Internal.Properties.get_value(
            both_tree, (), mr.FixedFreePool{1}(),
        )) == 1.
    end

    @testset "Volume sampling weights overlapping volume densities" begin
        box = mr.BoundingBox(2.)
        uniform_geometry = fix(mr.Spheres(radius=1.))
        Random.seed!(919)
        free_pool = mr.FixedFreePool{1}()
        uniform_samples = volume_sampling(uniform_geometry, free_pool, box, 20.)
        Random.seed!(919)
        original_samples = volume_sampling(
            uniform_geometry.geometry, InternalBoundingBox(box), 20.,
        )
        @test uniform_samples == original_samples

        geometry = fix(mr.Spheres(
            radius=1.,
            position=[[0., 0., 0.], [1., 0., 0.]],
            volume_density=[3., 3.],
        ))
        sample_density = 20.
        Random.seed!(817)
        positions, inside_indices = volume_sampling(
            geometry, mr.FixedFreePool{1}(), box, sample_density,
        )

        sphere_volume = 4π / 3
        overlap_volume = 5π / 12
        expected_overlap = sample_density * 9 * overlap_volume
        expected_exclusive = sample_density * 3 * (2sphere_volume - 2overlap_volume)
        expected_extracellular = sample_density * (64 - 2sphere_volume + overlap_volume)
        n_extracellular = count(isempty, inside_indices)
        n_overlap = count(indices -> length(indices) == 2, inside_indices)
        n_exclusive = count(indices -> length(indices) == 1, inside_indices)

        @test n_overlap ≈ expected_overlap rtol=0.12
        @test n_exclusive ≈ expected_exclusive rtol=0.12
        @test n_extracellular ≈ expected_extracellular rtol=0.12
        @test length(positions) == n_extracellular + n_overlap + n_exclusive
    end

    @testset "Liminal volume sampling weights cell volume density" begin
        extracellular_fraction = 0.25
        global_density = 0.2
        box = mr.BoundingBox(5.)
        cell_radius = 1.
        Random.seed!(12345)
        geometry = fix(mr.LiminalGeometry(
            geometries=[(1., mr.Spheres(radius=cell_radius, volume_density=3.))],
            extracellular_fraction=extracellular_fraction,
        ))

        @test geometry.geometry.weighted_cell_volume[] ≈ 4π * cell_radius^3 / 3 rtol=0.01

        Random.seed!(12345)
        positions, inside_indices = volume_sampling(
            geometry, mr.FixedFreePool{1}(), box, global_density,
        )
        box_volume = 1000.
        expected_extracellular = global_density * extracellular_fraction * box_volume
        expected_intracellular = global_density * (1 - extracellular_fraction) * 3 * box_volume
        @test count(isempty, inside_indices) ≈ expected_extracellular rtol=0.25
        @test count(!isempty, inside_indices) ≈ expected_intracellular rtol=0.12
        @test all(isempty(index) || first(index)[1][1] == 1 for index in inside_indices)
        @test length(positions) == length(inside_indices)
    end

    @testset "Snapshot sampling errors when no spins can be generated" begin
        geometry = mr.Spheres(radius=1., volume_density=0.)
        simulation = mr.Simulation([], geometry=geometry, diffusivity=1.)
        @test_throws ArgumentError mr.Snapshot(1, simulation, mr.BoundingBox(0.1))
    end

    @testset "Additional property factor respects consumed leaves" begin
        shared = GeometryLeafProperties(2.)
        @test additional_product_factor(shared, (1,), (), identity, property_test_pool) == 2.
        @test additional_product_factor(shared, (1,), [(1,)], identity, property_test_pool) == 0.5
        @test additional_product_factor(shared, (1,), [(2,)], identity, property_test_pool) == 1.
        @test additional_product_factor(shared, (1,), [(1,), (2,)], identity, property_test_pool) == 1.

        independent = GeometryVectorProperties([2., 3.])
        @test additional_product_factor(independent, (1,), [(2,)], identity, property_test_pool) == 2.
        @test additional_product_factor(independent, (1,), [(1,)], identity, property_test_pool) == 0.5
        @test additional_product_factor(independent, (1,), [(1,), (2,)], identity, property_test_pool) == 0.5

        positions = [SVector(0., 0., 0.), SVector(3., 0., 0.)]
        geometry = fix(mr.Spheres(
            radius=1.,
            position=positions,
            relative_diffusivity=[2., 3.],
            volume_density=[4., 5.],
        ))
        hit_volume = only(isinside_fixed(geometry, positions[1]).inside_of)
        other_volume = only(isinside_fixed(geometry, positions[2]).inside_of)
        @test additional_product_factor(
            geometry.volume.diffusivity, hit_volume, [other_volume],
            index -> mr.Geometries.Internal.to_property_index(geometry.geometry, index),
            property_test_pool,
        ) == 2.
        @test additional_product_factor(
            geometry.volume.volume_density, hit_volume, [other_volume],
            index -> mr.Geometries.Internal.to_property_index(geometry.geometry, index),
            property_test_pool,
        ) == 4.

        shared_geometry = fix(mr.Spheres(
            radius=1., position=positions,
            relative_diffusivity=2., volume_density=4.,
        ))
        shared_hit = only(isinside_fixed(shared_geometry, positions[1]).inside_of)
        shared_other = only(isinside_fixed(shared_geometry, positions[2]).inside_of)
        @test additional_product_factor(
            shared_geometry.volume.diffusivity, shared_hit, [shared_other],
            index -> mr.Geometries.Internal.to_property_index(shared_geometry.geometry, index),
            property_test_pool,
        ) == 1.
        @test additional_product_factor(
            shared_geometry.volume.volume_density, shared_hit, [shared_other],
            index -> mr.Geometries.Internal.to_property_index(shared_geometry.geometry, index),
            property_test_pool,
        ) == 1.
    end

    @testset "Maximum diffusivity timestep scaling" begin
        properties = mr.GlobalProperties()
        properties.diffusivity = 2.
        slow = fix(mr.Spheres(radius=1., relative_diffusivity=0.25), properties)
        @test maximum_diffusivity(slow) == 2.

        fast = fix(mr.Spheres(radius=[1., 2.], relative_diffusivity=[0.5, 3.]), properties)
        @test maximum_diffusivity(fast) == 6.

        simulation = mr.Simulation(
            [],
            geometry=mr.Spheres(radius=1., relative_diffusivity=4.),
            diffusivity=2.,
            timestep=(
                size_scale=3., tortuosity=1., gradient=8., permeability=1.,
                surface_relaxation=Inf, transfer=Inf, dwell_time=Inf,
            ),
        )
        @test simulation.timestep.max_timestep ≈ 9 / 8
        @test simulation.timestep.scaled_gradient_precision == 1.
    end
end

end
