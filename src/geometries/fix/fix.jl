module Fix

include("fix_base_geometry.jl")
include("fix_transformations.jl")
include("fix_properties.jl")
include("fix_susceptibility.jl")

import ..User: LiminalGeometry
import ..User.Obstructions: ObstructionGroup, IndexedObstruction, Walls, Cylinders, Spheres, FiniteCylinders, Annuli, BendyCylinder, Mesh, isglobal
import ..User.Obstructions.ObstructionGroups: geometry_id
import ..User.Obstructions.ObstructionGroups: materialize
import ..Internal.PhysicalGeometries: PhysicalGeometry, simplify
import ..Internal: SizeScaleOverride
import ..Internal.PhysicalGeometries.Transparents: IgnoreOverlapping
import ..Internal.PhysicalGeometries.Groups: GeometryTuple, GeometryVector
import ..Internal.PhysicalGeometries: FixedLiminalGeometry
import ..Internal.Properties: GeometryLeafProperties, GeometryTupleProperties, GeometryVectorProperties
import ..Internal: FixedGeometry
import ..Internal.Susceptibility: LiminalSusceptibility
import ..Internal: contains_repeat
import ....MolecularPoolsConfig: MolecularPools, FixedMolecularPools, fix_pools
import ....MolecularPoolsConfig: FreePool, BoundPool
import ....Properties: GlobalProperties, GlobalParameterTables, build_global_parameter_tables
import .FixBaseGeometry: fix_base_geometry, annuli_size_scale
import .FixTransformations: fix_transformations
import .FixProperties: fix_properties, _zero_volume, _zero_surface, pool_vector_properties, _pool_family
import ..Internal.Properties: geometry_id_properties
import .FixSusceptibility: fix_susceptibility

_fixed_pools(pools::FixedMolecularPools; kwargs...) = pools
_parameter_table(global_parameter_tables, family) =
    isnothing(global_parameter_tables) ? nothing : getproperty(global_parameter_tables, family)

function _fixed_pools(
    pools::MolecularPools;
    diffusivity=3.,
    R1=0.,
    R2=0.,
    off_resonance=0.,
    dwell_time=0.,
    surface_relaxivity=0.,
    permeability=0.,
    surface_density=nothing,
    kwargs...,
)
    fix_pools(
        pools;
        diffusivity, R1, R2, off_resonance,
        dwell_time=isnothing(dwell_time) ? 0. : dwell_time,
        surface_relaxivity=isnothing(surface_relaxivity) ? 0. : surface_relaxivity,
        permeability=isnothing(permeability) ? 0. : permeability,
        surface_density=isnothing(surface_density) ? 0. : surface_density,
    )
end

function fix(
    geometry::FixedGeometry,
    molecular_pools::Union{MolecularPools, FixedMolecularPools}=MolecularPools();
    diffusivity=3.,
    R1=0.,
    R2=0.,
    off_resonance=0.,
    permeability=nothing,
    dwell_time=nothing,
    surface_relaxivity=nothing,
    surface_density=nothing,
    debug=false,
    global_parameter_tables=nothing,
)
    debug isa Bool || throw(ArgumentError("debug must be a Bool"))
    debug && throw(ArgumentError(
        "cannot enable debug for an already fixed geometry; pass the original geometry to fix instead",
    ))
    isnothing(global_parameter_tables) || throw(ArgumentError(
        "cannot add global parameter tables to an already fixed geometry; pass the original geometry",
    ))
    ((isnothing(permeability) || permeability == 0.) &&
     (isnothing(dwell_time) || dwell_time == 0.) &&
     (isnothing(surface_relaxivity) || surface_relaxivity == 0.) &&
     (isnothing(surface_density) || surface_density == 0.)) ||
        throw(ArgumentError("cannot apply fix keywords to an already fixed geometry"))
    geometry
end

function _merge_vector_properties(fixed, field_name::Symbol, category::Symbol)
    first_properties = getproperty(first(fixed), field_name)
    fields = propertynames(first_properties)
    NamedTuple{fields}(
        Tuple(
            pool_vector_properties([
                getproperty(getproperty(geometry, field_name), field)
                for geometry in fixed
            ], first(fixed).molecular_pools,
                _pool_family(field, category))
            for field in fields
        ),
    )
end

function fix(
    collection::LiminalGeometry,
    molecular_pools::Union{MolecularPools, FixedMolecularPools}=MolecularPools();
    debug=false,
    global_parameter_tables=nothing,
    kwargs...,
)
    fixed_pools = _fixed_pools(molecular_pools; kwargs...)
    debug isa Bool || throw(ArgumentError("debug must be a Bool"))
    debug && any(geometry isa FixedGeometry for (_, geometry) in collection.geometries) &&
        throw(ArgumentError(
            "cannot enable debug for an already fixed geometry in LiminalGeometry; pass the original geometry to fix instead",
        ))
    fixed = [
        geometry isa FixedGeometry ? geometry :
            fix(geometry, fixed_pools; debug, global_parameter_tables, kwargs...)
        for (_, geometry) in collection.geometries
    ]
    for geometry in fixed
        contains_repeat(typeof(geometry.geometry)) &&
            throw(ArgumentError("repeating geometries are not supported in LiminalGeometry"))
    end
    isfinite(collection.tortuosity_strength) && collection.tortuosity_strength >= 0 ||
        throw(ArgumentError("tortuosity_strength must be finite and nonnegative"))

    fractions = [fraction for (fraction, _) in collection.geometries]
    fractions ./= sum(fractions)
    physical_geometry = FixedLiminalGeometry(
        [geometry.geometry for geometry in fixed],
        fractions,
        collection.extracellular_fraction;
        tortuosity_strength=collection.tortuosity_strength,
    )
    physical_geometry = simplify(physical_geometry)
    volume = _merge_vector_properties(fixed, :volume, :inside)
    surface = _merge_vector_properties(fixed, :surface, :surface)
    susceptibility = LiminalSusceptibility(Tuple(geometry.susceptibility for geometry in fixed))
    FixedGeometry(
        physical_geometry,
        volume,
        surface,
        susceptibility,
        fixed_pools,
        _parameter_table(global_parameter_tables, :free),
        _parameter_table(global_parameter_tables, :bound),
    )
end

function fix(group::BendyCylinder, molecular_pools::Union{MolecularPools, FixedMolecularPools}=MolecularPools(); kwargs...)
    fix(Mesh(group), molecular_pools; kwargs...)
end

fix(
    obstruction::IndexedObstruction,
    molecular_pools::Union{MolecularPools, FixedMolecularPools}=MolecularPools();
    kwargs...,
) = fix(ObstructionGroup(obstruction.data, obstruction.index:obstruction.index), molecular_pools; kwargs...)

function fix(
    group::ObstructionGroup,
    molecular_pools::Union{MolecularPools, FixedMolecularPools}=MolecularPools();
    diffusivity=3.,
    R1=0.,
    R2=0.,
    off_resonance=0.,
    permeability=nothing,
    dwell_time=nothing,
    surface_relaxivity=nothing,
    surface_density=nothing,
    debug=false,
    global_parameter_tables=nothing,
)
    molecular_pools = _fixed_pools(
        molecular_pools;
        diffusivity, R1, R2, off_resonance, permeability, dwell_time,
        surface_relaxivity, surface_density,
    )
    debug isa Bool || throw(ArgumentError("debug must be a Bool"))
    source_geometry_ids = [geometry_id(group[index]) for index in 1:length(group)]
    if group.indices != collect(1:group.data.n_obstructions)
        group = materialize(group)
    end
    if isempty(group)
        return fix(
            ObstructionGroup[], molecular_pools; diffusivity, R1, R2,
            off_resonance, permeability, dwell_time, surface_relaxivity, surface_density, debug,
            global_parameter_tables,
        )
    end
    base_geometry = fix_base_geometry(group)
    physical_geometry = fix_transformations(group, base_geometry; debug)
    if group isa FiniteCylinders || (group isa Spheres && group.overlapping.value)
        physical_geometry = IgnoreOverlapping(physical_geometry)
    end
    size_scale = group.size_scale.value
    if isnothing(size_scale) && group isa Annuli
        size_scale = annuli_size_scale(group)
    end
    if !isnothing(size_scale)
        physical_geometry = SizeScaleOverride(physical_geometry, size_scale)
    end
    physical_geometry = simplify(physical_geometry)
    properties = fix_properties(
        group,
        molecular_pools;
        geometry_ids=source_geometry_ids,
        global_parameter_tables,
    )
    susceptibility = fix_susceptibility(group)
    FixedGeometry(
        physical_geometry,
        properties.volume,
        properties.surface,
        susceptibility,
        molecular_pools,
        _parameter_table(global_parameter_tables, :free),
        _parameter_table(global_parameter_tables, :bound),
    )
end

function _merge_properties(fixed, field_name::Symbol)
    first_properties = getproperty(first(fixed), field_name)
    fields = propertynames(first_properties)
    NamedTuple{fields}(
        Tuple(
            GeometryTupleProperties(Tuple(getproperty(getproperty(geometry, field_name), field) for geometry in fixed))
            for field in fields
        ),
    )
end

function fix(
    geometries::AbstractVector,
    molecular_pools::Union{MolecularPools, FixedMolecularPools}=MolecularPools();
    diffusivity=3.,
    R1=0.,
    R2=0.,
    off_resonance=0.,
    permeability=nothing,
    dwell_time=nothing,
    surface_relaxivity=nothing,
    surface_density=nothing,
    debug=false,
    global_parameter_tables=nothing,
)
    molecular_pools = _fixed_pools(
        molecular_pools;
        diffusivity, R1, R2, off_resonance, permeability, dwell_time,
        surface_relaxivity, surface_density,
    )
    debug isa Bool || throw(ArgumentError("debug must be a Bool"))
    if isempty(geometries)
        volume = _zero_volume(molecular_pools)
        surface = _zero_surface(molecular_pools)
        surface = merge(surface, (geometry_id=geometry_id_properties(Tuple{UInt, Int}[]),))
        if !isnothing(global_parameter_tables)
            empty_int_tree = GeometryVectorProperties{Int,GeometryLeafProperties{Int}}(
                GeometryLeafProperties{Int}[],
            )
            empty_pair_tree = GeometryVectorProperties{
                Tuple{Int,Int},GeometryLeafProperties{Tuple{Int,Int}},
            }(GeometryLeafProperties{Tuple{Int,Int}}[])
            volume = merge(volume, (free_index=empty_int_tree, bound_index=empty_int_tree))
            surface = merge(surface, (
                free_indices=empty_pair_tree, bound_indices=empty_pair_tree,
            ))
        end
        return FixedGeometry(
            GeometryTuple{3}(()),
            volume,
            surface,
            (),
            molecular_pools,
            _parameter_table(global_parameter_tables, :free),
            _parameter_table(global_parameter_tables, :bound),
        )
    end

    fixed = [
        fix(
            geometry,
            molecular_pools;
            permeability,
            dwell_time,
            surface_relaxivity,
            surface_density,
            debug,
            global_parameter_tables,
        )
        for geometry in geometries
    ]
    children = [geometry.geometry for geometry in fixed]
    physical_geometry = if all(geometry -> typeof(geometry) === typeof(first(children)), children)
        GeometryVector(children)
    else
        GeometryTuple(Tuple(children))
    end
    physical_geometry = simplify(physical_geometry)
    volume = _merge_properties(fixed, :volume)
    surface = _merge_properties(fixed, :surface)
    susceptibility = fix_susceptibility(geometries)
    FixedGeometry(
        physical_geometry,
        volume,
        surface,
        susceptibility,
        molecular_pools,
        _parameter_table(global_parameter_tables, :free),
        _parameter_table(global_parameter_tables, :bound),
    )
end

fix(
    geometry::Tuple,
    molecular_pools::Union{MolecularPools, FixedMolecularPools}=MolecularPools();
    kwargs...,
) = fix(collect(geometry), molecular_pools; kwargs...)

function _append_global_labels!(volume_labels, surface_labels, geometry)
    if geometry isa LiminalGeometry
        for (_, child) in geometry.geometries
            _append_global_labels!(volume_labels, surface_labels, child)
        end
    elseif geometry isa AbstractVector || geometry isa Tuple
        for child in geometry
            _append_global_labels!(volume_labels, surface_labels, child)
        end
    elseif hasproperty(geometry, :compartment) && hasproperty(geometry, :cell)
        cell = getproperty(geometry, :cell).value
        compartment_field = getproperty(geometry, :compartment)
        compartments = compartment_field.value
        compartments = isglobal(compartment_field) ? (compartments,) : compartments
        if geometry isa Annuli
            append!(volume_labels, ((cell, compartment, 1) for compartment in compartments))
            append!(volume_labels, ((cell, compartment, 2) for compartment in compartments))
            append!(surface_labels, ((cell, compartment, 1) for compartment in compartments))
            append!(surface_labels, ((cell, compartment, 2) for compartment in compartments))
        else
            labels = ((cell, compartment, nothing) for compartment in compartments)
            append!(volume_labels, labels)
            append!(surface_labels, ((cell, compartment, nothing) for compartment in compartments))
        end
    end
    nothing
end

function fix(geometry, properties::GlobalProperties; debug=false, kwargs...)
    if geometry isa FixedGeometry
        isnothing(geometry.free_parameter_tables) && throw(ArgumentError(
            "cannot attach GlobalProperties tables to an already fixed geometry; pass the original geometry",
        ))
        return geometry
    end
    global_value(name, pool; inside=nothing) = begin
        selectors = (; pool, cell=nothing, compartment=nothing, layer=nothing)
        isnothing(inside) || (selectors = merge(selectors, (; inside)))
        getindex(getproperty(properties, name); selectors..., extracellular=false)
    end
    free_pools = [
        FreePool(
            name;
            diffusivity=global_value(:diffusivity, name),
            volume_density=global_value(:volume_density, name),
            R1=global_value(:R1, name),
            R2=global_value(:R2, name),
            off_resonance=global_value(:off_resonance, name),
            permeability=global_value(:permeability, name; inside=false),
            surface_relaxivity=global_value(:surface_relaxivity, name; inside=false),
        )
        for name in properties.axes.free
    ]
    bound_pools = [
        BoundPool(
            name;
            R1=global_value(:R1, name),
            R2=global_value(:R2, name),
            off_resonance=global_value(:off_resonance, name),
            surface_density=global_value(:surface_density, name; inside=false),
        )
        for name in properties.axes.bound
    ]
    pools = MolecularPools(; free=free_pools, bound=bound_pools)
    volume_labels = Tuple{Union{Nothing,Symbol},Union{Nothing,Symbol},Union{Nothing,Int}}[]
    surface_labels = Tuple{Union{Nothing,Symbol},Union{Nothing,Symbol},Union{Nothing,Int}}[]
    _append_global_labels!(volume_labels, surface_labels, geometry)
    tables = build_global_parameter_tables(properties, volume_labels, surface_labels)
    fixed = fix(
        geometry, pools; debug, global_parameter_tables=tables, kwargs...,
    )
    FixedGeometry(
        fixed.geometry,
        fixed.volume,
        fixed.surface,
        fixed.susceptibility,
        fixed.molecular_pools,
        tables.free,
        tables.bound,
    )
end

end
