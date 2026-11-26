module Fix

include("fix_base_geometry.jl")
include("fix_transformations.jl")
include("fix_properties.jl")
include("fix_susceptibility.jl")

import ..User: LiminalGeometry
import ..User.Obstructions: ObstructionGroup, IndexedObstruction, Walls, Cylinders, Spheres, FiniteCylinders, Annuli, BendyCylinder, Mesh
import ..User.Obstructions.ObstructionGroups: geometry_id
import ..User.Obstructions.ObstructionGroups: materialize
import ..Internal.PhysicalGeometries: PhysicalGeometry, simplify
import ..Internal: SizeScaleOverride
import ..Internal.PhysicalGeometries.Transparents: IgnoreOverlapping
import ..Internal.PhysicalGeometries.Groups: GeometryTuple, GeometryVector
import ..Internal.PhysicalGeometries: FixedLiminalGeometry
import ..Internal.Properties: GeometryTupleProperties, GeometryVectorProperties
import ..Internal: FixedGeometry
import ..Internal.Susceptibility: LiminalSusceptibility
import ..Internal: contains_repeat
import ....MolecularPoolsConfig: MolecularPools, FixedMolecularPools, fix_pools
import .FixBaseGeometry: fix_base_geometry, annuli_size_scale
import .FixTransformations: fix_transformations
import .FixProperties: fix_properties, _zero_volume, _zero_surface, pool_vector_properties, _pool_family
import ..Internal.Properties: geometry_id_properties
import .FixSusceptibility: fix_susceptibility

_fixed_pools(pools::FixedMolecularPools; kwargs...) = pools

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
        diffusivity, R1, R2, off_resonance, dwell_time,
        surface_relaxivity, permeability,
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
    permeability=0.,
    dwell_time=0.,
    surface_relaxivity=0.,
    surface_density=nothing,
    debug=false,
)
    debug isa Bool || throw(ArgumentError("debug must be a Bool"))
    debug && throw(ArgumentError(
        "cannot enable debug for an already fixed geometry; pass the original geometry to fix instead",
    ))
    (permeability == 0. && dwell_time == 0. && surface_relaxivity == 0. &&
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
    kwargs...,
)
    fixed_pools = _fixed_pools(molecular_pools; kwargs...)
    debug isa Bool || throw(ArgumentError("debug must be a Bool"))
    debug && any(geometry isa FixedGeometry for (_, geometry) in collection.geometries) &&
        throw(ArgumentError(
            "cannot enable debug for an already fixed geometry in LiminalGeometry; pass the original geometry to fix instead",
        ))
    fixed = [
        geometry isa FixedGeometry ? geometry : fix(geometry, fixed_pools; debug, kwargs...)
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
    FixedGeometry{typeof(physical_geometry), typeof(volume), typeof(surface), typeof(susceptibility), typeof(fixed_pools)}(
        physical_geometry,
        volume,
        surface,
        susceptibility,
        fixed_pools,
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
    permeability=0.,
    dwell_time=0.,
    surface_relaxivity=0.,
    surface_density=nothing,
    debug=false,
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
        permeability,
        dwell_time,
        surface_relaxivity,
        surface_density,
    )
    susceptibility = fix_susceptibility(group)
    FixedGeometry{typeof(physical_geometry), typeof(properties.volume), typeof(properties.surface), typeof(susceptibility), typeof(molecular_pools)}(
        physical_geometry,
        properties.volume,
        properties.surface,
        susceptibility,
        molecular_pools,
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
    permeability=0.,
    dwell_time=0.,
    surface_relaxivity=0.,
    surface_density=nothing,
    debug=false,
)
    molecular_pools = _fixed_pools(
        molecular_pools;
        diffusivity, R1, R2, off_resonance, permeability, dwell_time,
        surface_relaxivity, surface_density,
    )
    debug isa Bool || throw(ArgumentError("debug must be a Bool"))
    if isempty(geometries)
        volume = _zero_volume(molecular_pools)
        surface = _zero_surface(molecular_pools; permeability, dwell_time, surface_relaxivity, surface_density)
        surface = merge(surface, (geometry_id=geometry_id_properties(Tuple{UInt, Int}[]),))
        return FixedGeometry{typeof(GeometryTuple{3}(())), typeof(volume), typeof(surface), Tuple{}, typeof(molecular_pools)}(
            GeometryTuple{3}(()),
            volume,
            surface,
            (),
            molecular_pools,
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
    FixedGeometry{typeof(physical_geometry), typeof(volume), typeof(surface), typeof(susceptibility), typeof(molecular_pools)}(
        physical_geometry,
        volume,
        surface,
        susceptibility,
        molecular_pools,
    )
end

fix(
    geometry::Tuple,
    molecular_pools::Union{MolecularPools, FixedMolecularPools}=MolecularPools();
    kwargs...,
) = fix(collect(geometry), molecular_pools; kwargs...)

end
