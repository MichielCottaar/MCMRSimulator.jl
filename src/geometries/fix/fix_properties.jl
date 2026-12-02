module FixProperties

import ...User.Obstructions: Walls, Cylinders, Spheres, FiniteCylinders, Annuli, Mesh, isglobal
import ...User.Obstructions.ObstructionGroups: geometry_id
import ...User.SplitMesh: components
import ...Internal.Properties: GeometryProperties, GeometryLeafProperties, GeometryVectorProperties, GeometryTupleProperties, GeometryPoolProperties, geometry_id_properties, select_pool_tree
import ....MolecularPoolsConfig: FixedMolecularPools, FixedFreePool, FixedBoundPool
import ....Properties: GlobalParameterTables
import ...User.Obstructions.Fields: value_for_pool
import StaticArrays: SVector

const _volume_factor_fields = (:relative_diffusivity, :volume_density)
const _volume_fields = (:R1, :R2, :off_resonance, _volume_factor_fields..., :free_exchange)
_volume_default(field::Symbol) = field in _volume_factor_fields ? 1. : 0.
const _surface_fields = (
    :R1, :R2, :off_resonance, :permeability, :surface_relaxivity,
    :dwell_time_from_free, :dwell_time_from_bound,
    :surface_density, :bound_exchange, :compartment,
)
const _surface_fields_with_geometry_id = (_surface_fields..., :geometry_id)

_source_geometry_ids(group) = [geometry_id(group[index]) for index in 1:length(group)]

function _global_index_tree(group, table, category::Symbol, layer; surface=false, indices=nothing)
    cell = group.cell.value
    compartment_field = group.compartment
    compartments = compartment_field.value
    lookup = surface ? table.surface_indices : table.volume_indices
    if isglobal(compartment_field)
        key = (cell, compartments, layer)
        return GeometryLeafProperties(lookup[key])
    end
    selected_indices = isnothing(indices) ? eachindex(compartments) : indices
    values = map(selected_indices) do i
        key = (cell, compartments[i], layer)
        lookup[key]
    end
    isempty(values) ?
        GeometryVectorProperties{eltype(values),GeometryLeafProperties{eltype(values)}}(
            GeometryLeafProperties{eltype(values)}[],
        ) :
        GeometryVectorProperties(values)
end

function _global_volume_indices(group, global_parameter_tables; layer=nothing, indices=nothing)
    isnothing(global_parameter_tables) && return NamedTuple()
    (;
        free_index=_global_index_tree(
            group, global_parameter_tables.free, :inside, layer; indices,
        ),
        bound_index=_global_index_tree(
            group, global_parameter_tables.bound, :inside, layer; indices,
        ),
    )
end

function _global_surface_indices(
    group,
    global_parameter_tables;
    category=:surface,
    layer=nothing,
    indices=nothing,
)
    isnothing(global_parameter_tables) && return NamedTuple()
    (;
        free_indices=_global_index_tree(
            group, global_parameter_tables.free, category, layer;
            surface=true, indices,
        ),
        bound_indices=_global_index_tree(
            group, global_parameter_tables.bound, category, layer;
            surface=true, indices,
        ),
    )
end

"""Validate the domain of the dimensionless volume factors during fixing."""
function validate_volume_factor(name::Symbol, value)
    name in _volume_factor_fields || return value
    values = value isa AbstractVector ? value : (value,)
    all(v -> v isa Real && isfinite(v) && v >= 0, values) ||
        throw(ArgumentError("$name must contain finite, nonnegative values"))
    value
end

function _property_values(group, field_name::Symbol, category::Symbol, default::Float64;
                          pool=nothing, pool_pair=nothing)
    field_value = getproperty(group, Symbol(field_name, "_", category))

    value = if !isnothing(pool_pair)
        value_for_pool(field_value, pool_pair)
    elseif !isnothing(pool) && field_value.field.pool_specific
        value_for_pool(field_value, pool)
    else
        field_value.value
    end
    validate_volume_factor(field_name, value)

    if isglobal(field_value, value)
        value = isnothing(value) ? default : value
        return Float64(value)
    end

    values = map(eachindex(value)) do index
        resolved = if !isnothing(pool_pair)
            value_for_pool(field_value, pool_pair; obstruction_index=index)
        elseif !isnothing(pool) && field_value.field.pool_specific
            value_for_pool(field_value, pool; obstruction_index=index)
        else
            field_value[index]
        end
        Float64(isnothing(resolved) ? default : resolved)
    end
    validate_volume_factor(field_name, values)
    values
end

function _property_node(values::Float64)
    GeometryLeafProperties(values)
end

function _property_node(values::Vector{Float64})
    isempty(values) && return GeometryVectorProperties{Float64, GeometryLeafProperties{Float64}}(GeometryLeafProperties{Float64}[])
    GeometryVectorProperties(values)
end

const _LabelValue = Union{Nothing, Symbol}
const _LabelLeaf = GeometryLeafProperties{_LabelValue}

_label_leaf(value) = _LabelLeaf(value)

function _label_property_node(values::AbstractVector{_LabelValue})
    leaves = _LabelLeaf[_label_leaf(value) for value in values]
    GeometryVectorProperties{_LabelValue, _LabelLeaf}(leaves)
end

_empty_label_property() = _label_property_node(_LabelValue[])

_cell_property(group) = _label_leaf(group.cell.value)
_layer_property(group, layer=nothing) = _label_leaf(layer)

function _compartment_property(group, category::Symbol, indices=nothing)
    field_value = group.compartment
    value = field_value.value
    if isglobal(field_value)
        return _label_leaf(value)
    end
    values = isnothing(indices) ? collect(value) : collect(value[indices])
    _label_property_node(values)
end

function _property_node(group, field_name::Symbol, category::Symbol, default::Float64, indices=nothing;
                        pool=nothing, pool_pair=nothing)
    values = _property_values(group, field_name, category, default; pool, pool_pair)
    if !isnothing(indices)
        values = values isa Float64 ? fill(values, length(group)) : values
        values = values[indices]
    end
    _property_node(values)
end

function _same_property_tree(a::GeometryLeafProperties, b::GeometryLeafProperties)
    isequal(a.value, b.value)
end
function _same_property_tree(a::GeometryVectorProperties, b::GeometryVectorProperties)
    length(a.properties) == length(b.properties) &&
        all(_same_property_tree(x, y) for (x, y) in zip(a.properties, b.properties))
end
function _same_property_tree(a::GeometryTupleProperties, b::GeometryTupleProperties)
    length(a.properties) == length(b.properties) &&
        all(_same_property_tree(x, y) for (x, y) in zip(a.properties, b.properties))
end
function _same_property_tree(a::GeometryPoolProperties, b::GeometryPoolProperties)
    a.family === b.family && a.free_count == b.free_count &&
        length(a.properties) == length(b.properties) &&
        all(_same_property_tree(x, y) for (x, y) in zip(a.properties, b.properties))
end
_same_property_tree(::GeometryProperties, ::GeometryProperties) = false

function _pool_tree(pools, make_child, default_child; family=:either, free_count=0)
    isempty(pools) && return default_child()
    if family === :either
        family = first(pools) isa FixedFreePool ? :free : :bound
    end
    children = Tuple(make_child(pool) for pool in pools)
    all(child -> _same_property_tree(first(children), child), Base.tail(children)) ?
        first(children) : GeometryPoolProperties(children; family, free_count)
end

function _pool_family(field_name::Symbol, category::Symbol)
    field_name === :geometry_id && return nothing
    if category in (:inside, :inner_volume, :outer_volume)
        return field_name in (:R1, :R2, :off_resonance) ? :both : :free
    end
    field_name in (:R1, :R2, :off_resonance, :surface_density, :bound_exchange,
                   :dwell_time_from_bound) && return :bound
    field_name in (:permeability, :surface_relaxivity,
                   :free_exchange, :dwell_time_from_free) && return :free
    nothing
end

function pool_vector_properties(children, pools::FixedMolecularPools, family)
    family === nothing && return GeometryVectorProperties(children)
    family_pools = family === :both ? (pools.free..., pools.bound...) : getproperty(pools, family)
    isempty(family_pools) && return GeometryVectorProperties(children)
    _pool_tree(
        family_pools,
        pool -> GeometryVectorProperties([select_pool_tree(child, pool) for child in children]),
        () -> GeometryVectorProperties(children),
        ; family, free_count=length(pools.free),
    )
end

function _vectorize_property_trees(trees::Tuple)
    isempty(trees) && return GeometryLeafProperties(SVector{0, Float64}())
    if all(tree -> tree isa GeometryLeafProperties, trees)
        return GeometryLeafProperties(SVector{length(trees), Float64}(Tuple(tree.value for tree in trees)))
    elseif all(tree -> tree isa GeometryVectorProperties, trees)
        n = length(first(trees).properties)
        if iszero(n)
            value_type = SVector{length(trees), Float64}
            child_type = GeometryLeafProperties{value_type}
            return GeometryVectorProperties{value_type, child_type}(child_type[])
        end
        return GeometryVectorProperties([
            _vectorize_property_trees(Tuple(tree.properties[i] for tree in trees))
            for i in 1:n
        ])
    elseif all(tree -> tree isa GeometryTupleProperties, trees)
        n = length(first(trees).properties)
        return GeometryTupleProperties(Tuple(
            _vectorize_property_trees(Tuple(tree.properties[i] for tree in trees))
            for i in 1:n
        ))
    end
    throw(ArgumentError("pool-pair property trees must have matching geometry structure"))
end

function _pair_property_tree(group, field_name::Symbol, category::Symbol, sources, destinations,
                             default::Float64; indices=nothing, diagonal_zero=false)
    source_trees = map(sources) do source
        destination_trees = map(destinations) do destination
            if diagonal_zero && source.name === destination.name
                _property_node(0.)
            else
                pair_default = if field_name === :dwell_time
                    source isa FixedFreePool ?
                    source.dwell_time_from_free[pool_index(destination)] :
                    source.dwell_time_from_bound[pool_index(destination)]
                elseif field_name === :bound_exchange
                    source.bound_exchange[pool_index(destination)]
                else
                    default
                end
                _property_node(group, field_name, category, pair_default, indices;
                               pool_pair=(source, destination))
            end
        end
        _vectorize_property_trees(Tuple(destination_trees))
    end
    _pool_tree(sources, source -> source_trees[pool_index(source)], () -> _vectorize_property_trees(Tuple(
        _property_node(0.) for _ in destinations
    )))
end

pool_index(::FixedFreePool{I}) where {I} = I
pool_index(::FixedBoundPool{I}) where {I} = I

function _validate_pool_reference(field_value, key, pools::FixedMolecularPools)
    free_names = Set(pool.name for pool in pools.free)
    bound_names = Set(pool.name for pool in pools.bound)
    field_name = field_value.field.name
    category = field_value.category
    volume_category = !isnothing(category) && category.scope === :volume

    valid = if field_name === :free_exchange
        key isa Tuple && length(key) == 2 && all(in(free_names), key)
    elseif field_name === :bound_exchange
        key isa Tuple && length(key) == 2 && all(in(bound_names), key)
    elseif field_name === :dwell_time
        key isa Tuple && length(key) == 2 &&
            ((key[1] in free_names && key[2] in bound_names) ||
             (key[2] in free_names && key[1] in bound_names))
    elseif field_name in (:R1, :R2, :off_resonance)
        key isa Symbol && (volume_category ? key in union(free_names, bound_names) : key in bound_names)
    elseif field_name in (:relative_diffusivity, :volume_density) ||
           (field_value.field.per_volume && !field_value.field.per_surface) || volume_category
        key isa Symbol && key in free_names
    elseif field_name === :surface_density
        key isa Symbol && key in bound_names
    elseif field_name === :permeability
        key isa Symbol && key in free_names
    elseif field_name === :surface_relaxivity
        key isa Symbol && key in free_names
    else
        key isa Symbol && (key in free_names || key in bound_names)
    end
    valid || throw(ArgumentError(
        "Pool-specific key $key for geometry field $field_name does not refer to the required pools in `molecular_pools`",
    ))
    nothing
end

function validate_pool_references(group, pools::FixedMolecularPools)
    seen = IdDict{Any, Nothing}()
    for field_value in values(group.data.field_values)
        field_value in keys(seen) && continue
        seen[field_value] = nothing
        field_value.field.pool_specific || continue
        for key in keys(field_value.pool_values)
            _validate_pool_reference(field_value, key, pools)
        end
    end
    nothing
end

function _volume_properties(group, category::Symbol, pools::FixedMolecularPools; indices=nothing)
    ordinary_fields = filter(!=(:free_exchange), _volume_fields)
    values = map(ordinary_fields) do field_name
        is_mri_field = field_name in (:R1, :R2, :off_resonance)
        field_pools = is_mri_field ? (pools.free..., pools.bound...) : pools.free
        _pool_tree(
            field_pools,
            pool -> _property_node(
                group, field_name, category, _volume_default(field_name), indices; pool,
            ),
            () -> _property_node(group, field_name, category, _volume_default(field_name), indices),
            ; family=is_mri_field ? :both : :free, free_count=length(pools.free),
        )
    end
    exchange = _pair_property_tree(
        group, :free_exchange, category, pools.free, pools.free, 0.;
        indices, diagonal_zero=true,
    )
    NamedTuple{_volume_fields}((values..., exchange))
end

function _surface_properties(
    group,
    category::Symbol,
    pools::FixedMolecularPools,
    indices=nothing;
    geometry_ids=_source_geometry_ids(group),
    permeability=0.,
    dwell_time=0.,
    surface_relaxivity=0.,
    surface_density=nothing,
)
    defaults = (
        R1 = 0., R2 = 0., off_resonance = 0.,
        permeability = Float64(permeability),
        dwell_time = Float64(dwell_time),
        surface_relaxivity = Float64(surface_relaxivity),
    )

    free_fields = (:permeability, :surface_relaxivity)
    free_values = map(free_fields) do field_name
        _pool_tree(
            pools.free,
            pool -> begin
                default = field_name === :permeability ? pool.permeability : pool.surface_relaxivity
                _property_node(group, field_name, category, default, indices; pool)
            end,
            () -> _property_node(group, field_name, category, getproperty(defaults, field_name), indices),
        )
    end
    bound_fields = (:R1, :R2, :off_resonance, :surface_density)
    base_bound_fields = bound_fields
    bound_values = map(zip(bound_fields, base_bound_fields)) do (field_name, base_field)
        _pool_tree(
            pools.bound,
            pool -> _property_node(
                group, base_field, category,
                 base_field === :surface_density ?
                    (isnothing(pool.surface_density) ? (isnothing(surface_density) ? 0. : Float64(surface_density)) : pool.surface_density) :
                    getproperty(defaults, base_field),
                indices; pool,
            ),
            () -> _property_node(
                group, base_field, category,
                base_field === :surface_density ? (isnothing(surface_density) ? 0. : Float64(surface_density)) :
                    getproperty(defaults, base_field),
                indices,
            ),
        )
    end
    dwell_time_from_free = _pair_property_tree(
        group, :dwell_time, category, pools.free, pools.bound, Float64(dwell_time); indices,
    )
    dwell_time_from_bound = _pair_property_tree(
        group, :dwell_time, category, pools.bound, pools.free, Float64(dwell_time); indices,
    )
    bound_exchange = _pair_property_tree(
        group, :bound_exchange, category, pools.bound, pools.bound, 0.;
        indices, diagonal_zero=true,
    )
    selected_ids = isnothing(indices) ? geometry_ids : geometry_ids[indices]
    merge(
        NamedTuple{_surface_fields}((
            bound_values[1], bound_values[2], bound_values[3], free_values[1], free_values[2],
            dwell_time_from_free, dwell_time_from_bound,
            bound_values[4], bound_exchange, _compartment_property(group, category, indices),
        )),
        (
            geometry_id=geometry_id_properties(selected_ids),
            cell=_cell_property(group),
            layer=_layer_property(group),
        ),
    )
end

function _zero_volume(pools::FixedMolecularPools)
    (
        compartment = _empty_label_property(),
        R1 = GeometryLeafProperties(0.0),
        R2 = GeometryLeafProperties(0.0),
        off_resonance = GeometryLeafProperties(0.0),
        relative_diffusivity = GeometryLeafProperties(1.0),
        volume_density = GeometryLeafProperties(1.0),
        free_exchange = GeometryLeafProperties(SVector{length(pools.free), Float64}(ntuple(_ -> 0., length(pools.free)))),
    )
end

function _zero_surface(
    pools::FixedMolecularPools;
    permeability=0.,
    dwell_time=0.,
    surface_relaxivity=0.,
    surface_density=nothing,
    )
    (
        R1 = GeometryLeafProperties(0.0),
        R2 = GeometryLeafProperties(0.0),
        off_resonance = GeometryLeafProperties(0.0),
        permeability = _pool_tree(
            pools.free,
            pool -> GeometryLeafProperties(pool.permeability),
            () -> GeometryLeafProperties(Float64(permeability)),
        ),
        surface_relaxivity = _pool_tree(
            pools.free,
            pool -> GeometryLeafProperties(pool.surface_relaxivity),
            () -> GeometryLeafProperties(Float64(surface_relaxivity)),
        ),
        dwell_time_from_free = _pool_tree(
            pools.free,
            pool -> GeometryLeafProperties(pool.dwell_time_from_free),
            () -> GeometryLeafProperties(SVector{length(pools.bound), Float64}(
                ntuple(_ -> Float64(dwell_time), length(pools.bound)),
            )),
        ),
        dwell_time_from_bound = _pool_tree(
            pools.bound,
            pool -> GeometryLeafProperties(pool.dwell_time_from_bound),
            () -> GeometryLeafProperties(SVector{length(pools.free), Float64}(
                ntuple(_ -> Float64(dwell_time), length(pools.free)),
            )),
        ),
        surface_density = _pool_tree(
            pools.bound,
            pool -> GeometryLeafProperties(pool.surface_density),
            () -> GeometryLeafProperties(isnothing(surface_density) ? 0. : Float64(surface_density)),
        ),
        bound_exchange = _pool_tree(
            pools.bound,
            pool -> GeometryLeafProperties(pool.bound_exchange),
            () -> GeometryLeafProperties(SVector{length(pools.bound), Float64}(
                ntuple(_ -> 0., length(pools.bound)),
            )),
        ),
    )
end

function fix_properties(
    group::Union{Cylinders, Spheres},
    molecular_pools::FixedMolecularPools;
    geometry_ids=_source_geometry_ids(group),
    permeability=0.,
    dwell_time=0.,
    surface_relaxivity=0.,
    surface_density=nothing,
    global_parameter_tables=nothing,
)
    validate_pool_references(group, molecular_pools)
    (
        volume = merge(
            _volume_properties(group, :inside, molecular_pools),
            (compartment=_compartment_property(group, :inside),),
            (cell=_cell_property(group),),
            (layer=_layer_property(group),),
            _global_volume_indices(group, global_parameter_tables),
        ),
        surface = merge(_surface_properties(
            group,
            :surface,
            molecular_pools;
            geometry_ids,
            permeability,
            dwell_time,
            surface_relaxivity,
            surface_density,
        ), _global_surface_indices(group, global_parameter_tables)),
    )
end

function fix_properties(
    group::Mesh,
    molecular_pools::FixedMolecularPools;
    geometry_ids=_source_geometry_ids(group),
    permeability=0.,
    dwell_time=0.,
    surface_relaxivity=0.,
    surface_density=nothing,
    global_parameter_tables=nothing,
)
    validate_pool_references(group, molecular_pools)
    triangle_components = components(group)
    component_surface_properties = [
        _surface_properties(
            group,
            :surface,
            molecular_pools,
            findall(==(component), triangle_components);
            geometry_ids,
            permeability,
            dwell_time,
            surface_relaxivity,
            surface_density,
        )
        for component in unique(triangle_components)
    ]
    surface = NamedTuple{_surface_fields_with_geometry_id}(Tuple(
        pool_vector_properties([
            getproperty(component_properties, field)
            for component_properties in component_surface_properties
        ], molecular_pools, _pool_family(field, :surface))
        for field in _surface_fields_with_geometry_id
    ))
    if !isnothing(global_parameter_tables)
        component_indices = [
            findall(==(component), triangle_components)
            for component in unique(triangle_components)
        ]
        surface = merge(surface, (
            free_indices=GeometryVectorProperties([
                _global_index_tree(
                    group, global_parameter_tables.free, :surface, nothing;
                    surface=true, indices,
                ) for indices in component_indices
            ]),
            bound_indices=GeometryVectorProperties([
                _global_index_tree(
                    group, global_parameter_tables.bound, :surface, nothing;
                    surface=true, indices,
                ) for indices in component_indices
            ]),
        ))
    end
    (
        volume = merge(
            _volume_properties(group, :inside, molecular_pools),
            (compartment=_compartment_property(group, :inside),),
            (cell=_cell_property(group),),
            (layer=_layer_property(group),),
            _global_volume_indices(group, global_parameter_tables),
        ),
        surface,
    )
end

function fix_properties(
    group::FiniteCylinders,
    molecular_pools::FixedMolecularPools;
    geometry_ids=_source_geometry_ids(group),
    permeability=0.,
    dwell_time=0.,
    surface_relaxivity=0.,
    surface_density=nothing,
    global_parameter_tables=nothing,
)
    validate_pool_references(group, molecular_pools)
    use_spherical_endpoint = isglobal(group.use_spherical_endpoint) ?
        fill(group.use_spherical_endpoint.value, length(group)) :
        group.use_spherical_endpoint.value
    endpoint_indices = findall(use_spherical_endpoint)
    connected_to = isglobal(group.connected_to) ?
        fill(group.connected_to.value, length(group)) :
        group.connected_to.value
    cylinder_indices = findall(connected_to .!= 0)
    endpoint_volume = _volume_properties(group, :inside, molecular_pools; indices=endpoint_indices)
    cylinder_volume = _volume_properties(group, :inside, molecular_pools; indices=cylinder_indices)
    endpoint_label = _compartment_property(group, :inside, endpoint_indices)
    cylinder_label = _compartment_property(group, :inside, cylinder_indices)
    endpoint_surface = _surface_properties(
        group, :surface, molecular_pools, endpoint_indices;
        geometry_ids,
        permeability, dwell_time, surface_relaxivity, surface_density,
    )
    cylinder_surface = _surface_properties(
        group, :surface, molecular_pools, cylinder_indices;
        geometry_ids,
        permeability, dwell_time, surface_relaxivity, surface_density,
    )
    volume_properties = NamedTuple{_volume_fields}(Tuple(
        any(use_spherical_endpoint) ?
            GeometryTupleProperties((getproperty(endpoint_volume, field), getproperty(cylinder_volume, field))) :
            getproperty(cylinder_volume, field)
        for field in _volume_fields
    ))
    volume = merge(volume_properties, (
        compartment = any(use_spherical_endpoint) ?
            GeometryTupleProperties((endpoint_label, cylinder_label)) : cylinder_label,
    ), (cell=_cell_property(group),))
    if !isnothing(global_parameter_tables)
        volume = merge(volume, (
        free_index = any(use_spherical_endpoint) ?
            GeometryTupleProperties((
                _global_index_tree(group, global_parameter_tables.free, :inside, nothing; indices=endpoint_indices),
                _global_index_tree(group, global_parameter_tables.free, :inside, nothing; indices=cylinder_indices),
            )) : _global_index_tree(group, global_parameter_tables.free, :inside, nothing; indices=cylinder_indices),
        bound_index = any(use_spherical_endpoint) ?
            GeometryTupleProperties((
                _global_index_tree(group, global_parameter_tables.bound, :inside, nothing; indices=endpoint_indices),
                _global_index_tree(group, global_parameter_tables.bound, :inside, nothing; indices=cylinder_indices),
            )) : _global_index_tree(group, global_parameter_tables.bound, :inside, nothing; indices=cylinder_indices),
        ))
    end
    surface = NamedTuple{_surface_fields}(Tuple(
        any(use_spherical_endpoint) ?
            GeometryTupleProperties((getproperty(endpoint_surface, field), getproperty(cylinder_surface, field))) :
            getproperty(cylinder_surface, field)
        for field in _surface_fields
    ))
    if !isnothing(global_parameter_tables)
        surface = merge(surface, (
        free_indices = any(use_spherical_endpoint) ?
            GeometryTupleProperties((
                _global_index_tree(group, global_parameter_tables.free, :surface, nothing; surface=true, indices=endpoint_indices),
                _global_index_tree(group, global_parameter_tables.free, :surface, nothing; surface=true, indices=cylinder_indices),
            )) : _global_index_tree(group, global_parameter_tables.free, :surface, nothing; surface=true, indices=cylinder_indices),
        bound_indices = any(use_spherical_endpoint) ?
            GeometryTupleProperties((
                _global_index_tree(group, global_parameter_tables.bound, :surface, nothing; surface=true, indices=endpoint_indices),
                _global_index_tree(group, global_parameter_tables.bound, :surface, nothing; surface=true, indices=cylinder_indices),
            )) : _global_index_tree(group, global_parameter_tables.bound, :surface, nothing; surface=true, indices=cylinder_indices),
        ))
    end
    (volume=volume, surface=surface)
end

function fix_properties(
    group::Walls,
    molecular_pools::FixedMolecularPools;
    geometry_ids=_source_geometry_ids(group),
    permeability=0.,
    dwell_time=0.,
    surface_relaxivity=0.,
    surface_density=nothing,
    global_parameter_tables=nothing,
)
    validate_pool_references(group, molecular_pools)
    (
        volume = merge(
            _zero_volume(molecular_pools), (cell=_cell_property(group),),
            _global_volume_indices(group, global_parameter_tables),
        ),
        surface = merge(_surface_properties(
            group,
            :surface,
            molecular_pools;
            geometry_ids,
            permeability,
            dwell_time,
            surface_relaxivity,
            surface_density,
        ), _global_surface_indices(group, global_parameter_tables)),
    )
end

function _inner_volume_factor(inner, outer, field::Symbol)
    if iszero(outer)
        iszero(inner) || throw(ArgumentError(
            "$field cannot be positive in an annulus inner volume when its outer volume value is zero",
        ))
        return 1.0
    end
    correction = inner / outer
    isfinite(correction) || throw(ArgumentError("$field annulus inner/outer correction must be finite"))
    correction
end

function _subtract_property_trees(a::GeometryLeafProperties, b::GeometryLeafProperties)
    GeometryLeafProperties(a.value - b.value)
end
function _subtract_property_trees(a::GeometryVectorProperties, b::GeometryVectorProperties)
    GeometryVectorProperties([
        _subtract_property_trees(x, y) for (x, y) in zip(a.properties, b.properties)
    ])
end
function _subtract_property_trees(a::GeometryTupleProperties, b::GeometryTupleProperties)
    GeometryTupleProperties(Tuple(
        _subtract_property_trees(x, y) for (x, y) in zip(a.properties, b.properties)
    ))
end

function _annulus_volume_property(group, field::Symbol, pools::FixedMolecularPools)
    if field === :free_exchange
        inner = _pair_property_tree(group, field, :inner_volume, pools.free, pools.free, 0.; diagonal_zero=true)
        outer = _pair_property_tree(group, field, :outer_volume, pools.free, pools.free, 0.; diagonal_zero=true)
        return _pool_tree(pools.free, pool -> begin
            inner_tree = select_pool_tree(inner, pool)
            outer_tree = select_pool_tree(outer, pool)
            GeometryTupleProperties((_subtract_property_trees(inner_tree, outer_tree), outer_tree))
        end, () -> GeometryTupleProperties((inner, outer)))
    end

    is_mri_field = field in (:R1, :R2, :off_resonance)
    field_pools = is_mri_field ? (pools.free..., pools.bound...) : pools.free
    _pool_tree(field_pools, pool -> begin
        inner = _property_values(group, field, :inner_volume, _volume_default(field); pool)
        outer = _property_values(group, field, :outer_volume, _volume_default(field); pool)
        correction = field in _volume_factor_fields ?
            _inner_volume_factor.(inner, outer, field) : inner .- outer
        GeometryTupleProperties((_property_node(correction), _property_node(outer)))
    end, () -> begin
        inner = _property_values(group, field, :inner_volume, _volume_default(field))
        outer = _property_values(group, field, :outer_volume, _volume_default(field))
        correction = field in _volume_factor_fields ?
            _inner_volume_factor.(inner, outer, field) : inner .- outer
        GeometryTupleProperties((_property_node(correction), _property_node(outer)))
    end; family=is_mri_field ? :both : :free, free_count=length(pools.free))
end

function fix_properties(
    group::Annuli,
    molecular_pools::FixedMolecularPools;
    geometry_ids=_source_geometry_ids(group),
    permeability=0.,
    dwell_time=0.,
    surface_relaxivity=0.,
    surface_density=nothing,
    global_parameter_tables=nothing,
)
    validate_pool_references(group, molecular_pools)
    inner_volume = NamedTuple{_volume_fields}(
        Tuple(
            _annulus_volume_property(group, field, molecular_pools)
            for field in _volume_fields
        ),
    )
    inner_surface = _surface_properties(
        group,
        :inner_surface,
        molecular_pools;
        geometry_ids,
        permeability,
        dwell_time,
        surface_relaxivity,
        surface_density,
    )
    outer_surface = _surface_properties(
        group,
        :outer_surface,
        molecular_pools;
        geometry_ids,
        permeability,
        dwell_time,
        surface_relaxivity,
        surface_density,
    )

    volume = merge(inner_volume, (
        compartment = GeometryTupleProperties((
            _compartment_property(group, :inner_volume),
            _compartment_property(group, :outer_volume),
        )),
    ), (cell=_cell_property(group),))
    if !isnothing(global_parameter_tables)
        volume = merge(volume, (
        free_index=GeometryTupleProperties((
            _global_index_tree(group, global_parameter_tables.free, :inner_volume, 1),
            _global_index_tree(group, global_parameter_tables.free, :outer_volume, 2),
        )),
        bound_index=GeometryTupleProperties((
            _global_index_tree(group, global_parameter_tables.bound, :inner_volume, 1),
            _global_index_tree(group, global_parameter_tables.bound, :outer_volume, 2),
        )),
        ))
    end
    surface = NamedTuple{_surface_fields}(
        Tuple(GeometryTupleProperties((getproperty(inner_surface, field), getproperty(outer_surface, field)))
              for field in _surface_fields),
    )
    if !isnothing(global_parameter_tables)
        surface = merge(surface, (
        free_indices=GeometryTupleProperties((
            _global_index_tree(group, global_parameter_tables.free, :inner_surface, 1; surface=true),
            _global_index_tree(group, global_parameter_tables.free, :outer_surface, 2; surface=true),
        )),
        bound_indices=GeometryTupleProperties((
            _global_index_tree(group, global_parameter_tables.bound, :inner_surface, 1; surface=true),
            _global_index_tree(group, global_parameter_tables.bound, :outer_surface, 2; surface=true),
        )),
        ))
    end
    return (
        volume = volume,
        surface = surface,
    )
end

end
