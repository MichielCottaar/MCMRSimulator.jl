"""Convert user-geometry fields into property trees, without combining values."""
module FixProperties

import ...User.Obstructions: ObstructionGroup, FiniteCylinders, Mesh, isglobal
import ...User.Obstructions.ObstructionGroups: geometry_id
import ...User.Obstructions.Fields: FieldCategory, field_value_name, value_for_pool, property_fields
import ...User.SplitMesh: components
import ...Internal.Properties: GeometryProperties, GeometryLeafProperties,
    GeometryVectorProperties, GeometryTupleProperties, GeometryPoolProperties,
    geometry_id_properties, select_pool_tree
import ....Properties: Property, ALL_PROPERTIES, FixedFreePool, FixedBoundPool,
    is_volume_property, is_surface_property, geometry_field_name,
    geometry_property_name, geometry_pool_family, target_pool_family,
    geometry_property_type, valid_value

_source_geometry_ids(group) = [geometry_id(obstruction) for obstruction in group]

# Geometry layout is independent of the property being converted. A region
# describes a user-field category and, optionally, a subset of obstructions.
_region(category, layer=nothing, indices=nothing) = (; category, layer, indices)

function property_regions(group::ObstructionGroup, domain::Symbol)
    names = domain === :volume ? group.type.volumes : group.type.surfaces
    regions = Tuple(
        _region(FieldCategory(domain, name), length(names) > 1 ? index : nothing)
        for (index, name) in enumerate(names)
    )
    length(regions) == 1 ? only(regions) : regions
end

function property_regions(group::FiniteCylinders, domain::Symbol)
    endpoints = findall([group.use_spherical_endpoint[i] for i in 1:length(group)])
    cylinders = findall([group.connected_to[i] != 0 for i in 1:length(group)])
    category = FieldCategory(domain, domain === :volume ? :inside : :surface)
    cylinder_region = _region(category, nothing, cylinders)
    isempty(endpoints) ? cylinder_region :
        (_region(category, nothing, endpoints), cylinder_region)
end

function property_regions(group::Mesh, domain::Symbol)
    domain === :volume && return _region(FieldCategory(:volume, :inside))
    labels = components(group)
    [_region(FieldCategory(:surface, :surface), nothing, findall(==(label), labels))
     for label in unique(labels)]
end

_map_regions(f, region::NamedTuple, pools, family) = f(region)
_map_regions(f, regions::Tuple, pools, family) =
    GeometryTupleProperties(map(region -> _map_regions(f, region, pools, family), regions))
_map_regions(f, regions::AbstractVector, pools, family) =
    pool_vector_properties(
        [_map_regions(f, region, pools, family) for region in regions], pools, family,
    )

_domain_properties(domain) = sort!([
    name => property for (name, property) in ALL_PROPERTIES
    if (domain === :volume ? is_volume_property(property) : is_surface_property(property))
]; by=first)

function _user_field(group, property::Property, region)
    name = geometry_field_name(property)
    field = only(field for field in property_fields if field.name === name)
    getproperty(group, field_value_name(field, region.category))
end

_pool_names(pools, family) =
    family === :both ? (pools.free..., pools.bound...) : Tuple(getproperty(pools, family))

function _property_for_field(field)
    name = field.field.name
    # Geometry dwell_time is a symmetric free/bound pair. Either directional
    # property describes the same normalized key; use the bound-source view.
    name === :dwell_time && return ALL_PROPERTIES[:dwell_time_from_bound]
    only(
        property for property in values(ALL_PROPERTIES)
        if geometry_field_name(property) === name
    )
end

function _valid_pool_key(field, key, pools)
    property = _property_for_field(field)
    domain = isnothing(field.category) ? :volume : field.category.scope
    source_family = geometry_pool_family(property, domain)
    source_names = Set(_pool_names(pools, source_family))
    target_family = target_pool_family(property)

    if isnothing(target_family)
        return key isa Symbol && key in source_names
    end

    key isa Tuple && length(key) == 2 || return false
    target_names = Set(getproperty(pools, target_family))
    (key[1] in source_names && key[2] in target_names) ||
        (key[2] in source_names && key[1] in target_names)
end

"""Reject pool-specific geometry values whose keys do not name configured pools."""
function validate_pool_references(group::ObstructionGroup, pools::NamedTuple)
    seen = IdDict{Any, Nothing}()
    for field in values(group.data.field_values)
        haskey(seen, field) && continue
        seen[field] = nothing
        field.field.pool_specific || continue
        for key in keys(field.pool_values)
            _valid_pool_key(field, key, pools) || throw(ArgumentError(
                "pool-specific key $key for geometry field $(field.field.name) " *
                "does not refer to included pools",
            ))
        end
    end
    nothing
end

function _value(field, key, index)
    isnothing(key) && return isnothing(index) ? field.value : field[index]
    value_for_pool(field, key; obstruction_index=index)
end

function _convert_value(field, property, source, pools, index)
    target = target_pool_family(property)
    value = if isnothing(target)
        raw = _value(field, source, index)
        isnothing(raw) ? nothing : Float64(raw)
    else
        T = geometry_property_type(property, pools)
        T(Tuple(
            # Same-family exchange has no self transition.
            source === destination ? 0.0 : _value(field, (source, destination), index)
            for destination in getproperty(pools, target)
        ))
    end
    valid_value(property, value) || throw(ArgumentError(
        "invalid value for geometry field $(field.field.name): $value",
    ))
    value
end

function _is_group_value(field, property, source, pools)
    target = target_pool_family(property)
    keys = isnothing(target) ? (source,) :
        Tuple((source, destination) for destination in getproperty(pools, target)
              if source !== destination)
    all(key -> isglobal(field, _value(field, key, nothing)), keys)
end

"""Build a leaf, or one leaf per obstruction, directly from a user field."""
function fix_property(group::ObstructionGroup, property::Property, region, pools::NamedTuple)
    field = _user_field(group, property, region)
    T = geometry_property_type(property, pools)
    family = geometry_pool_family(property, region.category.scope)
    sources = _pool_names(pools, family)
    make_tree = function(source)
        if _is_group_value(field, property, source, pools)
            return GeometryLeafProperties{T}(_convert_value(field, property, source, pools, nothing))
        end
        indices = isnothing(region.indices) ? (1:length(field)) : region.indices
        leaves = GeometryLeafProperties{T}[
            GeometryLeafProperties{T}(_convert_value(field, property, source, pools, index))
            for index in indices
        ]
        GeometryVectorProperties{T, GeometryLeafProperties{T}}(leaves)
    end
    _pool_tree(sources, make_tree, () -> GeometryLeafProperties{T}(nothing);
               family, free_count=length(pools.free))
end

function _label_tree(group, region)
    field = group.compartment
    isglobal(field) && return GeometryLeafProperties{Symbol}(field.value)
    indices = isnothing(region.indices) ? eachindex(field.value) : region.indices
    leaves = GeometryLeafProperties{Symbol}[
        GeometryLeafProperties{Symbol}(field.value[index]) for index in indices
    ]
    GeometryVectorProperties{Symbol, GeometryLeafProperties{Symbol}}(leaves)
end

function _domain_metadata(group, domain, regions, pools, geometry_ids)
    labels = _map_regions(region -> _label_tree(group, region), regions, pools, nothing)
    layers = _map_regions(region -> GeometryLeafProperties{Int}(region.layer), regions, pools, nothing)
    metadata = (; compartment=labels, cell=GeometryLeafProperties{Symbol}(group.cell.value), layer=layers)
    domain === :volume && return metadata
    ids = _map_regions(regions, pools, nothing) do region
        selected = isnothing(region.indices) ? geometry_ids : geometry_ids[region.indices]
        geometry_id_properties(selected)
    end
    merge(metadata, (; geometry_id=ids))
end

function _fix_domain(group, domain, pools, geometry_ids)
    regions = property_regions(group, domain)
    # Even volume-less groups need the same property names for collection fixing.
    isempty_regions = regions isa Tuple && isempty(regions)
    isempty_regions && return domain === :volume ? _zero_volume(pools) : _zero_surface(pools)
    properties = (; (
        geometry_property_name(property) => _map_regions(
            region -> fix_property(group, property, region, pools),
            regions, pools, geometry_pool_family(property, domain),
        )
        for (_, property) in _domain_properties(domain)
    )...)
    merge(properties, _domain_metadata(group, domain, regions, pools, geometry_ids))
end

"""
    fix_properties(group, pools; geometry_ids)

Convert each property registered in `ALL_PROPERTIES` into leaves or vectors of
leaves. `pools` contains only the ordered `free` and `bound` pool names.
Defaults, accumulation, and global parameter-table indices are not resolved here.
"""
function fix_properties(group::ObstructionGroup, pools::NamedTuple;
                        geometry_ids=_source_geometry_ids(group))
    validate_pool_references(group, pools)
    (;
        volume=_fix_domain(group, :volume, pools, geometry_ids),
        surface=_fix_domain(group, :surface, pools, geometry_ids),
    )
end

# Global-table indexing is a separate metadata step, not part of field conversion.
function _global_index_tree(group, table, region, domain)
    lookup = domain === :surface ? table.surface_indices : table.volume_indices
    cell = group.cell.value
    field = group.compartment
    index_for(label) = lookup[(cell, label, region.layer)]
    isglobal(field) && return GeometryLeafProperties(index_for(field.value))
    indices = isnothing(region.indices) ? eachindex(field.value) : region.indices
    values = [index_for(field.value[index]) for index in indices]
    T = valtype(typeof(lookup))
    leaves = GeometryLeafProperties{T}[GeometryLeafProperties{T}(value) for value in values]
    GeometryVectorProperties{T, GeometryLeafProperties{T}}(leaves)
end

function global_property_indices(group::ObstructionGroup, tables::NamedTuple)
    pools = (; free=tables.free.pool_names, bound=tables.bound.pool_names)
    domains = map((:volume, :surface)) do domain
        regions = property_regions(group, domain)
        if regions isa Tuple && isempty(regions)
            regions = _region(FieldCategory(domain, :inside))
        end
        names = domain === :volume ? (:free_index, :bound_index) : (:free_indices, :bound_indices)
        trees = map((:free, :bound)) do family
            _map_regions(region -> _global_index_tree(group, getproperty(tables, family), region, domain),
                         regions, pools, nothing)
        end
        NamedTuple{names}(trees)
    end
    (; volume=domains[1], surface=domains[2])
end

# Pool wrappers are shared with collection fixing. Collapse identical branches
# so a group-wide value remains one leaf rather than being counted per pool.
_same_property_tree(a::GeometryLeafProperties, b::GeometryLeafProperties) = isequal(a.value, b.value)
function _same_property_tree(a::T, b::T) where {T <: GeometryProperties}
    length(a.properties) == length(b.properties) &&
        all(_same_property_tree(x, y) for (x, y) in zip(a.properties, b.properties))
end
_same_property_tree(::GeometryProperties, ::GeometryProperties) = false

function _pool_tree(pools, make_child, default_child; family, free_count=0)
    isempty(pools) && return default_child()
    children = Tuple(make_child(pool) for pool in pools)
    all(child -> _same_property_tree(first(children), child), Base.tail(children)) ?
        first(children) : GeometryPoolProperties(children; family, free_count)
end

function _pool_family(field::Symbol, category::Symbol)
    domain = category in (:inside, :inner_volume, :outer_volume) ? :volume : :surface
    index = findfirst(property -> geometry_property_name(property) === field, ALL_PROPERTIES)
    isnothing(index) ? nothing : geometry_pool_family(ALL_PROPERTIES[index], domain)
end

_pool_token(::Val{:free}, index) = FixedFreePool{index}()
_pool_token(::Val{:bound}, index) = FixedBoundPool{index}()

function _merge_geometry_trees(children)
    if !isempty(children) &&
       all(child -> child isa GeometryLeafProperties &&
                    typeof(child) === typeof(first(children)) &&
                    isequal(child.value, first(children).value), children)
        return first(children)
    end
    GeometryVectorProperties(children)
end

function pool_vector_properties(children, pools::NamedTuple, family)
    isnothing(family) && return _merge_geometry_trees(children)
    names = _pool_names(pools, family)
    _pool_tree(eachindex(names), index -> begin
        selected_family, selected_index = family === :both ?
            (index <= length(pools.free) ? (:free, index) : (:bound, index - length(pools.free))) :
            (family, index)
        pool = _pool_token(Val(selected_family), selected_index)
        _merge_geometry_trees([select_pool_tree(child, pool) for child in children])
    end, () -> _merge_geometry_trees(children); family, free_count=length(pools.free))
end

function _empty_domain(domain, pools)
    properties = (; (
        geometry_property_name(property) =>
            GeometryLeafProperties{geometry_property_type(property, pools)}(nothing)
        for (_, property) in _domain_properties(domain)
    )...)
    label = GeometryLeafProperties{Symbol}(nothing)
    merge(properties, (; compartment=label, cell=label, layer=GeometryLeafProperties{Int}(nothing)))
end

_zero_volume(pools::NamedTuple) = _empty_domain(:volume, pools)
_zero_surface(pools::NamedTuple) = _empty_domain(:surface, pools)

end
