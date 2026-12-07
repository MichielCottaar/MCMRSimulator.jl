"""
Basic interface for setting the simulation properties

For the main interface see [`Simulation`](@ref MCMRSimulator.Simulations.Simulation).
"""
module Properties

import StaticArrays: SVector

export GlobalProperties, GlobalParameterTables, build_global_parameter_tables, pool_index

"""
    {property}(fixed_pool)

Returns the default value of the property for the given pool.

     {property}(fixed_pool, fixed_geometry, isinside)

Returns the property value for the volumes containing the spin, combined with
the pool's default value according to the property's accumulation rule.

    {property}(fixed_pool, fixed_geometry, property_index; inside=true)

Look up one geometry property path. The `inside` keyword selects the inside or
outside side for surface properties; volume properties use the indexed volume
when `inside=true` and the extracellular value otherwise.

    {property}(fixed_pool, fixed_geometry, isinside, collision)

Returns the property value for the spin at the surface represented by
`collision`. Properties that accumulate across volumes include those volume
contributions as well. Gap behavior is inferred from `collision.hit_gap`.

    {property}(simulation, spin)

Returns the property value for the spin in its current simulation state. This is
a convenient interface; internal code should use one of the specialized forms
above.

Replace `{property}` in these signatures with a property token such as `R1`,
`diffusivity`, or `surface_density`.
"""
struct Property{name} end

const ALL_PROPERTIES = Dict{Symbol, Property}()

"""
    accumulate_volume(property) -> +/*/nothing

How this property accumulates its value across multiple enclosing volumes.

Returns nothing if enclosing volumes should be ignored.
"""
function accumulate_volume end

"""
    is_volume_property(property) -> bool

Whether the property is defined within a volume.
"""
function is_volume_property end

"""
    is_surface_property(property) -> bool

Whether the property is defined on the surface.
"""
function is_surface_property end

"""
    for_bound_pool(property) -> bool

Whether the property is defined for the bound pool
"""
function for_bound_pool end

"""
    for_free_pool(property) -> bool

Whether the property is defined for the free pool
"""
function for_free_pool end


for (name, accumulator, volume_property, free_pool, surface_property, bound_pool) in [
        (:R1, (+), true, true, true, true),
        (:R2, (+), true, true, true, true),
        (:off_resonance, (+), true, true, true, true),
        (:dwell_time_from_free, nothing, false, true, true, false),
        (:dwell_time_from_bound, nothing, false, false, true, true),
        (:free_exchange, (+), true, true, false, false),
        (:bound_exchange, nothing, false, false, true, true),
        (:diffusivity, (*), true, true, false, false),
        (:volume_density, (*), true, true, false, false),
        (:surface_density, nothing, false, false, true, true),
        (:permeability, nothing, false, true, true, false),
        (:surface_relaxivity, nothing, false, true, true, false),
]
    if volume_property && isnothing(accumulator)
        error("Volume properties need to define how they accumulate across volumes")
    end
    @eval const $name = Property{$(QuoteNode(name))}()
    @eval accumulate_volume(::Property{$(QuoteNode(name))}) = $accumulator
    @eval is_surface_property(::Property{$(QuoteNode(name))}) = $surface_property
    @eval is_volume_property(::Property{$(QuoteNode(name))}) = $volume_property
    @eval for_bound_pool(::Property{$(QuoteNode(name))}) = $bound_pool
    @eval for_free_pool(::Property{$(QuoteNode(name))}) = $free_pool
    ALL_PROPERTIES[name] = @eval $name
end

"""
    valid_value(property, value) -> Bool

Whether a base or local contribution is valid for this property. Unset values
(`nothing`) are allowed; arrays are checked elementwise. Callers are responsible
for reporting invalid values with the appropriate context.
"""
valid_value(::Property, value) = true
valid_value(property::Property, values::AbstractArray) =
    all(value -> valid_value(property, value), values)
valid_value(::Union{Property{:diffusivity}, Property{:volume_density}}, value::Real) =
    isfinite(value) && value >= 0

"""User-geometry field backing a property (distinct from its public name)."""
geometry_field_name(::Property{name}) where {name} = name
geometry_field_name(::Property{:diffusivity}) = :relative_diffusivity
geometry_field_name(::Union{Property{:dwell_time_from_free}, Property{:dwell_time_from_bound}}) = :dwell_time

"""Name used to store a converted property on fixed geometry."""
geometry_property_name(property::Property) = geometry_field_name(property)
geometry_property_name(::Property{:diffusivity}) = :diffusivity
geometry_property_name(::Property{:dwell_time_from_free}) = :dwell_time_from_free
geometry_property_name(::Property{:dwell_time_from_bound}) = :dwell_time_from_bound

"""Source-pool family for a geometry property in a volume or on a surface."""
function geometry_pool_family(property::Property, domain::Symbol)
    # Surface MRI parameters describe bound spins; volume MRI parameters can
    # contribute to either family.
    free = for_free_pool(property) && !(domain === :surface && is_volume_property(property))
    bound = for_bound_pool(property)
    free && bound ? :both : free ? :free : :bound
end

"""Destination-pool family, or nothing for a scalar-valued property."""
target_pool_family(::Property) = nothing
target_pool_family(::Property{:free_exchange}) = :free
target_pool_family(::Property{:bound_exchange}) = :bound
target_pool_family(::Property{:dwell_time_from_free}) = :bound
target_pool_family(::Property{:dwell_time_from_bound}) = :free

"""Logical leaf type, independent of which local values happen to be unset."""
function geometry_property_type(property::Property, pools::NamedTuple)
    target = target_pool_family(property)
    isnothing(target) && return Float64
    SVector{length(getproperty(pools, target)), Union{Nothing, Float64}}
end

"""
    gap_value(property, geometry)

Returns the property value for gaps, using the geometry's configured pool counts
to size pool-indexed values.
"""
function gap_value end

_gap_value(::Property, ::Val{Nf}, ::Val{Nb}) where {Nf, Nb} = 0.
_gap_value(::Property{:permeability}, ::Val{Nf}, ::Val{Nb}) where {Nf, Nb} = Inf
_gap_value(::Property{:dwell_time_from_free}, ::Val{Nf}, ::Val{Nb}) where {Nf, Nb} =
    zero(SVector{Nb, Float64})
_gap_value(::Property{:dwell_time_from_bound}, ::Val{Nf}, ::Val{Nb}) where {Nf, Nb} =
    zero(SVector{Nf, Float64})
_gap_value(::Property{:free_exchange}, ::Val{Nf}, ::Val{Nb}) where {Nf, Nb} =
    zero(SVector{Nf, Float64})
_gap_value(::Property{:bound_exchange}, ::Val{Nf}, ::Val{Nb}) where {Nf, Nb} =
    zero(SVector{Nb, Float64})

const _global_label_axes = (:cell, :compartment)
const _global_dwell_time_views = (:dwell_time_from_free, :dwell_time_from_bound)
const _global_exchange_pool_families = (
    free_exchange=(:free, :free),
    bound_exchange=(:bound, :bound),
    dwell_time=(:bound, :free),
)

"""Common parent to identify individual pools in a way transparent to the Julia compiler; `I` is the pool index."""
abstract type FixedPool{I} end

"""Return the family-local index of a fixed pool."""
pool_index(::FixedPool{I}) where {I} = I

"""Immutable free-pool data whose local index is encoded in its type."""
struct FixedFreePool{I} <: FixedPool{I} end

"""Immutable bound-pool data whose local index is encoded in its type."""
struct FixedBoundPool{I} <: FixedPool{I} end


"""
    GlobalProperties(; free=[:water], bound=[:membrane],
        cell=Symbol[], compartment=[:soma, :axon, :basal_dendrite, :apical_dendrite, :neurite, :process], max_layer=2)

Mutable, labeled multidimensional storage for global MRI and collision
properties. `free` and `bound` name the available pools in each family.
`cell` and `compartment` are ordered label axes; `nothing` is appended to each
and always sorts last. The `layer` axis contains `1:max_layer`, followed by
`nothing`; layer 1 is the innermost layer. Surface properties have an
`inner::Bool` axis fixed to `false` and `true`, except for permeability
which has to be identical on both sides.
Exchange properties have `pool` and `target_pool` axes
whose families depend on the exchange parameter.

Property values can be broadcast or assigned through named axes:

```julia
props.R1[cell=:neuron, pool=:water] = 0.3
props.R2 = 0.1
props[compartment=:axon] += (R1=0.1, R2=0.4)
props.R1[pool=:water] = (intracellular=0.3, extracellular=0.5)
props.R1[extracellular=true, pool=:water] = 0.5
props.R1[extracellular=false]
```

For volume properties, an assignment without `cell`, `compartment`, or `layer`
selectors affects both intracellular and extracellular spaces. Adding any of
those selectors limits the assignment to intracellular values. Extracellular
values have the same pool and target-pool axes as their intracellular
counterparts. Surface-only properties instead apply to both sides of a surface
unless selected with `inner`; they cannot be assigned to extracellular space.
A read of a volume property without spatial selectors returns a named tuple
with `intracellular` and `extracellular` entries.
`inner=true` and `inner=false` select the inner and outer surface sides,
respectively. (This axis is separate from the `extracellular` selector for
volume properties.)
"""
mutable struct GlobalProperties
    axes::NamedTuple
    values::Dict{Symbol, Any}
    extracellular::Dict{Symbol, Array{Float64}}
end

mutable struct GlobalPropertyValues
    volume::Union{Nothing, Array{Float64}}
    surface::Union{Nothing, Array{Float64}}
end

function _ordered_labels(values, axis::Symbol; include_nothing=true)
    labels = Symbol[]
    seen = Set{Symbol}()
    values isa Union{Symbol, AbstractString, Nothing} && (values = (values,))
    for value in values
        if isnothing(value)
            if include_nothing
                throw(ArgumentError("nothing should not be included in the $axis axis value list; it will be automatically appended at the end"))
            else
                throw(ArgumentError("nothing is not a valid value on the $axis axis"))
            end
        end
        value isa Symbol || value isa AbstractString || throw(ArgumentError(
            "labels on the $axis axis must be Symbols or Strings",
        ))
        label = value isa Symbol ? value : Symbol(value)
        label in seen && throw(ArgumentError(
            "duplicate label $(repr(label)) on the $axis axis",
        ))
        push!(seen, label)
        push!(labels, label)
    end
    include_nothing ? (labels..., nothing) : Tuple(labels)
end

const _global_property_defaults = (
    R1=0.,
    R2=0.,
    off_resonance=0.,
    dwell_time=Inf,
    free_exchange=0.,
    bound_exchange=0.,
    diffusivity=3.,
    volume_density=1.,
    surface_density=0.,
    permeability=0.,
    surface_relaxivity=0.,
)

function _initialize_global_property!(properties, name, value, context)
    property_values = getfield(properties, :values)[name]
    if context === :inside
        isnothing(property_values.volume) && throw(ArgumentError(
            "$name is not defined on volumes",
        ))
        _assign_selected!(property_values.volume, value)
        _assign_selected!(getfield(properties, :extracellular)[name], value)
    elseif context === :surface
        isnothing(property_values.surface) && throw(ArgumentError(
            "$name is not defined on surfaces",
        ))
        _assign_selected!(property_values.surface, value)
    else
        isnothing(property_values.volume) || _assign_selected!(
            property_values.volume, value,
        )
        isnothing(property_values.surface) || _assign_selected!(
            property_values.surface, value,
        )
        if !isnothing(property_values.volume)
            _assign_selected!(getfield(properties, :extracellular)[name], value)
        end
    end
    nothing
end

function GlobalProperties(;
    free=[:water],
    bound=[:membrane],
    cell=Symbol[],
    compartment=[:soma, :axon, :basal_dendrite, :apical_dendrite, :neurite, :process],
    max_layer=2,
    kwargs...,
)
    max_layer isa Integer && !(max_layer isa Bool) && max_layer >= 1 ||
        throw(ArgumentError(
        "max_layer must be a positive integer",
    ))
    max_layer = Int(max_layer)
    axes = (
        free=_ordered_labels(free, :free; include_nothing=false),
        bound=_ordered_labels(bound, :bound; include_nothing=false),
        cell=_ordered_labels(cell, :cell),
        compartment=_ordered_labels(compartment, :compartment),
        layer=(Tuple(1:max_layer)..., nothing),
    )
    duplicated_pools = intersect(axes.free, axes.bound)
    isempty(duplicated_pools) || throw(ArgumentError(
        "pool names must be unique across free and bound pools: $(collect(duplicated_pools))",
    ))
    values = Dict{Symbol, Any}()

    field_names = [filter(key -> !(key in _global_dwell_time_views),  keys(ALL_PROPERTIES))..., :dwell_time]
    for name in field_names
        if name in _global_dwell_time_views
            continue
        end
        if name == :dwell_time
            values[name] = GlobalPropertyValues(
                nothing,
                fill(_global_property_defaults.dwell_time, _property_shape(axes, name, :surface)),
            )
        else
            property = ALL_PROPERTIES[name]
            volume_values = is_volume_property(property) ?
                fill(
                    getproperty(_global_property_defaults, name),
                    _property_shape(axes, name, :volume),
                ) : nothing
            surface_values = is_surface_property(property) ?
                fill(
                    getproperty(_global_property_defaults, name),
                    _property_shape(axes, name, :surface),
                ) : nothing
            values[name] = GlobalPropertyValues(volume_values, surface_values)
        end
    end
    extracellular = Dict(
        name => fill(
            getproperty(_global_property_defaults, name),
            _extracellular_shape(axes, name),
        )
        for name in field_names
    )
    properties = GlobalProperties(axes, values, extracellular)
    for (key, value) in pairs(kwargs)
        key_string = String(key)
        name, context = if endswith(key_string, "_inside")
            (Symbol(chop(key_string; tail=7)), :inside)
        elseif endswith(key_string, "_surface")
            (Symbol(chop(key_string; tail=8)), :surface)
        else
            (key, :both)
        end
        haskey(values, name) || throw(ArgumentError(
            "unknown GlobalProperties keyword: $key",
        ))
        _initialize_global_property!(properties, name, value, context)
    end
    properties
end

const GlobalParameterLabel = Tuple{
    Union{Nothing, Symbol}, Union{Nothing, Symbol}, Union{Nothing, Int},
}

"""
    GlobalParameterTables

Pool-ordered, deduplicated parameter vectors built from the label combinations
used by a geometry for one pool family. `pool_names` stores the names on that
family's pool axis in index order. `surface_indices[key]` stores the
outer/inner table indices for `(cell, compartment, layer)`;
`volume_indices[key]` stores the volume table index.

Volume table indices are sorted, so that if a spin is inside multiple volumes, it should select the first one.
"""
struct GlobalParameterTables{Np, V, S}
    pool_names::SVector{Np, Symbol}
    volume::Vector{SVector{Np, V}}
    volume_indices::Dict{GlobalParameterLabel, Int}
    volume_labels::Vector{GlobalParameterLabel}
    surface::Vector{SVector{Np, S}}
    surface_indices::Dict{GlobalParameterLabel, Tuple{Int, Int}}
    extracellular::SVector{Np, V}
end

function _global_parameter_value(properties, name::Symbol; selectors...)
    getindex(getproperty(properties, name); selectors...)
end

function _global_extracellular_value(
    properties::GlobalProperties,
    name::Symbol;
    selectors...,
)
    axes = getfield(properties, :axes)
    valid_axes = _property_axes(name, :volume)
    indices = map(filter(axis -> axis in valid_axes, (:pool, :target_pool))) do axis
        label = getproperty((; selectors...), axis)
        labels = _property_axis_values(axes, name, axis)
        index = findfirst(isequal(label), labels)
        isnothing(index) && throw(ArgumentError(
            "label $(repr(label)) is not present on the $axis axis",
        ))
        index
    end
    getindex(getfield(properties, :extracellular)[name], indices...)
end

function _global_extracellular_parameters(
    properties::GlobalProperties,
    pool::Symbol,
    family::Symbol,
)
    base = (
        R1=_global_extracellular_value(properties, :R1; pool),
        R2=_global_extracellular_value(properties, :R2; pool),
        off_resonance=_global_extracellular_value(
            properties, :off_resonance; pool,
        ),
    )
    family === :bound && return base
    merge(base, (
        diffusivity=_global_extracellular_value(
            properties, :diffusivity; pool,
        ),
        volume_density=_global_extracellular_value(
            properties, :volume_density; pool,
        ),
        free_exchange=SVector{length(properties.axes.free), Float64}(
            ntuple(
                i -> _global_extracellular_value(
                    properties, :free_exchange;
                    pool, target_pool=properties.axes.free[i],
                ),
                length(properties.axes.free),
            ),
        ),
    ))
end

function _global_pool_parameters(
    properties::GlobalProperties,
    pool::Symbol,
    family::Symbol,
    cell,
    compartment,
    layer,
    context::Symbol;
    inner=nothing,
)
    selectors = (; pool, cell, compartment, layer)
    if context === :surface
        selectors = merge(selectors, (; inner))
    end
    base = (
        R1=_global_parameter_value(properties, :R1; selectors...),
        R2=_global_parameter_value(properties, :R2; selectors...),
        off_resonance=_global_parameter_value(
            properties, :off_resonance; selectors...,
        ),
    )
    if context === :volume
        family === :free || return base
        return merge(base, (
            diffusivity=_global_parameter_value(
                properties, :diffusivity; selectors...,
            ),
            volume_density=_global_parameter_value(
                properties, :volume_density; selectors...,
            ),
            free_exchange=SVector{length(properties.axes.free), Float64}(
                ntuple(
                    i -> _global_parameter_value(
                        properties, :free_exchange;
                        merge(selectors, (; target_pool=properties.axes.free[i]))...,
                    ),
                    length(properties.axes.free),
                ),
            ),
        ))
    elseif family === :free
        return merge(base, (
            permeability=_global_parameter_value(
                properties, :permeability; selectors...,
            ),
            surface_relaxivity=_global_parameter_value(
                properties, :surface_relaxivity; selectors...,
            ),
            dwell_time_from_free=SVector{length(properties.axes.bound), Float64}(
                ntuple(
                    i -> _global_parameter_value(
                        properties, :dwell_time;
                        merge(
                            selectors,
                            (; pool=properties.axes.bound[i], target_pool=pool),
                        )...,
                    ),
                    length(properties.axes.bound),
                ),
            ),
        ))
    end
    merge(base, (
        surface_density=_global_parameter_value(
            properties, :surface_density; selectors...,
        ),
        bound_exchange=SVector{length(properties.axes.bound), Float64}(
            ntuple(
                i -> _global_parameter_value(
                    properties, :bound_exchange;
                    merge(selectors, (; target_pool=properties.axes.bound[i]))...,
                ),
                length(properties.axes.bound),
            ),
        ),
        dwell_time_from_bound=SVector{length(properties.axes.free), Float64}(
            ntuple(
                i -> _global_parameter_value(
                    properties, :dwell_time;
                    merge(
                        selectors,
                        (; pool=pool, target_pool=properties.axes.free[i]),
                    )...,
                ),
                length(properties.axes.free),
            ),
        ),
    ))
end

function _label_key_order(axes, key::NTuple{3, Any})
    cell, compartment, layer = key
    (
        findfirst(isequal(cell), axes.cell),
        findfirst(isequal(compartment), axes.compartment),
        findfirst(isequal(layer), axes.layer),
    )
end

function _checked_label_keys(properties::GlobalProperties, labels, axis_names)
    axes = getfield(properties, :axes)
    keys = Set{NTuple{3, Any}}()
    for label in labels
        key = label isa NamedTuple ?
            (label.cell, label.compartment, label.layer) : Tuple(label)
        length(key) == 3 || throw(ArgumentError(
            "each label combination must contain (cell, compartment, layer)",
        ))
        normalized = (key[1], key[2], key[3])
        for (axis, value) in zip(axis_names, normalized)
            value in getproperty(axes, axis) || throw(ArgumentError(
                "label $(repr(value)) is not present on the $axis axis",
            ))
        end
        push!(keys, normalized)
    end
    sort!(collect(keys); by=key -> _label_key_order(axes, key))
end

function _intern_parameter_vector!(table, values)
    index = findfirst(existing -> isequal(existing, values), table)
    isnothing(index) || return index
    push!(table, values)
    length(table)
end

function _intern_ordered_parameter_vector!(table, values)
    if isempty(table) || !isequal(last(table), values)
        push!(table, values)
    end
    length(table)
end

function _empty_global_parameter_table(
    properties::GlobalProperties,
    pools,
    family::Symbol,
    context::Symbol,
)
    isempty(pools) && return SVector{0, Union{}}[]

    key = (
        first(properties.axes.cell),
        first(properties.axes.compartment),
        first(properties.axes.layer),
    )
    cell, compartment, layer = key
    parameters = [
        _global_pool_parameters(
            properties, pool, family, cell, compartment, layer, context;
            inner=false,
        ) for pool in pools
    ]
    row = SVector{length(pools)}(Tuple(parameters))
    typeof(row)[]
end

"""
    build_global_parameter_tables(properties, volume_labels, surface_labels)

Build separate free- and bound-pool lookup tables for the `(cell, compartment,
layer)` combinations present in a geometry. Labels must already exist in
`properties`; unused axis labels (including `nothing`) are omitted. Each
surface table stores values for both sides (`inner=false` and `inner=true`).
Extracellular values apply only to volume properties; surface properties are
defined on the two sides of an actual surface.
"""
function _build_global_parameter_tables(
    properties::GlobalProperties,
    family::Symbol,
    volume_keys,
    surface_keys,
)
    pools = getproperty(properties.axes, family)
    volume_candidates = [
        SVector{length(pools)}(Tuple([
            _global_pool_parameters(
                properties, pool, family, cell, compartment, layer, :volume,
            ) for pool in pools
        ])) for (cell, compartment, layer) in volume_keys
    ]
    volume_table = isempty(volume_candidates) ?
        _empty_global_parameter_table(properties, pools, family, :volume) :
        similar(volume_candidates, 0)
    volume_indices = Dict{GlobalParameterLabel, Int}()
    for ((cell, compartment, layer), parameters) in zip(
        volume_keys, volume_candidates,
    )
        volume_indices[(cell, compartment, layer)] =
            _intern_ordered_parameter_vector!(volume_table, parameters)
    end

    surface_candidates = [
        SVector{length(pools)}(Tuple([
            _global_pool_parameters(
                properties, pool, family, cell, compartment, layer,
                :surface; inner,
            ) for pool in pools
        ]))
        for (cell, compartment, layer) in surface_keys
        for inner in (false, true)
    ]
    surface_table = isempty(surface_candidates) ?
        _empty_global_parameter_table(properties, pools, family, :surface) :
        similar(surface_candidates, 0)
    surface_indices = Dict{GlobalParameterLabel, Tuple{Int, Int}}()
    for (i, (cell, compartment, layer)) in enumerate(surface_keys)
        indices = ntuple(2) do side
            parameters = surface_candidates[2(i - 1) + side]
            _intern_parameter_vector!(surface_table, parameters)
        end
        surface_indices[(cell, compartment, layer)] = indices
    end

    extracellular = SVector{length(pools)}(
        Tuple([
            _global_extracellular_parameters(properties, pool, family)
            for pool in pools
        ]),
    )
    GlobalParameterTables(
        SVector{length(pools), Symbol}(Tuple(pools)),
        volume_table,
        volume_indices,
        GlobalParameterLabel[volume_keys...],
        surface_table,
        surface_indices,
        extracellular,
    )
end

function build_global_parameter_tables(
    properties::GlobalProperties,
    volume_labels,
    surface_labels,
)
    for (name, property) in ALL_PROPERTIES
        storage_name = name in _global_dwell_time_views ? :dwell_time : name
        values = getfield(properties, :values)[storage_name]
        for value in (values.volume, values.surface,
                      getfield(properties, :extracellular)[storage_name])
            valid_value(property, value) || throw(ArgumentError(
                "invalid value for global property $name",
            ))
        end
    end
    axis_names = (:cell, :compartment, :layer)
    volume_keys = _checked_label_keys(properties, volume_labels, axis_names)
    surface_keys = _checked_label_keys(properties, surface_labels, axis_names)
    (
        free=_build_global_parameter_tables(
            properties, :free, volume_keys, surface_keys,
        ),
        bound=_build_global_parameter_tables(
            properties, :bound, volume_keys, surface_keys,
        ),
    )
end

function _pool_families(name::Symbol)
    if name == :dwell_time
        return false, true
    end
    has_free = for_free_pool(ALL_PROPERTIES[name])
    has_bound = for_bound_pool(ALL_PROPERTIES[name])
    has_free, has_bound
end

function _property_axis_values(axes::NamedTuple, name::Symbol, axis::Symbol)
    if axis === :pool
        free, bound = _pool_families(name)
        pools = free && bound ? (axes.free..., axes.bound...) :
                free ? axes.free : bound ? axes.bound : ()
        return pools
    elseif axis === :target_pool
        families = getproperty(_global_exchange_pool_families, name)
        return getproperty(axes, families[2])
    elseif axis === :layer
        return axes.layer
    elseif axis in _global_label_axes
        return getproperty(axes, axis)
    elseif axis === :inner
        return (false, true)
    end
    throw(ArgumentError("unknown property axis $axis for $name"))
end

function _property_axes(name::Symbol, context::Symbol)
    axes = (:pool, _global_label_axes..., :layer)
    haskey(_global_exchange_pool_families, name) &&
        (axes = (:pool, :target_pool, _global_label_axes..., :layer))
    context === :surface ? (axes..., :inner) : axes
end

function _property_shape(axes::NamedTuple, name::Symbol, context::Symbol)
    Tuple(
        length(_property_axis_values(axes, name, axis))
        for axis in _property_axes(name, context)
    )
end

function _extracellular_shape(axes::NamedTuple, name::Symbol)
    Tuple(
        length(_property_axis_values(axes, name, axis))
        for axis in (:pool, :target_pool) if
            axis === :pool || haskey(_global_exchange_pool_families, name)
    )
end

struct GlobalProperty
    owner::GlobalProperties
    name::Symbol
    selectors::NamedTuple
end
GlobalProperty(owner::GlobalProperties, name::Symbol) =
    GlobalProperty(owner, name, NamedTuple())

struct GlobalPropertiesSelection
    owner::GlobalProperties
    selectors::NamedTuple
end

struct GlobalPropertiesUpdate
    values::NamedTuple
end

function Base.getproperty(properties::GlobalProperties, name::Symbol)
    name in fieldnames(GlobalProperties) && return getfield(properties, name)
    haskey(getfield(properties, :values), name) || return getfield(properties, name)
    GlobalProperty(properties, name)
end

function Base.setproperty!(properties::GlobalProperties, name::Symbol, value)
    haskey(getfield(properties, :values), name) || return setfield!(properties, name, value)
    numeric_value = Float64(value)
    property_values = getfield(properties, :values)[name]
    isnothing(property_values.volume) || fill!(property_values.volume, numeric_value)
    isnothing(property_values.surface) || fill!(property_values.surface, numeric_value)
    fill!(getfield(properties, :extracellular)[name], numeric_value)
    nothing
end

function _axis_indices(
    properties::GlobalProperties,
    name::Symbol,
    context::Symbol,
    selectors::NamedTuple,
)
    valid_axes = _property_axes(name, context)
    unknown = setdiff(collect(keys(selectors)), collect(valid_axes))
    isempty(unknown) || throw(ArgumentError(
        "unsupported $(context) axes for $name: $(join(string.(unknown), ", "))",
    ))
    map(valid_axes) do axis
        if !hasproperty(selectors, axis)
            Colon()
        elseif axis === :inner
            label = getproperty(selectors, axis)
            label isa Bool || throw(ArgumentError("inner selector must be Bool"))
            label ? 2 : 1
        else
            label = getproperty(selectors, axis)
            labels = _property_axis_values(
                getfield(properties, :axes), name, axis,
            )
            index = findfirst(isequal(label), labels)
            isnothing(index) && throw(ArgumentError(
                "label $(repr(label)) is not present on the $axis axis",
            ))
            index
        end
    end
end

function _property_contexts(name::Symbol, selectors::NamedTuple; write=false)
    if name == :dwell_time
        return (:surface, )
    end
    property = ALL_PROPERTIES[name]
    has_volume = is_volume_property(property)
    has_surface = is_surface_property(property)
    if hasproperty(selectors, :inner)
        has_surface || throw(ArgumentError("$name is not a surface property"))
        return (:surface,)
    elseif write
        return Tuple(
            context for (context, present) in
                ((:volume, has_volume), (:surface, has_surface)) if present
        )
    elseif has_volume
        return (:volume,)
    elseif has_surface
        return (:surface,)
    end
    ()
end

_has_volume_context(name::Symbol) =
    name !== :dwell_time && haskey(ALL_PROPERTIES, name) &&
        is_volume_property(ALL_PROPERTIES[name])

function _validate_extracellular_selector(name::Symbol, selectors::NamedTuple)
    hasproperty(selectors, :extracellular) && !_has_volume_context(name) &&
        throw(ArgumentError(
            "$name is a surface property and cannot be assigned to extracellular space; " *
            "use an inner selector to choose a surface side",
        ))
    nothing
end

_merge_selectors(existing::NamedTuple, added::NamedTuple) =
    merge(existing, added)

function _property_selection(property::GlobalProperty, selectors::NamedTuple)
    selectors = _merge_selectors(property.selectors, selectors)
    _validate_extracellular_selector(property.name, selectors)
    has_location_selector = any(
        key -> key in (:cell, :compartment, :layer, :inner),
        keys(selectors),
    )
    if hasproperty(selectors, :extracellular)
        extracellular = selectors.extracellular
        extracellular isa Bool || throw(ArgumentError(
            "extracellular selector must be Bool",
        ))
        extracellular && has_location_selector && throw(ArgumentError(
            "extracellular=true cannot be combined with intracellular label or inner selectors",
        ))
        return extracellular ?
            _extracellular_selection(property.owner, property.name, selectors) :
            _intracellular_selection(property.owner, property.name, selectors)
    elseif !has_location_selector && _has_volume_context(property.name)
        return (
            intracellular=_intracellular_selection(
                property.owner, property.name, selectors,
            ),
            extracellular=_extracellular_selection(
                property.owner, property.name, selectors,
            ),
        )
    end
    _intracellular_selection(property.owner, property.name, selectors)
end

function _intracellular_selection(
    properties::GlobalProperties,
    name::Symbol,
    selectors::NamedTuple,
)
    hasproperty(selectors, :extracellular) &&
        (selectors = Base.structdiff(selectors, (; extracellular=nothing)))
    contexts = _property_contexts(name, selectors)
    isempty(contexts) && throw(ArgumentError("unknown property $name"))
    context = only(contexts)
    indices = _axis_indices(properties, name, context, selectors)
    data = getproperty(getfield(properties, :values)[name], context)
    getindex(data, indices...)
end

function _extracellular_indices(
    properties::GlobalProperties,
    name::Symbol,
    selectors::NamedTuple,
)
    valid_axes = _property_axes(name, :volume)
    allowed = (:pool, :target_pool, :extracellular)
    unknown = setdiff(collect(keys(selectors)), allowed)
    isempty(unknown) || throw(ArgumentError(
        "unsupported extracellular axes for $name: $(join(string.(unknown), ", "))",
    ))
    external_axes = Tuple(
        axis for axis in (:pool, :target_pool) if axis in valid_axes
    )
    map(external_axes) do axis
        if !hasproperty(selectors, axis)
            Colon()
        else
            label = getproperty(selectors, axis)
            labels = _property_axis_values(getfield(properties, :axes), name, axis)
            index = findfirst(isequal(label), labels)
            isnothing(index) && throw(ArgumentError(
                "label $(repr(label)) is not present on the $axis axis",
            ))
            index
        end
    end
end

function _extracellular_selection(
    properties::GlobalProperties,
    name::Symbol,
    selectors::NamedTuple,
)
    indices = _extracellular_indices(properties, name, selectors)
    getindex(getfield(properties, :extracellular)[name], indices...)
end

Base.getindex(property::GlobalProperty; selectors...) =
    _property_selection(property, (; selectors...))

function _assign_selected!(view, value)
    if value isa Number
        view .= Float64(value)
    else
        view .= value
    end
    nothing
end

function _set_property_selection!(property::GlobalProperty, value, selectors::NamedTuple)
    selectors = _merge_selectors(property.selectors, selectors)
    _validate_extracellular_selector(property.name, selectors)
    property.name === :permeability && hasproperty(selectors, :inner) &&
        throw(ArgumentError(
            "permeability cannot be updated for only one surface side",
        ))
    value isa NamedTuple && !_has_volume_context(property.name) &&
        throw(ArgumentError(
            "paired intracellular/extracellular values are not valid for " *
            "surface-only property $(property.name); use inner selectors",
        ))
    has_location_selector = any(
        key -> key in (:cell, :compartment, :layer, :inner),
        keys(selectors),
    )
    selected_location = get(selectors, :extracellular, nothing)
    !isnothing(selected_location) && !(selected_location isa Bool) &&
        throw(ArgumentError("extracellular selector must be Bool"))

    if has_location_selector && selected_location === true
        throw(ArgumentError(
            "extracellular=true cannot be combined with intracellular label or inner selectors",
        ))
    end

    write_intracellular = selected_location !== true
    write_extracellular = if !_has_volume_context(property.name)
        false
    elseif !isnothing(selected_location)
        selected_location
    else
        !has_location_selector
    end

    intracellular_value = value
    extracellular_value = value
    if value isa NamedTuple
        (has_location_selector || !isnothing(selected_location)) &&
            throw(ArgumentError(
                "paired assignments require an unqualified intracellular/extracellular selection",
            ))
        keys(value) == (:intracellular, :extracellular) ||
            throw(ArgumentError(
                "paired assignments must have intracellular and extracellular fields",
            ))
        intracellular_value = value.intracellular
        extracellular_value = value.extracellular
        write_intracellular = selected_location === true ? false : true
        write_extracellular = selected_location === false ? false : true
    end

    if write_intracellular
        intracellular_selectors = hasproperty(selectors, :extracellular) ?
            Base.structdiff(selectors, (; extracellular=nothing)) : selectors
        contexts = _property_contexts(
            property.name, intracellular_selectors; write=true,
        )
        for context in contexts
            indices = _axis_indices(
                property.owner, property.name, context, intracellular_selectors,
            )
            data = getproperty(
                getfield(property.owner, :values)[property.name], context,
            )
            _assign_selected!(view(data, indices...), intracellular_value)
        end
    end
    if write_extracellular
        indices = _extracellular_indices(property.owner, property.name, selectors)
        data = getfield(property.owner, :extracellular)[property.name]
        _assign_selected!(view(data, indices...), extracellular_value)
    end
    property
end

function _add_selected!(view, value)
    if value isa Number
        view .+= Float64(value)
    else
        view .+= value
    end
    nothing
end

function _add_property_selection!(property::GlobalProperty, value, selectors::NamedTuple)
    selectors = _merge_selectors(property.selectors, selectors)
    _validate_extracellular_selector(property.name, selectors)
    property.name === :permeability && hasproperty(selectors, :inner) &&
        throw(ArgumentError(
            "permeability cannot be updated for only one surface side",
        ))
    value isa NamedTuple && !_has_volume_context(property.name) &&
        throw(ArgumentError(
            "paired intracellular/extracellular increments are not valid for " *
            "surface-only property $(property.name); use inner selectors",
        ))
    has_location_selector = any(
        key -> key in (:cell, :compartment, :layer, :inner),
        keys(selectors),
    )
    selected_location = get(selectors, :extracellular, nothing)
    !isnothing(selected_location) && !(selected_location isa Bool) &&
        throw(ArgumentError("extracellular selector must be Bool"))
    has_location_selector && selected_location === true &&
        throw(ArgumentError(
            "extracellular=true cannot be combined with intracellular label or inner selectors",
        ))

    intracellular_value = value
    extracellular_value = value
    if value isa NamedTuple
        (has_location_selector || !isnothing(selected_location)) &&
            throw(ArgumentError(
                "paired increments require an unqualified intracellular/extracellular selection",
            ))
        keys(value) == (:intracellular, :extracellular) ||
            throw(ArgumentError(
                "paired increments must have intracellular and extracellular fields",
            ))
        intracellular_value = value.intracellular
        extracellular_value = value.extracellular
    end

    write_intracellular = selected_location !== true
    write_extracellular = _has_volume_context(property.name) &&
        (!isnothing(selected_location) ? selected_location : !has_location_selector)
    intracellular_selectors = hasproperty(selectors, :extracellular) ?
        Base.structdiff(selectors, (; extracellular=nothing)) : selectors

    if write_intracellular
        for context in _property_contexts(
            property.name, intracellular_selectors; write=true,
        )
            indices = _axis_indices(
                property.owner, property.name, context, intracellular_selectors,
            )
            data = getproperty(
                getfield(property.owner, :values)[property.name], context,
            )
            _add_selected!(view(data, indices...), intracellular_value)
        end
    end
    if write_extracellular
        indices = _extracellular_indices(
            property.owner, property.name, selectors,
        )
        data = getfield(property.owner, :extracellular)[property.name]
        _add_selected!(view(data, indices...), extracellular_value)
    end
    property
end

Base.:+(
    values::NamedTuple{(:intracellular, :extracellular)},
    increment::Number,
) = (
    intracellular=values.intracellular .+ increment,
    extracellular=values.extracellular .+ increment,
)

Base.:+(
    values::NamedTuple{(:intracellular, :extracellular)},
    increments::NamedTuple{(:intracellular, :extracellular)},
) = (
    intracellular=values.intracellular .+ increments.intracellular,
    extracellular=values.extracellular .+ increments.extracellular,
)

Base.setindex!(property::GlobalProperty, value; selectors...) =
    _set_property_selection!(property, value, (; selectors...))

Base.getindex(properties::GlobalProperties; selectors...) =
    GlobalPropertiesSelection(properties, (; selectors...))

function Base.setindex!(properties::GlobalProperties, values::NamedTuple; selectors...)
    selection = (; selectors...)
    for (name, value) in pairs(values)
        haskey(getfield(properties, :values), name) || throw(ArgumentError(
            "unknown global property: $name",
        ))
        _set_property_selection!(GlobalProperty(properties, name), value, selection)
    end
    values
end

Base.:+(::GlobalPropertiesSelection, values::NamedTuple) =
    GlobalPropertiesUpdate(values)

function Base.setindex!(
    properties::GlobalProperties,
    update::GlobalPropertiesUpdate;
    selectors...,
)
    selection = (; selectors...)
    for (name, value) in pairs(update.values)
        haskey(getfield(properties, :values), name) || throw(ArgumentError(
            "unknown global property: $name",
        ))
        _add_property_selection!(GlobalProperty(properties, name), value, selection)
    end
    update
end

function Base.getproperty(selection::GlobalPropertiesSelection, name::Symbol)
    name in fieldnames(GlobalPropertiesSelection) && return getfield(selection, name)
    haskey(getfield(getfield(selection, :owner), :values), name) ||
        return getfield(selection, name)
    GlobalProperty(
        getfield(selection, :owner),
        name,
        getfield(selection, :selectors),
    )
end

function Base.setproperty!(selection::GlobalPropertiesSelection, name::Symbol, value)
    haskey(getfield(getfield(selection, :owner), :values), name) ||
        return setfield!(selection, name, value)
    _set_property_selection!(
        GlobalProperty(
            getfield(selection, :owner),
            name,
            getfield(selection, :selectors),
        ),
        value,
        NamedTuple(),
    )
    value
end

function _display_property_array(
    property::GlobalProperty,
    context::Symbol,
)
    selectors = property.selectors
    axes = _property_axes(property.name, context)
    indices = _axis_indices(property.owner, property.name, context, selectors)
    source = getproperty(getfield(property.owner, :values)[property.name], context)
    data = getindex(source, indices...)
    remaining_axes = Symbol[
        axis for (axis, index) in zip(axes, indices) if index isa Colon
    ]
    remaining_values = [
        _property_axis_values(getfield(property.owner, :axes), property.name, axis)
        for axis in remaining_axes
    ]
    data, remaining_axes, remaining_values
end

function _collapse_constant_axes(data, axis_names, axis_values)
    data isa Number && return data, Symbol[], Vector{Any}[]
    for dimension in reverse(1:ndims(data))
        first_slice = selectdim(data, dimension, first(axes(data, dimension)))
        if all(
            index -> isequal(
                selectdim(data, dimension, index),
                first_slice,
            ),
            axes(data, dimension),
        )
            data = first_slice
            deleteat!(axis_names, dimension)
            deleteat!(axis_values, dimension)
        end
    end
    ndims(data) == 0 ? data[] : data, axis_names, axis_values
end

function _is_default_value(value)
    value isa Number && return iszero(value)
    all(iszero, value)
end

function _show_axis_label(io::IO, name::Symbol, value)
    print(io, name, "=", repr(value))
end

function _show_property_values(
    io::IO,
    property::GlobalProperty;
    include_defaults::Bool,
    max_rows::Int=20,
)
    selectors = property.selectors
    extracellular_selector = hasproperty(selectors, :extracellular) ?
        selectors.extracellular : nothing
    has_location_selector = any(
        key -> key in (:cell, :compartment, :layer, :inner),
        keys(selectors),
    )
    hasproperty(selectors, :extracellular) &&
        (selectors = Base.structdiff(selectors, (; extracellular=nothing)))
    display_property = GlobalProperty(property.owner, property.name, selectors)
    contexts = if extracellular_selector === true
        ()
    elseif hasproperty(selectors, :inner)
        (:surface,)
    else
        values = getfield(property.owner, :values)[property.name]
        Tuple(
            context for (context, data) in
                ((:volume, values.volume), (:surface, values.surface))
            if !isnothing(data)
        )
    end
    values = getfield(property.owner, :values)[property.name]
    any_printed = false
    for context in contexts
        data = getproperty(values, context)
        isnothing(data) && continue
        selected, axis_names, axis_values =
            _display_property_array(display_property, context)
        !include_defaults && _is_default_value(selected) && continue
        selected, axis_names, axis_values =
            _collapse_constant_axes(selected, axis_names, axis_values)
        any_printed = true
        print(io, "  ", property.name, ".", context)
        if selected isa Number
            println(io, " = ", selected)
            continue
        end
        println(io, "[", join(string.(axis_names), ", "), "] =")
        count = 0
        total = length(selected)
        for index in CartesianIndices(selected)
            count += 1
            if count > max_rows
                println(io, "    … ", total - max_rows, " more values")
                break
            end
            labels = Tuple(axis_values[dimension][index[dimension]] for
                           dimension in eachindex(axis_names))
            print(io, "    ")
            for (dimension, name) in enumerate(axis_names)
                dimension > 1 && print(io, ", ")
                _show_axis_label(io, name, labels[dimension])
            end
            println(io, " => ", selected[index])
        end
    end

    show_extracellular = extracellular_selector === true ||
        (isnothing(extracellular_selector) && !has_location_selector)
    if show_extracellular
        extracellular = _extracellular_selection(
            property.owner, property.name, selectors,
        )
        if include_defaults || !_is_default_value(extracellular)
            extracellular_axes = Symbol[
                axis for axis in (:pool, :target_pool)
                if axis in _property_axes(property.name, :volume) &&
                    !hasproperty(selectors, axis)
            ]
            extracellular_values = [
                _property_axis_values(
                    getfield(property.owner, :axes), property.name, axis,
                ) for axis in extracellular_axes
            ]
            print(io, "  ", property.name, ".extracellular")
            if extracellular isa Number
                println(io, " = ", extracellular)
            else
                println(io, "[", join(string.(extracellular_axes), ", "), "] =")
                for index in CartesianIndices(extracellular)
                    labels = Tuple(
                        extracellular_values[dimension][index[dimension]]
                        for dimension in eachindex(extracellular_axes)
                    )
                    print(io, "    ")
                    for (dimension, name) in enumerate(extracellular_axes)
                        dimension > 1 && print(io, ", ")
                        _show_axis_label(io, name, labels[dimension])
                    end
                    println(io, " => ", extracellular[index])
                end
            end
            any_printed = true
        end
    end
    any_printed
end

function _supports_global_selection(
    properties::GlobalProperties,
    name::Symbol,
    selectors::NamedTuple,
)
    explicit_extracellular = hasproperty(selectors, :extracellular)
    extracellular = explicit_extracellular ? selectors.extracellular : false
    explicit_extracellular && !(extracellular isa Bool) && return false
    has_spatial_selector = any(
        key -> key in (:cell, :compartment, :layer, :inner),
        keys(selectors),
    )
    if explicit_extracellular && extracellular && has_spatial_selector
        return false
    end
    if explicit_extracellular && extracellular
        selectors = Base.structdiff(selectors, (; extracellular=nothing))
        valid_axes = Tuple(
            axis for axis in (:pool, :target_pool)
            if axis in _property_axes(name, :volume)
        )
        return all(key -> key in valid_axes, keys(selectors)) &&
            all(
                pair -> begin
                    axis, label = pair
                    label in _property_axis_values(
                        getfield(properties, :axes), name, axis,
                    )
                end,
                pairs(selectors),
            )
    end
    explicit_extracellular &&
        (selectors = Base.structdiff(selectors, (; extracellular=nothing)))
    if name == :dwell_time
        contexts = (:surface,)
    else
        property = ALL_PROPERTIES[name]
        contexts = if hasproperty(selectors, :inner)
            is_surface_property(property) ? (:surface,) : ()
        else
            Tuple(
                context for (context, present) in
                    ((:volume, is_volume_property(property)),
                     (:surface, is_surface_property(property))) if present
            )
        end
    end
    for context in contexts
        axes = _property_axes(name, context)
        all(key -> key in axes, keys(selectors)) || continue
        all(
            pair -> begin
                axis, label = pair
                axis === :inner ? label isa Bool :
                    label in _property_axis_values(
                        getfield(properties, :axes), name, axis,
                    )
            end,
            pairs(selectors),
        ) && return true
    end
    false
end

function _show_global_properties(
    io::IO,
    properties::GlobalProperties;
    selectors::NamedTuple=NamedTuple(),
    only_property::Union{Nothing, Symbol}=nothing,
    include_defaults::Bool=false,
)
    if isnothing(only_property)
        print(io, "GlobalProperties")
        !isempty(selectors) && print(io, "(", join(
            ("$key=$(repr(value))" for (key, value) in pairs(selectors)), ", ",
        ), ")")
        println(io)
    else
        print(io, "GlobalProperties")
        !isempty(selectors) && print(io, "(", join(
            ("$key=$(repr(value))" for (key, value) in pairs(selectors)), ", ",
        ), ")")
        println(io, ".", only_property)
    end

    property_names = isnothing(only_property) ?
        collect(keys(properties.values)) : [only_property]
    any_printed = false
    for name in property_names
        haskey(properties.values, name) || continue
        _supports_global_selection(properties, name, selectors) || continue
        property = GlobalProperty(properties, name, selectors)
        any_printed |= _show_property_values(
            io, property; include_defaults=include_defaults,
        )
    end
    any_printed || println(io, "  (no non-default values)")
    nothing
end

Base.show(io::IO, properties::GlobalProperties) =
    print(io, "GlobalProperties(", join(string.(keys(getfield(properties, :axes))), ", "), ")")

Base.show(io::IO, property::GlobalProperty) =
    print(io, "GlobalProperties.", property.name)

Base.show(io::IO, selection::GlobalPropertiesSelection) =
    print(io, "GlobalProperties view ", repr(selection.selectors))

Base.show(io::IO, ::MIME"text/plain", properties::GlobalProperties) =
    _show_global_properties(io, properties)

Base.show(io::IO, ::MIME"text/plain", property::GlobalProperty) =
    _show_global_properties(
        io, property.owner; selectors=property.selectors,
        only_property=property.name, include_defaults=true,
    )

Base.show(io::IO, ::MIME"text/plain", selection::GlobalPropertiesSelection) =
    _show_global_properties(
        io, selection.owner; selectors=selection.selectors,
    )

end
