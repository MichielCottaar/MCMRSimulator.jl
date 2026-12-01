"""
Defines the properties of a certain geometry type.

Types:
- `ObstructionType`

Functions:
- `fields`
- `key_value_pairs`
"""
module ObstructionTypes

import StaticArrays: MVector, SMatrix
import LinearAlgebra: I
import ..Fields: Field, FieldCategory, field_value_name, property_fields, FieldValue

"""
Defines individual obstruction types
"""
struct ObstructionType{N}
    singular :: Symbol
    plural :: Symbol
    ndim :: Int
    surfaces :: Vector{Symbol}
    volumes :: Vector{Symbol}
    group_volumes :: Bool
    extra_fields :: Vector{Field}
    include_shift :: Bool
end

function ObstructionType(singular::Symbol; plural=nothing, ndim=3, surfaces=[:surface], volumes=[:inside], group_volumes=false, fields=Field[], include_shift=true)
    if isnothing(plural)
        plural = Symbol(String(singular) * "s")
    end
    ObstructionType{plural}(singular, plural, ndim, surfaces, volumes, group_volumes, fields, include_shift)
end

function Base.show(io::IO, field::ObstructionType)
    print(io, String(field.singular))
end

function fields(ot::ObstructionType)
    position_type = ot.ndim == 1 ? Float64 : MVector{ot.ndim, Float64}
    default_rotation = SMatrix{3, ot.ndim}(I(3)[:, 1:ot.ndim])
    fields = [
        ot.extra_fields...,
        Field{SMatrix{3, ot.ndim, Float64, 3 * ot.ndim}}(:rotation, "Rotation applied to all obstructions in group. Can be set to a matrix or one of :x, :y, or, :z (see [`MCMRSimulator.get_rotation`](@ref MCMRSimulator.Methods.get_rotation)).", default_rotation, only_group=true, required=true),
        Field{MVector{ot.ndim, Float64}}(:repeats, "Length scale on which the obstructions are repeated (um).", only_group=true),
        Field{Float64}(:grid_resolution, "Resolution of the grid that the volume is split up into (um). Defaults to roughly one grid element per obstruction.", only_group=true),
        Field{Symbol}(:cell, "Cell type that this obstruction represents (e.g., :astrocyte, :pyramidal_neuron). Can be used to assign MRI parameters through `GlobalProperties`."; only_group=true),
        Field{Symbol}(:compartment, "Compartment type for each element in this cell (e.g., :axon, :soma). Can be used to assign MRI parameters through `GlobalProperties`."),
        property_fields...,
    ]
    if ot.include_shift
        push!(fields, Field{position_type}(:position, "Spatial offset of obstruction from origin.", zero(position_type), required=true))
    end

     fields = filter(f -> (
        ~(f.per_surface || f.per_volume) ||
        (f.per_surface && !isempty(ot.surfaces)) ||
        (f.per_volume && !isempty(ot.volumes))
        ), fields)
    sort!(fields, by=f -> ~f.required)
    return fields
end

function _category_aliases(field::Field, category::FieldCategory)
    canonical_name = field_value_name(field, category)
    names = Symbol[canonical_name]
    # Keep the region-first spelling as a convenient synonym for the new name.
    scope_is_explicit = field.per_surface && field.per_volume &&
        !(category.region in (:surface, :inside))
    if !scope_is_explicit
        push!(names, Symbol(String(category.region), "_", String(field.name)))
    end
    # Preserve the old scope-bearing forms when the region was previously part
    # of a category such as `inner_surface` or `inner_volume`.
    if !(category.region in (:surface, :inside))
        legacy_category = Symbol(String(category.region), "_", String(category.scope))
        push!(names, Symbol(String(field.name), "_", String(legacy_category)))
        push!(names, Symbol(String(legacy_category), "_", String(field.name)))
    end
    unique(names)
end

"""
    key_value_pairs(obstruction_type, n_obstructions)

Defines a mapping from symbols to [`FieldValue`](@ref) objects.

Returns a type with:
- a sub-set of symbols that are enough to set all unique field values.
- a mapping from symbols to field values.
"""
function key_value_pairs(field::Field, ot::ObstructionType, n_obstructions=0)
    D = Dict{Symbol, FieldValue}
    if ~field.per_surface && ~field.per_volume
        return [field.name], D(field.name => FieldValue(field, n_obstructions))
    end
    categories = FieldCategory[]
    if field.per_surface
        append!(categories, (FieldCategory(:surface, region) for region in ot.surfaces))
    end
    if field.per_volume
        append!(categories, (FieldCategory(:volume, region) for region in ot.volumes))
    end
    if isempty(categories)
        return Symbol[], D()
    end

    values = [FieldValue(field, n_obstructions, category) for category in categories]
    unique_names = length(categories) == 1 ? [field.name] :
        [field_value_name(field, category) for category in categories]
    mapping = D()
    length(categories) == 1 && (mapping[field.name] = first(values))
    for (category, value) in zip(categories, values)
        for name in _category_aliases(field, category)
            mapping[name] = value
        end
    end
    unique_names, mapping
end

function key_value_pairs(fields::Vector{<:Field}, ot::ObstructionType, n_obstructions=0)
    (unique_keys, mapping) = zip([
        key_value_pairs(f, ot, n_obstructions) for f in fields
    ]...)

    return vcat(unique_keys...), mergewith((a, b) -> error("Duplicate field name found"), mapping...)
end

function key_value_pairs(ot::ObstructionType, n_obstructions=0)
    return key_value_pairs(fields(ot), ot, n_obstructions)
end

end
