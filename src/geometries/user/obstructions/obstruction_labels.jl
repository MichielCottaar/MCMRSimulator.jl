"""
SWC type names used to label geometry obstructions.

Labels are plain `Symbol`s. SWC type IDs 0–7 map to their standard names;
IDs greater than 7 map to `:custom_N`, preserving the numeric ID.
"""
module ObstructionLabels

export obstruction_label, swc_type_id, is_obstruction_label, SWC_TYPE_NAMES

const SWC_TYPE_NAMES = (
    :undefined,            # 0
    :soma,                 # 1
    :axon,                 # 2
    :basal_dendrite,       # 3
    :apical_dendrite,      # 4
    :custom,               # 5
    :unspecified_neurite,  # 6
    :glia_processes,        # 7
)

"""
    obstruction_label(type_id::Integer) -> Symbol
    obstruction_label(label::Symbol) -> Symbol

Convert an SWC type ID to its label, or validate and return an existing label.
IDs greater than 7 become `:custom_N`. Valid symbols are the standard SWC
labels or canonical `:custom_N` labels with N greater than 7.
"""
function obstruction_label(type_id::Integer)
    type_id >= 0 || throw(ArgumentError(
        "SWC type ID must be nonnegative, got $type_id",
    ))
    type_id <= 7 && return SWC_TYPE_NAMES[Int(type_id) + 1]
    type_id <= typemax(Int) || throw(ArgumentError(
        "SWC type ID is too large to represent: $type_id",
    ))
    Symbol("custom_", string(type_id))
end

function obstruction_label(label::Symbol)
    is_obstruction_label(label) || throw(ArgumentError(
        "unsupported obstruction label $label; expected an SWC label or :custom_N with N > 7",
    ))
    label
end

obstruction_label(label::AbstractString) = obstruction_label(Symbol(label))

obstruction_label(label) = throw(ArgumentError(
    "obstruction labels must be SWC type IDs or label names, got $(typeof(label))",
))

"""
    swc_type_id(label::Symbol) -> Union{Nothing, Int}

Return the SWC type ID represented by a valid label. Return `nothing` for a
symbol that is not a valid SWC label.
"""
function swc_type_id(label::Symbol)
    index = findfirst(==(label), SWC_TYPE_NAMES)
    isnothing(index) && return _custom_type_id(label)
    index - 1
end

function _custom_type_id(label::Symbol)
    matched = match(r"^custom_([1-9][0-9]*)$", String(label))
    isnothing(matched) && return nothing
    type_id = tryparse(Int, matched.captures[1])
    isnothing(type_id) || type_id <= 7 ? nothing : type_id
end

"""Whether `label` is a supported SWC obstruction label."""
is_obstruction_label(label::Symbol) = !isnothing(swc_type_id(label))
is_obstruction_label(label) = false

end
