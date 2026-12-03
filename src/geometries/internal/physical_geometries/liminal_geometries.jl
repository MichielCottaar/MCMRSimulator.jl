"""Physical geometry for a collection of independently placed cell templates."""
module LiminalGeometries

import StaticArrays: SVector, SMatrix
import LinearAlgebra: norm, ⋅, Symmetric, eigen, Diagonal
import Random: rand, randperm, default_rng
import Distributions: Poisson
import SphericalHarmonics
import ..PhysicalGeometries: PhysicalGeometry, child_type, has_inside, has_single_inside,
    get_intersection_params_requires_inside, inside_indices_eltype, intersection_type,
    inside_indices, find_intersection, find_intersection_requires_inside, get_child,
    volume_sampling, inside_sampling, random_surface_positions, bound_intersection_type,
    _merge_types, InternalBoundingBox, get_intersection_params, to_inside_index, to_property_index,
    projected_surface_area, normal_second_moment, inverse_mean_free_path, _geometry_mesh,
    distance_to_surface, size_scale, is_liminal
import ..MonteCarloMeasures: estimate_volume, estimate_surface, SurfaceEstimate
import ..PhysicalGeometries: leaf_bounding_boxes
import ..PhysicalGeometries: contains_mesh
import ..PhysicalGeometries: simplify, rewrap, finalise!
import ..PhysicalGeometries: all_property_indices
import ..Groups: GeometryTuple
import ..Groups: inside_indices_for_any_type, _append_type
import ..Transformations: Shift
import ...InsideViews: InsideView, child_view
import ...InternalBoundingBoxes
import ....BoundingBoxes: BoundingBoxNotSupported
import ...Properties: GeometryProperties, GeometryLeafProperties

export FixedLiminalGeometry, OuterSurfaceSampling, SphericalSurfaceArea, normal_second_moment, sample!

const SPHERICAL_SURFACE_AREA_SAMPLE_COUNT = 100_000

struct SphericalSurfaceArea{C}
    degree::Int
    coefficients::Vector{Float64}
    normal_second_moment_coefficients::Vector{Float64}
    legendre_coefficients::C
end

function _tortuosity_transforms(normals, strength)
    normal_tensor = zeros(Float64, 3, 3)
    for normal in normals
        unit_normal = normal / norm(normal)
        normal_tensor .+= unit_normal * unit_normal'
    end
    normal_tensor ./= length(normals)
    normal_tensor = SMatrix{3, 3, Float64, 9}(normal_tensor)
    decomposition = eigen(Symmetric(normal_tensor))
    factors = 1 .- strength .* decomposition.values
    # Permit rounding error at the positive-semidefinite boundary.
    minimum(factors) >= -16eps(Float64) ||
        throw(ArgumentError("tortuosity_strength produces a tortuosity tensor that is not positive semidefinite"))
    factors = max.(factors, 0.)
    transform = SMatrix{3, 3, Float64, 9}(
        decomposition.vectors * Diagonal(sqrt.(factors)) * decomposition.vectors',
    )
    inverse_transform = SMatrix{3, 3, Float64, 9}(
        decomposition.vectors * Diagonal(map(factor -> iszero(factor) ? 0. : inv(sqrt(factor)), factors)) * decomposition.vectors',
    )
    normal_tensor, transform, inverse_transform
end

function _abs_dot_legendre_coefficients(degree::Int)
    polynomials = [Float64[1.]]
    degree == 0 && return [1.]
    push!(polynomials, Float64[0., 1.])
    for l in 2:degree
        polynomial = zeros(Float64, l + 1)
        for power in eachindex(polynomial)
            power > 1 && (polynomial[power] += (2l - 1) * polynomials[l][power - 1])
            power <= l - 1 && (polynomial[power] -= (l - 1) * polynomials[l - 1][power])
            polynomial[power] /= l
        end
        push!(polynomials, polynomial)
    end
    coefficients = zeros(Float64, degree + 1)
    for l in 0:2:degree
        coefficients[l + 1] = 2 * sum(
            coefficient / (power + 1)
            for (power, coefficient) in enumerate(polynomials[l + 1])
        )
    end
    coefficients
end

function _negative_cubed_dot_legendre_coefficients(degree::Int)
    polynomials = [Float64[1.]]
    degree == 0 || push!(polynomials, Float64[0., 1.])
    for l in 2:degree
        polynomial = zeros(Float64, l + 1)
        for power in eachindex(polynomial)
            power > 1 && (polynomial[power] += (2l - 1) * polynomials[l][power - 1])
            power <= l - 1 && (polynomial[power] -= (l - 1) * polynomials[l - 1][power])
            polynomial[power] /= l
        end
        push!(polynomials, polynomial)
    end
    [
        2 * (-1)^(l - 1) *
        sum(coefficient / (power + 3) for (power, coefficient) in enumerate(polynomial))
        for (l, polynomial) in enumerate(polynomials)
    ]
end

function SphericalSurfaceArea(
    normals::AbstractVector{<:SVector{3, <:Real}};
    degree::Integer=8,
    sample_weight::Real=1.,
)
    degree >= 0 || throw(ArgumentError("degree must be non-negative"))
    isfinite(sample_weight) || throw(ArgumentError("sample weight must be finite"))
    degree = Int(degree)
    legendre_coefficients = SphericalHarmonics.compute_coefficients(Float64, degree)
    legendre_polynomials = SphericalHarmonics.allocate_p(Float64, degree)
    harmonics = SphericalHarmonics.allocate_y(
        Float64,
        degree,
        SphericalHarmonics.FullRange,
    )
    coefficients = zeros(Float64, (degree + 1)^2)
    normal_second_moment_coefficients = zeros(Float64, (degree + 1)^2)
    kernel_coefficients = _abs_dot_legendre_coefficients(degree)
    normal_second_moment_kernel_coefficients =
        _negative_cubed_dot_legendre_coefficients(degree)
    for normal in normals
        radius = norm(normal)
        iszero(radius) && throw(ArgumentError("normals must be non-zero"))
        unit_normal = normal / radius
        θ = acos(unit_normal[3])
        ϕ = atan(unit_normal[2], unit_normal[1])
        SphericalHarmonics.computePlmcostheta!(
            legendre_polynomials,
            θ,
            degree,
            legendre_coefficients,
        )
        SphericalHarmonics.computeYlm!(
            harmonics,
            legendre_polynomials,
            θ,
            ϕ,
            degree,
            nothing,
            SphericalHarmonics.FullRange,
            SphericalHarmonics.RealHarmonics(),
        )
        for l in 0:degree
            factor = π * kernel_coefficients[l + 1] * sample_weight
            normal_second_moment_factor =
                π * normal_second_moment_kernel_coefficients[l + 1] * sample_weight
            offset = l^2
            for mode in 1:(2l + 1)
                coefficients[offset + mode] += factor * harmonics[offset + mode]
                normal_second_moment_coefficients[offset + mode] +=
                    normal_second_moment_factor * harmonics[offset + mode]
            end
        end
    end
    SphericalSurfaceArea(
        degree,
        coefficients,
        normal_second_moment_coefficients,
        legendre_coefficients,
    )
end

function projected_surface_area(
    surface_area::SphericalSurfaceArea,
    direction::SVector{3, <:Real},
)
    radius = norm(direction)
    iszero(radius) && throw(ArgumentError("direction must be non-zero"))
    unit_direction = direction / radius
    θ = acos(unit_direction[3])
    ϕ = atan(unit_direction[2], unit_direction[1])
    legendre_polynomials = SphericalHarmonics.allocate_p(Float64, surface_area.degree)
    SphericalHarmonics.computePlmcostheta!(
        legendre_polynomials,
        θ,
        surface_area.degree,
        surface_area.legendre_coefficients,
    )
    harmonics = SphericalHarmonics.allocate_y(
        Float64,
        surface_area.degree,
        SphericalHarmonics.FullRange,
    )
    SphericalHarmonics.computeYlm!(
        harmonics,
        legendre_polynomials,
        θ,
        ϕ,
        surface_area.degree,
        nothing,
        SphericalHarmonics.FullRange,
        SphericalHarmonics.RealHarmonics(),
    )
    sum(surface_area.coefficients[index] * harmonics[index] for index in eachindex(harmonics))
end

"""
    normal_second_moment(surface_area, direction)

Calculate the flux-weighted second moment of collision-surface normals for a
travel direction ``direction``. For the unit direction ``u``, this evaluates

```math
M_2(u) =
\\frac{\\int \\sigma(n)\\max(0,-n\\cdot u)(n\\cdot u)^2\\,dn}
     {\\int \\sigma(n)\\max(0,-n\\cdot u)\\,dn}.
```

The weighting ``max(0, -n dot u)`` selects surface elements encountered by a
particle travelling in direction ``u``. For the closed outer surfaces used by
liminal geometries, the denominator is equal to the projected surface area
represented by `projected_surface_area`.

The direction must be non-zero.
"""
function normal_second_moment(
    surface_area::SphericalSurfaceArea,
    direction::SVector{3, <:Real},
)
    projected_area = projected_surface_area(surface_area, direction)
    iszero(projected_area) && return NaN
    radius = norm(direction)
    iszero(radius) && throw(ArgumentError("direction must be non-zero"))
    unit_direction = direction / radius
    θ = acos(unit_direction[3])
    ϕ = atan(unit_direction[2], unit_direction[1])
    legendre_polynomials = SphericalHarmonics.allocate_p(Float64, surface_area.degree)
    SphericalHarmonics.computePlmcostheta!(
        legendre_polynomials,
        θ,
        surface_area.degree,
        surface_area.legendre_coefficients,
    )
    harmonics = SphericalHarmonics.allocate_y(
        Float64,
        surface_area.degree,
        SphericalHarmonics.FullRange,
    )
    SphericalHarmonics.computeYlm!(
        harmonics,
        legendre_polynomials,
        θ,
        ϕ,
        surface_area.degree,
        nothing,
        SphericalHarmonics.FullRange,
        SphericalHarmonics.RealHarmonics(),
    )
    numerator = sum(
        surface_area.normal_second_moment_coefficients[index] * harmonics[index]
        for index in eachindex(harmonics)
    )
    numerator / projected_area
end

"""Mutable library of sampled outer-surface data for liminal cells.

`surface_indices` stores raw intersection indices followed by the sampled
inside-side flag. Samples are consumed in order starting at
`index_to_sample`.
"""
mutable struct OuterSurfaceSampling{I}
    positions::Vector{SVector{3, Float64}}
    normals::Vector{SVector{3, Float64}}
    cell_indices::Vector{Int}
    surface_indices::Vector{I}
    weight::Float64
    index_to_sample::Int
    lock::ReentrantLock
end

function projected_surface_area(
    sampling::OuterSurfaceSampling,
    direction::SVector{3, Float64},
)
    direction_norm = norm(direction)
    iszero(direction_norm) && throw(ArgumentError("direction must be non-zero"))
    unit_direction = direction / direction_norm
    projected_sum = sum(
        abs(normal ⋅ unit_direction)
        for normal in sampling.normals
    ) / 2
    sampling.weight * projected_sum
end

"""
    FixedLiminalGeometry(geometries, number_fractions, extracellular_fraction;
        tortuosity_strength=2.)

Construct independently placed cell geometries. Derived volume, surface, and
tortuosity statistics are computed by `finalise!`.

Outer-surface samples are generated during finalisation, using the current
geometry's intersection paths.
"""
struct FixedLiminalGeometry{P <: PhysicalGeometry{3}, I} <: PhysicalGeometry{3}
    geometries::Vector{P}
    number_fractions::Vector{Float64}
    extracellular_fraction::Float64
    tortuosity_strength::Float64
    total_surface_area::Base.RefValue{Float64}
    weighted_cell_volume::Base.RefValue{Float64}
    spherical_surface_area::Base.RefValue{SphericalSurfaceArea}
    normal_second_moment_tensor::Base.RefValue{SMatrix{3, 3, Float64, 9}}
    tortuosity_transform::Base.RefValue{SMatrix{3, 3, Float64, 9}}
    inverse_tortuosity_transform::Base.RefValue{SMatrix{3, 3, Float64, 9}}
    outer_surface_sampling::OuterSurfaceSampling{I}

    function FixedLiminalGeometry(
        geometries::AbstractVector{<:PhysicalGeometry{3}},
        number_fractions::AbstractVector{<:Real},
        extracellular_fraction::Real;
        tortuosity_strength::Real=2.,
    )
        isfinite(extracellular_fraction) && 0 <= extracellular_fraction <= 1 ||
            throw(ArgumentError("extracellular_fraction must be between 0 and 1"))
        isfinite(tortuosity_strength) && tortuosity_strength >= 0 ||
            throw(ArgumentError("tortuosity_strength must be finite and nonnegative"))
        length(geometries) == length(number_fractions) ||
            throw(ArgumentError("geometries and number_fractions must have the same length"))
        isempty(geometries) && throw(ArgumentError("at least one liminal geometry is required"))
        fractions = Float64[number_fractions...]
        all(isfinite, fractions) && all(>(0), fractions) ||
            throw(ArgumentError("cell number fractions must be finite and positive"))
        fractions ./= sum(fractions)
        child_types = unique(typeof.(geometries))
        child_type = length(child_types) == 1 ?
            only(child_types) : Core.apply_type(Union, child_types...)
        surface_index_type = _append_type(
            _merge_types(intersection_type(child) for child in _child_types(child_type)),
            Bool,
        )
        fixed = new{child_type, surface_index_type}(
            convert(Vector{child_type}, collect(geometries)),
            fractions,
            Float64(extracellular_fraction),
            Float64(tortuosity_strength),
            Ref(NaN),
            Ref(NaN),
            Ref{SphericalSurfaceArea}(),
            Ref{SMatrix{3, 3, Float64, 9}}(),
            Ref{SMatrix{3, 3, Float64, 9}}(),
            Ref{SMatrix{3, 3, Float64, 9}}(),
            OuterSurfaceSampling{surface_index_type}(
                SVector{3, Float64}[],
                SVector{3, Float64}[],
                Int[],
                surface_index_type[],
                0.,
                1,
                ReentrantLock(),
            ),
        )
        fixed
    end
end

function all_property_indices(geometry::FixedLiminalGeometry; volumes_only=false, sub_tree=())
    if !isempty(sub_tree)
        cell_index = first(sub_tree)
        (cell_index isa Integer && 1 <= cell_index <= length(geometry.geometries)) ||
            throw(ArgumentError(
            "sub_tree cell index $cell_index is outside 1:$(length(geometry.geometries))",
        ))
        return (
            tuple(cell_index, property_index...)
            for property_index in all_property_indices(
                geometry.geometries[cell_index];
                volumes_only,
                sub_tree=Base.tail(sub_tree),
            )
        )
    end
    if volumes_only
        has_inside(typeof(geometry)) || return ()
        has_single_inside(typeof(geometry)) && return ((),)
    end
    Iterators.flatten((
        (
            tuple(index, property_index...)
            for property_index in all_property_indices(child; volumes_only)
        )
        for (index, child) in enumerate(geometry.geometries)
    ))
end

function simplify(geometry::FixedLiminalGeometry, pass::Val)
    children = map(child -> simplify(child, pass), geometry.geometries)
    all(index -> children[index] === geometry.geometries[index], eachindex(children)) && return geometry
    rewrap(geometry, children)
end

function finalise!(geometry::FixedLiminalGeometry)
    foreach(finalise!, geometry.geometries)
    geometry.total_surface_area[] = sum(
        fraction * estimate_surface(child; outer=true, include_gap=true).area
        for (fraction, child) in zip(geometry.number_fractions, geometry.geometries)
    )
    geometry.weighted_cell_volume[] = sum(
        fraction * estimate_volume(child)
        for (fraction, child) in zip(geometry.number_fractions, geometry.geometries)
    )
    spherical_sampling = _sample_outer_surface(
        geometry.geometries,
        geometry.number_fractions,
        geometry.total_surface_area[],
        SPHERICAL_SURFACE_AREA_SAMPLE_COUNT,
        eltype(geometry.outer_surface_sampling.surface_indices),
    )
    geometry.spherical_surface_area[] = SphericalSurfaceArea(
        spherical_sampling.normals; sample_weight=spherical_sampling.weight,
    )
    normal_tensor, transform, inverse_transform = _tortuosity_transforms(
        spherical_sampling.normals,
        geometry.tortuosity_strength * (1 - geometry.extracellular_fraction),
    )
    geometry.normal_second_moment_tensor[] = normal_tensor
    geometry.tortuosity_transform[] = transform
    geometry.inverse_tortuosity_transform[] = inverse_transform
    sample!(geometry.outer_surface_sampling, geometry)
    nothing
end

rewrap(geometry::FixedLiminalGeometry, children::AbstractVector{<:PhysicalGeometry{3}}) = FixedLiminalGeometry(
    children, geometry.number_fractions, geometry.extracellular_fraction;
    tortuosity_strength=geometry.tortuosity_strength,
)

is_liminal(::Type{<:FixedLiminalGeometry}) = true

function Base.show(io::IO, ::Type{T}) where {T <: FixedLiminalGeometry}
    print(io, nameof(T))
    T isa UnionAll && return
    child_type = T.parameters[1]
    child_types = child_type isa Union ? Base.uniontypes(child_type) : (child_type,)
    print(io, "{")
    for (index, child) in enumerate(child_types)
        index > 1 && print(io, ", ")
        show(io, child)
    end
    print(io, "}")
end

_geometry_mesh(::FixedLiminalGeometry; kwargs...) = throw(ArgumentError(
    "geometry meshes are not supported for liminal geometries",
))

distance_to_surface(::FixedLiminalGeometry, position) = throw(ArgumentError(
    "distance_to_surface is not defined for liminal geometries",
))

size_scale(geometry::FixedLiminalGeometry) = minimum(size_scale, geometry.geometries)

function _liminal_bounding_box(bounding_box)
    isnothing(bounding_box) && throw(BoundingBoxNotSupported(
        "liminal geometry estimates require a bounding box",
    ))
    InternalBoundingBox(bounding_box)
end

function estimate_volume(
    geometry::FixedLiminalGeometry;
    bounding_box=nothing,
    kwargs...,
)
    box = _liminal_bounding_box(bounding_box)
    box_volume = prod(2 .* InternalBoundingBoxes.half_size(box))
    (1 - geometry.extracellular_fraction) * box_volume
end

function estimate_surface(
    geometry::FixedLiminalGeometry;
    bounding_box=nothing,
    outer=false,
    include_gap=false,
    kwargs...,
)
    box = _liminal_bounding_box(bounding_box)
    box_volume = prod(2 .* InternalBoundingBoxes.half_size(box))
    weighted_surface_area = sum(
        fraction * estimate_surface(
            child; outer, include_gap, kwargs...
        ).area
        for (fraction, child) in zip(geometry.number_fractions, geometry.geometries)
    )
    area = box_volume * (1 - geometry.extracellular_fraction) *
        weighted_surface_area / geometry.weighted_cell_volume[]
    SurfaceEstimate(
        area,
        SVector{3, Float64}[],
        SVector{3, Float64}[],
        Tuple[],
        Float64[],
        0.,
        outer,
    )
end

InternalBoundingBox(::FixedLiminalGeometry; kwargs...) = throw(BoundingBoxNotSupported(
    "liminal geometries do not have a finite bounding box",
))

leaf_bounding_boxes(::FixedLiminalGeometry; inside=false) = throw(BoundingBoxNotSupported(
    "liminal geometries do not have finite leaf bounding boxes; query their cell geometries instead",
))

function inverse_mean_free_path(
    geometry::FixedLiminalGeometry,
    direction::SVector{3, Float64},
)
    iszero(geometry.extracellular_fraction) && return Inf
    cell_number_density = (1 - geometry.extracellular_fraction) /
        (geometry.extracellular_fraction * geometry.weighted_cell_volume[])
    cell_number_density * projected_surface_area(geometry.spherical_surface_area[], direction)
end

normal_second_moment(
    geometry::FixedLiminalGeometry,
    direction::SVector{3, Float64},
) = normal_second_moment(geometry.spherical_surface_area[], direction)

function _is_outer_surface_sample(
    geometry::PhysicalGeometry,
    position,
    full_index;
    no_deproject=false,
)
    collision_indices = full_index[1:(end - 1)]
    current_inside = to_inside_index(geometry, collision_indices)
    all(
        inside_index == current_inside
        for inside_index in inside_indices_for_any_type(
            geometry, position, nothing; no_deproject,
        )
    )
end

function sample!(
    sampling::OuterSurfaceSampling,
    geometry::FixedLiminalGeometry,
    N::Integer=1000,
)
    N >= 0 || throw(ArgumentError("number of surface samples must be non-negative"))
    sampled = _sample_outer_surface(
        geometry.geometries,
        geometry.number_fractions,
        geometry.total_surface_area[],
        N,
        eltype(geometry.outer_surface_sampling.surface_indices),
    )
    sampling.positions = sampled.positions
    sampling.normals = sampled.normals
    sampling.cell_indices = sampled.cell_indices
    sampling.surface_indices = sampled.surface_indices
    sampling.weight = sampled.weight
    sampling.index_to_sample = 1
    sampling
end

function _sample_outer_surface(
    geometries,
    number_fractions,
    total_surface_area::Float64,
    N::Integer,
    ::Type{I},
) where {I}
    sampling = OuterSurfaceSampling{I}(
        SVector{3, Float64}[],
        SVector{3, Float64}[],
        Int[],
        I[],
        0.,
        1,
        ReentrantLock(),
    )
    N >= 0 || throw(ArgumentError("number of surface samples must be non-negative"))
    iszero(N) && return sampling
    iszero(total_surface_area) && return sampling

    sample_density = N / total_surface_area
    sampling.weight = inv(sample_density)
    density = GeometryLeafProperties(1.0)
    for (cell_index, child) in enumerate(geometries)
        scale_density = sample_density * number_fractions[cell_index]
        positions, indices = random_surface_positions(
            child,
            density,
            InternalBoundingBox(child; no_deproject=true),
            scale_density,
            ; include_gap=true, no_deproject=true,
        )
        for (position, full_index) in zip(positions, indices)
            _is_outer_surface_sample(child, position, full_index; no_deproject=true) || continue
            params = get_intersection_params(
                child,
                position,
                position,
                (full_index..., 0.0),
            )
            normal = full_index[end] ? -params.normal : params.normal
            push!(sampling.positions, position)
            push!(sampling.normals, normal)
            push!(sampling.cell_indices, cell_index)
            push!(sampling.surface_indices, full_index)
        end
    end
    permutation = randperm(length(sampling.positions))
    sampling.positions .= sampling.positions[permutation]
    sampling.normals .= sampling.normals[permutation]
    sampling.cell_indices .= sampling.cell_indices[permutation]
    sampling.surface_indices .= sampling.surface_indices[permutation]
    sampling
end

function inside_indices(
    ::FixedLiminalGeometry,
    ::SVector{3, Float64},
    ; kwargs...,
)
    throw(ArgumentError(
        "inside_indices is not defined for FixedLiminalGeometry without cell context; " *
        "use the cached inside indices instead",
    ))
end

function inside_indices(
    geometry::FixedLiminalGeometry,
    position::SVector{3, Float64},
    intersection,
    ; no_deproject=false,
    kwargs...,
)
    isnothing(intersection) && throw(ArgumentError(
        "inside_indices is not defined for FixedLiminalGeometry without cell context; " *
        "use the cached inside indices instead",
    ))
    cell_index, offset = intersection[1]
    child = Shift(geometry.geometries[cell_index], offset)
    child_indices = inside_indices_for_any_type(
        child, position - offset, intersection[2:end]; no_deproject, kwargs...
    )
    [tuple((cell_index, offset), index...) for index in child_indices]
end

child_type(::Type{<:FixedLiminalGeometry{P}}) where {P} = Shift{3, P}
contains_mesh(::Type{<:FixedLiminalGeometry{P}}) where {P} =
    P isa Union ? any(contains_mesh, Base.uniontypes(P)) : contains_mesh(P)
has_single_inside(::Type{<:FixedLiminalGeometry}) = false

_child_types(::Type{P}) where {P} = P isa Union ? Base.uniontypes(P) : (P,)
_shifted_child_type(::Type{P}) where {P} = Shift{3, P}
_geometry_tuple_type(::Type{P}) where {P} =
    Core.apply_type(GeometryTuple, 3, Core.apply_type(Tuple, (_shifted_child_type(child) for child in _child_types(P))...))
find_intersection_requires_inside(::Type{<:FixedLiminalGeometry}) = Val(true)

function _prepend_liminal_index(::Type{T}) where {T}
    T === Union{} && return Union{}
    T isa Union && return Union{(_prepend_liminal_index(type) for type in Base.uniontypes(T))...}
    T <: Tuple || throw(MethodError(_prepend_liminal_index, (Type{T},)))
    Tuple{Tuple{Int, SVector{3, Float64}}, T.parameters...}
end

inside_indices_eltype(::Type{<:FixedLiminalGeometry{P}}) where {P} =
    _prepend_liminal_index(
        _merge_types(inside_indices_eltype(_shifted_child_type(child)) for child in _child_types(P)),
    )

intersection_type(::Type{<:FixedLiminalGeometry{P}}) where {P} =
    _prepend_liminal_index(
        _merge_types(intersection_type(_shifted_child_type(child)) for child in _child_types(P)),
    )

function bound_intersection_type(
    geometry::FixedLiminalGeometry,
    fixed_geometry,
    pool,
    property_index::Tuple,
)
    _merge_types(
        _prepend_liminal_index(bound_intersection_type(
            child,
            fixed_geometry,
            pool,
            (property_index..., (index, zero(SVector{3, Float64}))),
        ))
        for (index, child) in enumerate(geometry.geometries)
    )
end

function get_child(geometry::FixedLiminalGeometry, indices::Tuple)
    index, offset = indices[1]
    Shift(geometry.geometries[index], offset), indices[2:end]
end

function to_property_index(geometry::FixedLiminalGeometry, indices::Tuple)
    child, child_indices = get_child(geometry, indices)
    cleaned = to_property_index(child, child_indices)
    (indices[1][1], cleaned...)
end

function _wrapped_offset(
    position::SVector{3, Float64},
    bounding_box::InternalBoundingBox{3},
)
    lower = InternalBoundingBoxes.lower(bounding_box)
    size = 2 .* InternalBoundingBoxes.half_size(bounding_box)
    translated = lower + rand(3) .* size + position
    wrapped = mod.(translated - lower, size) + lower
    wrapped - position
end

function volume_sampling(
    geometry::FixedLiminalGeometry,
    bounding_box::InternalBoundingBox{3},
    volume_density::Number,
    ; no_deproject=false,
    density_at_inside=nothing,
    initial_density_scale=1.,
)
    volume_density >= 0 || throw(ArgumentError("volume density must be non-negative"))
    intracellular_density = volume_density * (1 - geometry.extracellular_fraction)
    density_scale = prod(2 .* InternalBoundingBoxes.half_size(bounding_box)) /
        geometry.weighted_cell_volume[]
    positions = SVector{3, Float64}[]
    indices = Vector{Vector{inside_indices_eltype(typeof(geometry))}}()

    for (cell_index, child) in enumerate(geometry.geometries)
        child_density = intracellular_density * geometry.number_fractions[cell_index] * density_scale
        child_positions, child_indices = if isnothing(density_at_inside)
            inside_sampling(child, child_density; no_deproject=true)
        else
            child_density_at_inside = function (child_inside)
                liminal_inside = [
                    tuple((cell_index, zero(SVector{3, Float64})), index...)
                    for index in child_inside
                ]
                density_at_inside(liminal_inside)
            end
            inside_sampling(
                child,
                child_density;
                no_deproject=true,
                density_at_inside=child_density_at_inside,
                initial_density_scale,
            )
        end
        for (position, child_index) in zip(child_positions, child_indices)
            offset = _wrapped_offset(position, bounding_box)
            push!(positions, position + offset)
            push!(indices, [
                tuple((cell_index, offset), index...)
                for index in child_index
            ])
        end
    end

    nsamples = rand(Poisson(geometry.extracellular_fraction * volume_density *
        prod(2 .* InternalBoundingBoxes.half_size(bounding_box))))
    lower = InternalBoundingBoxes.lower(bounding_box)
    size = 2 .* InternalBoundingBoxes.half_size(bounding_box)
    append!(positions, [SVector{3, Float64}(rand(3) .* size .+ lower) for _ in 1:nsamples])
    append!(indices, [Vector{inside_indices_eltype(typeof(geometry))}() for _ in 1:nsamples])
    positions, indices
end

function random_surface_positions(
    geometry::FixedLiminalGeometry,
    density::GeometryProperties,
    bounding_box::InternalBoundingBox{3},
    scale_density,
    ; include_gap=false,
    no_deproject=false,
    density_at_index=nothing,
    kwargs...,
)
    positions = SVector{3, Float64}[]
    indices = Tuple[]
    intracellular_scale = (1 - geometry.extracellular_fraction)
    density_scale = prod(2 .* InternalBoundingBoxes.half_size(bounding_box)) /
        geometry.weighted_cell_volume[]
    for (cell_index, child) in enumerate(geometry.geometries)
        child_density_at_index = isnothing(density_at_index) ? nothing :
            (child_index, inside) -> density_at_index(
                ((cell_index, zero(SVector{3, Float64})), child_index...),
                inside,
            )
        child_positions, child_indices = random_surface_positions(
            child,
            density.properties[cell_index],
            InternalBoundingBox(child; no_deproject=true, kwargs...),
            scale_density * density_scale * intracellular_scale * geometry.number_fractions[cell_index],
            ; include_gap, no_deproject=true,
            density_at_index=child_density_at_index,
            kwargs...,
        )
        for (position, child_index) in zip(child_positions, child_indices)
            offset = _wrapped_offset(position, bounding_box)
            push!(positions, position + offset)
            push!(indices, tuple((cell_index, offset), child_index...))
        end
    end
    positions, indices
end

function find_intersection(
    geometry::FixedLiminalGeometry,
    start::SVector{3, Float64},
    destination::SVector{3, Float64},
    previous_hit=nothing,
    inside=nothing,
    candidate::Union{Nothing, Tuple}=nothing,
)
    isnothing(candidate) || throw(ArgumentError("FixedLiminalGeometry requires unrestricted candidates; select a candidate inside its cell geometries"))
    displacement = destination - start
    distance = norm(displacement)
    iszero(distance) && return nothing
    liminal_step = (isnothing(inside) || isempty(inside)) &&
        (isnothing(previous_hit) || !previous_hit[end - 1])

    if liminal_step
        direction = displacement / distance
        inverse_path = inverse_mean_free_path(geometry, direction)
        iszero(inverse_path) && return nothing
        encounter_distance = -log1p(-rand()) / inverse_path
        path_scale = inv(norm(geometry.inverse_tortuosity_transform[] * direction))
        encounter_distance *= path_scale
        encounter_distance > distance && return nothing
        sampling = geometry.outer_surface_sampling
        lock(sampling.lock)
        sample_position = zero(SVector{3, Float64})
        sample_cell_index = 0
        sample_surface_index = ()
        try
            selected = 0
            while true
                if sampling.index_to_sample > length(sampling.positions)
                    sample!(sampling, geometry)
                end
                selected = sampling.index_to_sample
                sampling.index_to_sample += 1
                acceptance_probability = max(0., -direction ⋅ sampling.normals[selected])
                if rand() < acceptance_probability
                    break
                end
            end
            sample_position = sampling.positions[selected]
            sample_cell_index = sampling.cell_indices[selected]
            sample_surface_index = sampling.surface_indices[selected]
        finally
            unlock(sampling.lock)
        end
        encounter_position = start + encounter_distance * direction
        offset = encounter_position - sample_position
        return (
            (
                sample_cell_index,
                offset,
            ),
            sample_surface_index[1:(end - 1)]...,
            false,
            encounter_distance / distance,
        )
    elseif !isnothing(inside)
        isempty(inside) && throw(ArgumentError("cached inside indices are empty for FixedLiminalGeometry"))
        cached_index = inside.indices[inside.first][inside.depth + 1] :: Tuple{Int, SVector{3, Float64}}
        index, offset = cached_index
        child_inside = InsideView(
            inside.indices,
            inside.first,
            inside.last,
            inside.depth + 1,
        )
        child_previous = isnothing(previous_hit) ? nothing : previous_hit[2:end]
    elseif !isnothing(previous_hit)
        index, offset = previous_hit[1]
        child_inside = nothing
        child_previous = previous_hit[2:end]
    else
        throw(ArgumentError("invalid FixedLiminalGeometry intersection state"))
    end

    child = Shift(geometry.geometries[index], offset)
    intersection = find_intersection(child, start, destination, child_previous, child_inside, nothing)
    isnothing(intersection) ? nothing : ((index, offset), intersection...)
end

for trait in (
    :has_inside,
    :get_intersection_params_requires_inside,
)
    @eval function $trait(::Type{<:FixedLiminalGeometry{P}}) where {P}
        $trait(_geometry_tuple_type(P))
    end
end

end
