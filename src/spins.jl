"""
Types:
- [`Snapshot`](@ref)
- [`Spin`](@ref)
- [`SpinOrientation`](@ref)
- `FixedXoshiro`

Methods:
- [`longitudinal`](@ref)
- [`transverse`](@ref)
- [`phase`](@ref)
- [`orientation`](@ref)
- [`isinside`](@ref)
- [`stuck`](@ref)
- [`stuck_to`](@ref)
- [`get_sequence`](@ref)
"""
module Spins

export spin_sampling, spin_type

import Random
import StaticArrays: SVector
import LinearAlgebra: ⋅, norm
import ..Geometries.BoundingBoxes: BoundingBox, lower, upper
import ..Reflections: Reflection, has_intersection, has_hit, previous_hit, possible_reflection_types
import ..Geometries.Internal:
    random_surface_positions, volume_sampling,
    FixedGeometry,
    isinside_fixed, IsInside, inside_cache_type, property_cache_type, sorted_property_indices,
    R1, R2, off_resonance, susceptibility_off_resonance
import ..Geometries.User: LiminalGeometry
import ..Geometries.User.Obstructions: ObstructionGroup, IndexedObstruction
import ..Methods: get_time, norm_angle
import ..Properties: GlobalProperties
import ..MolecularPoolsConfig: FixedPool, FixedFreePool, FixedBoundPool, pool_state_type

const MAX_EMPTY_SPIN_SAMPLING_ATTEMPTS = 100
import ..Geometries: fix, fix_susceptibility

"""Immutable version of the Xoshiro random number generator state

Used to store the current state in the Spin object.
To evolve the spin in a predictable manner set the seed using `copy!(spin.rng, Random.TaskLocalRNG)`.
"""
struct FixedXoshiro
    s0::UInt64
    s1::UInt64
    s2::UInt64
    s3::UInt64
    function FixedXoshiro(state::Random.Xoshiro)
        FixedXoshiro(state.s0, state.s1, state.s2, state.s3)
    end
    FixedXoshiro(s0::Integer, s1::Integer, s2::Integer, s3::Integer) = new(s0, s1, s2, s3)
end

function FixedXoshiro(seed=nothing) 
    if isnothing(seed)
        seed = rand(typemin(UInt64):typemax(UInt64))
    end
    FixedXoshiro(Random.Xoshiro(seed))
end
Random.Xoshiro(rng::FixedXoshiro) = Random.Xoshiro(rng.s0, rng.s2, rng.s2, rng.s3)
function Base.copy!(dst::Random.TaskLocalRNG, src::FixedXoshiro)
    copy!(dst, Random.Xoshiro(src))
    dst
end

"""
    SpinOrientation(longitudinal, transverse, phase)

The spin orientation. Usually created as part of a [`Spin`](@ref) object.

    SpinOrientation(snapshot::Snapshot)

Returns the average spin orientations of all [`Spin`](@ref) objects in the [`Snapshot`](@ref).

This information can be extracted using:
- [`longitudinal`](@ref) to get the spin in the z-direction (equilibrium of 1)
- [`transverse`](@ref) to get the spin in the x-y-plane
- [`phase`](@ref) to get the spin angle in x-y plane (in degrees)
- [`orientation`](@ref) to get the spin orientation as a length-3 vector
"""
mutable struct SpinOrientation
    longitudinal :: Float64
    transverse :: Float64
    phase :: Float64
    SpinOrientation(longitudinal, transverse, phase) = new(Float64(longitudinal), Float64(transverse), Float64(phase))
end

SpinOrientation() = SpinOrientation(1., 0., 0.)
SpinOrientation(orientation::AbstractVector) = SpinOrientation(SVector{3, Float64}(orientation))
SpinOrientation(so::SpinOrientation) = SpinOrientation(so.longitudinal, so.transverse, so.phase)
SpinOrientation(vector::SVector{3, Float64}) = SpinOrientation(
    vector[3],
    sqrt(vector[1] * vector[1] + vector[2] * vector[2]),
    rad2deg(atan(vector[2], vector[1])),
)

Base.show(io::IO, orient::SpinOrientation) = print(io, "SpinOrientation(longitudinal=$(longitudinal(orient)), transverse=$(transverse(orient)), phase=$(phase(orient))°)")

Base.deepcopy_internal(so::SpinOrientation, ::IdDict) = SpinOrientation(so.longitudinal, so.transverse, so.phase)

"""
Spin particle with a position and `nsequences` spin orientations (stored as [`SpinOrientation`](@ref)).

A random number generator is stored in the `Spin` object as well, which will be used for evolving the spin into the future in a reproducible manner.

# Constructors
    Spin(;nsequences=1, position=[0, 0, 0], longitudinal=1., transverse=0., phase=0.)

Creates a new spin with `nsequences` identical spin orientations (given by `longitudinal`, `transverse`, and `phase` flags).
The spin will start at given position.

    Spin(reference_spin::Spin{1}, nsequences)

Create a new spin with the same position as `reference_spin` with the orientation of `reference_spin` replicated `nsequences` times.

# Extracting spin information
- [`longitudinal`](@ref) to get the `nsequences` spin magnitudes in the z-direction (equilibrium of 1)
- [`transverse`](@ref) to get the `nsequences` spin magnitudes in the x-y-plane
- [`phase`](@ref) to get the `nsequences` spin angles in x-y plane (in degrees)
- [`orientation`](@ref) to get a (`nsequences`x3) matrix with the spin orientations in 3D space
- [`position`](@ref) to get a length-3 vector with spin location
"""
mutable struct Spin{N, ST<:AbstractVector{SpinOrientation}, R<:Union{Nothing, Reflection}, I<:Union{Nothing, AbstractVector}, P<:Union{Nothing, AbstractVector}, PT<:Union{Nothing, FixedPool}}
    position :: SVector{3, Float64}
    orientations :: ST
    reflection :: R
    rng :: FixedXoshiro
    isinside :: I
    status :: Symbol
    property_indices :: P
    pool :: PT
end

Spin{N, ST, R, I}(position, orientations, reflection, rng, isinside, status=:valid, pool=nothing) where {N, ST, R, I} =
    Spin{N, ST, R, I, Nothing, typeof(pool)}(position, orientations, reflection, rng, isinside, status, nothing, pool)

static_vector_type(N) = N < 50 ? SVector{N} : Vector

function Spin(position::AbstractArray{<:Real}, orientations::AbstractVector{SpinOrientation}, reflection=nothing, rng::FixedXoshiro=FixedXoshiro(), isinside=nothing, status::Symbol=:valid, property_indices=nothing, pool::Union{Nothing, FixedPool}=nothing)
    st = static_vector_type(length(orientations)){SpinOrientation}
    Spin{length(orientations), st, Union{Nothing, Reflection}, typeof(isinside), typeof(property_indices), typeof(pool)}(SVector{3, Float64}(position), st(SpinOrientation.(orientations)), reflection, rng, isinside, status, property_indices, pool)
end

function Spin(;nsequences=1, position=zero(SVector{3,Float64}), longitudinal=1., transverse=0., phase=0., reflection=nothing, rng=FixedXoshiro(), isinside=nothing, status=:valid, pool::Union{Nothing, FixedPool}=nothing)
    base = Spin(SVector{3, Float64}(position), SVector{1}(SpinOrientation(longitudinal, transverse, phase)), reflection, rng, isinside, status, nothing, pool)
    return nsequences == 1 ? base : Spin(base, nsequences)
end
function Spin(reference_spin::Spin{1, ST, R, I, P, PT}, nsequences::Int) where {ST, R, I, P, PT}
    st = static_vector_type(nsequences){SpinOrientation}
    Spin{nsequences, st, R, I, P, PT}(
        reference_spin.position, st(repeat(reference_spin.orientations, nsequences)),
        reference_spin.reflection, reference_spin.rng, deepcopy(reference_spin.isinside),
        reference_spin.status, deepcopy(reference_spin.property_indices), reference_spin.pool,
    )
end
function Spin(reference_spin::Spin{0, ST, R, I, P, PT}, nsequences::Int) where {ST, R, I, P, PT}
    st = static_vector_type(nsequences){SpinOrientation}
    Spin{nsequences, st, R, I, P, PT}(
        reference_spin.position, st(fill(SpinOrientation(), nsequences)),
        reference_spin.reflection, reference_spin.rng, deepcopy(reference_spin.isinside),
        reference_spin.status, deepcopy(reference_spin.property_indices), reference_spin.pool,
    )
end

show_helper(io::IO, spin::Spin{0}) = print(io, "with no magnetisation information)")
show_helper(io::IO, spin::Spin{1}) = print(io, "with $(repr(spin.orientations[1], context=io)))")
show_helper(io::IO, spin::Spin{N}) where {N} = print(io, "with magnetisations for $N sequences)")
function Base.show(io::IO, spin::Spin) 
    if stuck(spin)
        print(io, "stuck ")
    end
    print(io, "Spin(status=$(spin.status), position=$(spin.position) ")
    show_helper(io, spin)
end

Base.deepcopy_internal(spin::Spin{N, ST, R, I, P, PT}, stackdict::IdDict) where {N, ST, R, I, P, PT} = Spin{N, ST, R, I, P, PT}(
    spin.position, map(spin.orientations) do orient 
        Base.deepcopy_internal(orient, stackdict)
    end, Base.deepcopy_internal(spin.reflection, stackdict), spin.rng,
    Base.deepcopy_internal(spin.isinside, stackdict), spin.status,
    Base.deepcopy_internal(spin.property_indices, stackdict), spin.pool
)

function Base.deepcopy_internal(spins::Vector{<:Spin}, stackdict::IdDict)
    if haskey(stackdict, spins)
        return stackdict[spins]
    else
        new_spins = map(spins) do spin
            Base.deepcopy_internal(spin, stackdict)
        end
        stackdict[spins] = new_spins
        return new_spins
    end
end

"""
    stuck(spin)
    stuck(simulation, spin)
    stuck(simulation, geometry, spin)
    stuck(simulation, snapshot)
    stuck(simulation, geometry, snapshot)

Returns true if the spin is stuck on the surface.
When given a simulation and user geometry, the geometry must be a subset of the
original geometry supplied to the simulation. The result is true if the spin is
bound to a surface in that geometry. Snapshot overloads return a Boolean for
each spin.
This can be used to filter a [`Snapshot`](@ref) using:
```julia
only_stuck = filter(stuck, snapshot)
only_free = filter(s -> !stuck(s), snapshot)
```
"""
stuck(spin::Spin) = has_intersection(spin.reflection)

"""
    stuck_to(spin)

Return the indices of the obstruction the spin is stuck to.
Will return (0, 0) for a free spin.
"""
function stuck_to(spin::Spin)
    return has_hit(spin.reflection)
end

"""
    stuck_to(spin, geometry)

Return the internal representation of the obstruction the spin is stuck to.
Raises an error if the spin is free.
"""
function stuck_to(spin::Spin, geometry)
    indices = stuck_to(spin)
    if isempty(indices)
        error("Free spin is not stuck to any obstructions.")
    end
    return indices
end


macro spin_rng(spin, expr)
    return quote
        local old_rng_state = copy(Random.TaskLocalRNG())
        copy!(Random.TaskLocalRNG(), $(esc(spin)).rng)
        result = $(esc(expr))
        $(esc(spin)).rng = FixedXoshiro(copy(Random.TaskLocalRNG()))
        copy!(Random.TaskLocalRNG(), old_rng_state)
        result
    end
end

"""
    longitudinal(spin; mean=false)
    longitudinal(snapshot; mean=false)

Returns the longitudinal magnitude of the spin (i.e., magnitude aligned with the magnetic field) for a single particle ([`Spin`](@ref)) or averaged across a group of particles in a [`Snapshot`].
For aggregate results, `mean=true` returns the value per contributing spin instead of the total.
When orientations for multiple sequences are available an array of longitudinal values is returned with a value for each sequence.
"""
function longitudinal end

"""
    transverse(spin; mean=false)
    transverse(snapshot; mean=false)

Returns the transverse spin (i.e., magnitude in the plane perpendicular to the magnetic field) for a single particle ([`Spin`](@ref)) or averaged across a group of particles in a [`Snapshot`].
For aggregate results, `mean=true` returns the magnitude of the mean transverse magnetisation instead of the total.
When orientations for multiple sequences are available an array of transverse values is returned with a value for each sequence.
"""
function transverse end

"""
    phase(spin)
    phase(snapshot)

Returns the phase in the x-y plane of the spin for a single particle ([`Spin`](@ref)) or averaged across a group of particles in a [`Snapshot`].
When orientations for multiple sequences are available  an array of phase values is returned with a value for each sequence.
"""
function phase end

"""
    orientation(spin; mean=false)
    orientation(snapshot; mean=false)

Returns the spin orientation as a length-3 vector for a single particle ([`Spin`](@ref)) or averaged across a group of particles in a [`Snapshot`].
For aggregate results, `mean=true` returns the orientation per contributing spin instead of the total.
When orientations for multiple sequences are available an array of vectors is returned with a value for each sequence.
"""
function orientation end

for param in (:longitudinal, :transverse)
    @eval $param(o :: SpinOrientation; mean=false) = o.$param
end
phase(o :: SpinOrientation; mean=false) = norm_angle(o.phase)
orientation(o :: SpinOrientation; mean=false) = SVector{3, Float64}(
    o.transverse * cosd(o.phase),
    o.transverse * sind(o.phase),
    o.longitudinal
)

for param in (:longitudinal, :transverse, :phase, :orientation)
    @eval $param(s :: Spin{1}; mean=false) = $param(s.orientations[1]; mean=mean)
    @eval $param(s :: Spin; mean=false) = map(orient -> $param(orient; mean=mean), s.orientations)
end

"""
    get_sequence(spin, sequence_index)
    get_sequence(snapshot, sequence_index)

Extracts the spin orientation corresponding to a specific sequence, where the sequence index uses the order in which the sequences where provided in the `Simulation`.
"""
function get_sequence(spin::Spin{N, ST, R, I, P, PT}, index) where {N, ST, R, I, P, PT}
    Spin{1, SVector{1, SpinOrientation}, R, I, P, PT}(
        spin.position,
        SVector{1}([spin.orientations[index]]),
        spin.reflection,
        spin.rng,
        deepcopy(spin.isinside),
        spin.status,
        deepcopy(spin.property_indices),
        spin.pool,
    )
end


"""
    position(s::Spin)

Returns the position of the spin particle as a vector of length 3.
"""
position(s :: Spin) = s.position

const UserGeometry = Union{ObstructionGroup, IndexedObstruction, LiminalGeometry, AbstractVector, Tuple}

function _pool_for_spin(spin::Spin, geometry::FixedGeometry)
    !isnothing(spin.pool) && return spin.pool
    pools = geometry.molecular_pools
    if stuck(spin)
        isempty(pools.bound) && throw(ArgumentError("A bound pool is required for a stuck spin"))
        return first(pools.bound)
    end
    isempty(pools.free) && throw(ArgumentError("A free pool is required for a moving spin"))
    first(pools.free)
end

_is_user_geometry(::Union{ObstructionGroup, IndexedObstruction, LiminalGeometry}) = true
_is_user_geometry(geometry::AbstractArray) = all(_is_user_geometry, geometry)
_is_user_geometry(geometry::Tuple) = all(_is_user_geometry, geometry)
_is_user_geometry(::Any) = false

function _fixed_user_geometry(geometry::UserGeometry)
    _is_user_geometry(geometry) || throw(ArgumentError("isinside only accepts user-defined geometries"))
    fix(geometry)
end

"""
    isinside(geometry, position)
    isinside(geometry, spin)
    isinside(geometry, snapshot)
    isinside(simulation, [geometry, ]spin)
    isinside(simulation, [geometry, ]snapshot)

For a position or spin, returns the number of obstructions in the user-defined
`geometry` that contain it. For a snapshot, returns a vector with the count for
each spin.

When a `simulation` is provided, the cached inside state of each spin is used.
If `geometry` is also provided, it must be a subset of the original geometry
supplied to the simulation. The result counts the inside regions associated with
that geometry. If `geometry` is omitted, the full simulation geometry is
considered.
Fixed geometries are accepted by internal geometry queries, not by this public
function.
"""
isinside(geometry::UserGeometry, position::AbstractVector) =
    length(isinside_fixed(_fixed_user_geometry(geometry), SVector{3, Float64}(position)))

isinside(geometry::UserGeometry, spin::Spin) =
    length(isinside_fixed(_fixed_user_geometry(geometry), spin.position, previous_hit(spin.reflection)))


"""
Represents the positions and orientations of multiple [`Spin`](@ref) objects at a specific `time`.

Note that times are in milliseconds and positions in micrometer. 
The equilibrium longitudinal spin (after T1 relaxation) is always 1.

# Useful constructors
    Snapshot(positions; time=0., longitudinal=1., transverse=0., phase=0., nsequences=1)
    Snapshot(nspins[, bounding_box[, geometry]]; time=0., longitudinal=1., transverse=0., phase=0., nsequences=1)
    Snapshot(nspins, simulation[, bounding_box; time=0., longitudinal=1., transverse=0., phase=0., nsequences=1)

Creates a new Snapshot at the given `time` with spins initialised for simulating `nsequences` sequences.
All spins will start out in equilibrium, but that can be changed using the `longitudinal`, `transverse`, and/or `phase` flags.
This initial spin locations are given by `positions` (Nx3 matrix or sequence of vectors of size 3).
Alternatively the number of spins can be given in which case the spins are randomly distributed in the given `bounding_box`. For a simulation, the default is the finite geometry bounding box for non-repeating geometries and a 1x1x1 mm box centered on the origin otherwise.
The bounding_box can be a [`BoundingBox`](@ref) object, a tuple with the lower and upper bounds (i.e., two vectors of length 3) or a number `r` (resulting in spins filling a cube from `-r` to `+r`)

    Snapshot(snap::Snapshot{1}, nsequences)

Replicates the positions and orientations for a single sequence in the input snapshot across `nsequences`.

# Extracting summary information
- [`longitudinal`](@ref)(snapshot) to get the `nsequences` spin magnitudes in the z-direction (equilibrium of 1) averaged over all spins
- [`transverse`](@ref)(snapshot) to get the `nsequences` spin magnitudes in the x-y-plane averaged over all spins
- [`phase`](@ref)(snapshot) to get the `nsequences` spin angles in x-y plane (in degrees) averaged over all spins
- [`orientation`](@ref)(snapshot) to get a (`nsequences`x3) matrix with the spin orientations in 3D space averaged over all spins
- [`SpinOrientation`](@ref)(snapshot) to get a `nsequences` vector of [`SpinOrientation`] objects with the average spin orientation across all spins
- [`position`](@ref).(snapshot) to get a the position for each spin in a vector (no averaging applied)

Information for a single sequence can be extracted by calling [`get_sequence`](@ref) first.
"""
struct Snapshot{N, S<:Spin{N}} <: AbstractVector{S}
    spins :: AbstractVector{S}
    time :: Float64
    Snapshot(spins :: AbstractVector{S}, time=0.) where {N, S<:Spin{N}} = new{N, S}(spins, Float64(time))
end

function Snapshot(positions :: AbstractMatrix{<:Real}; time :: Real=0., kwargs...) 
    @assert size(positions, 2) == 3
    Snapshot(map(p -> Spin(; position=p, kwargs...), eachrow(positions)), time)
end
function Snapshot(positions :: AbstractVector{<:AbstractVector{<:Real}}; time :: Real=0., kwargs...) 
    Snapshot(map(p -> Spin(; position=p, kwargs...), positions), time)
end

spin_type(geometry::FixedGeometry, nsequences::Integer=1) = spin_type(geometry, Val(nsequences))

function spin_type(geometry::FixedGeometry, ::Val{N}) where {N}
    Spin{
        N,
        static_vector_type(N){SpinOrientation},
        possible_reflection_types(geometry),
        inside_cache_type(geometry),
        property_cache_type(geometry),
        pool_state_type(geometry.molecular_pools),
    }
end

function spin_sampling(geometry::FixedGeometry, bounding_box::BoundingBox, volume_density::Number)
    isempty(geometry.molecular_pools.free) && throw(ArgumentError(
        "Cannot sample free spins without a configured free pool",
    ))
    volume_positions, volume_indices = volume_sampling(geometry, bounding_box, volume_density)
    S = spin_type(geometry, Val(0))
    cache_type = inside_cache_type(geometry)
    orientations = static_vector_type(0){SpinOrientation}()
    spins = S[
        S(position, orientations, nothing, FixedXoshiro(), cache_type(indices), :valid,
          sorted_property_indices(geometry, indices), first(geometry.molecular_pools.free))
        for (position, indices) in zip(volume_positions, volume_indices)
    ]

    surface_positions, intersections = random_surface_positions(geometry, bounding_box, volume_density)
    !isempty(surface_positions) && isempty(geometry.molecular_pools.bound) && throw(ArgumentError(
        "Cannot sample bound spins without a configured bound pool",
    ))
    for (position, intersection) in zip(surface_positions, intersections)
        direction = Random.randn(SVector{3, Float64})
        direction ⋅ intersection.normal < 0 && (direction = -direction)
        reflection = Reflection(intersection, -direction, norm(direction), 0., 0.)
        indices = cache_type(isinside_fixed(geometry, position, intersection).inside_of)
        push!(spins, S(position, orientations, reflection, FixedXoshiro(), indices, :valid,
                       sorted_property_indices(geometry, indices), first(geometry.molecular_pools.bound)))
    end
    spins
end

function _expand_sample(sample::Spin{0}, ::Type{S}; kwargs...) where {S <: Spin}
    orientation = SpinOrientation(
        get(kwargs, :longitudinal, 1.),
        get(kwargs, :transverse, 0.),
        get(kwargs, :phase, 0.),
    )
    nsequences = S.parameters[1]
    S(
        sample.position,
        static_vector_type(nsequences)(fill(orientation, nsequences)),
        sample.reflection,
        sample.rng,
        deepcopy(sample.isinside),
        sample.status,
        deepcopy(sample.property_indices),
        sample.pool,
    )
end

function Snapshot(nspins::Integer, bounding_box=500, geometry=(); time::Real=0., kwargs...)
    if iszero(nspins)
        nseq = get(kwargs, :nsequences, 1)
        return Snapshot(Spin{nseq, static_vector_type(nseq){SpinOrientation}, Union{Nothing, Reflection}, Nothing, Nothing, Nothing}[], time)
    end
    geometry = geometry isa FixedGeometry ? geometry : fix(geometry)
    bounding_box = BoundingBox(bounding_box)
    sz = (upper(bounding_box) - lower(bounding_box))
    volume = prod(sz)
    density = nspins / volume * 1.2 # take a slightly higher density to ensure enough spins are sampled
    samples = Spin{0}[]
    empty_sampling_attempts = 0
    while length(samples) < nspins
        new_samples = spin_sampling(geometry, bounding_box, density)
        if isempty(new_samples)
            empty_sampling_attempts += 1
            empty_sampling_attempts >= MAX_EMPTY_SPIN_SAMPLING_ATTEMPTS &&
                throw(ArgumentError(
                    "Unable to sample any spins after $MAX_EMPTY_SPIN_SAMPLING_ATTEMPTS consecutive attempts. " *
                    "Check the volume and surface proton densities in the sampling region.",
                ))
        else
            empty_sampling_attempts = 0
            append!(samples, new_samples)
        end
    end
    samples = Random.shuffle(samples)[1:nspins]
    nsequences = get(kwargs, :nsequences, 1)
    S = spin_type(geometry, Val(nsequences))
    Snapshot(map(sample -> _expand_sample(sample, S; kwargs...), samples), time)
end

Base.show(io::IO, snap::Snapshot{1}) = print(io, "Snapshot($(length(snap)) spins with total magnetisation of $(repr(SpinOrientationSum(snap), context=io)) at t=$(get_time(snap))ms)")
Base.show(io::IO, snap::Snapshot{N}) where {N} = print(io, "Snapshot($(length(snap)) spins with magnetisations for $N sequences at t=$(get_time(snap))ms)")


function random_surface_spins(geometry::FixedGeometry, bounding_box::BoundingBox, volume_density::Number; nsequences=1, kwargs...)
    pool = isempty(geometry.molecular_pools.bound) ? nothing : first(geometry.molecular_pools.bound)
    spins = Spin{nsequences, static_vector_type(nsequences){SpinOrientation}, Union{Nothing, Reflection}, Nothing, Nothing, typeof(pool)}[]
    positions, intersections = random_surface_positions(geometry, bounding_box, volume_density)
    !isempty(positions) && isempty(geometry.molecular_pools.bound) && throw(ArgumentError(
        "Cannot create bound spins without a configured bound pool",
    ))
    for (position, intersection) in zip(positions, intersections)
        use_normal = intersection.normal
        direction = Random.randn(SVector{3, Float64})
        if direction ⋅ use_normal < 0
            direction = - direction
        end
        displacement = norm(direction)
        reflection = Reflection(intersection, -direction, displacement, 0., 0.)
        isempty(geometry.molecular_pools.bound) && throw(ArgumentError(
            "Cannot create bound spins without a configured bound pool",
        ))
        push!(spins, Spin(; position=position, reflection=reflection, pool, nsequences=nsequences, kwargs...))
    end
    return spins
end

get_time(s :: Snapshot) = s.time

function orientation(s :: Snapshot; mean=false)
    valid_spins = Iterators.filter(spin -> spin.status == :valid, s.spins)
    result = sum(orientation, valid_spins, init=zero(SVector{3, Float64}))
    nvalid = count(spin -> spin.status == :valid, s.spins)
    return mean && !iszero(nvalid) ? result ./ nvalid : result
end

for symbol in (:R1, :R2)
    @eval begin
        """
            $($symbol)(snapshot, geometry, global_properties)
            $($symbol)(spins, geometry, global_properties)
            $($symbol)(positions, geometry, global_properties)
        
        Returns the $($symbol) experienced by the [`Spin`](@ref) objects given the surface and volume properties of the [`FixedGeometry`](@ref).
        Alternatively, the `position` of the spins can be provided. In that case the spins will be presumed to be free.
        """
        function $symbol(position::AbstractVector{<:Number}, geometry, global_properties::GlobalProperties=GlobalProperties())
            $symbol(Spin(; position=position, nsequences=0), geometry, global_properties)
        end
        function $symbol(snap::Snapshot, geometry, global_properties::GlobalProperties=GlobalProperties())
            $symbol(snap.spins, geometry, global_properties)
        end
        function $symbol(spin::Spin, geometry, global_properties::GlobalProperties=GlobalProperties())
            $symbol([spin], geometry, global_properties)[1]
        end
        function $symbol(positions::AbstractVector{<:AbstractVector{<:Number}}, geometry, global_properties::GlobalProperties=GlobalProperties())
            $symbol(Spin.(positions), geometry, global_properties)
        end
        function $symbol(spins::AbstractVector{<:Spin}, geometry, global_properties::GlobalProperties=GlobalProperties())
            fg = fix(geometry)
            return $symbol(spins, fg, global_properties)
        end
        function $symbol(spins::AbstractVector{<:Spin}, geometry::FixedGeometry, global_properties::GlobalProperties=GlobalProperties())
            [
                $symbol(
                    sp.position,
                    geometry,
                    global_properties,
                    previous_hit(sp.reflection),
                    _pool_for_spin(sp, geometry),
                )
                for sp in spins
            ]
        end
    end
end


"""
    off_resonance(snapshot, geometry, global_properties)
    off_resonance(spin(s), geometry, global_properties)
    off_resonance(position(s), geometry, global_properties)

Computes the off-resonance field experienced by each spin in the [`Snapshot`](@ref).

A tuple is returned with:
1. the off-resonance field due to susceptibility sources in ppm (e.g., myelin/iron).
2. the off-resonance field due to other sources in kHz (i.e., `off_resonance=...` set by the user).
"""
off_resonance(snap::Snapshot, geometry, global_properties::GlobalProperties=GlobalProperties()) = off_resonance(snap.spins, geometry, global_properties)

function off_resonance(spins::AbstractVector{<:Spin}, geometry, global_properties::GlobalProperties=GlobalProperties())
    fg = fix(geometry)

    function get_both_offresonance(spin::Spin)
        previous = previous_hit(spin.reflection)
        inside_state = isnothing(spin.isinside) ?
            isinside_fixed(fg, spin.position, previous) :
            IsInside(spin.isinside, spin.property_indices)
        susc = susceptibility_off_resonance(
            fg, spin.position, previous, inside_state,
        )
        other = off_resonance(
            spin.position, fg, global_properties, previous, _pool_for_spin(spin, fg),
        )
        return (susc, other)
    end
    return get_both_offresonance.(spins)
end

off_resonance(spin::Spin, geometry, global_properties::GlobalProperties=GlobalProperties()) = off_resonance([spin], geometry, global_properties)[1]
off_resonance(position::AbstractVector{<:Number}, geometry, global_properties::GlobalProperties=GlobalProperties()) = off_resonance(Spin(position=position, nsequences=0), geometry, global_properties)
off_resonance(positions::AbstractVector{<:AbstractVector{<:Number}}, geometry, global_properties::GlobalProperties=GlobalProperties()) = off_resonance(Spin.(position), geometry, global_properties)


"""
    SpinOrientationSum(snapshot)

Computes the total signal and the number of valid spins in a [`Snapshot`](@ref).
The number of spins can be found by running `length(spin_orientation_sum)`.
Only spins with status `:valid` contribute to the signal and spin count.
The `invalid_spins` dictionary records the number of invalid spins by status.
The optional `snr` field contains the component SNR when the result was produced by a signal readout with uncertainty tracking.
The spin orientation information can be found in the same way as for [`SpinOrientation`](@ref),
namely by calling [`transverse`](@ref), [`longitudinal`](@ref), or [`phase`](@ref).
"""
struct SpinOrientationSum
    orient :: SpinOrientation
    nspins :: Int
    snr :: Union{Nothing, SVector{3, Float64}}
    invalid_spins :: Dict{Symbol, Int}
end
SpinOrientationSum(orient::SpinOrientation, nspins::Int, snr) = SpinOrientationSum(orient, nspins, snr, Dict{Symbol, Int}())
SpinOrientationSum(orient::SpinOrientation, nspins::Int) = SpinOrientationSum(orient, nspins, nothing)
function SpinOrientationSum(s::Snapshot)
    invalid_spins = Dict{Symbol, Int}()
    nvalid = 0
    for spin in s
        if spin.status == :valid
            nvalid += 1
        else
            invalid_spins[spin.status] = get(invalid_spins, spin.status, 0) + 1
        end
    end
    return SpinOrientationSum(SpinOrientation(orientation(s)), nvalid, nothing, invalid_spins)
end

Base.length(s::SpinOrientationSum) = s.nspins
function Base.show(io::IO, orient::SpinOrientationSum)
    text = "SpinOrientationSum(longitudinal=$(longitudinal(orient)), transverse=$(transverse(orient)), phase=$(phase(orient))°, nspins=$(length(orient))"
    isempty(orient.invalid_spins) || (text *= ", invalid_spins=$(orient.invalid_spins)")
    isnothing(orient.snr) ? print(io, text * ")") : print(io, text * ", snr=$(orient.snr))")
end

for param in (:longitudinal, :transverse, :phase)
    @eval $param(s :: SpinOrientationSum; mean=false) = begin
        value = $param(s.orient)
        mean && !iszero(s.nspins) ? value / s.nspins : value
    end
end
function orientation(s :: SpinOrientationSum; mean=false)
    value = orientation(s.orient)
    return mean && !iszero(s.nspins) ? value ./ s.nspins : value
end

for param in (:longitudinal, :transverse, :phase)
    @eval $param(s :: Snapshot; mean=false) = $param(SpinOrientationSum(s); mean=mean)
end
snr(s :: SpinOrientationSum) = s.snr

function Base.:+(sp1::SpinOrientationSum, sp2::SpinOrientationSum)
    return SpinOrientationSum(
        SpinOrientation(orientation(sp1) .+ orientation(sp2)),
        sp1.nspins + sp2.nspins,
        nothing,
        mergewith(+, sp1.invalid_spins, sp2.invalid_spins),
    )
end

# Abstract Vector interface (following https://docs.julialang.org/en/v1/manual/interfaces/#man-interface-array)
Base.size(s::Snapshot) = size(s.spins)
Base.getindex(s::Snapshot, index::Int) = s.spins[index]
Base.getindex(s::Snapshot, index) = Snapshot(s.spins[index], s.time)
Base.length(s::Snapshot) = length(s.spins)
Base.iterate(s::Snapshot) = iterate(s.spins)
Base.iterate(s::Snapshot, state) = iterate(s.spins, state)
Base.IndexStyle(::Type{Snapshot}) = IndexLinear()

"""
    position.(s::Snapshot)

Returns all the positions of the spin particles as a vector of length-3 vectors.
"""
position(s::Snapshot) = position.(s.spins)

Snapshot(snap :: Snapshot{1}, nsequences::Integer) = Snapshot([Spin(spin, nsequences) for spin in snap.spins], snap.time)
Snapshot(snap :: Snapshot{0}, nsequences::Integer) = Snapshot([Spin(spin, nsequences) for spin in snap.spins], snap.time)
Snapshot(snap :: AbstractVector{<:Snapshot}, nsequences::Integer) = map(s -> Snapshot(s, nsequences), snap)
get_sequence(snap::Snapshot, index) = Snapshot(get_sequence.(snap.spins, index), snap.time)
isinside(geometry::UserGeometry, snapshot::Snapshot) = begin
    fixed_geometry = _fixed_user_geometry(geometry)
    [length(isinside_fixed(fixed_geometry, spin.position, previous_hit(spin.reflection))) for spin in snapshot]
end

end
