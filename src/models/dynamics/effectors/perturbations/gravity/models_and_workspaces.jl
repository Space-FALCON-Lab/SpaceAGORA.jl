const sqrt_2 = sqrt(2.0)
const sqrt_3 = sqrt(3.0)
const _J2_COMPARE_LOG_COUNT = Base.Threads.Atomic{Int}(0)
const _MARS_MU_M3S2 = 0.4282837285418775e5 * 1e9
const _SPICE_FORCE_BARYCENTER_BODIES = (
    "mars",
    "jupiter",
    "saturn",
    "uranus",
    "neptune",
    "pluto",
)
const _THIRD_BODY_MU = Dict{String, Float64}(
    "sun" => 1.32712440041279419e20,
    "mercury" => 2.2032e13,
    "venus" => 3.248585926e14,
    "earth" => EARTH_MU_M3S2,
    "moon" => 4.9028005821478e12,
    "mars" => _MARS_MU_M3S2,
    "jupiter" => 1.26686534e17,
    "saturn" => 3.7931187e16,
    "uranus" => 5.793939e15,
    "neptune" => 6.836529e15,
    "pluto" => 8.71e11,
    "titan" => 8.981e12
)

@inline _canonical_spice_name(name::String) = replace(lowercase(strip(name)), ' ' => '_')
@inline _mu_lookup_name(name::String) = replace(_canonical_spice_name(name), "_barycenter" => "")

@inline function _spice_query_name_uncached(name::String)::String
    key = _canonical_spice_name(name)
    if endswith(key, "_barycenter")
        return key
    end
    return key in _SPICE_FORCE_BARYCENTER_BODIES ? key * "_barycenter" : key
end

# Canonical SPICE body names are resolved on the RHS hot path: the per-satellite
# environment sample asks for one per third body per spacecraft per derivative
# evaluation (simulation/engine/effector_sampling.jl), and `strip`, `lowercase`
# and `replace` each allocate a fresh short string every time. At 256
# spacecraft, degree-50 harmonics and a Sun/Moon third body, that name
# resolution was 741 of the 7606 profile samples taken inside the constellation
# RHS -- ~10% of the derivative evaluation spent lowercasing "Sun" and "Moon"
# once per spacecraft -- and 706 of the 1457 sampled allocation events.
#
# The names come from a handful of model and planet fields and never change
# during a run, so the resolved form is interned and the hot path becomes one
# dictionary read with no allocation.
#
# Publication is copy-on-write behind a lock: a reader takes the table by an
# atomic load and that table is never mutated afterwards, so a reader can never
# observe a rehash in progress even though the RHS resolves names from many
# threads. The interned value is exactly the String the uncached expression
# produces, so every downstream comparison, dictionary key and SPICE query is
# unchanged.
mutable struct _SpiceQueryNameIntern
    @atomic table::Dict{String, String}
end

const _SPICE_QUERY_NAME_INTERN = _SpiceQueryNameIntern(Dict{String, String}())
const _SPICE_QUERY_NAME_INTERN_LOCK = ReentrantLock()

@noinline function _intern_spice_query_name(name::String)::String
    return lock(_SPICE_QUERY_NAME_INTERN_LOCK) do
        current = @atomic :acquire _SPICE_QUERY_NAME_INTERN.table
        existing = get(current, name, nothing)
        existing === nothing || return existing
        resolved = _spice_query_name_uncached(name)
        # Copy-on-write: publish a table that no reader is walking.
        updated = copy(current)
        updated[name] = resolved
        @atomic :release _SPICE_QUERY_NAME_INTERN.table = updated
        return resolved
    end
end

@inline function _spice_query_name(name::String)::String
    table = @atomic :acquire _SPICE_QUERY_NAME_INTERN.table
    cached = get(table, name, nothing)
    cached === nothing || return cached
    return _intern_spice_query_name(name)
end
@inline function _resolve_third_body_mu(name::String)::Float64
    key = _mu_lookup_name(name)
    μ = get(_THIRD_BODY_MU, key, NaN)
    isfinite(μ) || throw(ArgumentError("Unsupported third body '$name' for NBodyGravityModel. Add its GM to _THIRD_BODY_MU in Perturbations.jl."))
    return μ
end

@inline function _spice_lock()
    mod = @__MODULE__
    while true
        if isdefined(mod, :RuntimeServices)
            return getproperty(mod, :RuntimeServices).SPICE_LOCK
        end
        parent = parentmodule(mod)
        parent === mod && break
        mod = parent
    end
    error("RuntimeServices.SPICE_LOCK not found in module ancestry for perturbations.jl")
end

# N-body gravity perturbation model
struct NBodyGravityModel{P <: AbstractPlanet, NP <: Tuple{Vararg{String}}, NM <: Tuple{Vararg{Float64}}} <: AbstractForceTorqueModel
    body_names::NP  # Names of celestial bodies to include
    body_mus::NM    # Gravitational parameters [m^3/s^2] for each third body
    primary_body_name::String # Name of the primary body
    planet::P # Planet data for primary body
end

@inline function _make_nbody_scratch_workspace(n_bodies::Int)::NBodyScratchWorkspace
    n_bodies >= 0 || throw(ArgumentError("NBody scratch workspace size must be >= 0, got $n_bodies"))
    pos_primary_k_all = [SVector{3, Float64}(0.0, 0.0, 0.0) for _ in 1:n_bodies]
    body_force_ii = [SVector{3, Float64}(0.0, 0.0, 0.0) for _ in 1:n_bodies]
    return NBodyScratchWorkspace(pos_primary_k_all, body_force_ii)
end

@inline function _ensure_nbody_workspace_capacity!(
    workspace::NBodyScratchWorkspace,
    n_bodies::Int,
    n_workers::Int
)::NBodyScratchWorkspace
    if length(workspace.pos_primary_k_all) < n_bodies
        resize!(workspace.pos_primary_k_all, n_bodies)
    end
    if length(workspace.body_force_ii) < n_bodies
        resize!(workspace.body_force_ii, n_bodies)
    end
    return workspace
end

@inline function _nbody_workspace_for_sat!(
    param::ODEParams,
    sat_idx::Int,
    n_bodies::Int,
    n_workers::Int
)::NBodyScratchWorkspace
    workspaces = param.shared_buffers.nbody_workspaces
    if sat_idx > length(workspaces)
        return _ensure_nbody_workspace_capacity!(_make_nbody_scratch_workspace(n_bodies), n_bodies, n_workers)
    end

    sat_entry = @inbounds workspaces[sat_idx]
    workspace = if sat_entry === nothing
        created = _make_nbody_scratch_workspace(n_bodies)
        @inbounds workspaces[sat_idx] = created
        created
    else
        sat_entry::NBodyScratchWorkspace
    end
    _ensure_nbody_workspace_capacity!(workspace, n_bodies, n_workers)
    return workspace
end

@inline function _canonical_harmonics_normalization(normalization)::Symbol
    norm = Symbol(normalization)
    if norm === :full || norm === :fully_normalized
        return :full
    elseif norm === :schmidt || norm === :schmidt_quasi_normalized || norm === :schmidt_quasinormalized
        return :schmidt
    elseif norm === :unnormalized || norm === :none
        return :unnormalized
    end
    throw(ArgumentError(
        "Unsupported gravitational harmonics normalization '$normalization'. " *
        "Supported values are :full (or :fully_normalized), :schmidt, and :unnormalized."
    ))
end

@inline function _fully_normalized_legendre_scale(l::Int, m::Int)::Float64
    l >= 0 || throw(ArgumentError("Degree must be >= 0, got $l."))
    0 <= m <= l || throw(ArgumentError("Order must satisfy 0 <= m <= l, got l=$l, m=$m."))
    δ0m = (m == 0) ? 1.0 : 0.0
    ratio = exp(0.5 * (loggamma(l - m + 1) - loggamma(l + m + 1)))
    return sqrt((2.0 - δ0m) * (2.0 * l + 1.0)) * ratio
end

@inline function _convert_harmonics_coefficients_to_full!(
    C::AbstractMatrix{Float64},
    S::AbstractMatrix{Float64},
    L::Int,
    M::Int,
    normalization::Symbol
)::Nothing
    norm = _canonical_harmonics_normalization(normalization)
    norm === :full && return nothing

    @inbounds for l in 0:L
        i = l + 1
        for m in 0:min(M, l)
            j = m + 1
            scale = if norm === :schmidt
                sqrt(2.0 * l + 1.0)
            else
                _fully_normalized_legendre_scale(l, m)
            end
            C[i, j] /= scale
            S[i, j] /= scale
        end
    end
    return nothing
end

struct GravitationalHarmonicsModel{P <: AbstractPlanet} <: AbstractForceTorqueModel
    L::Int64 # Degree
    M::Int64 # Order
    C::Matrix{Float64} # Cosine coefficients stored in fully normalized form
    S::Matrix{Float64} # Sine coefficients stored in fully normalized form
    A::Matrix{Float64} # Preallocated ALF array
    R::Vector{Float64} # Preallocated real terms powers
    I::Vector{Float64} # Preallocated imaginary terms vector
    VR01::Matrix{Float64} # Preallocated VR01 array
    VR11::Matrix{Float64} # Preallocated VR11 array
    N1::Matrix{Float64} # Preallocated N1 array
    N2::Matrix{Float64} # Preallocated N2 array
    sqrt_2n_plus_3::Vector{Float64} # Precalculated sqrt(2n+3) values
    coefficient_normalization::Symbol # Canonicalized source normalization keyword
    active_orders_by_degree::Vector{Vector{Int}} # Nonzero tesseral/sectoral orders per degree (m >= 1)
    reference_radius_m::Float64 # Reference radius the harmonics coefficients were solved/normalized against
    gm_m3s2::Float64 # Gravitational parameter associated with this specific gravity solution
    include_central::Bool # Include the inverse-square primary-body term in this gravity model
    degree_cap_tolerance::Float64 # Allowed dropped-degree acceleration relative to GM/r^2; 0 disables the cap
    degree_cap_radii_m::Vector{Float64} # [c + 1] smallest radius at which cutting after degree c meets the tolerance; empty when disabled
    planet::P # Planet data for primary body
end

# Gravity coefficient files may carry a `#`-prefixed metadata header (reference
# radius, GM, source citation) documenting the specific gravity solution the
# coefficients were fit against -- this is *not* the same thing as the generic
# per-planet Rp_e/μ used elsewhere (atmosphere, orbit propagation, etc.), since
# different gravity solutions for the same body are commonly normalized against
# slightly different reference radii/GM (e.g. Mars-50c vs GMM-2B differ by
# ~0.08% in reference radius). `CSV.File`/`CSV.Rows` are called with
# `comment="#"` elsewhere in this file so these lines are transparently
# skipped by the coefficient parser; this function re-reads them separately to
# recover the values.
@inline function _read_harmonics_source_metadata(coefficients_file::String)::Dict{String, Float64}
    metadata = Dict{String, Float64}()
    isfile(coefficients_file) || return metadata
    open(coefficients_file) do io
        for line in eachline(io)
            startswith(line, "#") || break
            m = match(r"^#\s*(reference_radius_m|gm_m3s2)\s*[:=]\s*([-+0-9.eE]+)\s*$", line)
            m === nothing && continue
            metadata[m.captures[1]] = parse(Float64, m.captures[2])
        end
    end
    return metadata
end

# The coefficients are normalized to the model's own GM and reference radius, so
# a potential computed with any other pair is inconsistent. There is no fallback
# to the planet's values: a file without them (and no explicit keyword) is an error.
function _harmonics_file_parameter(coefficients_file::String, key::String)::Float64
    metadata = _read_harmonics_source_metadata(coefficients_file)
    haskey(metadata, key) && return metadata[key]
    throw(ArgumentError("Gravity coefficient file '$coefficients_file' has no '# $key:' metadata line " *
        "and no explicit keyword was given; the harmonic potential needs the GM and reference radius the " *
        "coefficients were solved with (see data/planets/gravity/README.md)."))
end

@inline function _make_harmonics_scratch_workspace(model::GravitationalHarmonicsModel)::HarmonicsScratchWorkspace
    L = model.L
    # Same rolling window as the batch kernel (see HarmonicsBatchWorkspace),
    # with the row as the slow index so each row is a unit-stride column.
    # The full (L+4)^2 triangle was ~23 KB per spacecraft at degree 50; one
    # workspace per spacecraft put 90 MB in play at 4096 spacecraft.
    A = zeros(Float64, L + 4, 3)
    diag = zeros(Float64, L + 4)
    diag[1] = 1.0
    @inbounds for l = 1:(L + 2)
        i = l + 1
        diag[i] = sqrt((2 * l + 1) / (2 * l)) * diag[i - 1]
    end
    return HarmonicsScratchWorkspace(A, diag, zeros(Float64, L + 4), zeros(Float64, L + 4))
end

@inline function _harmonics_workspace_for_sat!(
    model::GravitationalHarmonicsModel,
    param::ODEParams,
    sat_idx::Int
)::HarmonicsScratchWorkspace
    workspaces = param.shared_buffers.harmonics_workspaces
    if sat_idx > length(workspaces)
        return _make_harmonics_scratch_workspace(model)
    end

    sat_entry = @inbounds workspaces[sat_idx]
    sat_map = if sat_entry === nothing
        created = Dict{UInt, HarmonicsScratchWorkspace}()
        @inbounds workspaces[sat_idx] = created
        created
    else
        sat_entry::Dict{UInt, HarmonicsScratchWorkspace}
    end

    key = objectid(model)
    workspace = get(sat_map, key, nothing)
    if workspace === nothing
        workspace = _make_harmonics_scratch_workspace(model)
        sat_map[key] = workspace
    end
    return workspace
end

# ---------------------------------------------------------------------------
# Batched harmonics workspace — satellite index is the first (fastest) dimension
# so that @inbounds loops over the batch are unit-stride in memory.
# ---------------------------------------------------------------------------

# Row r of the ALF triangle lives in slot ((r-1) % 3) + 1 of the rolling window.
# Degree l touches rows l, l+1 and l+2, which are three consecutive rows and so
# always three distinct slots.
@inline _harmonics_row_slot(row::Int)::Int = ((row - 1) % 3) + 1

# Tail of the degree sum beyond degree `c`, as an acceleration relative to
# GM/r^2: each degree l contributes at most (l+1) sqrt(2l+1) K_l (Re/r)^l, with
# K_l the root-sum-square of its fully normalized coefficients.
function _harmonics_degree_cap_radii(
    C::Matrix{Float64}, S::Matrix{Float64}, L::Int, M::Int, RE::Float64, tolerance::Float64,
)::Vector{Float64}
    tolerance > 0.0 || return Float64[]
    K = [sqrt(sum(abs2, C[l + 1, 1:(min(l, M) + 1)]) + sum(abs2, S[l + 1, 1:(min(l, M) + 1)])) for l in 0:L]
    tail(c, r) = sum((l + 1) * sqrt(2l + 1) * K[l + 1] * (RE / r)^l for l in (c + 1):L; init=0.0)
    radii = zeros(Float64, L + 1)
    for c in 0:(L - 1)
        lo, hi = 0.5 * RE, 1.0e6 * RE
        # Bisection on log r; the tail decreases monotonically in r.
        while hi / lo > 1 + 1e-12
            mid = sqrt(lo * hi)
            tail(c, mid) <= tolerance ? (hi = mid) : (lo = mid)
        end
        radii[c + 1] = hi
    end
    # Cutting fewer degrees never needs a larger radius.
    for c in (L - 1):-1:0
        radii[c + 1] = max(radii[c + 1], radii[c + 2])
    end
    return radii
end

# Smallest degree whose dropped tail is within tolerance at this radius; L when
# the cap is off.
@inline function _harmonics_effective_degree(model::GravitationalHarmonicsModel, pos::SVector{3, Float64})::Int
    radii = model.degree_cap_radii_m
    isempty(radii) && return model.L
    # The frame rotation preserves length, so the inertial position gives the
    # radius without the planet-frame transform.
    r = sqrt(pos[1]^2 + pos[2]^2 + pos[3]^2)
    # Scan down from L: the radii do not increase with c, and a spacecraft near
    # the planet, the common case, keeps every degree after one comparison.
    c = model.L
    @inbounds while c > 0 && r >= radii[c]
        c -= 1
    end
    return c
end

struct HarmonicsBatchWorkspace
    # Rolling 3-row window over the ALF triangle, not the whole [B, L+4, L+4]
    # triangle. Degree l reads rows l and l+1 and writes row l+2, so exactly
    # three rows are live at any point; row r lives in slot ((r-1) % 3) + 1.
    #
    # The full triangle was 91 MB at B=4096, L=50 -- past this box's 64 MB L3,
    # which is what made the kernel bandwidth-bound at large B (see the
    # register-blocking result: strip-mining regressed 0.87x median because it
    # turned contiguous column walks into strided gathers). The window is
    # 3/(L+4) of that: 5.1 MB at the same point, which stays resident.
    A::Array{Float64, 3}    # [B, 3, L+4]
    # Position-independent diagonal A[r, r], previously stored in the triangle
    # itself and never overwritten. A rolling slot cannot hold it across the
    # rows that share the slot, so it is precomputed once per model instead.
    diag::Vector{Float64}    # [L+4]
    R::Matrix{Float64}       # [B, M+3]
    I::Matrix{Float64}       # [B, M+3]
    s_vec::Vector{Float64}   # x/r per satellite
    t_vec::Vector{Float64}   # y/r per satellite
    u_vec::Vector{Float64}   # z/r per satellite
    inv_r::Vector{Float64}
    degree_cap::Vector{Int}  # effective degree per satellite
    degree_count::Vector{Int} # [L+2] counting-sort offsets by effective degree
    perm::Vector{Int}        # position b -> batch member, ordered by degree_cap descending when capped
    sat_idx::Vector{Int}     # position b -> satellite index for the Phase 5 scatter
    mass::Vector{Float64}
    rVec::Matrix{Float64}    # [3, B] planet-frame positions
    ρ::Vector{Float64}
    ρ_np1::Vector{Float64}
    rr::Vector{Float64}
    a1::Vector{Float64}
    a2::Vector{Float64}
    a3::Vector{Float64}
    a4::Vector{Float64}
    sum1::Vector{Float64}
    sum2::Vector{Float64}
    sum3::Vector{Float64}
    sum4::Vector{Float64}
end

function _make_harmonics_batch_workspace(model::GravitationalHarmonicsModel, batch_size::Int)
    L = model.L
    M = model.M
    B = batch_size
    A = zeros(Float64, B, 3, L + 4)
    # Diagonal elements are position-independent. Same recurrence, same order,
    # same values as the in-triangle version this replaces.
    diag = zeros(Float64, L + 4)
    diag[1] = 1.0
    @inbounds for l = 1:(L + 2)
        i = l + 1
        diag[i] = sqrt((2 * l + 1) / (2 * l)) * diag[i - 1]
    end
    z = B -> zeros(Float64, B)
    return HarmonicsBatchWorkspace(
        A,
        diag,
        zeros(Float64, B, M + 3),
        zeros(Float64, B, M + 3),
        z(B), z(B), z(B), z(B), zeros(Int, B), zeros(Int, L + 2), zeros(Int, B), zeros(Int, B), z(B),
        zeros(Float64, 3, B),
        z(B), z(B), z(B), z(B), z(B), z(B), z(B), z(B), z(B), z(B), z(B),
    )
end

# Per-worker workspace pools, keyed by objectid(model).
#
# Each model owns a short list of pools (oldest first), one per (workers, rows)
# shape that has been asked for, and a request is served by the newest pool that
# fits it: at least `n_workers` workspaces, and rows in
# [batch_size, HARMONICS_BATCH_POOL_MAX_ROW_RATIO * batch_size]. The list is
# replaced, never mutated (copy-on-write), so the lock-free read in the fast
# path below and the snapshot/restore helpers see a consistent value.
#
# This replaces a grow-only rule ("keep the widest x tallest pool for the
# model's lifetime"). That rule protected the per-region width search, which
# alternates widths, from rebuilding the whole pool on every switch. It also
# meant any one oversized request -- the calibration sweep's allotment-1 flat
# candidate asks for a 4096-row workspace, a pinned width-4 plan for 1024 -- left
# every later 16-worker solve slicing 256-row batches out of 1024- or 4096-row
# workspaces (leading dimension of the Legendre/recursion arrays), measured about
# 7% slower per RHS call at 4096 satellites, 16 threads. A workspace's rows only
# set its leading dimension and capacity; the kernel loops over the slice it was
# given, so which pool serves a request cannot change a result.
#
# The rebuild cost the old rule avoided stays bounded: at most
# HARMONICS_BATCH_POOL_MAX_SHAPES pools per model are kept (oldest evicted), so a
# search that alternates between a few widths builds each once and then reuses it.
#
# The key -> pools map is itself copy-on-write: a published Dict is never
# mutated. Writers (under the lock) build an updated copy and publish it with an
# atomic store; the lock-free fast path does one atomic load and reads that
# immutable Dict, so it can never observe an insert or rehash in progress.
# Dead models' keys stay until the next snapshot/restore, so each miss copies the
# map (O(models alive over the process), misses only; hits are untouched).
mutable struct _HarmonicsPoolMap
    @atomic d::Dict{UInt, Vector{Vector{HarmonicsBatchWorkspace}}}
end
const _HARMONICS_BATCH_POOL = _HarmonicsPoolMap(Dict{UInt, Vector{Vector{HarmonicsBatchWorkspace}}}())
const _HARMONICS_BATCH_POOL_LOCK = ReentrantLock()

# ASSUMED, not measured: a pool up to this many times taller than the request is
# reused. 2 matches the spacing of the width ladder (halving the width doubles
# the slice), so neighboring rungs share a pool, while the 4x-16x oversize that
# showed the slowdown is rebuilt. Not fitted to a benchmark.
const HARMONICS_BATCH_POOL_MAX_ROW_RATIO = 2
# ASSUMED, not measured: pools kept per model. Enough for a few distinct widths
# of a width search; memory per pool is n_workers x rows x O(L) doubles.
const HARMONICS_BATCH_POOL_MAX_SHAPES = 4

@inline function _harmonics_pool_fits(pool::Vector{HarmonicsBatchWorkspace}, n_workers::Int, batch_size::Int)::Bool
    isempty(pool) && return false
    length(pool) >= n_workers || return false
    rows = size(pool[1].A, 1)
    return batch_size <= rows <= HARMONICS_BATCH_POOL_MAX_ROW_RATIO * batch_size
end

function _find_harmonics_pool(shapes, n_workers::Int, batch_size::Int)
    shapes === nothing && return nothing
    for i in length(shapes):-1:1
        _harmonics_pool_fits(shapes[i], n_workers, batch_size) && return shapes[i]
    end
    return nothing
end

function _get_harmonics_batch_pool(
    model::GravitationalHarmonicsModel,
    n_workers::Int,
    batch_size::Int,
)::Vector{HarmonicsBatchWorkspace}
    key = objectid(model)
    hit = _find_harmonics_pool(get(@atomic(_HARMONICS_BATCH_POOL.d), key, nothing), n_workers, batch_size)
    hit === nothing || return hit
    return lock(_HARMONICS_BATCH_POOL_LOCK) do
        cur = @atomic _HARMONICS_BATCH_POOL.d
        shapes = get(cur, key, nothing)
        again = _find_harmonics_pool(shapes, n_workers, batch_size)
        again === nothing || return again
        pool = [_make_harmonics_batch_workspace(model, batch_size) for _ in 1:n_workers]
        updated = shapes === nothing ? [pool] : vcat(shapes, [pool])
        length(updated) > HARMONICS_BATCH_POOL_MAX_SHAPES &&
            (updated = updated[(end - HARMONICS_BATCH_POOL_MAX_SHAPES + 1):end])
        next = copy(cur)
        next[key] = updated
        @atomic _HARMONICS_BATCH_POOL.d = next
        return pool
    end
end

# Snapshot/restore of the pool for callers that visit many shapes temporarily.
#
# The pool getter now keeps each shape right-sized, so an oversized request no
# longer degrades later solves; what the sweep still leaves behind is memory
# (its allotment-1 and -2 candidates build 2048-4096-row pools, up to 260 MB at
# 4096 satellites) and an eviction of the pools the solve had before it. The
# snapshot is a shallow copy of the key -> list-of-pools map; lists are replaced,
# never mutated, so restoring the entry object restores the pre-snapshot state
# exactly. Entries created after the snapshot are removed; entries that existed
# are put back. Results are unaffected: workspaces are scratch.
harmonics_batch_pool_snapshot() = lock(_HARMONICS_BATCH_POOL_LOCK) do
    # Published Dicts are immutable, so the snapshot is the Dict itself.
    @atomic _HARMONICS_BATCH_POOL.d
end

function harmonics_batch_pool_restore!(snapshot::Dict{UInt, Vector{Vector{HarmonicsBatchWorkspace}}})::Nothing
    lock(_HARMONICS_BATCH_POOL_LOCK) do
        # Publishing the snapshot itself drops entries created since and puts
        # back those that existed; it is never mutated afterwards.
        @atomic _HARMONICS_BATCH_POOL.d = snapshot
    end
    return nothing
end

# Fetch the solve's batch pool. The pools live in the solve's own `pool_ref`
# (a list of shapes, same fit and eviction rules as the process-wide map above),
# never in the shared map: concurrent solves that share one gravity model would
# otherwise hand the same scratch workspaces to workers of different solves, which
# write them at the same time. That corrupted forces and hung concurrent flat
# runs. Workspaces are scratch and the kernel loops over the slice it is given, so
# which pool serves a request cannot change a result.
function _get_harmonics_batch_pool_cached!(
    pool_ref::Base.RefValue{Any},
    model::GravitationalHarmonicsModel,
    n_workers::Int,
    batch_size::Int,
)::Vector{HarmonicsBatchWorkspace}
    shapes = pool_ref[]
    hit = _find_harmonics_pool(shapes, n_workers, batch_size)
    hit === nothing || return hit
    pool = [_make_harmonics_batch_workspace(model, batch_size) for _ in 1:n_workers]
    updated = shapes === nothing ? [pool] : vcat(shapes, [pool])
    length(updated) > HARMONICS_BATCH_POOL_MAX_SHAPES &&
        (updated = updated[(end - HARMONICS_BATCH_POOL_MAX_SHAPES + 1):end])
    pool_ref[] = updated
    return pool
end

# Batched harmonics kernel: processes satellites item_start..item_end together.
# Coefficients (C, S, VR01, VR11) are loaded once per (degree, order) pair
# and reused across the batch, whose loops LLVM is free to vectorise.
#
# BIT-IDENTICAL to `_harmonics_scalar_force_ii` by construction. Two properties
# make that true and both are load-bearing:
#
#   1. No `@turbo` or `@fastmath`, and `@simd ivdep` only on the three
#      per-degree batch loops (`b = 1:B`), never across `l` or `j`. `@turbo`
#      and `@fastmath` license reassociation and FMA contraction, which is
#      what made the previous batched kernel round differently from the
#      scalar one; `@simd ivdep` licenses neither on its own, it only tells
#      LLVM the iterations don't alias. That is true here regardless of batch
#      size: each `b` writes only its own workspace slot and reads no other
#      iteration's, so there is no loop-carried dependency to reorder and no
#      reduction for the annotation to reassociate — the per-satellite
#      floating-point operations stay exactly where the scalar kernel puts
#      them. Plain `@inbounds` on the other loops leaves LLVM to prove
#      vectorisability on its own, which it does above a batch-size threshold
#      only; `@simd ivdep` makes the same vectorisation unconditional (see
#      `git log -1 cd212833aa`).
#   2. The nesting is degree, then order, then batch. For any one satellite the
#      sum1..sum4 accumulations therefore run in exactly the scalar kernel's
#      sequence. Hoisting the batch loop outwards, or reducing across the batch,
#      would break it.
function _harmonics_flat_batch_kernel!(
    slots::Array{Float64, 3},
    eff_idx::Int,
    model::GravitationalHarmonicsModel,
    sc_state,
    work_items::Vector{Int},
    item_start::Int,
    item_end::Int,
    lpi::SMatrix{3, 3, Float64, 9},
    ws::HarmonicsBatchWorkspace,
)::Nothing
    B = item_end - item_start + 1
    B <= 0 && return nothing

    L = model.L
    M = model.M
    RE = model.reference_radius_m
    μ = model.gm_m3s2
    A = ws.A
    R = ws.R
    I = ws.I

    # Phase 1: gather per-satellite position components and initialise accumulators.
    # When capped, satellites are laid out by effective degree, descending (stable),
    # so that degree l touches the leading n_l positions only. The single-worker
    # route hands the whole constellation over as one batch, so a masked loop would
    # leave far satellites paying for the degrees of the nearest one.
    capped = !isempty(model.degree_cap_radii_m)
    if capped
        @inbounds for b = 1:B
            sc = sc_state[work_items[item_start + b - 1]]
            ws.degree_cap[b] = _harmonics_effective_degree(model, SVector{3, Float64}(sc[1], sc[2], sc[3]))
        end
        # Stable counting sort by degree, descending. The kernel runs every RHS
        # call, so this must not allocate.
        counts = ws.degree_count
        fill!(counts, 0)
        @inbounds for b = 1:B
            counts[ws.degree_cap[b] + 1] += 1
        end
        first_slot = 0
        @inbounds for d = L:-1:0
            n_d = counts[d + 1]
            counts[d + 1] = first_slot
            first_slot += n_d
        end
        @inbounds for b = 1:B
            d = ws.degree_cap[b] + 1
            counts[d] += 1
            ws.perm[counts[d]] = b
        end
    end
    @inbounds for b = 1:B
        src = capped ? ws.perm[b] : b
        sat_idx = work_items[item_start + src - 1]
        ws.sat_idx[b] = sat_idx
        sc = sc_state[sat_idx]
        pos_ii = SVector{3, Float64}(sc[1], sc[2], sc[3])
        rVec, inv_r_b, s_b, t_b, u_b = _harmonics_frame_terms(lpi, pos_ii)
        ws.rVec[1, b] = rVec[1]
        ws.rVec[2, b] = rVec[2]
        ws.rVec[3, b] = rVec[3]
        ws.s_vec[b]   = s_b
        ws.t_vec[b]   = t_b
        ws.u_vec[b]   = u_b
        ws.inv_r[b]   = inv_r_b
        ws.degree_cap[b] = _harmonics_effective_degree(model, pos_ii)
        ws.mass[b]    = sc[7]
        ws.ρ[b]       = RE * inv_r_b
        ws.ρ_np1[b]   = -μ * inv_r_b * ws.ρ[b]
        ws.a1[b] = 0.0
        ws.a2[b] = 0.0
        ws.a3[b] = 0.0
        ws.a4[b] = 0.0
    end

    # Phase 2: seed the two base rows of the recursion. Every later row is built
    # inside Phase 4, into its rolling slot, immediately before the degree that
    # reads it — the sub-diagonal pre-pass over all L+1 rows is gone with the
    # full triangle.
    #
    # `zcol` here and in Phase 4 is the one column per row that the kernel reads
    # but never writes, and which therefore has to hold zero: column r+1 while
    # r-1 <= M (the triangle's zero above the diagonal), column M+2 past that
    # (the order truncation — mathematically A[l, M+1] is nonzero for M+1 <= l,
    # but the recursion stops at M+1 columns, so the full-triangle version read
    # its allocation zero there and this must too). Every other column read for
    # row r is written by the recursion, the sub-diagonal or the diagonal.
    # Zeroing it is what makes a slot safe to reuse — three rows later within
    # this call, and on the next call, which maps different rows onto the same
    # three slots and would otherwise leave a late row's columns visible to an
    # early one.
    slot_1 = _harmonics_row_slot(1)
    slot_2 = _harmonics_row_slot(2)
    diag_2 = ws.diag[2]
    @inbounds for b = 1:B
        A[b, slot_1, 1] = 1.0
        A[b, slot_1, 2] = 0.0
        A[b, slot_2, 1] = ws.u_vec[b] * sqrt_3
        A[b, slot_2, 2] = diag_2
        A[b, slot_2, 3] = 0.0
    end

    # Phase 3: longitude trig recurrence R[b,j] + i*I[b,j] = (s[b]+i*t[b])^(j-1).
    @inbounds for b = 1:B
        R[b, 1] = 1.0
        I[b, 1] = 0.0
    end
    @inbounds for j = 2:(M + 2)
        @inbounds for b = 1:B
            sv  = ws.s_vec[b]
            tv  = ws.t_vec[b]
            Rn  = R[b, j - 1]
            In  = I[b, j - 1]
            R[b, j] = sv * Rn - tv * In
            I[b, j] = sv * In + tv * Rn
        end
    end

    # Phase 4: main degree/order accumulation — coefficients loaded once per (l,m)
    # pair and reused across the batch. The nesting (degree, then order, then
    # batch) is what makes this bit-identical to the scalar kernel: for a fixed
    # satellite the sums are accumulated in exactly the scalar sequence.
    L_batch = capped ? ws.degree_cap[1] : L
    n_active = B
    @inbounds for l = 1:L_batch
        if capped
            while ws.degree_cap[n_active] < l
                n_active -= 1
            end
        end
        row = l + 1
        next_row = row + 1
        slot_prev = _harmonics_row_slot(row - 1)
        slot_row = _harmonics_row_slot(row)
        slot_next = _harmonics_row_slot(next_row)

        # Build row l+2, the only row this degree creates. The full-triangle
        # version wrapped this in `next_row > max_recur_row` beside a companion
        # `row > max_recur_row` branch; the companion was dead and this guard
        # always true, because max_recur_row is l+2 after iteration l while row
        # is l+1. One row per degree is exactly what the three live slots hold.
        jmax_next = min(max(M, 1) + 1, l)
        for j = 1:jmax_next
            N1v = model.N1[next_row, j]
            N2v = model.N2[next_row, j]
            @inbounds for b = 1:n_active
                A[b, slot_next, j] = ws.u_vec[b] * N1v * A[b, slot_row, j] - N2v * A[b, slot_prev, j]
            end
        end
        # m_cap, not M: the recursion's column bound is min(max(M, 1) + 1, l), so
        # at M = 0 it still writes column 2 and zeroing M + 2 = 2 here would
        # clobber it. Every M >= 1 is unaffected, which is why only the
        # zonal-only configuration saw it.
        m_cap = max(M, 1)
        zcol_next = (next_row - 1) <= m_cap ? (next_row + 1) : (m_cap + 2)
        if zcol_next <= L + 4
            @inbounds for b = 1:n_active
                A[b, slot_next, zcol_next] = 0.0
            end
        end
        # Sub-diagonal and diagonal, written after the zeroing so that a zcol
        # landing on either is restored rather than lost.
        sub_j = next_row - 1
        s2n3 = model.sqrt_2n_plus_3[next_row - 2]
        sub_diag_src = ws.diag[sub_j]
        diag_next = ws.diag[next_row]
        @inbounds for b = 1:n_active
            A[b, slot_next, sub_j] = ws.u_vec[b] * s2n3 * sub_diag_src
            A[b, slot_next, next_row] = diag_next
        end

        @inbounds for b = 1:n_active
            ws.ρ_np1[b] *= ws.ρ[b]
            ws.rr[b]   = ws.ρ_np1[b] / RE
            ws.sum1[b] = 0.0
            ws.sum2[b] = 0.0
            ws.sum3[b] = 0.0
            ws.sum4[b] = 0.0
        end

        # m=0 zonal term: I[b,1]==0 and R[b,1]==1 always, so D0 = C0*sqrt_2.
        C0      = model.C[row, 1]
        D0      = C0 * sqrt_2
        VR01_r1 = model.VR01[row, 1]
        VR11_r1 = model.VR11[row, 1]
        @inbounds @simd ivdep for b = 1:n_active
            ws.sum3[b] += VR01_r1 * A[b, slot_row, 2] * D0
            ws.sum4[b] += VR11_r1 * A[b, slot_next, 2] * D0
        end

        active_orders = model.active_orders_by_degree[row]
        for idx in eachindex(active_orders)
            ord    = active_orders[idx]
            j      = ord + 1
            Cv     = model.C[row, j]
            Sv     = model.S[row, j]
            VR01v  = model.VR01[row, j]
            VR11v  = model.VR11[row, j]
            ordf   = Float64(ord)
            @inbounds @simd ivdep for b = 1:n_active
                R_prev = R[b, j - 1]
                I_prev = I[b, j - 1]
                Rj     = R[b, j]
                Ij     = I[b, j]
                D = (Cv * Rj    + Sv * Ij)    * sqrt_2
                E = (Cv * R_prev + Sv * I_prev) * sqrt_2
                F = (Sv * R_prev - Cv * I_prev) * sqrt_2
                mA = ordf * A[b, slot_row, j]
                ws.sum1[b] += mA * E
                ws.sum2[b] += mA * F
                ws.sum3[b] += VR01v * A[b, slot_row, j + 1] * D
                ws.sum4[b] += VR11v * A[b, slot_next, j + 1] * D
            end
        end

        @inbounds @simd ivdep for b = 1:n_active
            ws.a1[b] += ws.rr[b] * ws.sum1[b]
            ws.a2[b] += ws.rr[b] * ws.sum2[b]
            ws.a3[b] += ws.rr[b] * ws.sum3[b]
            ws.a4[b] -= ws.rr[b] * ws.sum4[b]
        end
    end

    # Phase 5: back-transform to inertial frame and scatter into totals.
    include_central = model.include_central
    @inbounds for b = 1:B
        sat_idx  = ws.sat_idx[b]
        sv       = ws.s_vec[b]
        tv       = ws.t_vec[b]
        uv       = ws.u_vec[b]
        inv_r_b  = ws.inv_r[b]
        mass_b   = ws.mass[b]
        rVec_b   = SVector{3, Float64}(ws.rVec[1, b], ws.rVec[2, b], ws.rVec[3, b])
        force_ii, _ = _harmonics_back_transform(
            ws.a1[b], ws.a2[b], ws.a3[b], ws.a4[b], sv, tv, uv, inv_r_b,
            mass_b, rVec_b, lpi, μ, include_central,
        )
        slots[1, eff_idx, sat_idx] = force_ii[1]
        slots[2, eff_idx, sat_idx] = force_ii[2]
        slots[3, eff_idx, sat_idx] = force_ii[3]
    end
    return nothing
end

@inline function _harmonics_lpi_cache_key(model::GravitationalHarmonicsModel, param::ODEParams, et::Float64)
    return (
        model.planet.name,
        ephemerides_cache_key(param.args.environment_model.ephemerides_model),
        et,
    )
end

function _harmonics_lpi_at!(
    model::GravitationalHarmonicsModel,
    param::ODEParams,
    et::Float64
)::SMatrix{3, 3, Float64, 9}
    shared = param.shared_buffers
    key = _harmonics_lpi_cache_key(model, param, et)

    # The RHS evaluates all spacecraft at the same t. Avoid repeating the same
    # SPICE pxform inside every harmonics force evaluation.
    # The key slot is `Ref{Any}`; comparing against it untyped boxes `key`, a
    # heap allocation per spacecraft per RHS call on the per-spacecraft routes.
    cached_key = shared.harmonics_lpi_key[]
    if cached_key isa typeof(key) && cached_key == key
        return shared.harmonics_lpi[]
    end

    return lock(shared.harmonics_lpi_lock) do
        if shared.harmonics_lpi_key[] != key
            ephemerides_model = param.args.environment_model.ephemerides_model
            if ephemerides_requires_spice(ephemerides_model)
                Base.Threads.atomic_add!(shared.spice_runtime_counters.planet_pxform_runtime_calls, 1)
            end
            shared.harmonics_lpi[] = ephemerides_frame_lpi(ephemerides_model, model.planet, et)
            shared.harmonics_lpi_key[] = key
        end
        shared.harmonics_lpi[]
    end
end
