module SpaceAGORAGRAMSuiteExt

using SpaceAGORA
using GRAMSuite
using StaticArrays
using SPICE
using Serialization
using PrecompileTools: @compile_workload

const EM = SpaceAGORA.SimulationModel.EnvironmentModels
# Spelled out rather than routed through `RS` below: ci_architecture_contract_gate
# asserts this exact reference textually, because the one thing that must never
# drift here is which lock this is. Same reason the gate exists at all.
const GRAM_LOCK = SpaceAGORA.RuntimeServices.GRAM_LOCK
const RS = SpaceAGORA.RuntimeServices

include(joinpath("SpaceAGORAGRAMSuiteExt", "gram_grid_atmosphere.jl"))
include(joinpath("SpaceAGORAGRAMSuiteExt", "gram_near_surface_atmosphere.jl"))

# Attributed views of the one shared native lock. Same critical section, same
# mutual exclusion; the site only decides which occupancy counter the time lands
# in. See RuntimeServices' native-lock section for why occupancy is attributed
# by call site rather than by density-model family.
@inline _tl(site::Symbol) = RS.tracked_lock(site)

# Lock used to serialize native GRAM calls for this model instance. With
# SPACEAGORA_GRAM_LOCK_SCOPE=global every call in the process contends on
# GRAM_LOCK; with the default model scope only calls on the same wrapper
# instance serialize, so per-sample/per-worker model copies evaluate
# concurrently (the same instance-isolation premise as the isolated-pool batch
# path).
#
# Until an instance has completed its first native update since construction or
# reseed, its calls go through a `_FirstUpdateGate`: that update runs GRAM's
# one-time initialization, which on Earth reaches CSPICE (see
# `_gram_walk_sample`), and CSPICE is not thread-safe. Where the library keeps
# its CSPICE to itself (`EM._gram_native_spice_isolated`) there is nothing to
# serialize against and the gate is skipped.
#
# The gate decides, and clears the flag, while holding the process-wide lock, so
# on a model shared by several threads no caller can take the instance lock
# while an earlier caller is still waiting for the process-wide one. It never
# holds both locks: the ephemeris hook takes the global lock while an instance
# lock is held, so a global -> instance order could deadlock. A gate obtained
# before the flag was cleared and locked afterwards falls through to the scoped
# lock.
#
# The scoped lock's type differs by branch: the global branch is a tracked view
# of the shared lock, the per-model branch the instance's own `ReentrantLock`.
# GRAMSuite's `lock_obj` keyword is untyped and reaches it through `lock(f, l)`,
# so every kind works; the small Union splits at the call site.
#
# Per-model occupancy is deliberately NOT recorded: those calls do not contend
# on the shared lock at all, which is the entire point of that mode, so their
# absence from the shared counters is the correct reading. What is lost is the
# per-instance duty cycle, which needs its own counters if that mode is ever
# measured rather than merely offered.
struct _FirstUpdateGate{M}
    model::M
    clears::Bool # whether the call guarded by this gate is a native update
end

@inline _gram_scoped_lock(model::EM.GRAMAtmosphereModel) =
    (EM._gram_lock_scope() === :model && EM._gram_concurrent_instances_safe(model)) ? model.instance_lock : _tl(:gram_density)

function Base.lock(f, gate::_FirstUpdateGate)
    model = gate.model
    ran, result = lock(_tl(:gram_setup)) do
        model.first_update_pending[] || return (false, nothing)
        value = f()
        # Only after a normal return, so a failed first update keeps the guard.
        gate.clears && (model.first_update_pending[] = false)
        return (true, value)
    end
    return ran ? result : lock(f, _gram_scoped_lock(model))
end

# Whether a pending instance still needs the gate. An isolated library never
# does, so its flag is cleared on the first call: asking the library takes a
# process-wide lock, which every later call would otherwise pay.
function _gram_needs_first_update_gate!(model::EM.GRAMAtmosphereModel)::Bool
    EM._gram_native_spice_isolated(model.core) || return true
    model.first_update_pending[] = false
    return false
end

# For calls that do not run a native update (winds, last state, reseed).
@inline function _gram_call_lock(model::EM.GRAMAtmosphereModel)
    return model.first_update_pending[] && _gram_needs_first_update_gate!(model) ?
        _FirstUpdateGate(model, false) : _gram_scoped_lock(model)
end

# For the calls that run a native update, the only ones that may clear the flag.
@inline function _gram_update_lock(model::EM.GRAMAtmosphereModel)
    return model.first_update_pending[] && _gram_needs_first_update_gate!(model) ?
        _FirstUpdateGate(model, true) : _gram_scoped_lock(model)
end

function __init__()
    EM._GRAM_USE_GLOBAL_LOCK_FN[] = () -> GRAMSuite.gram_use_global_lock()
    EM._GRAM_DEFAULT_SURROGATE_FILE_FN[] = planet -> GRAMSuite.gram_default_surrogate_file(planet)
    EM._CLEAR_GRAM_STATIC_GRID_CACHE_FN[] = () -> GRAMSuite.clear_gram_static_grid_cache!()
    EM._CLEAR_GRAM_OFFLINE_SURROGATE_CACHE_FN[] = () -> GRAMSuite.clear_gram_offline_surrogate_cache!()
    GRAMSuite._GRAM_EPHEMERIS_STATE_FN[] = _gram_spice_ephemeris_state
    # See the comment on RuntimeServices.GRAM_LOCK/SPICE_LOCK: where libGRAM's
    # statically-linked CSPICE symbols are not hidden (macOS, and older Linux
    # builds), it exports the same internal symbol names as SpaceAGORA's own
    # SPICE.jl bindings, so GRAM model construction (the only unlocked-by-default
    # native-call path inside GRAMSuite.jl) must serialize against the same
    # process-wide lock as every other CSPICE-touching call. Construction stays
    # on this lock everywhere: the library is not known until the first
    # construction has loaded it, and loading the native wrapper mutates
    # process-global Julia state.
    GRAMSuite._GRAM_DEFAULT_LOCK_HOOK[] = GRAM_LOCK
    EM._COLLECT_UNREFERENCED_GRAM_ATMOSPHERES_FN[] = _collect_unreferenced_native_atmospheres!
end

# ---------------------------------------------------------------------------
# Native atmosphere accounting
#
# Every native GRAM atmosphere is freed by the wrapper's finalizer
# (GRAM Suite 2.0/Julia/types.jl, `Atmosphere`), i.e. only once the Julia
# collector has found it unreferenced -- and the collector decides when to run
# from the Julia heap alone, which a native atmosphere barely touches (its
# wrapper is two words; for Earth the native side is about 106 MB resident,
# measured). A process that builds one per run therefore holds every
# atmosphere it has discarded until the Julia heap happens to grow enough to
# trigger a collection. On a one-spacecraft-per-sample process-pool worker that
# was about 106 MB of resident memory per sample, with no collection at all in
# 147 samples under a 7.4 GB --heap-size-hint (docs/architecture/
# gram_thread_scaling.md, "Pool-worker memory growth").
#
# The counts below are exact: one per native atmosphere constructed through
# this extension, one per such atmosphere finalized. `run_simulation` calls
# `_collect_unreferenced_native_atmospheres!` after each run, which runs a full
# collection once `limit` more atmospheres are alive than were alive right after
# the previous collection it ran. Atmospheres still referenced survive it and
# move the baseline up, so a process that legitimately keeps many alive pays at
# most one collection per `limit` new ones. Collecting only changes when the
# native memory is released, never what any run computes.
# ---------------------------------------------------------------------------

const _NATIVE_ATMOSPHERES_CREATED = Threads.Atomic{Int}(0)
const _NATIVE_ATMOSPHERES_FINALIZED = Threads.Atomic{Int}(0)
const _NATIVE_ATMOSPHERES_BASELINE = Threads.Atomic{Int}(0)
const _NATIVE_COLLECT_IN_PROGRESS = Threads.Atomic{Bool}(false)

# DERIVED default: at the measured ~106 MB resident per Earth atmosphere, 8
# unreferenced atmospheres bound the excess at under 1 GB per process. The
# budget itself (about 1 GB) is ASSUMED; SPACEAGORA_GRAM_NATIVE_COLLECT_LIMIT
# overrides it, and 0 or "off" disables the collection.
const _NATIVE_COLLECT_LIMIT_DEFAULT = 8

function _native_collect_limit()::Int
    raw = lowercase(strip(get(ENV, "SPACEAGORA_GRAM_NATIVE_COLLECT_LIMIT", "")))
    isempty(raw) && return _NATIVE_COLLECT_LIMIT_DEFAULT
    raw == "off" && return 0
    parsed = tryparse(Int, raw)
    return parsed === nothing || parsed < 0 ? _NATIVE_COLLECT_LIMIT_DEFAULT : parsed
end

_native_atmospheres_live()::Int = _NATIVE_ATMOSPHERES_CREATED[] - _NATIVE_ATMOSPHERES_FINALIZED[]

function _track_native_atmosphere!(core)
    # A raw-core wrapper may hold a core that owns no native atmosphere (a
    # stand-in core, or one from an older GRAMSuite); there is nothing to count.
    hasfield(typeof(core), :gram_atmosphere) || return nothing
    atmosphere = getfield(core, :gram_atmosphere)
    ismutable(atmosphere) || return nothing
    Threads.atomic_add!(_NATIVE_ATMOSPHERES_CREATED, 1)
    # Counts only; the wrapper's own finalizer still frees the native object.
    finalizer(_ -> Threads.atomic_add!(_NATIVE_ATMOSPHERES_FINALIZED, 1), atmosphere)
    return nothing
end

function _collect_unreferenced_native_atmospheres!()::Bool
    limit = _native_collect_limit()
    limit > 0 || return false
    _native_atmospheres_live() - _NATIVE_ATMOSPHERES_BASELINE[] >= limit || return false
    # One collection at a time; a caller that finds one running skips it.
    Threads.atomic_cas!(_NATIVE_COLLECT_IN_PROGRESS, false, true) && return false
    try
        _native_atmospheres_live() - _NATIVE_ATMOSPHERES_BASELINE[] >= limit || return false
        GC.gc(true)
        _NATIVE_ATMOSPHERES_BASELINE[] = _native_atmospheres_live()
        return true
    finally
        _NATIVE_COLLECT_IN_PROGRESS[] = false
    end
end

# ---------------------------------------------------------------------------
# GRAM ephemeris-state bypass (see the long comment above
# GRAMSuite._gram_apply_user_ephemeris_state! for why this exists: GRAM's
# vendored native library has its own private, isolated CSPICE instance whose
# default kernels don't work for non-Earth bodies). Reimplements GRAM's own
# common/source/Ephemeris.cpp formulas using SpaceAGORA's working SPICE.jl
# bindings. Units/conventions matched to EphemerisStateC's fields: solarTime
# in hours, longitudeSun/subsolarLatitude/subsolarLongitude/solarZenithAngle
# in degrees, orbitalRadius in AU, oneWayLightTime in minutes, secondsPerSol
# in seconds.
# ---------------------------------------------------------------------------

const _GRAM_AU_KM = 149_597_870.7

# From NSSDCA Planetary Fact Sheet -- literal constants copied from
# Ephemeris::updateSecondsPerSol() in the vendored C++ (they are treated as
# fixed per-body values there too, not recomputed from ephemeris).
const _GRAM_SECONDS_PER_SOL = Dict(
    "VENUS" => 1.00872e7,
    "EARTH" => 86400.00,
    "MARS" => 88774.92,
    "JUPITER" => 35733.24,
    "URANUS" => 62064.0,
    "NEPTUNE" => 57996.0,
    "SATURN" => 38361.6,
    "TITAN" => 1377648.0,
)

function _gram_utc_string(initial_time)::String
    return string(
        Int(initial_time.year), "-", Int(initial_time.month), "-", Int(initial_time.day), " ",
        Int(initial_time.hour), ":", Int(initial_time.minute), ":", Float64(initial_time.second),
        " UTC"
    )
end

# ---------------------------------------------------------------------------
# Epoch-level ephemeris cache.
#
# Six of the eight EphemerisStateC fields -- longitudeSun, subsolarLatitude,
# subsolarLongitude, orbitalRadius, oneWayLightTime, secondsPerSol -- depend
# only on (body, epoch). They do NOT depend on the query lat/lon. Only
# solarTime and solarZenithAngle do, and both are closed-form arithmetic on the
# subsolar point.
#
# Every satellite in a constellation is evaluated at the same `el_time` within
# one right-hand-side call, so without a cache the four SPICE calls below
# (utc2et, spkpos, lspcn, subslr) run once per satellite per stage and
# serialize on the SPICE lock. Caching the epoch-level result collapses that to
# once per epoch -- the same "compute shared environment once, amortize across
# the constellation" mechanism already used for the N-body/SRP prepass.
#
# The cache holds ONE entry per body (the most recent epoch), not a growing
# map: `el_time` advances every step, so an unbounded Dict keyed on epoch would
# grow without limit over a mission. One entry is the right size because the
# access pattern is "all satellites at epoch t, then all satellites at t'".
#
# Set SPACEAGORA_GRAM_EPHEMERIS_CACHE=off to bypass (for A/B checking), which also
# bypasses the sampled table below; the cached and uncached paths compute bit-identical
# values, the table's do not.
#
# Locking: the cache is guarded by GRAM_LOCK, which is `const GRAM_LOCK =
# SPICE_LOCK` (runtime_services.jl:15) -- the same object that serializes every
# other CSPICE call in the process. That matters because the miss path calls
# SPICE.jl (utc2et/spkpos/lspcn/subslr), and CSPICE is not thread-safe:
# guarding with a private lock would serialize misses against each other but
# not against SpaceAGORA's own SRP/N-body SPICE calls on another thread. Using
# the one shared lock also removes any lock-ordering hazard, since it is
# reentrant and is already held on entry under the default global lock scope.
# ---------------------------------------------------------------------------

const _GRAM_EPHEM_CACHE = Dict{String, Tuple{Float64, NTuple{6, Float64}}}()
const _GRAM_ET0_CACHE = Dict{String, Float64}()
const _GRAM_EPHEM_GENERATION = Ref{UInt}(0)

# Lock-free front of the epoch cache. Every density call on every thread asks for
# the ephemeris, and all but the first of a constellation's queries at one epoch
# hit. Answering a hit under the SPICE lock made that lock the bottleneck of
# threaded GRAM: the native call alone scales to ~25x on 32 threads, the hook
# alone saturates at ~77000 calls/s and falls to ~50000 beyond 8 threads
# (data/raw/gram_multisat_20261209/timing_trx50 and profile). The entry is
# immutable and replaced whole, so a reader sees either the previous epoch or the
# new one, never a mixture; it records the kernel generation it was computed
# under so a kernel change invalidates it without taking the lock.
struct _GramEpochEntry
    generation::UInt
    start::NTuple{6, Float64}
    el_time::Float64
    values::NTuple{6, Float64}
    et0::Float64 # ephemeris time of `start`, which a later epoch of the same run reuses
end
mutable struct _GramEpochSlot
    @atomic entry::Union{Nothing, _GramEpochEntry}
end
# Read-only after load, so concurrent lookups need no lock.
const _GRAM_EPOCH_SLOTS = Dict{String, _GramEpochSlot}(
    name => _GramEpochSlot(nothing) for name in keys(_GRAM_SECONDS_PER_SOL)
)

# Called only while holding the shared SPICE lock. Kernel changes can affect
# every body, including a previously cached Earth epoch when Mars is loaded.
# A generation comparison keeps cache hits free of additional SPICE calls.
@inline function _ensure_gram_ephemeris_cache_current!()
    generation = SpaceAGORA.SimulationModel.Planets._SPICE_KERNEL_POOL_GENERATION[]
    if _GRAM_EPHEM_GENERATION[] != generation
        empty!(_GRAM_EPHEM_CACHE)
        empty!(_GRAM_ET0_CACHE)
        _GRAM_EPHEM_GENERATION[] = generation
    end
    return nothing
end

@inline function _gram_ephemeris_cache_enabled()::Bool
    raw = lowercase(strip(get(ENV, "SPACEAGORA_GRAM_EPHEMERIS_CACHE", "on")))
    raw in ("on", "1", "true", "yes") && return true
    raw in ("off", "0", "false", "no") && return false
    throw(ArgumentError(
        "Unsupported SPACEAGORA_GRAM_EPHEMERIS_CACHE='$raw'. Use one of: on, off."
    ))
end

"""
    clear_gram_ephemeris_cache!()

Drop the cached epoch-level ephemeris, start-epoch lookups and sampled ephemeris tables. Managed
planet kernel changes invalidate them automatically. Call this after changing
kernels directly through SPICE rather than the planet constructors.
"""
function clear_gram_ephemeris_cache!()
    lock(_tl(:gram_setup)) do
        empty!(_GRAM_EPHEM_CACHE)
        empty!(_GRAM_ET0_CACHE)
        for slot in values(_GRAM_EPOCH_SLOTS)
            @atomic slot.entry = nothing
        end
        for slot in values(_GRAM_TABLE_SLOTS)
            @atomic slot.set = _empty_gram_table_set()
        end
        _GRAM_EPHEM_GENERATION[] = SpaceAGORA.SimulationModel.Planets._SPICE_KERNEL_POOL_GENERATION[]
    end
    return nothing
end

# The start epoch is fixed for the whole run; utc2et parses a string, so it does not
# belong in a per-call path.
@inline function _gram_et0(utc::String)::Float64
    lock(_tl(:spice_body)) do
        _ensure_gram_ephemeris_cache_current!()
        get!(_GRAM_ET0_CACHE, utc) do
            SPICE.utc2et(utc)
        end
    end
end

# The epoch-only half: longitudeSun, subsolarLat, subsolarLon, orbitalRadius,
# oneWayLightTime, secondsPerSol.
#
# oneWayLightTime is 0, GRAM's own default, and no ltime call is made. With a user-supplied
# state GRAM skips every ephemeris update (Ephemeris::update, common/source/Ephemeris.cpp:111-119)
# and never reads the field; only the profile printers do (common/source/ProfilePrinter.cpp).
# The one other consumer, GramTime::getSpiceTime (common/source/GramTime.cpp:298-306), uses the
# GramTime copy, which only Ephemeris::updateOneWayLightTime sets, and only matters in the
# Earth-receive-time frame.
function _gram_body_ephemeris_uncached(naif_name::String, et::Float64)::NTuple{6, Float64}
    frame = "IAU_" * naif_name

    pos_sun, _ = SPICE.spkpos(naif_name, et, "J2000", "NONE", "SUN")
    orbital_radius_au = sqrt(sum(abs2, pos_sun)) / _GRAM_AU_KM

    longitude_sun_deg = mod(rad2deg(SPICE.lspcn(naif_name, et, "NONE")), 360.0)

    spoint, _, _ = SPICE.subslr("NEAR POINT/ELLIPSOID", naif_name, et, frame, "NONE", naif_name)
    _, subsolar_lon, subsolar_lat = SPICE.reclat(spoint)
    subsolar_lon_deg = mod(rad2deg(subsolar_lon), 360.0)
    subsolar_lat_deg = rad2deg(subsolar_lat)

    return (
        longitude_sun_deg, subsolar_lat_deg, subsolar_lon_deg,
        orbital_radius_au, 0.0, _GRAM_SECONDS_PER_SOL[naif_name]
    )
end

function _gram_body_ephemeris(naif_name::String, et::Float64)::NTuple{6, Float64}
    _gram_ephemeris_cache_enabled() || return _gram_body_ephemeris_uncached(naif_name, et)
    lock(_tl(:spice_ephemeris)) do
        _ensure_gram_ephemeris_cache_current!()
        hit = get(_GRAM_EPHEM_CACHE, naif_name, nothing)
        # Exact epoch match only: the value is a nonlinear function of et, so
        # interpolating or tolerating a nearby epoch would silently change the
        # atmosphere. Every satellite in one RHS call shares et exactly.
        if hit !== nothing && hit[1] === et
            return hit[2]
        end
        value = _gram_body_ephemeris_uncached(naif_name, et)
        _GRAM_EPHEM_CACHE[naif_name] = (et, value)
        return value
    end
end

# ---------------------------------------------------------------------------
# Sampled epoch table
#
# Each density call of each sample asks for the ephemeris at its own epoch, and a
# Runge-Kutta stage is a new epoch, so the one-entry cache above misses on almost
# every call of an independent sample and the miss runs three CSPICE calls under
# the process-wide SPICE lock (about 15 us per call, held ~40% of a six-thread
# solve). The quantities vary slowly: a table samples them from CSPICE every
# `_GRAM_TABLE_SPAN_S` and the lookup interpolates with a cubic, taking no lock once
# its span is built. There is one table per planet and start epoch. The values are NOT
# bit-identical to the exact CSPICE ones: against them the largest differences measured
# were 2.7e-9 deg (Earth and Mars) in subsolar longitude, starts 2001 to 2033 with queries up to
# 2e7 s later, and 3.4e-10 deg in the other quantities. The longitude error is CSPICE's own: its subsolar
# longitude is quantized by the rounding of the epoch (adjacent doubles near 2031 differ
# by 8e-10 deg, near 2001 by 1.6e-10 deg). A start epoch whose fourth-
# difference estimate misses the target uses the exact path, as does
# SPACEAGORA_GRAM_EPHEMERIS_TABLE=off.
# ---------------------------------------------------------------------------

const _GRAM_TABLE_SPAN_S = 1800.0   # node spacing, and the span a chunk covers
const _GRAM_TABLE_TARGET_REL = 1.0e-12
# The planets whose table error was measured against CSPICE; the others take the exact path.
const _GRAM_TABLE_PLANETS = ("EARTH", "MARS", "VENUS")

# The four nodes around one span, at -1, 0, 1 and 2 spans from its start. Angles are unwrapped.
# A span whose nodes CSPICE cannot all sample (near the edge of kernel coverage) is stored as
# `nothing` and answers from the exact path.
struct _GramTableChunk
    longitude_sun::Vector{Float64}
    subsolar_lat::Vector{Float64}
    subsolar_lon::Vector{Float64}
    radius_au::Vector{Float64}
end
# `usable` depends on the start epoch alone, so every route and process agrees on the path.
mutable struct _GramTable
    const et0::Float64
    const usable::Bool
    @atomic chunks::Dict{Int, Union{Nothing, _GramTableChunk}}
end
# The tables of one planet under one kernel generation, keyed by start epoch. Replaced whole
# (copy on write) under the SPICE lock, so readers need no lock; a new generation starts empty.
struct _GramTableSet
    generation::UInt
    tables::Dict{NTuple{6, Float64}, _GramTable}
end
mutable struct _GramTableSlot
    @atomic set::_GramTableSet
end
# Bound on start epochs per planet; reaching it drops the set, and rebuilt tables give the same values.
# A table costs about 0.4 KB per span it has answered in (320 B of nodes plus the dictionary slot;
# measured 0.58 MB for 30 days and 3.2 MB for 180 days), so the memory limit is this bound times that.
const _GRAM_TABLE_MAX_STARTS = 4096
_empty_gram_table_set() = _GramTableSet(UInt(0), Dict{NTuple{6, Float64}, _GramTable}())
const _GRAM_TABLE_SLOTS = Dict{String, _GramTableSlot}(
    name => _GramTableSlot(_empty_gram_table_set()) for name in _GRAM_TABLE_PLANETS
)

@inline function _gram_ephemeris_table_enabled()::Bool
    raw = lowercase(strip(get(ENV, "SPACEAGORA_GRAM_EPHEMERIS_TABLE", "on")))
    raw in ("on", "1", "true", "yes") && return true
    raw in ("off", "0", "false", "no") && return false
    throw(ArgumentError(
        "Unsupported SPACEAGORA_GRAM_EPHEMERIS_TABLE='$raw'. Use one of: on, off."
    ))
end

function _unwrap_degrees(values::Vector{Float64})::Vector{Float64}
    for i in 2:length(values)
        values[i] += 360.0 * round((values[i - 1] - values[i]) / 360.0)
    end
    return values
end

# Whether the cubic over `_GRAM_TABLE_SPAN_S` nodes meets `target_rel` at `et`, estimated
# from the fourth difference of five exact nodes: the cubic's error between the middle
# nodes is at most 3/128 times it. Angles are compared with `target_rel * 360` degrees,
# the radius with `target_rel` of its own value. An estimate at the start epoch, not a
# bound at every later epoch. The nodes are at and after the start epoch, so a start at the
# edge of kernel coverage keeps its table; if CSPICE cannot sample one, the start is not
# usable. Run under the SPICE lock.
function _gram_table_usable(naif_name::String, et::Float64; target_rel::Float64=_GRAM_TABLE_TARGET_REL)::Bool
    v = _gram_table_nodes(naif_name, et .+ (0:4) .* _GRAM_TABLE_SPAN_S)
    v === nothing && return false
    d4(q) = 3 / 128 * abs(q[1] - 4q[2] + 6q[3] - 4q[4] + q[5])
    radius = [x[4] for x in v]
    return d4(radius) <= target_rel * abs(radius[3]) &&
        all(d4(q) <= target_rel * 360.0 for q in
            (_unwrap_degrees([x[1] for x in v]), [x[2] for x in v], _unwrap_degrees([x[3] for x in v])))
end

# The exact ephemeris at each time, or `nothing` where CSPICE has no data (only its own
# error is caught; the exact path then raises for an epoch really outside coverage).
function _gram_table_nodes(naif_name::String, times)
    try
        return [_gram_body_ephemeris_uncached(naif_name, t) for t in times]
    catch e
        e isa SPICE.SpiceError || rethrow()
        return nothing
    end
end

# Computed under the SPICE lock; the chunk is immutable once published.
function _gram_table_chunk(naif_name::String, et0::Float64, k::Int)
    nodes = _gram_table_nodes(naif_name, et0 .+ (k .+ (-1:2)) .* _GRAM_TABLE_SPAN_S)
    nodes === nothing && return nothing
    return _GramTableChunk(_unwrap_degrees([v[1] for v in nodes]), [v[2] for v in nodes],
                           _unwrap_degrees([v[3] for v in nodes]), [v[4] for v in nodes])
end

@inline function _lagrange4_uniform(v::Vector{Float64}, s::Float64)::Float64
    # Nodes 1..4 sit at -1, 0, 1, 2; the query is at s in [0, 1).
    return (-s * (s - 1.0) * (s - 2.0) * v[1] / 6.0 +
            (s + 1.0) * (s - 1.0) * (s - 2.0) * v[2] / 2.0 -
            (s + 1.0) * s * (s - 2.0) * v[3] / 2.0 +
            (s + 1.0) * s * (s - 1.0) * v[4] / 6.0)
end

# The table's answer, or `nothing` when this start epoch's table is not accurate enough.
function _gram_table_ephemeris(naif_name::String, initial_time, el_time::Float64;
                               target_rel::Float64=_GRAM_TABLE_TARGET_REL)
    (slot = get(_GRAM_TABLE_SLOTS, naif_name, nothing)) === nothing && return nothing
    start = (Float64(initial_time.year), Float64(initial_time.month), Float64(initial_time.day),
        Float64(initial_time.hour), Float64(initial_time.minute), Float64(initial_time.second))
    generation = SpaceAGORA.SimulationModel.Planets._SPICE_KERNEL_POOL_GENERATION[]
    set = @atomic :acquire slot.set
    table = set.generation == generation ? get(set.tables, start, nothing) : nothing
    if table === nothing
        et0 = _gram_et0(_gram_utc_string(initial_time))
        lock(_tl(:spice_ephemeris)) do
            current = @atomic :acquire slot.set
            tables = current.generation == generation ? current.tables : empty(current.tables)
            table = get(tables, start, nothing)
            if table === nothing
                table = _GramTable(et0, _gram_table_usable(naif_name, et0; target_rel), Dict{Int, Union{Nothing, _GramTableChunk}}())
                grown = length(tables) >= _GRAM_TABLE_MAX_STARTS ? empty(tables) : copy(tables)
                grown[start] = table
                @atomic :release slot.set = _GramTableSet(generation, grown)
            end
        end
    end
    table.usable || return nothing
    k = floor(Int, el_time / _GRAM_TABLE_SPAN_S)
    chunk = get(@atomic(:acquire, table.chunks), k, missing)
    if chunk === missing
        lock(_tl(:spice_ephemeris)) do
            current = @atomic :acquire table.chunks
            chunk = get(current, k, missing)
            if chunk === missing
                chunk = _gram_table_chunk(naif_name, table.et0, k)
                grown = copy(current)
                grown[k] = chunk
                @atomic :release table.chunks = grown
            end
        end
    end
    chunk === nothing && return nothing
    u = el_time / _GRAM_TABLE_SPAN_S - k
    ls = mod(_lagrange4_uniform(chunk.longitude_sun, u), 360.0)
    lat = _lagrange4_uniform(chunk.subsolar_lat, u)
    lon = mod(_lagrange4_uniform(chunk.subsolar_lon, u), 360.0)
    rad = _lagrange4_uniform(chunk.radius_au, u)
    return (ls, lat, lon, rad, 0.0, _GRAM_SECONDS_PER_SOL[naif_name])
end

# The epoch-level ephemeris of `naif_name` at `el_time` after `initial_time`.
# The common case, the same epoch as the previous query under unchanged kernels,
# is answered without a lock.
function _gram_epoch_ephemeris(naif_name::String, initial_time, el_time::Float64)::NTuple{6, Float64}
    if isfinite(el_time) && 0.0 <= el_time < 1.0e9 &&
       _gram_ephemeris_cache_enabled() && _gram_ephemeris_table_enabled()
        values = _gram_table_ephemeris(naif_name, initial_time, el_time)
        values === nothing || return values
    end
    if _gram_ephemeris_cache_enabled()
        # Keyed by value, not by the InitialTime object: callers hand over either
        # GRAMSuite's or SpaceAGORA's type, and a held mutable one could change.
        start = (Float64(initial_time.year), Float64(initial_time.month), Float64(initial_time.day),
                 Float64(initial_time.hour), Float64(initial_time.minute), Float64(initial_time.second))
        slot = _GRAM_EPOCH_SLOTS[naif_name]
        # Read before computing: a kernel change during the computation then
        # leaves an entry that no later reader accepts.
        generation = SpaceAGORA.SimulationModel.Planets._SPICE_KERNEL_POOL_GENERATION[]
        entry = @atomic :acquire slot.entry
        if entry !== nothing && entry.generation == generation && entry.el_time === el_time &&
           entry.start === start
            return entry.values
        end
        # The start epoch is fixed for the run, so only its first query formats it as a
        # string; this is reached once per derivative evaluation.
        et0 = entry !== nothing && entry.generation == generation && entry.start === start ?
            entry.et0 : _gram_et0(_gram_utc_string(initial_time))
        values = _gram_body_ephemeris(naif_name, et0 + el_time)
        @atomic :release slot.entry = _GramEpochEntry(generation, start, el_time, values, et0)
        return values
    end
    return _gram_body_ephemeris(naif_name, _gram_et0(_gram_utc_string(initial_time)) + el_time)
end

function _gram_spice_ephemeris_state(
    planet_name::String,
    initial_time,
    el_time::Float64,
    lat_deg::Float64,
    lon_deg::Float64,
)
    naif_name = uppercase(planet_name)
    haskey(_GRAM_SECONDS_PER_SOL, naif_name) || return nothing

    longitude_sun_deg, subsolar_lat_deg, subsolar_lon_deg,
        orbital_radius_au, one_way_light_time_min, seconds_per_sol =
            _gram_epoch_ephemeris(naif_name, initial_time, el_time)

    # Local solar time & solar zenith angle from the subsolar point vs. the
    # query lat/lon (standard spherical-geometry relations; matches GRAM's
    # own updateLocalSolarTime()/updateSolarZenithAngle()). These are the only
    # per-satellite terms, and they are pure arithmetic -- no SPICE.
    hour_angle_deg = mod(lon_deg - subsolar_lon_deg + 180.0, 360.0) - 180.0
    solar_time_hr = mod(12.0 + hour_angle_deg / 15.0, 24.0)
    # Venus and Uranus rotate retrograde, so GRAM counts their solar time the
    # other way round (Ephemeris::updateLocalSolarTime). The east-west wind and
    # the density at the injected epoch both change with it (Venus Express
    # reconstructions, 2026-12-10), so a wrong sign is not a wind-only error.
    if naif_name == "VENUS" || naif_name == "URANUS"
        solar_time_hr = mod(24.0 - solar_time_hr, 24.0)
    end

    lat_r, sublat_r = deg2rad(lat_deg), deg2rad(subsolar_lat_deg)
    dlon_r = deg2rad(lon_deg - subsolar_lon_deg)
    cos_zenith = sin(lat_r) * sin(sublat_r) + cos(lat_r) * cos(sublat_r) * cos(dlon_r)
    solar_zenith_deg = rad2deg(acos(clamp(cos_zenith, -1.0, 1.0)))

    return (
        solar_time_hr, longitude_sun_deg, subsolar_lat_deg, subsolar_lon_deg,
        orbital_radius_au, one_way_light_time_min, solar_zenith_deg, seconds_per_sol
    )
end

# ---------------------------------------------------------------------------
# Constructors
# ---------------------------------------------------------------------------

# ---------------------------------------------------------------------------
# Process-wide native static tables
#
# Native Earth-GRAM keeps the MAP (middle-atmosphere) tables in class statics
# that are loaded on first use, and one reader does not load them before it
# reads them: EarthModel::getStandardDeviations calls
# MAP::getWindStandardDeviations (Earth/source/MAP.cpp:262, no
# initializeData() call) before MAP::getStandardDeviations, which is the first
# call that runs MAP::initializeData(). That order runs inside
# EarthAtmosphere::initializePerturbations, i.e. on the first update() of every
# atmosphere. So the first atmosphere in a process to be updated at a height
# above the lower-atmosphere fairing initializes its perturbation model from
# all-zero wind standard deviations: its perturbed winds start at the mean
# winds, and the north/south component is NaN (0/0 in the large-scale wind
# correlation). Every later atmosphere in the process reads the loaded tables.
# Density and temperature, which come from the mean state, are unaffected.
#
# The effect was that the first run in a process got different perturbed winds
# from every later run with identical inputs. Updating one throwaway atmosphere
# per process before any model is used loads the tables.
#
# The pinned dev GRAMSuite now carries the upstream fix (initializeData() at the
# top of MAP::getWindStandardDeviations), and the warm-up is kept anyway:
# - native GRAM built from sources without that fix (the public wrapper, or a
#   native tree built before the pin moved) still has the defect;
# - GRAM's lazy statics are guarded by an unsynchronized `initialized` flag, so
#   loading them once, under the setup lock, keeps concurrent first updates on
#   separate instances (isolated-pool workers, SPACEAGORA_GRAM_LOCK_SCOPE=model)
#   from racing on them.
#
# Only Earth is warmed: it is the only body where this read-before-load was
# found (Mars and Venus first-instance values match later instances).
# ---------------------------------------------------------------------------

const _NATIVE_STATIC_WARM_PLANETS = ("earth",)
const _NATIVE_STATIC_WARMED = Set{String}()
# Above Earth-GRAM's lower-atmosphere fairing, so initializePerturbations takes
# the MAP branch that loads the tables. The value is otherwise arbitrary.
const _NATIVE_STATIC_WARM_HEIGHT_M = 150.0e3

function _ensure_native_static_tables!(core)::Nothing
    hasfield(typeof(core), :planet_name) || return nothing
    planet = lowercase(String(getfield(core, :planet_name)))
    planet in _NATIVE_STATIC_WARM_PLANETS || return nothing
    lock(_tl(:gram_setup)) do
        planet in _NATIVE_STATIC_WARMED && return nothing
        try
            throwaway = GRAMSuite.GRAMAtmosphereModel(;
                gram_root_directory=String(core.gram_root),
                gram_data_directory=String(core.gram_data_root),
                spice_directory=String(core.spice_root),
                planet_name=planet,
                initial_time=deepcopy(core.initial_time),
            )
            GRAMSuite.point_density_state(
                throwaway, _NATIVE_STATIC_WARM_HEIGHT_M, 0.0, 0.0, 0.0, true;
                lock_obj=_tl(:gram_setup))
            push!(_NATIVE_STATIC_WARMED, planet)
        catch err
            err isa InterruptException && rethrow()
            # Typically SpaceAGORA's SPICE kernels are not loaded yet (the
            # ephemeris hook needs them; a planet built with SPICE loads them).
            # Not marked, so the next construction or the pre-solve reset in
            # run_simulation retries once they are.
            @debug "Native GRAM static-table warm-up deferred." planet exception=err
        end
        return nothing
    end
    return nothing
end

@inline function _gram_core_seed(model::EM.GRAMAtmosphereModel)::Union{Nothing, Int}
    recipe = model.constructor_kwargs
    if recipe === nothing
        core = model.core
        hasfield(typeof(core), :_constructor_kwargs) || return nothing
        recipe = getfield(core, :_constructor_kwargs)
        recipe === nothing && return nothing
    end
    # The GRAMSuite keyword constructor's default seed.
    return Int(get(recipe, :seed, 1001))
end

"""
Reset the native perturbation model of `model` to its post-construction state
by reseeding it with its configured seed. GRAM's `setSeed` reseeds the random
number generator and marks the next update as the first of a trajectory, which
re-initializes every perturbation (Earth) or the correlated random walk and its
previous-position state (the common `PerturbedAtmosphere`). Measured: a used
Earth or Mars atmosphere reseeded this way returns bit-identical values to a
freshly constructed one along the same query sequence.

A raw-core wrapper with no recorded recipe has an unknown seed and is left
alone (returns `false`).
"""
function EM.reset_density_model_history!(model::EM.GRAMAtmosphereModel)::Bool
    seed = _gram_core_seed(model)
    seed === nothing && return false
    core = model.core
    hasfield(typeof(core), :gram) && hasfield(typeof(core), :gram_atmosphere) || return false
    gram = core.gram
    # Native bindings may have been loaded after the caller entered its world.
    # The availability check and binding lookup need the same latest-world
    # boundary as the call itself, including on the first construction/reset.
    Base.invokelatest(isdefined, gram, :set_seed!) || return false
    _ensure_native_static_tables!(core)
    lock(_gram_call_lock(model)) do
        set_seed! = Base.invokelatest(getfield, gram, :set_seed!)
        Base.invokelatest(set_seed!, core.gram_atmosphere, seed)
    end
    model.first_update_pending[] = true
    return true
end

function EM._rebuild_gram_epoch_model(recipe::Dict{Symbol, Any})
    return lock(_tl(:gram_setup)) do
        EM.GRAMAtmosphereModel(; recipe...)
    end
end

function EM.GRAMAtmosphereModel(; kwargs...)
    # Own the recipe independently of both the caller and the native model.
    # In particular, mutable option values must not alias either one.
    recipe = deepcopy(Dict{Symbol, Any}(kwargs))
    core = GRAMSuite.GRAMAtmosphereModel(; deepcopy(recipe)...)
    _track_native_atmosphere!(core)
    _ensure_native_static_tables!(core)
    # Preserve what construction resolved, even if the working directory or
    # path-discovery environment changes before copying or process transfer.
    recipe[:gram_root_directory] = String(core.gram_root)
    recipe[:gram_data_directory] = String(core.gram_data_root)
    recipe[:spice_directory] = String(core.spice_root)
    recipe[:planet_name] = String(core.planet_name)
    recipe[:initial_time] = deepcopy(core.initial_time)
    if haskey(recipe, :gram_library_path) && !isempty(recipe[:gram_library_path])
        recipe[:gram_library_path] = GRAMSuite.resolve_path(recipe[:gram_library_path])
    end
    return EM.GRAMAtmosphereModel(core, ReentrantLock(), recipe)
end

function EM.GRAMAtmosphereModelSurrogate(;
    surrogate_file::String="",
    point_fallback_below_m::Union{Nothing, Real}=nothing,
    kwargs...
)
    base_model = EM.GRAMAtmosphereModel(; kwargs...)
    file = isempty(strip(surrogate_file)) ?
        GRAMSuite.gram_default_surrogate_file(base_model.planet_name; gram_root=base_model.gram_root) :
        GRAMSuite.resolve_path(surrogate_file)
    point_fallback = if point_fallback_below_m === nothing
        GRAMSuite.gram_default_point_fallback_below_m(base_model.planet_name)
    else
        value = Float64(point_fallback_below_m)
        value >= 0.0 || throw(ArgumentError("point_fallback_below_m must be >= 0.0 m, got $value"))
        value
    end
    return EM.GRAMAtmosphereModelSurrogate(base_model, file, point_fallback)
end

# ---------------------------------------------------------------------------
# Precomputation / cache management
# ---------------------------------------------------------------------------

function EM.precompute_gram_static_grids!(
    base_model::EM.GRAMAtmosphereModel;
    planets::Union{Nothing, AbstractVector{<:AbstractString}}=nothing,
    wind::Bool=true
)
    return GRAMSuite.precompute_gram_static_grids!(
        base_model.core;
        planets=planets,
        wind=wind,
        lock_obj=_tl(:gram_setup)
    )
end


# ---------------------------------------------------------------------------
# deepcopy
# ---------------------------------------------------------------------------

function EM._gram_deepcopy(model::EM.GRAMAtmosphereModel, stackdict::IdDict)
    haskey(stackdict, model) && return stackdict[model]
    copied = lock(_tl(:gram_setup)) do
        recipe = model.constructor_kwargs
        # Raw-core wrappers retain their previous fallback; no recipe is
        # inferred from the subset of settings exposed by the core.
        if recipe === nothing
            core = deepcopy(model.core)
            _track_native_atmosphere!(core)
            _ensure_native_static_tables!(core)
            EM.GRAMAtmosphereModel(core)
        else
            EM.GRAMAtmosphereModel(; recipe...)
        end
    end
    stackdict[model] = copied
    return copied
end

# Cloning the native atmosphere (`copyAtmosphere_*`) of a never-updated model
# gives the same state as constructing it again, because construction only
# creates the atmosphere and applies the recipe's settings. Mars has its own
# native type and copy entry point.
function _clone_gram_core(core)
    gram = core.gram
    atmosphere = core.gram_atmosphere
    copier = Base.invokelatest(getproperty, gram,
        Int(atmosphere.body) == Int(Base.invokelatest(getproperty, gram, :BODY_MARS)) ?
        :copy_mars_atmosphere : :copy_atmosphere)
    return GRAMSuite.GRAMAtmosphereModel(
        gram, Base.invokelatest(copier, atmosphere), core.gram_root, core.gram_data_root,
        core.spice_root, core.planet_name, deepcopy(core.initial_time),
        core.offline_surrogate_supported, core.offline_surrogate_unsupported_reason,
        GRAMSuite._GRAMStaticGridCacheOwner(), core.is_planetocentric,
        deepcopy(core._constructor_kwargs))
end

function EM._gram_pool_worker_models(template::EM.GRAMAtmosphereModel, n::Int)
    recipe = template.constructor_kwargs
    (recipe === nothing || n < 1) && return [deepcopy(template) for _ in 1:n]
    return lock(_tl(:gram_setup)) do
        # The template may have been advanced; a fresh construction is the reference state.
        first_model = EM.GRAMAtmosphereModel(; recipe...)
        models = Vector{EM.GRAMAtmosphereModel}(undef, n)
        models[1] = first_model
        for i in 2:n
            core = _clone_gram_core(first_model.core)
            _track_native_atmosphere!(core)
            _ensure_native_static_tables!(core)
            models[i] = EM.GRAMAtmosphereModel(core, ReentrantLock(), deepcopy(recipe))
        end
        models
    end
end

function EM._gram_deepcopy(model::EM.GRAMAtmosphereModelSurrogate, stackdict::IdDict)
    haskey(stackdict, model) && return stackdict[model]
    copied = lock(_tl(:gram_setup)) do
        EM.GRAMAtmosphereModelSurrogate(
            deepcopy(model.base_model),
            model.surrogate_file,
            model.point_fallback_below_m
        )
    end
    stackdict[model] = copied
    return copied
end

# ---------------------------------------------------------------------------
# Custom Serialization -- same rationale as GRAMSuite.jl's own
# GRAMAtmosphereModel/GRAMAtmosphereModelSurrogate methods: `core` wraps a live
# native handle, and `instance_lock` is a ReentrantLock that must never be
# serialized as-is (Task/condition-variable state has no meaning on another
# process, mirroring why deepcopy_internal above never copies it either).
# Known keyword-built models send a tagged constructor recipe, never their
# native core. Raw-core wrappers retain the legacy core payload and fallback.
# The receiver accepts that legacy payload too, but cannot recover options
# the core's own serializer omitted. All reconstructed wrappers get a fresh
# instance lock. Distributed workers must load the same SpaceAGORA version.
# ---------------------------------------------------------------------------

const _GRAM_CONSTRUCTOR_RECIPE_TAG = :SpaceAGORA_GRAM_constructor_recipe_v1

function Serialization.serialize(s::Serialization.AbstractSerializer, model::EM.GRAMAtmosphereModel)
    Serialization.writetag(s.io, Serialization.OBJECT_TAG)
    Serialization.serialize(s, EM.GRAMAtmosphereModel)
    recipe = model.constructor_kwargs
    payload = recipe === nothing ? model.core : (_GRAM_CONSTRUCTOR_RECIPE_TAG, recipe)
    Serialization.serialize(s, payload)
    return nothing
end

function Serialization.deserialize(s::Serialization.AbstractSerializer, ::Type{EM.GRAMAtmosphereModel})
    payload = Serialization.deserialize(s)
    if payload isa Tuple{Symbol, Dict{Symbol, Any}} && payload[1] === _GRAM_CONSTRUCTOR_RECIPE_TAG
        return EM.GRAMAtmosphereModel(; payload[2]...)
    end
    return EM.GRAMAtmosphereModel(payload)
end

function Serialization.serialize(s::Serialization.AbstractSerializer, model::EM.GRAMAtmosphereModelSurrogate)
    Serialization.writetag(s.io, Serialization.OBJECT_TAG)
    Serialization.serialize(s, EM.GRAMAtmosphereModelSurrogate)
    Serialization.serialize(s, model.base_model)
    Serialization.serialize(s, model.surrogate_file)
    Serialization.serialize(s, model.point_fallback_below_m)
    return nothing
end

function Serialization.deserialize(s::Serialization.AbstractSerializer, ::Type{EM.GRAMAtmosphereModelSurrogate})
    base_model = Serialization.deserialize(s)
    surrogate_file = Serialization.deserialize(s)
    point_fallback_below_m = Serialization.deserialize(s)
    return EM.GRAMAtmosphereModelSurrogate(base_model, surrogate_file, point_fallback_below_m)
end

# ---------------------------------------------------------------------------
# _gram_core_density_state — used by the isolated-pool callback path
# ---------------------------------------------------------------------------

@inline EM._gram_core_wind_is_history_dependent(::GRAMSuite.GRAMAtmosphereModel)::Bool =
    GRAMSuite._gram_wind_mode() !== :nominal

# Venus-GRAM's mean density depends on the previous query position; see
# EM.density_model_mean_history_dependent.
@inline EM._gram_core_mean_is_history_dependent(core::GRAMSuite.GRAMAtmosphereModel)::Bool =
    lowercase(core.planet_name) == "venus"

function EM._gram_core_density_state(
    core::GRAMSuite.GRAMAtmosphereModel,
    h::Float64,
    lat::Float64,
    lon::Float64,
    el_time::Float64,
    wind::Bool,
    lock_obj,
    vacuum_temperature::Float64
)::Tuple{Float64, Float64, SVector{3, Float64}}
    return GRAMSuite.density_state(
        core, h, lat, lon, el_time, wind;
        lock_obj=lock_obj,
        vacuum_temperature=vacuum_temperature
    )
end

# ---------------------------------------------------------------------------
# _gram_point_density
# ---------------------------------------------------------------------------

@inline function EM._gram_point_density(
    model::EM.GRAMAtmosphereModel,
    h::Float64,
    lat::Float64,
    lon::Float64,
    el_time::Float64,
    wind::Bool
)::Tuple{Float64, Float64, SVector{3, Float64}}
    h_gram = max(h, -30.0)
    return GRAMSuite.point_density_state(model.core, h_gram, lat, lon, el_time, wind; lock_obj=_gram_update_lock(model))
end

# ---------------------------------------------------------------------------
# Perturbed-density access (opt-in SPACEAGORA_GRAM_DENSITY_PERTURBATION modes)
# ---------------------------------------------------------------------------
#
# GRAM's seeded perturbation is a correlated random walk advanced by every
# set_position!/update! on an instance. The mean density the RHS uses comes from
# DynamicsStateC.density; the walk's value is only in DensityStateC
# (perturbedDensity, densityStandardDeviation), read here through the existing
# get_density_state binding. Nothing in data/GRAMSuite.jl is changed.

@inline function _gram_density_state_tuple(core)
    get_density_state = Base.invokelatest(getproperty, core.gram, :get_density_state)
    ds = Base.invokelatest(get_density_state, core.gram_atmosphere)
    return (
        Float64(ds.perturbedDensity),
        Float64(ds.density),
        Float64(ds.densityStandardDeviation),
        Float64(ds.relativeStepSize),
    )
end

function EM._gram_walk_clone(model::EM.GRAMAtmosphereModel)
    model.constructor_kwargs === nothing && throw(ArgumentError(
        "A GRAM perturbation walk instance needs the mean model's constructor recipe; " *
        "this GRAMAtmosphereModel was built without one."
    ))
    return EM.GRAMAtmosphereModel(; deepcopy(model.constructor_kwargs)...)
end

function EM._gram_walk_sample(
    model::EM.GRAMAtmosphereModel,
    h::Float64,
    lat::Float64,
    lon::Float64,
    el_time::Float64;
    first_update::Bool=false
)::NTuple{4, Float64}
    # Query and read under one lock acquisition so no other caller can move this
    # instance between the update and the read.
    #
    # The first update after the instance was cloned or reseeded takes GRAM's
    # one-time initialization branch, which on Earth reaches CSPICE
    # (EarthAtmosphere.cpp `if (initializing)` -> getDayOfYear / getStartTime ->
    # timout_c). CSPICE is not thread-safe and shares its state with SpaceAGORA's
    # own SPICE.jl (GRAM_LOCK === SPICE_LOCK), so unless the library keeps its
    # CSPICE to itself that update runs under the process-wide lock even with
    # SPACEAGORA_GRAM_LOCK_SCOPE=model, as the pool and per-satellite warm-ups
    # do. No throwaway query is added: the walk's random stream is the same
    # either way. Later updates use the model's own call lock.
    lock_obj = first_update && !EM._gram_native_spice_isolated(model.core) ?
        _tl(:gram_setup) : _gram_update_lock(model)
    return GRAMSuite._with_gram_lock(lock_obj) do
        GRAMSuite._gram_density_state_native(model.core, max(h, -30.0), lat, lon, el_time, false)
        state = _gram_density_state_tuple(model.core)
        # Inside the lock, so no caller can see the flag cleared before the update is done.
        first_update && (model.first_update_pending[] = false)
        return state
    end
end

function EM._gram_walk_wind_delta(model::EM.GRAMAtmosphereModel)::SVector{3, Float64}
    core = model.core
    Base.invokelatest(isdefined, core.gram, :get_winds_state) || return SVector{3, Float64}(0.0, 0.0, 0.0)
    ws = GRAMSuite._with_gram_lock(_gram_call_lock(model)) do
        Base.invokelatest(Base.invokelatest(getproperty, core.gram, :get_winds_state), core.gram_atmosphere)
    end
    # Same 0.0 the wrapper substitutes for non-finite GRAM winds in point queries.
    fin(x) = isfinite(x) ? Float64(x) : 0.0
    return SVector{3, Float64}(
        fin(ws.perturbedEWWind - ws.ewWind),
        fin(ws.perturbedNSWind - ws.nsWind),
        fin(ws.perturbedVerticalWind - ws.verticalWind),
    )
end

function EM._gram_walk_reseed!(model::EM.GRAMAtmosphereModel, seed::Int)::Nothing
    GRAMSuite._with_gram_lock(_gram_call_lock(model)) do
        set_seed! = Base.invokelatest(getproperty, model.core.gram, Symbol("set_seed!"))
        Base.invokelatest(set_seed!, model.core.gram_atmosphere, seed)
    end
    model.first_update_pending[] = true
    return nothing
end

EM._gram_recipe_seed(model::EM.GRAMAtmosphereModel)::Int =
    model.constructor_kwargs === nothing ? 1001 : Int(get(model.constructor_kwargs, :seed, 1001))

function EM._gram_last_density_state(model::EM.GRAMAtmosphereModel)::NTuple{4, Float64}
    return GRAMSuite._with_gram_lock(_gram_call_lock(model)) do
        _gram_density_state_tuple(model.core)
    end
end

# ---------------------------------------------------------------------------
# getDensity
# ---------------------------------------------------------------------------

function EM._gram_get_density(
    model::EM.GRAMAtmosphereModel,
    h::Float64,
    lat::Float64,
    lon::Float64,
    el_time::Float64,
    wind::Bool,
    p::params
)::Tuple{Float64, Float64, SVector{3, Float64}} where params
    EI = p.args.environment_model.EI * 1e3
    drag_state = h - EI <= 0.0

    if h > 2000.0e3
        rho = 0.0
        T = p.args.environment_model.planet.T_ref
        wind_vec = SVector{3, Float64}(0.0, 0.0, 0.0)
    elseif !drag_state && !p.args.mission_configuration.keplerian
        rho, T, wind_vec = EM.density_polyfit(h, p)
    else
        h_gram = max(h, -30.0)
        rho, T, wind_vec = GRAMSuite.density_state(
            model.core,
            h_gram,
            lat,
            lon,
            el_time,
            wind;
            lock_obj=_gram_update_lock(model),
            vacuum_temperature=p.args.environment_model.planet.T_ref
        )
    end

    return rho, T, wind_vec
end

function EM._gram_get_density(
    model::EM.GRAMAtmosphereModelSurrogate,
    h::Float64,
    lat::Float64,
    lon::Float64,
    el_time::Float64,
    wind::Bool,
    p::params
)::Tuple{Float64, Float64, SVector{3, Float64}} where params
    EI = p.args.environment_model.EI * 1e3
    drag_state = h - EI <= 0.0

    if h > 2000.0e3
        return 0.0, p.args.environment_model.planet.T_ref, SVector{3, Float64}(0.0, 0.0, 0.0)
    elseif !drag_state && !p.args.mission_configuration.keplerian
        return EM.density_polyfit(h, p)
    end

    base_model = model.base_model isa EM.GRAMAtmosphereModel ? model.base_model.core : model.base_model
    point_fallback = model.base_model isa EM.GRAMAtmosphereModel ? nothing :
        (m, h_i, lat_i, lon_i, t_i, w_i) -> EM._gram_point_density(m, h_i, lat_i, lon_i, t_i, w_i)
    lock_obj = model.base_model isa EM.GRAMAtmosphereModel ? _gram_call_lock(model.base_model) : _tl(:gram_density)
    h_gram = max(h, -30.0)

    # println("GRAM density altitude = $(h) m ($(h / 1e3) km)")
    return GRAMSuite.surrogate_density_state(
        base_model,
        model.surrogate_file,
        model.point_fallback_below_m,
        h_gram,
        lat,
        lon,
        el_time,
        wind;
        lock_obj=lock_obj,
        point_density_fallback=point_fallback,
        vacuum_temperature=p.args.environment_model.planet.T_ref
    )
end

# GRAMSuite's own `Base.deepcopy_internal(::GRAMSuite.GRAMAtmosphereModel, ::IdDict)`
# invalidates the generic deepcopy that SpaceAGORA's precompiled run path uses
# (239 methods), so the first run after `using GRAMSuite` recompiled them. Replay
# SpaceAGORA's workload here, with GRAMSuite loaded, so this image carries valid
# copies. The workload uses no GRAM model.
@compile_workload SpaceAGORA._run_spice_precompile_workload()

end # module SpaceAGORAGRAMSuiteExt
