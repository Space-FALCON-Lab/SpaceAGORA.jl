"""
    ProcessPool

A cached set of `Distributed` worker processes bootstrapped with `SpaceAGORA`
(and, best-effort, `GRAMSuite`, so the GRAM package extension is active on
every worker for campaigns that need it), the default SPICE kernel set
(leapseconds + DE44x planetary ephemerides), and a warmed-up GRAM native
wrapper module (avoids a world-age `MethodError` on the first GRAM-density
sample dispatched to a fresh worker), so campaigns using the standard
vendored kernels and a GRAM density model don't need any extra per-worker
setup of their own. A campaign on a non-default kernel directory still needs
to furnish those kernels on the pool's workers itself.

Each worker is started with `--threads=1` unless the pool was grown with
`threads_per_worker > 1` (see [`ensure_process_workers!`](@ref)): process
workers do not share the coordinator's Julia thread pool, so inner
thread-based parallelism inside a worker's own `run_simulation` call is
unaffected by (and does not contend with) how many process workers are
active. `threads_per_worker` is one value for the whole pool; campaign
dispatch runs that many samples at once on each worker.
"""
mutable struct ProcessPool
    workers::Vector{Int}
    project_path::String
    lock::ReentrantLock
    threads_per_worker::Int
    # True once a caller sized the pool itself (`ensure_process_workers!` or
    # `adopt_process_workers!`). Only the caller's setup (loaded study files,
    # custom kernels) is on those workers, so the campaign router must not add
    # workers that lack it.
    caller_sized::Bool
end

ProcessPool(project_path::AbstractString) = ProcessPool(
    Int[], String(project_path), ReentrantLock(), 1, false)

const _CAMPAIGN_PROCESS_POOL = ProcessPool(Base.active_project())

"""
    campaign_process_pool() -> ProcessPool

Return the process-global [`ProcessPool`](@ref) that campaign runners consult
and grow when routed to `:process`. Shared across repeated campaigns in the
same session so worker processes (and their one-time SpaceAGORA/GRAMSuite
precompilation cost) are reused rather than respawned per campaign.
"""
campaign_process_pool()::ProcessPool = _CAMPAIGN_PROCESS_POOL

# Default per-worker GC heap-size-hint. DERIVED from a P6p diagnostic on
# TRX50 (4096 one-satellite native-GRAM samples, process route, job
# 20260923-111926-55080, memory sampled every 5 s, 200 GB cgroup cap): at the
# 8-worker rung, during the predictive mode's campaigns, system memory went
# from 107 GB to 181 GB to 211 GB across three consecutive 10 s samples, with
# thirteen Julia processes totaling 103/174/203 GB and the largest single
# process reaching 13/24/30 GB, before the cap killed the job. Nothing handed
# any worker's collector a size to aim for, so nothing bounded its growth
# toward the whole machine.
#
# The default hint is a SHARE of the machine's total memory split
# (pool_size + 1) ways -- the pool's `pool_size` workers plus the coordinator
# process sharing the same machine -- floored and capped so the formula
# degenerates sensibly at both ends of the pool-size range.
#
# The share matters on its own, separately from the per-process split: a
# heap-size-hint is a soft target a process can overshoot, and
# total_memory ÷ (pool_size + 1) alone hints every process at its exact
# equal share of the WHOLE machine, so the pool plus the coordinator are
# together hinted at 100% of physical memory with nothing held back for the
# native GRAM images, MERRA2 buffers, the OS, or another job sharing the
# machine. At TRX50's ~250 GB and 16 workers that was 17 processes hinted at
# 14.7 GiB each -- 250 GiB in aggregate, none of it headroom.
const _POOL_WORKER_HEAP_HINT_FLOOR_BYTES = 2 * 1024^3    # 2 GiB. ASSUMED: below this a hint would fight a single sample's own working set (GRAM tables, harmonics buffers) rather than bound growth across many samples.
const _POOL_WORKER_HEAP_HINT_CEIL_BYTES = 64 * 1024^3    # 64 GiB. ASSUMED: comfortably above every per-process peak (<=30 GB) the diagnostic observed, so it only engages for a small pool on a very large machine, where it adds no protection anyway.
# ASSUMED: half the machine's memory is budgeted for Julia worker heaps in
# aggregate; the other half is headroom for native images, the OS, and
# anything else sharing the machine. Overridable, not re-derived per host,
# since how much headroom a given machine needs is a deployment choice this
# formula cannot see (concurrent non-Julia jobs, native library footprint,
# page cache pressure, ...).
const _POOL_WORKER_HEAP_HINT_SHARE_DEFAULT = 0.5

@inline function _pool_worker_heap_hint_share()::Float64
    raw = strip(get(ENV, "SPACEAGORA_POOL_WORKER_HEAP_HINT_SHARE", ""))
    isempty(raw) && return _POOL_WORKER_HEAP_HINT_SHARE_DEFAULT
    parsed = tryparse(Float64, raw)
    (parsed === nothing || parsed <= 0.0) ? _POOL_WORKER_HEAP_HINT_SHARE_DEFAULT : parsed
end

@inline function _default_pool_worker_heap_hint_bytes(pool_size::Int)::Int
    budget = Float64(Sys.total_memory()) * _pool_worker_heap_hint_share()
    per_worker = floor(Int, budget / max(1, pool_size + 1))
    return clamp(per_worker, _POOL_WORKER_HEAP_HINT_FLOOR_BYTES, _POOL_WORKER_HEAP_HINT_CEIL_BYTES)
end

@inline function _format_heap_size_hint(bytes::Integer)::String
    # Julia's --heap-size-hint takes a byte count with an optional unit
    # suffix (K/M/G/T); whole-GiB keeps the flag readable in a process listing.
    return string(round(bytes / 1024^3; digits=2), "G")
end

"""
    _pool_worker_heap_size_hint(pool_size::Int)::Union{Nothing, String}

Resolve the `--heap-size-hint` argument for a process-pool worker, where
`pool_size` is the pool's target worker count (see
[`_default_pool_worker_heap_hint_bytes`](@ref) for the derivation).

`SPACEAGORA_POOL_WORKER_HEAP_SIZE_HINT` overrides the computed default:
`"off"` (case-insensitive) disables the hint entirely (returns `nothing`, so
no `--heap-size-hint` flag is added at all); any other non-empty value is
passed through verbatim as the flag's argument. Unset (the default) uses the
derived value.
"""
function _pool_worker_heap_size_hint(pool_size::Int)::Union{Nothing, String}
    raw = strip(get(ENV, "SPACEAGORA_POOL_WORKER_HEAP_SIZE_HINT", ""))
    if !isempty(raw)
        lowercase(raw) == "off" && return nothing
        return raw
    end
    return _format_heap_size_hint(_default_pool_worker_heap_hint_bytes(pool_size))
end

"""
    _worker_gc_threads_flag(threads::Int)::Union{Nothing, String}

The `--gcthreads` argument for a worker process with `threads` compute
threads: `max(2, threads ÷ 8)`, so collector threads are 1/8 of the compute
threads and never fewer than two. This applies to every execution plan (lab
decision, 2026-12-27); the profiling that motivated it is in the first-solve
GC-thread runs of the no-fixed-rules policy study.

If the user has set `JULIA_NUM_GC_THREADS`, return `nothing` so no flag is
added: the variable reaches workers through the inherited environment, and an
explicit `--gcthreads` would override it, so omitting the flag is what lets the
user's setting win.
"""
function _worker_gc_threads_flag(threads::Int)::Union{Nothing, String}
    isempty(strip(get(ENV, "JULIA_NUM_GC_THREADS", ""))) || return nothing
    return "--gcthreads=$(max(2, threads ÷ 8))"
end

@inline function _process_worker_exeflags(project_path::AbstractString, pool_size::Int=1,
                                           threads::Int=1)::Cmd
    flags = String["--threads=$(threads)", "--startup-file=no", "--project=$(project_path)"]
    gc_flag = _worker_gc_threads_flag(threads)
    gc_flag === nothing || push!(flags, gc_flag)
    hint = _pool_worker_heap_size_hint(pool_size)
    hint === nothing || push!(flags, "--heap-size-hint=$(hint)")
    return Cmd(flags)
end

# Distributed inherits the coordinator's LOAD_PATH unless JULIA_LOAD_PATH is
# supplied explicitly. A prepended vendored GRAMSuite environment can therefore
# shadow the pool project on fresh workers. This mixed package resolution was
# reproduced during PR139 CI triage; the exact CI-only extension-precompile
# failure still requires confirmation on the runner's Julia version.
# Put the worker's --project first, retaining other coordinator entries in order
# as fallbacks for packages the project does not carry.
function _process_worker_load_path()::String
    pathsep = Sys.iswindows() ? ";" : ":"
    rest = String[entry for entry in LOAD_PATH if entry != "@"]
    return join(["@"; rest], pathsep)
end

@inline function _spawn_process_workers(n::Int, project_path::AbstractString, pool_size::Int=n,
                                        threads::Int=1)::Vector{Int}
    return ParallelProfiles.with_unpinned_caller() do
        addprocs(n;
            exeflags=_process_worker_exeflags(project_path, pool_size, threads),
            env=["JULIA_LOAD_PATH" => _process_worker_load_path()])
    end
end

# `Distributed.remotecall_eval` (the plain function `@everywhere` itself
# expands to -- not the macro, which expands to a `:toplevel` Expr and is
# therefore only legal as a direct top-level statement, never inside a
# function body like this one) instead of a `remotecall_wait` closure: any
# closure defined inside the SpaceAGORA package itself has
# SpaceAGORA.ParallelProcess as its *home module*, and Distributed needs that
# module to already exist on the worker to deserialize the closure at all --
# a chicken-and-egg problem on a bare worker that hasn't loaded SpaceAGORA
# yet. `remotecall_eval` sidesteps this by shipping unevaluated source (an
# `Expr`) and `eval`ing it directly in the worker's Main, with no
# closure/module resolution step. Once SpaceAGORA itself is loaded this way,
# subsequent `remotecall_wait` closures defined inside the package work
# normally, since SpaceAGORA.ParallelProcess now exists on the worker to
# resolve against.
# A worker outlives a coordinator that dies without running its exit hooks
# (SIGKILL, the OOM killer): Distributed does not notice, and the worker sits
# idle holding its memory. Measured on trx50 2026-12-12: 115 idle pool workers
# at about 1.7 GB each after a benchmark series. The worker therefore exits
# once its parent process is gone. Plain Base code, so it is installed before
# SpaceAGORA loads and also covers a worker orphaned during its bootstrap.
const _EXIT_WITH_PARENT = :(let parent = ccall(:getppid, Cint, ())
    Timer(2.0; interval=2.0) do _
        ccall(:getppid, Cint, ()) == parent || exit(0)
    end
    nothing
end)

function _bootstrap_process_worker!(worker::Int, project_path::String)::Nothing
    Sys.isunix() && Distributed.remotecall_eval(Main, [worker], _EXIT_WITH_PARENT)
    Distributed.remotecall_eval(Main, [worker], :(using SpaceAGORA))
    _preload_worker_packages!(worker)
    # GRAMSuite is a weak/optional dependency (only in [weakdeps]/[extras]),
    # so plain `using GRAMSuite` doesn't resolve even on the coordinator
    # without first pushing its vendored path onto LOAD_PATH (see
    # examples/common.jl's `ensure_gramsuite_loaded!`, which this mirrors for
    # the worker side). `import GRAMSuite`, not `using GRAMSuite`: SpaceAGORA
    # and GRAMSuite both export a same-named `InitialTime` (different types),
    # so `using` both in the same Main makes any unqualified reference to it
    # ambiguous -- `import` only binds the module name itself, matching
    # `ensure_gramsuite_loaded!`'s own deliberate choice for the same reason.
    # Best-effort: a campaign that never touches a GRAM density model doesn't
    # need this to succeed.
    try
        repo_root = dirname(project_path)
        vendored_gramsuite = joinpath(repo_root, "data", "GRAMSuite.jl")
        remotecall_wait(worker, vendored_gramsuite) do path
            Main.SpaceAGORA.RuntimeServices._prepare_gramsuite_load_path!(path; prepend=true)
            nothing
        end
        Distributed.remotecall_eval(Main, [worker], :(import GRAMSuite))
    catch err
        @warn "Process worker $(worker) could not load GRAMSuite; campaigns using a GRAM density model will fail on this worker." exception=(err, catch_backtrace())
    end
    _furnish_default_spice_kernels!(worker)
    return nothing
end

# Packages named in SPACEAGORA_PROCESS_WORKER_PRELOAD (comma-separated), each
# loaded into a new worker's Main right after SpaceAGORA. For a package whose
# only purpose is its precompiled code -- the paper benchmark harness's
# precompile workload (benchmarks/studies/paper_parallelization_benchmarks/
# workload) is one -- loading it is what makes a fresh worker's first sample
# skip compilation. The worker resolves the name through its own load path,
# which `_process_worker_load_path` builds from the coordinator's. Only a name
# that is already precompiled for the worker's environment is loaded: a stale
# image would otherwise be rebuilt inside the worker, in the middle of a
# campaign, once per worker. Best-effort, like the GRAMSuite load below.
function _process_worker_preload_names()::Vector{String}
    raw = strip(get(ENV, "SPACEAGORA_PROCESS_WORKER_PRELOAD", ""))
    isempty(raw) && return String[]
    return String[strip(s) for s in split(raw, ",") if !isempty(strip(s))]
end

function _preload_worker_packages!(worker::Int)::Nothing
    for name in _process_worker_preload_names()
        Base.isidentifier(name) || continue
        try
            loaded = Distributed.remotecall_eval(Main, worker, quote
                let id = Base.identify_package($name)
                    if id !== nothing && Base.isprecompiled(id)
                        Base.require(id)
                        true
                    else
                        false
                    end
                end
            end)
            loaded || @warn "Process worker $(worker) skipped preloading $(name): not found or not precompiled for this environment."
        catch err
            @warn "Process worker $(worker) could not preload $(name)." exception=(err, catch_backtrace())
        end
    end
    return nothing
end

# SPICE kernel state (leapseconds, planetary ephemerides, orientation frames)
# is per-OS-process, not part of any value that crosses a Distributed
# boundary: a `SimulationConfiguration`'s `AbstractPlanet` deserializes fine
# as plain data (radius, mass, ...), but the *side effect* of furnishing
# kernels that happened on the coordinator when it was originally
# constructed never replays on the worker, since deserialization only
# rebuilds field values, not the original constructor call. Reconstructing a
# default Earth() on each worker furnishes the same shared kernel set
# (leapseconds + DE44x planetary ephemerides) that the vast majority of
# SpaceAGORA campaigns already rely on -- covering the common case
# automatically. A campaign built on a non-default SPICE kernel directory,
# or a non-Earth-primary mission whose required kernels aren't in that
# shared set, must still furnish its own kernels on the pool's workers
# (e.g. via `remotecall_wait` on `ensure_process_workers!`'s return value)
# before dispatching -- best-effort here, not a full solution.
function _furnish_default_spice_kernels!(worker::Int)::Nothing
    try
        # remotecall_eval, not a remotecall_wait closure referencing
        # `SpaceAGORA` by bare name: this function is itself defined inside
        # SpaceAGORA.ParallelProcess, a submodule that does not automatically
        # see its own parent's name (ordinary Julia scoping, unrelated to
        # Distributed) -- `..SpaceAGORA` isn't resolvable at ParallelProcess's
        # own include time either, since ParallelProcess is included before
        # SpaceAGORA finishes defining its other submodules. Shipping the
        # quoted expression and letting Main resolve `SpaceAGORA` on the
        # worker (already bound there by the `using SpaceAGORA` bootstrap
        # step above) sidesteps both problems at once.
        Distributed.remotecall_eval(Main, [worker], :(SpaceAGORA.SimulationModel.Earth("")))
    catch err
        @warn "Process worker $(worker) could not furnish default SPICE kernels; campaigns needing SPICE ephemerides (native GRAM, N-body, SRP, orientation) may fail on this worker unless the caller furnishes kernels itself." exception=(err, catch_backtrace())
    end
    _warm_gram_wrapper!(worker)
    return nothing
end

# GRAMSuite dynamically `Base.include`s its native wrapper module (GRAM.jl) on
# first-ever GRAMAtmosphereModel construction in a process (see
# _load_gram_wrapper! in data/GRAMSuite.jl), which defines new types/methods
# (e.g. GRAMSuite.GRAM.EphemerisStateC) at a *later* Julia world age than
# whatever code triggered the construction. If that first construction happens
# inside a single already-compiled closure `f` dispatched to this worker (the
# ordinary case: a campaign's per-sample closure builds its own density model),
# `f`'s own later code -- e.g. run_simulation's GRAM ephemeris-bypass density
# callback, which calls EphemerisStateC(...) without its own invokelatest --
# still executes under the pre-dynamic-load world age and throws
# `MethodError(..., world_age=...)`, even though GRAMAtmosphereModel's own
# constructor safely self-recurses via invokelatest for its own construction.
# Forcing this dynamic load here, in its own separate remote call (so it gets
# its own fresh world age before any real campaign closure ever runs), avoids
# the whole class of issue -- the same "serial warmup first" workaround this
# session's own GRAM-concurrency testing already relies on. Best-effort: a
# campaign that never uses a GRAM density model doesn't need this to succeed.
#
# Must exercise density SAMPLING too, not just construction: a bare
# GRAMAtmosphereModel() warmup alone was not sufficient in testing -- a later
# real campaign sample still hit the same world-age MethodError, this time
# from inside the GRAM ephemeris-bypass hook (`_gram_apply_user_ephemeris_state!`
# in ext/SpaceAGORAGRAMSuiteExt.jl, which calls `GRAMSuite.GRAM.EphemerisStateC`
# without its own invokelatest). That code path is only reached once a density
# *query* actually happens, not at model construction. Running a real
# `point_density_state` call here, in this same warmup remote call, forces
# every world-age-sensitive code path a later campaign sample will hit to
# settle before any real work is dispatched to this worker.
function _warm_gram_wrapper!(worker::Int)::Nothing
    try
        Distributed.remotecall_eval(Main, [worker], quote
            _spaceagora_parallel_process_gram_warmup_model = SpaceAGORA.SimulationModel.GRAMAtmosphereModel(planet_name="earth")
            GRAMSuite.point_density_state(
                _spaceagora_parallel_process_gram_warmup_model.core, 150.0e3, 0.0, 0.0, 0.0, false
            )
            nothing
        end)
    catch err
        @warn "Process worker $(worker) could not warm up the GRAM native wrapper; the first GRAM-density campaign sample dispatched here may fail with a world-age MethodError." exception=(err, catch_backtrace())
    end
    return nothing
end

"""
    PROCESS_WARMUP

Scoped override for the warm-up the campaign runner gives new process workers.
`nothing` (default) warms new workers one at a time with the campaign's own
first sample, preserving exclusive access to that sample's output/checkpoint
files. A zero-argument callable instead warms new workers concurrently with
that call (a short representative run is much cheaper than a full sample of a
long campaign). `false` skips warm-up, leaving each worker's first-call
compilation inside its first sample.

The override applies when an adaptive campaign grows its process pool. Existing
workers are not warmed again. Generic worker bootstrap remains concurrent. A
custom warm-up must not write conflicting files or depend on an ordering
between workers. A failed warm-up emits a warning and leaves compilation to the
real dispatch.

    using Base.ScopedValues: with
    with(SpaceAGORA.PROCESS_WARMUP => () -> short_run(seed)) do
        run_monte_carlo(f, seeds)
    end
"""
const PROCESS_WARMUP = Base.ScopedValues.ScopedValue{Any}(nothing)

"""
    ensure_process_workers!(pool::ProcessPool, n::Int; threads_per_worker=nothing,
                            warmup_fn=nothing, warmup_concurrent=true) -> Vector{Int}

Grow `pool` to at least `n` bootstrapped workers (spawning new `addprocs`
workers only for the shortfall) and return its current worker ids.

Calling this marks the pool as sized by the caller: the campaign router then
uses the pool as it is and never adds workers, because the workers it would add
do not have whatever setup the caller gave these (study files loaded, custom
kernels furnished). Without a call, the router grows the pool itself, to what
a campaign can use. [`shutdown_process_pool!`](@ref) clears the mark.

`threads_per_worker` starts new workers with `--threads=T`, for a
processes-by-threads hybrid: campaign dispatch then runs up to `T` samples at
once on every worker, each on its own thread. `nothing` (the default) keeps
the pool's current value, which is 1 for a pool that has never held workers,
so existing callers (including the campaign router, which never passes it)
are unchanged. A pool has one thread count: an explicit value different from
that of a pool that already holds workers throws `ArgumentError`; call
[`shutdown_process_pool!`](@ref) first to change it.

New workers are started against `pool.project_path` and bootstrapped with
`SpaceAGORA`/`GRAMSuite`/default SPICE kernels before being added to the pool,
so any worker id this function returns is immediately ready to accept
campaign work using the standard vendored kernel set. Generic bootstrap runs
concurrently across new workers.

`warmup_concurrent=true` also runs a supplied warm-up concurrently. Set it to
`false` when the warm-up repeats a sample with shared output/checkpoint files
or otherwise requires exclusive access. Adaptive campaigns select serial
warm-up for their implicit first sample and concurrent warm-up only for an
explicit `PROCESS_WARMUP` callable. This setting does not change bootstrap.

`warmup_fn`, if given, is a zero-argument closure `remotecall_fetch`'d
(best-effort) on each *newly added* worker only, after the generic bootstrap
above and before the worker is added to the pool. This exists to close a gap
the generic bootstrap can't: `_warm_gram_wrapper!` above only exercises GRAM's
native wrapper module, not the much larger JIT/specialization surface of a
full `run_simulation` call, which is specialized per exact
`SimulationConfiguration` type combination -- something this generic,
caller-agnostic bootstrap has no way to predict. Measured directly: a worker's
first-ever full campaign-sample call can take ~70s cold vs. a fraction of a
second once warm, on an identical workload. A caller that knows its own
representative call (e.g. `() -> f(first(seeds))`, reusing the exact closure
it's about to dispatch for real) can pay that cost here, once per new worker,
instead of it silently landing inside the caller's own first real (measured)
dispatch. Everything `warmup_fn` references must already be resolvable on the
worker (ordinary Distributed closure-shipping rule -- see the campaign
dispatch closures this same pool already ships for real work).
"""
function ensure_process_workers!(pool::ProcessPool, n::Int; kwargs...)::Vector{Int}
    lock(() -> (pool.caller_sized = true), pool.lock)
    return _grow_process_pool!(pool, n; kwargs...)
end

# The growth itself, without the caller-sized mark: what the campaign router
# calls when it grows the pool on its own.
function _grow_process_pool!(pool::ProcessPool, n::Int;
                             threads_per_worker::Union{Nothing, Integer}=nothing,
                             warmup_fn=nothing,
                             warmup_concurrent::Bool=true)::Vector{Int}
    desired = max(1, n)
    threads_per_worker === nothing || threads_per_worker >= 1 || throw(ArgumentError(
        "threads_per_worker must be at least 1; got $(threads_per_worker)."))
    lock(pool.lock) do
        if threads_per_worker !== nothing && threads_per_worker != pool.threads_per_worker
            isempty(pool.workers) || throw(ArgumentError(
                "The pool already holds workers started with $(pool.threads_per_worker) " *
                "thread(s); cannot add workers with $(threads_per_worker). " *
                "Call shutdown_process_pool! first."))
            pool.threads_per_worker = Int(threads_per_worker)
        end
        shortfall = desired - length(pool.workers)
        if shortfall > 0
            # pool_size is `desired` (the pool's target total), not `shortfall`:
            # the heap-size-hint share is per member of the final pool, not per
            # newly spawned worker.
            new_workers = _spawn_process_workers(shortfall, pool.project_path, desired,
                                                pool.threads_per_worker)
            # Join every bootstrap before releasing the lock, including when
            # one fails. asyncmap may throw while sibling tasks are still live.
            try
                @sync for w in new_workers
                    @async _bootstrap_process_worker!(w, pool.project_path)
                end
            catch
                # Existing pool members remain usable. The failed addition
                # has not been registered, so reclaim only its new workers.
                try
                    rmprocs(new_workers)
                catch cleanup_err
                    @warn "Could not remove new process workers after bootstrap failed." workers=new_workers exception=(cleanup_err, catch_backtrace())
                end
                rethrow()
            end
            # Pinned before warm-up so that the JIT work runs on the final cores.
            for (i, w) in enumerate(new_workers)
                ParallelProfiles.pin_worker_threads!(
                    w, length(pool.workers) + i, pool.threads_per_worker)
            end
            if warmup_fn !== nothing
                # The router serializes its implicit first-sample warm-up,
                # whose repeated calls can share output/checkpoint paths.
                warmup_map = warmup_concurrent ? asyncmap : foreach
                warmup_map(new_workers) do w
                    try
                        remotecall_fetch(warmup_fn, w)
                    catch err
                        @warn "Process worker $(w) warmup_fn failed; its first real dispatch may be slow." exception=(err, catch_backtrace())
                    end
                end
            end
            append!(pool.workers, new_workers)
        end
        return copy(pool.workers)
    end
end

"""
    adopt_process_workers!(pool::ProcessPool, worker_ids) -> Vector{Int}

Register Distributed workers that already exist -- and are already
bootstrapped with everything the campaign's `f` needs -- with `pool`, so a
later `ensure_process_workers!` finds them instead of spawning a second pool
beside them. Returns the pool's worker ids. Nothing is spawned, bootstrapped
or validated here: the caller vouches for the workers.

Written for the paper benchmark harness, which starts its own workers with
its study files loaded and then measures the adaptive profiles through the
shipped campaign runner; without adoption that runner would add its own
workers, doubling the pool's memory and oversubscribing the cores. Adopting
marks the pool as sized by the caller, so the router never adds workers to it
(see [`ensure_process_workers!`](@ref)).
"""
function adopt_process_workers!(pool::ProcessPool, worker_ids::AbstractVector{<:Integer})::Vector{Int}
    lock(pool.lock) do
        pool.caller_sized = true
        for w in worker_ids
            Int(w) in pool.workers || push!(pool.workers, Int(w))
        end
        return copy(pool.workers)
    end
end

"""
    shutdown_process_pool!(pool::ProcessPool) -> Nothing

Remove every worker currently in `pool` via `rmprocs` and clear it. Mainly
useful for tests; campaign code leaves the process-global pool warm across
calls by design.
"""
function shutdown_process_pool!(pool::ProcessPool)::Nothing
    lock(pool.lock) do
        pool.caller_sized = false
        isempty(pool.workers) && return nothing
        rmprocs(pool.workers)
        empty!(pool.workers)
        return nothing
    end
end
