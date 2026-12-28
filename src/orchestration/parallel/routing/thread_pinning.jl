# Opt-in pinning of Julia's default-pool threads to distinct physical cores
# (SPACEAGORA_PIN_THREADS=1, read once in `SpaceAGORA.__init__`).
#
# Why: on a 64-core machine with eight L3 caches, identical unpinned runs at
# -t 64 took about 25 s or 31 s; pinned with JULIA_EXCLUSIVE=1 they all took 25 s.
# Why off by default: two independent SpaceAGORA processes on one machine would
# both pin to the first cores, and the kernel cannot move a pinned thread away
# from its twin, so they would run at half speed with no recovery. A process
# cannot see another process's pins, so a safe default cannot be detected.
#
# Pinning uses the runtime's own `jl_setaffinity`, which reaches any Julia
# thread from any other, on Linux and Windows. Only default-pool threads are
# pinned; interactive and GC threads stay free.
#
# SPACEAGORA_PIN_THREADS=core is the whole-core variant. Each default thread may
# use every hardware thread (SMT sibling) of its own core, the solver's calling
# thread is pinned to the first core, and the default threads follow it, so the
# last one shares the solver's core only when the cores run out. Julia 1.12 runs
# a script on an extra interactive thread, so `-t 64` is 65 threads on 64 cores;
# left free, the solver's thread lands on a core another thread uses. Measured
# on one 64-core machine (Threadripper PRO 9985WX, December 2026): a laser-linked
# case 34.67 to 31.71 s, 4096 spacecraft in vacuum 0.624 to 0.590 s per solve. Worker processes must start with the original
# affinity, since a child inherits the mask of the thread that forks it.

const _PIN_THREADS = Ref(false)
# The coordinator's cores, read once when pinning is switched on.
const _PINNABLE_CORES = Ref(Int[])
# Whether the whole-core variant is on (SPACEAGORA_PIN_THREADS=core).
const _PIN_WHOLE_CORE = Ref(false)
# The affinity mask the process had before the first pin (Linux only).
const _UNPINNED_MASK = Ref{Union{Nothing, Vector{UInt8}}}(nothing)
# The CPUs each pinned thread was given, by thread id. `with_unpinned_caller`
# restores these rather than the mask it finds on entry: two tasks on one thread
# can both be inside it, and the second would read the first's unpinned mask.
const _PLANNED_CPUS = Dict{Int, Vector{Int}}()

pin_threads_enabled()::Bool = _PIN_THREADS[]

# Whether this process's default threads were all pinned, in either mode.
const _THREADS_PINNED = Ref(false)
threads_pinned()::Bool = _THREADS_PINNED[]

"""
    pin_mode(raw) -> Symbol

The pinning mode named by a `SPACEAGORA_PIN_THREADS` value: `:off` (unset, `0`),
`:thread` (`1`, one CPU per default thread) or `:core` (whole cores). The
boolean spellings repeat `parse_bool_env`'s, which this module cannot reach.
"""
function pin_mode(raw::AbstractString)::Symbol
    v = lowercase(strip(raw))
    v == "core" && return :core
    v in ("1", "true", "yes", "on") && return :thread
    v in ("", "0", "false", "no", "off") && return :off
    throw(ArgumentError("Invalid SPACEAGORA_PIN_THREADS='$v'. Use one of: 1/0, true/false, yes/no, on/off, core."))
end

function _thread_mask(tid::Int)::Vector{UInt8}
    n = Int(ccall(:uv_cpumask_size, Cint, ()))
    mask = zeros(UInt8, n)
    ccall(:jl_getaffinity, Cint, (Int16, Ptr{UInt8}, Cint), tid - 1, mask, n) == 0 ||
        error("jl_getaffinity failed")
    return mask
end

_set_thread_mask(tid::Int, mask::Vector{UInt8}) =
    ccall(:jl_setaffinity, Cint, (Int16, Ptr{UInt8}, Cint), tid - 1, mask, length(mask))

function _cpus_mask(cpus::Vector{Int})::Vector{UInt8}
    mask = zeros(UInt8, Int(ccall(:uv_cpumask_size, Cint, ())))
    foreach(c -> mask[c + 1] = 1, cpus)
    return mask
end

"""
    with_unpinned_caller(f)

Run `f()` with the calling thread allowed every CPU the process had before
pinning, then pin it again. Any thread may call it: a campaign's solves run on
the default threads, and each can start worker processes. On Linux a child
process inherits the mask of the thread that forks it, so a worker started from
a pinned thread would be confined to that thread's core, its collector threads
included. Afterward the thread gets the CPUs it was pinned to, or the mask it
had on entry if it was never pinned. A no-op unless pinning is on, and on every
non-Linux system, where children do not inherit.
"""
function with_unpinned_caller(f)
    original = _UNPINNED_MASK[]
    (_PIN_THREADS[] && original !== nothing) || return f()
    tid = Threads.threadid()
    planned = get(_PLANNED_CPUS, tid, nothing)
    pinned = planned === nothing ? _thread_mask(tid) : _cpus_mask(planned)
    _set_thread_mask(tid, original)
    try
        return f()
    finally
        _set_thread_mask(tid, pinned)
    end
end

# CPUs for `nthreads` threads: the first cores in order. Pinning more threads
# than cores would stack two on one core, which is worse than leaving them free.
_pin_plan(cores::Vector{Int}, nthreads::Int)::Vector{Int} =
    nthreads <= length(cores) ? cores[1:nthreads] : Int[]

# Whole-core placement: the solver's core and one core per default thread, in
# thread order. The solver takes the first core. A caller outside the default
# pool is an extra thread, so the default threads start on the second core and
# the last wraps onto the solver's when there are as many threads as cores; a
# caller inside the pool is default thread 1 and already owns the first core.
# More threads than cores is refused, as in `_pin_plan`.
function _whole_core_plan(cores::Vector{Int}, nthreads::Int, caller_in_pool::Bool)
    (isempty(cores) || nthreads > length(cores)) && return (caller = 0, threads = Int[])
    shift = caller_in_pool ? 0 : 1
    return (caller = cores[1], threads = [cores[(i - 1 + shift) % length(cores) + 1] for i in 1:nthreads])
end

# The cores of process worker `slot` (1-based): blocks of `threads_per_worker`
# counted back from the last core, while the coordinator takes the first cores.
# Workers therefore never share a core with each other, however the pool grows,
# and overlap the coordinator only when both do not fit; the coordinator mostly
# waits while workers run. If the workers alone do not fit, they stay unpinned.
function _worker_pin_slice(cores::Vector{Int}, slot::Int, threads_per_worker::Int)::Vector{Int}
    hi = length(cores) - (slot - 1) * threads_per_worker
    lo = hi - threads_per_worker + 1
    return lo >= 1 ? cores[lo:hi] : Int[]
end

# Pins the calling thread to `cpus`; 0 is success. A thread must pin itself:
# on Windows libuv's cross-thread `jl_setaffinity` fails with UV_EBADF for every
# thread but the first, so one in-thread path serves all systems.
_pin_self(cpu::Int)::Int = _pin_self([cpu])
function _pin_self(cpus::Vector{Int})::Int
    if Sys.islinux()
        n = Int(ccall(:uv_cpumask_size, Cint, ()))
        all(c -> n > c >= 0, cpus) || return -1
        mask = zeros(UInt8, n)
        foreach(c -> mask[c + 1] = 1, cpus)
        return Int(ccall(:jl_setaffinity, Cint, (Int16, Ptr{UInt8}, Cint),
                         Threads.threadid() - 1, mask, n))
    elseif Sys.iswindows()
        # Safe shift: one processor group (at most 64 CPUs) is guaranteed.
        thread = ccall((:GetCurrentThread, "kernel32"), stdcall, Ptr{Cvoid}, ())
        old = ccall((:SetThreadAffinityMask, "kernel32"), stdcall, UInt,
                    (Ptr{Cvoid}, UInt), thread, reduce(|, UInt(1) .<< cpus))
        return old == 0 ? max(1, Int(Libc.GetLastError())) : 0
    end
    return -1
end

const _PIN_FAILURE_HINT = Sys.isapple() ? "thread affinity is unsupported on macOS" :
    Sys.iswindows() ? "SetThreadAffinityMask failed; the code is GetLastError" :
    "jl_setaffinity failed"

# Pin this process's default-pool threads, in order, to `cpus`, each thread
# pinning itself. With `whole_core`, a thread may use every CPU of its core
# (`core_cpus`), and a calling thread outside the default pool is pinned to the
# core of `caller_cpu`. Returns whether every thread was pinned; on failure the
# process keeps running, with the threads already pinned staying so.
function _pin_threads!(cpus::Vector{Int}; whole_core::Bool=false,
                       caller_cpu::Union{Nothing, Int}=nothing)::Bool
    tids = Threads.threadpooltids(:default)
    if length(cpus) != length(tids)
        @warn "SPACEAGORA_PIN_THREADS: not pinning; got $(length(cpus)) CPUs for $(length(tids)) default threads on process $(Distributed.myid())." maxlog=1
        return false
    end
    # Read the core count now, while every thread may still use the whole machine. It
    # comes from the first thread's affinity, and with no interactive thread
    # (`julia -t N,0`) that thread is pinned below: a later first read saw one core.
    machine_topology()
    # Read before any pin: the siblings are filtered by the process's allowed
    # CPUs, which shrink once thread 1 is pinned.
    masks = whole_core ? [core_cpus(c) for c in cpus] : [[c] for c in cpus]
    caller_mask = whole_core && caller_cpu !== nothing ? core_cpus(caller_cpu) : nothing
    cpu_of = Dict(zip(tids, masks))
    slot_of = Dict(tid => i for (i, tid) in enumerate(tids))
    codes = fill(-1, length(tids))
    # Static scheduling gives each default thread exactly one iteration, but not
    # necessarily iteration i to thread i, so the CPU is looked up by thread id.
    Threads.@threads :static for _ in 1:length(tids)
        tid = Threads.threadid()
        haskey(cpu_of, tid) && (codes[slot_of[tid]] = _pin_self(cpu_of[tid]))
    end
    for (tid, code, cpus) in zip(tids, codes, masks)
        code == 0 && (_PLANNED_CPUS[tid] = cpus)
    end
    if caller_mask !== nothing && Threads.threadpool() != :default
        code = _pin_self(caller_mask)
        code == 0 && (_PLANNED_CPUS[Threads.threadid()] = caller_mask)
        code != 0 && @warn "SPACEAGORA_PIN_THREADS: could not pin the calling thread to CPUs $caller_mask (code $code; $_PIN_FAILURE_HINT); it runs unpinned." maxlog=1
    end
    bad = findfirst(!=(0), codes)
    if bad !== nothing
        @warn "SPACEAGORA_PIN_THREADS: could not pin thread $(tids[bad]) to CPUs $(masks[bad]) (code $(codes[bad]); $_PIN_FAILURE_HINT); threads that failed run unpinned." maxlog=1
        return false
    end
    @info "SPACEAGORA_PIN_THREADS: pinned $(length(tids)) threads on process $(Distributed.myid()), tid=>cpus $(join(string.(tids, "=>", join.(masks, "/")), ", "))$(caller_mask === nothing ? "" : "; caller=>" * join(caller_mask, "/"))" maxlog=1
    return _THREADS_PINNED[] = true
end

"""
    enable_thread_pinning!(; whole_core=false) -> Bool

Switch pinning on for this process and its future process workers, and pin the
coordinator's default threads, one CPU each. With `whole_core` (mode `core`),
each thread may use its whole core and the calling thread is pinned to the first
core, with the default threads on the cores after it. Logs the chosen mapping, or why nothing was
pinned. Called only from `SpaceAGORA.__init__` on the coordinator.
"""
function enable_thread_pinning!(; whole_core::Bool=false)::Bool
    _PIN_THREADS[] = true
    _PIN_WHOLE_CORE[] = whole_core
    _PINNABLE_CORES[] = pinnable_cores()
    cores = _PINNABLE_CORES[]
    n = Threads.nthreads(:default)
    plan = _whole_core_plan(cores, n, Threads.threadpool() == :default)
    cpus = whole_core ? plan.threads : _pin_plan(cores, n)
    Sys.islinux() && (_UNPINNED_MASK[] = _thread_mask(Threads.threadid()))
    if isempty(cpus)
        reason = isempty(cores) ? "no pinnable cores known on this system" :
                 "$n default threads exceed the $(length(cores)) physical cores"
        @warn "SPACEAGORA_PIN_THREADS: not pinning: $reason." maxlog=1
        return false
    end
    return _pin_threads!(cpus; whole_core, caller_cpu = whole_core ? plan.caller : nothing)
end

# Pin process worker `worker`, which holds position `slot` of the pool. The
# coordinator computes the CPUs; the worker only applies them, because a worker
# reading the switch itself would take cores 1..t like every other worker.
function pin_worker_threads!(worker::Int, slot::Int, threads_per_worker::Int)::Nothing
    pin_threads_enabled() || return nothing
    cpus = _worker_pin_slice(_PINNABLE_CORES[], slot, threads_per_worker)
    if isempty(cpus)
        @warn "SPACEAGORA_PIN_THREADS: process worker $worker (slot $slot, $threads_per_worker threads) does not fit on $(length(_PINNABLE_CORES[])) cores; running unpinned." maxlog=1
        return nothing
    end
    try
        # Captured here: the worker's own flag was never switched on.
        whole_core = _PIN_WHOLE_CORE[]
        Distributed.remotecall_wait(c -> _pin_threads!(c; whole_core), worker, cpus)
    catch err
        @warn "SPACEAGORA_PIN_THREADS: could not pin process worker $worker." exception=(err, catch_backtrace()) maxlog=1
    end
    return nothing
end
