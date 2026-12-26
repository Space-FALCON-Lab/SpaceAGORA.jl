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

const _PIN_THREADS = Ref(false)
# The coordinator's cores, read once when pinning is switched on.
const _PINNABLE_CORES = Ref(Int[])

pin_threads_enabled()::Bool = _PIN_THREADS[]

# CPUs for `nthreads` threads: the first cores in order. Pinning more threads
# than cores would stack two on one core, which is worse than leaving them free.
_pin_plan(cores::Vector{Int}, nthreads::Int)::Vector{Int} =
    nthreads <= length(cores) ? cores[1:nthreads] : Int[]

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

# Pins the calling thread to one CPU; 0 is success. A thread must pin itself:
# on Windows libuv's cross-thread `jl_setaffinity` fails with UV_EBADF for every
# thread but the first, so one in-thread path serves all systems.
function _pin_self(cpu::Int)::Int
    if Sys.islinux()
        n = Int(ccall(:uv_cpumask_size, Cint, ()))
        (n > cpu >= 0) || return -1
        mask = zeros(UInt8, n)
        mask[cpu + 1] = 1
        return Int(ccall(:jl_setaffinity, Cint, (Int16, Ptr{UInt8}, Cint),
                         Threads.threadid() - 1, mask, n))
    elseif Sys.iswindows()
        # Safe shift: one processor group (at most 64 CPUs) is guaranteed.
        thread = ccall((:GetCurrentThread, "kernel32"), stdcall, Ptr{Cvoid}, ())
        old = ccall((:SetThreadAffinityMask, "kernel32"), stdcall, UInt,
                    (Ptr{Cvoid}, UInt), thread, UInt(1) << cpu)
        return old == 0 ? max(1, Int(Libc.GetLastError())) : 0
    end
    return -1
end

const _PIN_FAILURE_HINT = Sys.isapple() ? "thread affinity is unsupported on macOS" :
    Sys.iswindows() ? "SetThreadAffinityMask failed; the code is GetLastError" :
    "jl_setaffinity failed"

# Pin this process's default-pool threads, in order, to `cpus`, each thread
# pinning itself. Returns whether every thread was pinned; on failure the
# process keeps running, with the threads already pinned staying so.
function _pin_threads!(cpus::Vector{Int})::Bool
    tids = Threads.threadpooltids(:default)
    if length(cpus) != length(tids)
        @warn "SPACEAGORA_PIN_THREADS: not pinning; got $(length(cpus)) CPUs for $(length(tids)) default threads on process $(Distributed.myid())." maxlog=1
        return false
    end
    # Read the core count now, while every thread may still use the whole machine. It
    # comes from the first thread's affinity, and with no interactive thread
    # (`julia -t N,0`) that thread is pinned below: a later first read saw one core.
    machine_topology()
    cpu_of = Dict(zip(tids, cpus))
    slot_of = Dict(tid => i for (i, tid) in enumerate(tids))
    codes = fill(-1, length(tids))
    # Static scheduling gives each default thread exactly one iteration, but not
    # necessarily iteration i to thread i, so the CPU is looked up by thread id.
    Threads.@threads :static for _ in 1:length(tids)
        tid = Threads.threadid()
        haskey(cpu_of, tid) && (codes[slot_of[tid]] = _pin_self(cpu_of[tid]))
    end
    bad = findfirst(!=(0), codes)
    if bad !== nothing
        @warn "SPACEAGORA_PIN_THREADS: could not pin thread $(tids[bad]) to CPU $(cpus[bad]) (code $(codes[bad]); $_PIN_FAILURE_HINT); threads that failed run unpinned." maxlog=1
        return false
    end
    @info "SPACEAGORA_PIN_THREADS: pinned $(length(tids)) threads on process $(Distributed.myid()), tid=>cpu $(join(string.(tids, "=>", cpus), ", "))" maxlog=1
    return true
end

"""
    enable_thread_pinning!() -> Bool

Switch pinning on for this process and its future process workers, and pin the
coordinator's default threads. Logs the chosen mapping, or why nothing was
pinned. Called only from `SpaceAGORA.__init__` on the coordinator.
"""
function enable_thread_pinning!()::Bool
    _PIN_THREADS[] = true
    _PINNABLE_CORES[] = pinnable_cores()
    cores = _PINNABLE_CORES[]
    n = Threads.nthreads(:default)
    cpus = _pin_plan(cores, n)
    if isempty(cpus)
        reason = isempty(cores) ? "no pinnable cores known on this system" :
                 "$n default threads exceed the $(length(cores)) physical cores"
        @warn "SPACEAGORA_PIN_THREADS: not pinning: $reason." maxlog=1
        return false
    end
    return _pin_threads!(cpus)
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
        Distributed.remotecall_wait(_pin_threads!, worker, cpus)
    catch err
        @warn "SPACEAGORA_PIN_THREADS: could not pin process worker $worker." exception=(err, catch_backtrace()) maxlog=1
    end
    return nothing
end
