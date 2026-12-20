# DIAGNOSTIC ONLY (opt-in, SPACEAGORA_DIAG_TIMED_DECISIONS=1): logs every
# timing-driven verdict of a solve and prints them at process exit.
const DIAG_ON = Ref(false)
const DIAG_T0 = Ref(time_ns())
const DIAG_LOG = String[]
const DIAG_LOCK = ReentrantLock()
const DIAG_ROUTES = [Threads.Atomic{Int}(0) for _ in 1:3]  # serial, channel, spin
function __init_diag__()
    DIAG_T0[] = time_ns()
    DIAG_ON[] = get(ENV, "SPACEAGORA_DIAG_TIMED_DECISIONS", "0") == "1"
    DIAG_ON[] && atexit() do
        println("[DIAG] control dispatches serial=$(DIAG_ROUTES[1][]) channel=$(DIAG_ROUTES[2][]) spin=$(DIAG_ROUTES[3][])")
        foreach(println, DIAG_LOG)
    end
end
diag_event!(msg::AbstractString) = DIAG_ON[] && lock(DIAG_LOCK) do
    push!(DIAG_LOG, "[DIAG t=$(round((time_ns() - DIAG_T0[]) * 1e-9; digits=2))s] " * msg)
end
diag_route!(i::Int) = DIAG_ON[] && Threads.atomic_add!(DIAG_ROUTES[i], 1)
