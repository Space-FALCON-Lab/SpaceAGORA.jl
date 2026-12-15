function record_route_discard!()
    ctx = _active_policy_context()
    lock(ctx.lock) do
        ctx.telemetry.policy_discarded_by_route_total += 1
    end
    return nothing
end

# Accounting only: nothing reads these totals to choose a width.
function record_policy_observation!(
    source::Symbol;
    mode::Symbol,
    num_items::Int,
    use_threads::Bool,
    elapsed_ns::Integer,
    env::Union{Nothing, PolicyDecisionEnvConfig}=nothing,
    # The context the matching decision ran in, when the caller can supply it
    # (`policy_context_hint(p)`). `nothing` resolves to the task's active
    # context, which is the shipped behaviour and is wrong on a worker task --
    # see policy_context_hint for why.
    ctx::Union{Nothing, PolicyContext}=nothing
)
    elapsed_ns_i64 = try
        Int64(elapsed_ns)
    catch
        typemax(Int64)
    end
    elapsed_ns_clamped = max(Int64(0), elapsed_ns_i64)
    ctx = ctx === nothing ? _active_policy_context() : ctx
    lock(ctx.lock) do
        t = ctx.telemetry
        t.observations_total += 1
        t.last_elapsed_ns = elapsed_ns_clamped
        t.elapsed_ns_total += elapsed_ns_clamped
        if use_threads
            t.threaded_elapsed_ns_total += elapsed_ns_clamped
            t.policy_threading_dispatched_total += 1
        else
            t.serial_elapsed_ns_total += elapsed_ns_clamped
        end
    end
    return nothing
end
