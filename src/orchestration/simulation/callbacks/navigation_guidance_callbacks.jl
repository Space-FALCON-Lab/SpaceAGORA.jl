# Run-once, not specialized on the configuration type (see `_validate_run_models!` in setup.jl).
Base.@nospecializeinfer function get_navigation_callbacks(num_sats::Int, args::SimulationConfiguration)::Vector{DiscreteCallback}
    @nospecialize
    navigation_models = args.navigation_model.navigation_effectors
    navigation_rates = args.navigation_model.navigation_rates
    callbacks = Vector{DiscreteCallback}(undef, length(navigation_models))
    for i in eachindex(navigation_models)
        navigation_model = navigation_models[i]
        navigation_rate = navigation_rates[i]
        navigation_func = integrator -> _gnc_tick_scope!(update_navigation!, navigation_model, state_view(integrator),
            integrator.p, integrator.t, num_sats, _run_scope_slot(integrator.p, :navigation, i))
        callbacks[i] = _run_clock_periodic_callback(navigation_func, navigation_rate)
    end
    return callbacks
end

Base.@nospecializeinfer function get_guidance_callbacks(num_sats::Int, args::SimulationConfiguration)::Vector{DiscreteCallback}
    @nospecialize
    guidance_models = args.guidance_model.guidance_effectors
    guidance_rates = args.guidance_model.guidance_rates
    callbacks = Vector{DiscreteCallback}(undef, length(guidance_models))
    for i in eachindex(guidance_models)
        guidance_model = guidance_models[i]
        guidance_rate = guidance_rates[i]
        guidance_func = (integrator, due=_always_due) -> _gnc_tick_scope!(update_guidance!, guidance_model,
            state_view(integrator), integrator.p, integrator.t, num_sats, _run_scope_slot(integrator.p, :guidance, i), due)
        gate = _atmosphere_gate(args.guidance_model.guidance_gates[i], :guidance, guidance_model, i, num_sats, Float64(guidance_rate),
            args.guidance_model.guidance_coast_periods[i])
        callbacks[i] = _run_clock_periodic_callback(guidance_func, guidance_rate; gate)
    end
    return callbacks
end
