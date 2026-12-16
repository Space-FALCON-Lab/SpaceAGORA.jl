# Compatibility facade only. The lookups into the sampled ephemeris tables are
# owned by DynamicEffectors.PerturbationEffectors, which the right-hand side
# reads; GNC sources reach the same lookups through this boundary instead of
# depending on DynamicEffectors directly.
module EphemerisTables

using ..DynamicEffectors.PerturbationEffectors: _planet_lpi_at_et, _planet_relative_state, _planet_fixed_state_at_et

export _planet_lpi_at_et, _planet_relative_state, _planet_fixed_state_at_et

end # module EphemerisTables
