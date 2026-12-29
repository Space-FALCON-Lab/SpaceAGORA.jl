# Thread pools created by RHS calls made outside a solve, released by the test
# that made them.
#
# A solve builds its pools in its own policy scope and stops them when it ends.
# An engine call made outside a solve, such as `spacecraft_dynamics!` on a
# hand-built `ODEParams`, builds them in the global scope instead, and they live
# for the rest of the process. Their worker tasks keep the method world they
# started in, so a later test that defines a method (a link kind, an effector)
# and calls the RHS outside a solve gets the old methods on the worker threads:
# a `ProbeLink` defined in interlink_tests.jl lost its whole force this way after
# third_body_route_parity_tests.jl ran in the same process.

"Stop and drop every pool of the global policy scope."
function release_global_pools!()
    policy = SpaceAGORA.SimulationModel.ParallelPolicy
    policy._destroy_persistent_foreach_scope!(policy._policy_scope_id(policy._global_policy_context[]))
    return nothing
end
