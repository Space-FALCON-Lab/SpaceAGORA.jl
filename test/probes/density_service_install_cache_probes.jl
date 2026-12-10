# Does not need native GRAM: the model builder is stubbed on the workers. Real
# worker processes are started, so this takes a few seconds of bootstrap.
#
# The coordinator calls `ensure_density_workers!` before every batch, and each
# call used to make one blocking install round trip per worker, one worker after
# another. The install is now made once per (recipe, worker set). Every round
# trip is made visible here by emptying each worker's model after the call: a
# repeated install then has to rebuild, and the stub counts builds.
module DensityServiceInstallCacheProbes
using Test, Distributed, SpaceAGORA

const PP = SpaceAGORA.ParallelProcess

function stub_workers!(workers)
    for w in workers
        remotecall_fetch(Core.eval, w, Main, quote
            global STUB_BUILDS = Ref(0)
            let pp = SpaceAGORA.ParallelProcess
                pp._DENSITY_SERVICE_BUILD_MODEL_FN[] = recipe -> (STUB_BUILDS[] += 1; :stub_model)
                pp._DENSITY_SERVICE_EVAL_FN[] = (args...) -> (1.0e-9, 200.0, nothing)
            end
            nothing
        end)
    end
end

builds(workers) = sum(w -> remotecall_fetch(Core.eval, w, Main, :(STUB_BUILDS[])), workers)

function forget_installed_models!(workers)
    for w in workers
        remotecall_fetch(Core.eval, w, Main, quote
            SpaceAGORA.ParallelProcess._WORKER_DENSITY_MODEL[] = nothing
            nothing
        end)
    end
end

# `ensure_density_workers!` starts the pool itself, but the stub has to be in
# place before its first install, so the pool is started here first.
function ready_workers(n, recipe)
    workers = PP.ensure_process_workers!(PP.density_process_pool(), n)
    stub_workers!(workers)
    return workers, () -> PP.ensure_density_workers!(n; constructor_kwargs=recipe)
end

@testset "density service installs once per recipe and worker set" begin
    @test isempty(PP.density_process_pool().workers)
    recipe_a = Dict{Symbol,Any}(:planet_name => "earth", :seed => 1)
    recipe_b = Dict{Symbol,Any}(:planet_name => "earth", :seed => 2)
    try
        workers, ensure_a = ready_workers(2, recipe_a)
        @test sort(ensure_a()) == sort(workers)
        @test builds(workers) == 2                       # first call: one install per worker
        forget_installed_models!(workers)
        @test sort(ensure_a()) == sort(workers)
        @test builds(workers) == 2                       # repeat: no round trip

        PP.ensure_density_workers!(2; constructor_kwargs=recipe_b)
        @test builds(workers) == 4                       # another recipe installs again
        forget_installed_models!(workers)
        PP.ensure_density_workers!(2; constructor_kwargs=recipe_b)
        @test builds(workers) == 4

        # A new pool is a new worker setup, so the first call installs again.
        PP.shutdown_density_workers!()
        workers, ensure_a = ready_workers(2, recipe_a)
        @test builds(workers) == 0
        @test sort(ensure_a()) == sort(workers)
        @test builds(workers) == 2
    finally
        PP.shutdown_density_workers!()
    end
    @test isempty(PP.density_process_pool().workers)
end
end
