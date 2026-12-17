#!/usr/bin/env bash
# Untimed, once per synced tree, on the shared partition (not the benchmark node):
#   EXPANSE_ACCOUNT=<account> ./expanse.sh run --cpus 8 --mem 24G --time 00:45:00 \
#       -- bash benchmarks/studies/mars_mixed_regime_constellation/expanse/setup_env.sh
# Builds the jobs' environment next to this script: the tree's SpaceAGORA and EDG
# provider developed in place, the driver's CSV/DataFrames, and GRAMSuite's own
# dependencies (GRAMSuite is loaded from data/GRAMSuite.jl on LOAD_PATH, so its
# packages must resolve from this environment). Then it checks that native GRAM
# builds, that Mars GRAM instances may run concurrently (the thread-safe libGRAM),
# and precompiles everything the jobs load.
set -eu
cd "$(dirname "$0")/../../../.." || exit 1
ENV_DIR=benchmarks/studies/mars_mixed_regime_constellation/expanse/env
julia --project=. scripts/ensure_gram_native.jl
julia --startup-file=no --project="$ENV_DIR" -e '
using Pkg
Pkg.develop(path=pwd())
Pkg.develop(path=joinpath(pwd(), "packages", "gnc", "SpaceAGORAEDG.jl"))
Pkg.add(["CSV", "DataFrames", "StaticArrays", "SHA", "Serialization"])
Pkg.instantiate()'
julia --startup-file=no --project="$ENV_DIR" -e '
using SpaceAGORA, SpaceAGORAEDG, CSV, DataFrames
SpaceAGORA.RuntimeServices._prepare_gramsuite_load_path!(joinpath(pwd(), "data", "GRAMSuite.jl"); prepend=true)
@eval import GRAMSuite
SpaceAGORA.EDGServices.require_provider()
println("EDG provider ", pkgversion(SpaceAGORAEDG), " at ", pkgdir(SpaceAGORAEDG))
lib = joinpath(pwd(), "data", "GRAMSuite.jl", "GRAM Suite 2.0", "Build", "lib", "libGRAM.so")
sym = Base.Libc.Libdl.dlsym_e(Base.Libc.Libdl.dlopen(lib), :gram_thread_safe_instances)
ok = sym != C_NULL && ccall(sym, Cint, ()) == 1
println("thread-safe libGRAM (", lib, "): ", ok)
ok || exit(5)'
