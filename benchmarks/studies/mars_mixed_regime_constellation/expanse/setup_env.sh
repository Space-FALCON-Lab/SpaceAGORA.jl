#!/usr/bin/env bash
# Untimed, once per synced tree, on the shared partition (not the benchmark node):
#   EXPANSE_ACCOUNT=<account> ./expanse.sh run --cpus 8 --mem 24G --time 00:45:00 \
#       -- bash benchmarks/studies/mars_mixed_regime_constellation/expanse/setup_env.sh
# Builds the jobs' environment next to this script: the tree's SpaceAGORA developed in
# place, the EDG provider pinned to c5527a841 (branch bench/heat-load-spaceagora-0.8:
# the heat-load kernel of dd852304d, EDG PR 26, which every trx50 sizing used, with only
# the compat line that admits SpaceAGORA 0.8), the driver's CSV/DataFrames, and GRAMSuite's own
# dependencies (GRAMSuite is loaded from data/GRAMSuite.jl on LOAD_PATH, so its
# packages must resolve from this environment). Then it checks that native GRAM
# builds, that Mars GRAM instances may run concurrently (the thread-safe libGRAM),
# and precompiles everything the jobs load.
set -eu
cd "$(dirname "$0")/../../../.." || exit 1
ENV_DIR=data/mars_study_env   # built by setup_env.sh; under data/ so expanse.sh sync never prunes it
julia --project=. scripts/ensure_gram_native.jl
julia --startup-file=no --project="$ENV_DIR" -e '
using Pkg
Pkg.develop(path=pwd())
Pkg.add(url="https://github.com/Space-FALCON-Lab/SpaceAGORAEDG.jl", rev="c5527a8411d82e349c1040e6e5f1ca2eeebcf089")
Pkg.add(["CSV", "DataFrames", "StaticArrays", "SHA", "Serialization"])
Pkg.instantiate()'
julia --startup-file=no --project="$ENV_DIR" -e '
using Pkg, SpaceAGORA, SpaceAGORAEDG, CSV, DataFrames
SpaceAGORA.RuntimeServices._prepare_gramsuite_load_path!(joinpath(pwd(), "data", "GRAMSuite.jl"); prepend=true)
@eval import GRAMSuite
SpaceAGORA.EDGServices.require_provider()
println("EDG provider ", pkgversion(SpaceAGORAEDG), " at ", pkgdir(SpaceAGORAEDG))
rev = Pkg.dependencies()[Base.UUID("a782e8ee-96d7-4dd6-8231-bb64649e6ad4")].git_revision
println("EDG revision: ", rev)
rev == "c5527a8411d82e349c1040e6e5f1ca2eeebcf089" || exit(6)
lib = joinpath(pwd(), "data", "GRAMSuite.jl", "GRAM Suite 2.0", "Build", "lib", "libGRAM.so")
sym = Base.Libc.Libdl.dlsym_e(Base.Libc.Libdl.dlopen(lib), :gram_thread_safe_instances)
ok = sym != C_NULL && ccall(sym, Cint, ()) == 1
println("thread-safe libGRAM (", lib, "): ", ok)
ok || exit(5)'
