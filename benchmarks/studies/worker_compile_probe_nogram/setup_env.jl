# Builds a Julia environment that runs probe.jl against one SpaceAGORA checkout.
# Usage: julia setup_env.jl <SpaceAGORA checkout> <new env dir> [template env dir]
# With a template, its Project.toml and Manifest.toml are copied first, so every
# compared environment resolves to the same dependency versions; only the
# SpaceAGORA path differs.
using Pkg
target, env = abspath(ARGS[1]), abspath(ARGS[2])
mkpath(env)
if length(ARGS) >= 3
    for f in ("Project.toml", "Manifest.toml")
        cp(joinpath(abspath(ARGS[3]), f), joinpath(env, f); force=true)
    end
    Pkg.activate(env)
    Pkg.develop(path=target)
    Pkg.instantiate()
else
    Pkg.activate(env)
    Pkg.develop(path=target)
    Pkg.add(url="https://github.com/Space-FALCON-Lab/SpaceAGORAEDG.jl", rev="dd852304da22233cef3a3a9ceabf8467dff3a7b3")
    Pkg.add(["CSV", "DataFrames", "StaticArrays"])
end
Pkg.precompile()
