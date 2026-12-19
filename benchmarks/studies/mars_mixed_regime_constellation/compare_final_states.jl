# Difference (norm) of each spacecraft's final position and velocity between two
# runs, the norm of the final position and velocity difference, from the CSVs of thread_scaling.jl --save-final (links on against links off).
#
#   julia compare_final_states.jl LINKS_ON.csv LINKS_OFF.csv
using CSV
using DataFrames
using LinearAlgebra

length(ARGS) == 2 || error("usage: compare_final_states.jl A.csv B.csv")
a, b = sort.(CSV.read.(ARGS, DataFrame), :spacecraft)   # separate-mode files list solves in finish order
nrow(a) == nrow(b) || error("the runs have $(nrow(a)) and $(nrow(b)) spacecraft")
norms(names) = [norm(Vector(a[i, names]) - Vector(b[i, names])) for i in 1:nrow(a)]
dpos, dvel = norms([:posx, :posy, :posz]), norms([:velx, :vely, :velz])
println("spacecraft  dpos_m  dvel_mps")
for i in 1:nrow(a)
    println(a.spacecraft[i], "  ", dpos[i], "  ", dvel[i])
end
println("max  ", maximum(dpos), "  ", maximum(dvel))
