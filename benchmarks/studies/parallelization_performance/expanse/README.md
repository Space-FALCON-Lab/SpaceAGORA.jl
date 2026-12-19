# E6 jobs

Single-solve strong scaling (`e6_strong_scaling.sh`), GC settings (`e6_gc.sh`), headroom (`e6_headroom.sh`) and NUMA placement (`e6_numa.sh`) for the JAIS paper's Sec. VI. Each job runs `e6_point.jl` (or `e6_headroom_point.jl`) once per case in a fresh process.

The usage lines in the job headers call `expanse.sh`, a lab-local wrapper around `sbatch` that syncs the tree to the cluster and submits the job with the given resources. Outside the lab, run the job script directly on a dedicated node.
