# Mars mixed-regime constellation

Aerobraking and vacuum spacecraft flown together around Mars, with MarsGRAM,
every perturbation on and energy-depletion guidance on the aerobrakers. The
study measures what the execution policy gains on a constellation whose members
sit in different regimes (JAIS paper, Sec. VI): thread scaling of one shared
solve, shared versus separate solves, and a GRAM Monte Carlo campaign.

## Entry points

- `scenario.jl`: builds the constellation (`n_aerobrakers` + `n_vacuum`, 4 + 4 by default).
- `run_pilot.jl`: one-orbit pilot with the physical checks that decide the scenario is fit to campaign.
- `thread_scaling.jl`: one timed solve at a chosen size and thread count (`julia -t N`). `forced_rhs.jl` runs it with one RHS plan forced.
- `run_campaign.jl`: Monte Carlo campaign through `run_monte_carlo`, as one shared solve per sample or one solve per spacecraft. `--plan=threads@w64` pins the campaign route with a forced plan.
- `compare_final_states.jl`: final-state differences between two runs saved with `--save-final`.
- `expanse/`: the batch jobs that ran the paper's measurements (`setup_env.sh` first, then `thread_sweep.sh`, `thread_sweep_fresh.sh`, `mc_campaign.sh`, `mixed_regime.sh`, `interlink_arm.sh`, `policy_vs_fixed.sh`). Each prints its commands with `DRY=1` and runs no Julia. Their usage lines call `expanse.sh`, a lab-local wrapper around `sbatch` that syncs the tree to the cluster and submits the job with the given resources; outside the lab, run the job script directly on a dedicated node.

Every script documents its options in its header. Run them with an environment
that has SpaceAGORA, SpaceAGORAEDG, CSV and DataFrames, for example:

```bash
julia --project=<env> -t 16 benchmarks/studies/mars_mixed_regime_constellation/thread_scaling.jl --n-aero=4 --n-vac=4
```

Wall times from a shared or loaded machine are not performance results; the
batch jobs run on dedicated nodes with fresh processes per repeat.
