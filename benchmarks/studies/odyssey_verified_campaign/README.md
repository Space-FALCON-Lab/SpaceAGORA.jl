# Verified Odyssey MarsGRAM dispersed campaign

Runs the verified Mars Odyssey MarsGRAM reconstruction (JAIS paper, Sec. V.C)
as a dispersed campaign (Sec. VI): per-pass GRAM density reseeding and
dispersed initial conditions, one member per seed, through `run_monte_carlo`.
The nominal member is the verified configuration itself.

## Entry points

- `odyssey_marsgram.toml`: copy of the reconstruction manifest, with a header naming its source.
- `run_campaign.jl`: the campaign driver. `--member=nominal` runs the verified member alone; `--plan=process@w64` pins the route, and unpinned the planner chooses.
- `odyssey_sample.jl`: one member as a callable shipped to process workers.
- `member_status.jl`: classifies each member's outcome before any statistic is taken.
- `equivalence_check.jl`: checks the nominal member against the telemetry runner's path, and per-orbit outputs between routes.
- `analyze_campaign.py`: summarizes a results directory (`<results_dir> <telemetry_dir> <out_dir> [n_passes=40]`).

```bash
julia --project=. -t 1 benchmarks/studies/odyssey_verified_campaign/run_campaign.jl \
    --seeds=101:228 --orbits=42 --workers=64 --plan=process@w64 --outdir=<dir>
```

The script headers list every option. Run it on a dedicated machine; wall
times from a loaded one are not performance results.
