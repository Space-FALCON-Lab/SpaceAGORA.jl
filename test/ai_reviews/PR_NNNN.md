# AI Review: Stop the Odyssey campaign driver from saving per-step solver history

The file is named PR_NNNN.md because the PR number is not known until the PR is
opened; rename it to the real number then.

## Scope
- Intent: one driver-level change to `odyssey_verified_campaign/run_campaign.jl`
  plus one documentation note. Reviewed all changed files line by line against
  the engineering practices.
- (a) The driver defaults `SPACEAGORA_SOLVER_SAVE_EVERYSTEP` and `SAVE_ON` to
  false (an environment value or `--keep-history` overrides). The driver never
  reads the per-step solver record; only the telemetry runner's `fallback_used`
  flag does, and the telemetry runner is unchanged.
- (b) The `run_monte_carlo` docstring and the parallel-execution guide say a
  sample should return a summary, since the result keeps every return value
  until the campaign ends.
- No GRAM table, logging, planet-frame or worker-loading change is included.

## Changed Files
- `benchmarks/studies/odyssey_verified_campaign/run_campaign.jl`
- `docs/src/user/parallel_execution.md`
- `src/orchestration/simulation/campaigns/monte_carlo.jl`
- `test/ai_reviews/PR_NNNN.md`

## Findings
- No findings at P1 or P2.
- P3 (accepted): the driver is a benchmark script with no unit test; its check
  is the run below. Only the docstring part of `monte_carlo.jl` changed, no code.

## P1 Assessment
- 4 seeds x 3 orbits, `-t 4`: per-member `per_orbit.csv`, `per_pass_r.csv`,
  perturbation log and `simulation_results.feather` are byte-identical between
  the base driver and this branch on the process route (20 of 20 files).
- On `threads@w4` four `per_orbit.csv` apsis values differ at 1e-9 km, and two
  runs of the base driver differ from each other in the same four files. That is
  the shared planet-frame race on main that PR 751 fixes, not this change.
- No unresolved P1 finding.

## Tests Added/Updated
- None added: no library logic changed. Coverage is the driver runs above.

## Residual Risk
- A user who wants the per-step solver history sets the environment variables or
  passes `--keep-history`.

Unresolved P1: No
