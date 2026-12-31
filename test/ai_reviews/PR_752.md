# AI Review: Count a memory limit on pool workers as memory, not as the caller's limit

## Scope
- Intent: when memory limits the process pool, `_router_layout` must keep the
  cores' concurrency (hybrid workers); a caller's limit that merely equals the
  memory cap must stay a limit. Reviewed all five changed files line by line
  against the engineering practices (one self-contained change, tests with the
  logic, comments say why).
- Design: instead of comparing two numbers, the limit's origin is fixed in the
  type. `OuterRouteTuning.process_max_workers` holds the core or caller limit
  only; memory is `process_memory_cap`, which `effective_process_workers`
  already applied. This removes the ambiguity rather than papering over it.
- Good: the diff deletes `_outer_process_worker_cap` and one local variable
  (`cores`) and is smaller than the code it replaces.

## Changed Files
- `src/orchestration/parallel/routing/outer_route_state.jl`
- `src/orchestration/simulation/campaigns/earned_dispatch.jl`
- `test/unit/parallel/earned_dispatch_tests.jl`
- `test/unit/parallel/machine_topology_tests.jl`
- `test/unit/parallel/policy_v2_tests.jl`

## Findings
- No findings at P1 or P2.
- P3 (accepted): `_campaign_layout` rounds a limit up when memory binds (`cld`),
  so a caller's limit that does not divide evenly can run a few slots over
  (for example 4 with 3 memory workers is 3 x 2). This is existing behavior,
  not changed here; the tests use limits that divide.
- P3 (accepted): `process_max_workers` is a public tuning field whose default
  no longer includes memory. Consumers inside the repository read it only
  through `effective_process_workers`, which takes the minimum with the memory
  cap, so routing decisions are unchanged; checked by grep over `src`, `test`,
  `docs`, `benchmarks`, `scripts`.

## P1 Assessment
- The memory-binds-alone case fails on 16f79806b (11 passed, 1 failed) and
  passes with the change. Layouts for 64 cores and 250e9 B are identical before
  and after for S, longS-128, longS-512, L128, Odyssey. Desktop 18-sample case at
  MemoryMax=16G: 3 x 4, peak memory 7.94 GB of 16 GiB, hashes equal to the
  threads arm.
- No unresolved P1 finding.

## Tests Added/Updated
- `test/unit/parallel/earned_dispatch_tests.jl`: new testset covering memory
  alone, caller alone, both equal, neither, asserting workers x slots and the
  memory limit on workers; the environment sets the memory so the tuning's
  default is the one under test. The existing "router layout" test now computes
  its expectation from the new rule.
- `test/unit/parallel/policy_v2_tests.jl`, `machine_topology_tests.jl`: the
  default `process_max_workers` is the core/request limit, not memory.
- Rerun on this branch at -t 12: earned_dispatch, policy_v2, machine_topology (54 of 54). Also run earlier and passing: campaign_run, campaign_pool_ownership,
  resident_worker_cap, default_policy, default_policy_process_route,
  default_policy_concurrency, gram_memory_model, mixed_dispatch,
  gram_process_earned_start, auto_split.

## Residual Risk
- Integration suites that need SpaceAGORAEDG or HYPR were not run; the change
  does not touch their code paths (routing and layout only).
- Third-party code that read `process_max_workers` expecting a memory-capped
  value would now see the core count; none exists in the repository.
- The L128 and Odyssey layout inputs (mission time) are assumed; memory does not
  bind in either version at 250 GB, so the changed branch is not reached.

Unresolved P1: No
