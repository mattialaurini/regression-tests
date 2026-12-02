# NIST separable regression experiments

This suite compares branch-and-bound (BnB) with SCIP on eight bounded NIST
regression problems and evaluates screening with a matched-grid ablation.
It uses the original linear-box vertex formulation: no enclosing-simplex
modification is included. All documentation and code comments are in English.

## Requirements and setup

MATLAB with Optimization Toolbox and licensed Gurobi are required. SCIP runs
also need Python, PySCIPOpt and NumPy (`requirements-scip.txt`). The tested
versions are documented in the environment records generated at runtime.
From the repository root:

```matlab
setup_experiments;
test_portable_inputs;
run_regression_tests;
```

Configure the SCIP Python interpreter before loading Python if necessary:

```matlab
setup_experiments("/path/to/python");
```

## One protocol for comparison and ablation

| Relative tolerance | Time limit [s] |
| --- | ---: |
| 0.1 | 100 |
| 0.01 | 1000 |
| 0.001 | 3600 |

The absolute tolerance is 1e-10 on RSS/s, with
`s=max(NIST certified RSS,1e-8)`. Certification uses
`L >= (1-epsilon_r)*U-epsilon_a` on that scale. Incumbent solutions remain
within the original coefficient and nonlinear boxes.

The comparison uses M=5, N=2, Nhat=3 for BnB. The ablation uses N=2 and
M=Nhat in {3,5,9,17}, with and without m2, for every problem and tolerance.
Local searches remain enabled. The no-m2 variant removes screening and its
priority effects. The shared memory guard skips planned allocations whose
estimated requirement exceeds 8 GiB. Resource exclusions differ from timeouts.

## Execution

Run BnB and SCIP independently:

```matlab
[resultsBnB, summaryBnB] = run_comparison_bnb;
[resultsSCIP, summarySCIP] = run_comparison_scip;
export_comparison;
```

Run the ablation:

```matlab
[resultsAblation, summaryAblation] = run_ablation;
```

To select only relative tolerance 0.01, use `CaseIndices=2`, for example:

```matlab
run_comparison_bnb(CaseIndices=2);
run_comparison_scip(CaseIndices=2);
run_ablation(CaseIndices=2);
```

`CaseIndices=1` and `3` select the other tolerances. `ProblemIds` selects a
problem subset, `OutputDirectory` selects a new output folder, and
`DryRun=true` prints a plan without calling an optimizer. Repeating the same
command resumes completed checkpoints from that output directory. Changing
the configuration or source requires a new output directory.

## Measurements and outputs

Per-instance reports contain scaled bounds, raw wall time, configured
budget, visited nodes and the gap outcome. SCIP reports its processed-node
count. BnB counts distinct regions; repeated queue extractions are not extra
nodes. Ntol counts regions pruned with a valid bound in
`[(1-epsilon_r)*U-epsilon_a,U)` at discard time, including applicable queued
closure at certification and excluding regions open at a time limit.

Ablation reports also contain absolute/relative final gaps and the exact
cheap/costly partition. A costly region receives at least one m1 evaluation;
a cheap region receives none. Cheap regions can still incur incumbent-QP
or local-search costs. Counts do not by themselves measure equal solver work.

Fresh runs are written under `nist/outputs/`:

* `bnb/nist_tolerance_results.mat`;
* `scip/nist_tolerance_results.mat`;
* `ablation/nist_diagonal_grid_results.mat`.

Raw wall times are preserved. Time-limit entries in generated reference
tables show the configured budget with a marker; they are not times to
certification. Table generation uses direct times rather than a penalized
runtime score. 

## Reference observations and validation

Reference CSVs contain all 48 BnB/SCIP comparison observations and all 180
executed matched-grid ablation observations. The progress file also records
12 planned memory exclusions. `reference/RESULTS_STATUS.json` records
completeness. Configured budgets are 100, 1000 and 3600 seconds consistently
in both experiment families. Raw timings, bounds and node counts are retained.

```bash
python3 nist/scripts/verify_package.py
python3 -m unittest discover -s nist/tests -v
```

The complete original solver recovery and node-instrumentation tests remain
available in MATLAB. The packaging environment cannot execute MATLAB/Gurobi.
The numerical algorithm, local-search routine, objective and derivatives are
unchanged. Scheduling, result bookkeeping and generic time-limit defaults
are updated to the common protocol.
