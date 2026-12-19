# FPmeetsFW

A feasibility pump for mixed-integer programs in which the projection step is solved with the Frank-Wolfe algorithm. It runs inside SCIP as a primal heuristic at the root node. The code belongs to the bachelor thesis "A Frank-Wolfe based feasibility pump for mixed-integer programming".

## Method

The feasibility pump alternates between two steps until the rounded point is feasible:

```
xFrac <- root LP solution
repeat
    xRound <- round the integer variables of xFrac
    submit xRound to SCIP, stop if it is accepted
    xFrac  <- point of the LP relaxation closest to xRound
until a solution is found or a limit is reached
```

The classical pump computes the closest point with an LP. Here it is computed with Frank-Wolfe from [FrankWolfe.jl](https://github.com/ZIB-IOL/FrankWolfe.jl). Each Frank-Wolfe iteration solves one LP over the relaxation, the linear minimization oracle, and moves towards the vertex it returns, so every iterate stays LP-feasible.

The pump works in two stages, first only the binaries and then all integer variables. When the rounding repeats or the distance stops improving, the rounding is perturbed, and after too many perturbations it is restarted.

## Requirements

- Julia 1.12
- The packages in `Project.toml`. SCIP comes with SCIP.jl. FrankWolfe.jl is pinned to 0.6.4, because `src/fw/linesearch.jl` adapts code from that version.

```bash
julia --project -e 'using Pkg; Pkg.instantiate()'
```

## Usage

```bash
julia --project main.jl <instance> [config.cfg] [key=value ...]
```

- `<instance>` is an `.mps`, `.mps.gz` or `.lp` file.
- `config.cfg` is a path, or a path relative to `settings/`. Without it, `settings/fpfw.cfg` is used.
- `key=value` arguments override single settings of the config file.
- `resultsDir=<dir>` writes the statistics of the run to `<dir>/results.json`.

Examples:

```bash
julia --project main.jl testcase/test1.mps presolve=false
julia --project main.jl testcase/test4.mps presolve=false norm=euclidean fwStepSize=adaptive seed=3
julia --project main.jl instance.mps.gz lock/euc_vanilla_unitary_t2_k20.cfg resultsDir=out
```

The instances in `testcase/` are small enough that SCIP's presolving solves them on its own, so the examples turn presolving off to let the pump run.

`warmup.jl` takes the same arguments. It solves the instance twice and keeps only the second run, so the measured times do not include Julia's compilation. All experiments of the thesis were run this way.

## Settings

These keys must be set in the config file or on the command line:

| Key | Values | Meaning |
|-----|--------|---------|
| `runName` | text | name stored in `results.json` |
| `norm` | `euclidean`, `manhattan` | distance used in the projection |
| `fwVariant` | `vanilla`, `away`, `blended_pairwise`, `blended` | Frank-Wolfe variant |
| `fwStepSize` | `unitary`, `agnostic`, `fixed`, `adaptive`, `secant`, `backtracking` | step size rule, the last three need `euclidean` |
| `fwMaxIterations` | integer >= 1 | Frank-Wolfe iterations per projection |
| `timeLimit` | seconds | time limit of the heuristic |
| `alpha`, `alphaFactor` | numbers in [0, 1] and (0, 1) | weight of the objective and its decay per iteration, 0 turns it off |
| `randomizedRounding` | `true`, `false` | random rounding threshold instead of 0.5 |
| `randomFeasibilityCheck` | `true`, `false` | try a few random roundings of the current point each iteration |
| `walksatPerturb` | `true`, `false` | fill up perturbations with variables of violated rows |
| `fwWarmStart` | `true`, `false` | keep the active set between projections, `euclidean` only |
| `lmoWarmStart` | `true`, `false` | LMO on SCIP's LP interface with a warm-started basis, otherwise a new MOI model |
| `useDive` | `true`, `false` | fix the integers to the rounding and solve the LP for the continuous variables |
| `presolve` | `true`, `false` | SCIP presolving |
| `seed` | integer | random seed |
| `verbose` | 0 to 3 | 0 summary, 1 pump table, 2 debug output per iteration, 3 also SCIP's log and the xRound and xProj vectors |

Optional keys, with their defaults:

| Key | Default | Meaning |
|-----|---------|---------|
| `fixedStepSize` | 0.5 | step size for `fwStepSize=fixed` |
| `fwStallMaxIters` | 0 | stop a projection after this many Frank-Wolfe iterations without enough progress in the dual gap, 0 turns it off |
| `fwMinImprovement` | 0.10 | relative dual gap progress that counts as progress |
| `fwLockThreshold` | 0 | fix a variable in the LMO after its rounding stayed the same this many iterations, 0 turns it off, needs `lmoWarmStart` and `euclidean` |
| `fwLockMaxFrac`, `fwLockCap` | 0.1, 100 | limit on new locks per iteration, as a share of the columns and as a number |
| `fwActiveSetRound` | false | round a random vertex of the active set instead of the current point |
| `fwActiveSetRoundStagnation`, `fwActiveSetRoundMaxStagnation` | 0, 0 | range of the stagnation counter in which `fwActiveSetRound` is used |
| `fwAsrShakes` | 0 | roundings of active set vertices tried before a perturbation |
| `fwResetOnEscape` | false | drop the active set after a perturbation or restart |
| `exactCycleCheck` | true | with `unitary`, perturb when a rounding repeats exactly |
| `pumpStagnation` | true | perturb when the distance stops improving |
| `scipTimeLimit` | 0 | time limit for SCIP before the heuristic starts, 0 uses `timeLimit` |

Fixed parameters of the pump, such as stage limits, perturbation counts and tolerances, are in `src/constants.jl`. The config files used in the thesis are in the subfolders of `settings/`.

## Experiments

The scripts in `scripts/` run on a SLURM cluster. Partition, node constraint and Julia path are set in `scripts/cluster.env`. They expect the instances in `../instances/miplib_selected` and write to `../compResult`, both next to the repository.

- `scripts/instance_filter/` selects the MIPLIB 2017 instances by a root node test and copies them into `miplib_selected`.
- `scripts/experiment/submit_sweep.sh` runs configs over seeds and instances as one array job. Run it with `-R` to use `warmup.jl`.
- `scripts/experiment/rerun_instance.sh` reruns one instance of a sweep.
- `scripts/experiment/analyze_configs.sh` and `summarize_folder.sh` collect the `results.json` files into tables.

The primal gap is computed against the best known objective values in `data/miplib2017-v36.solu`.

## Repository layout

```
main.jl, warmup.jl     entry points
settings/              config files
data/                  MIPLIB solution values and the instance filter result
scripts/               cluster and analysis scripts
testcase/              small example instances
src/
  FPmeetsFW.jl         module and includes
  structures.jl        config, statistics and state types
  constants.jl         fixed parameters
  heur/
    fpfw.jl            the pump loop, called by SCIP
    pump.jl            rounding, perturbation, restart, randomized check
    lock.jl            bound locking in the LMO
    runner.jl          reads the instance and runs SCIP
  fw/
    driver.jl          objective, gradient and call of the Frank-Wolfe variant
    linesearch.jl      step size rules, including a guarded adaptive step
    lmoLPI.jl          LMO on SCIP's LP interface
    lmoMOI.jl          LMO as a separate MOI model
    diagnostics.jl     active set counts for debugging
  scip/
    setup.jl           SCIP parameters
    queries.jl         reading the LP and checking solutions
    submit.jl          submitting solutions and the dive
  utils/
    config.jl          reading and checking the settings
    stats.jl           statistics, printed summary and results.json
    display.jl         console output of the pump
```
