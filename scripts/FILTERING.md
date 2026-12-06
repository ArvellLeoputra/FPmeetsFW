# Filtering MIPLIB instances - how it works

Quick notes so I don't have to re-figure this out again later.

## The flow

Basically 3 steps, 3 scripts:

1. `filter_instances.jl` (task mode) is the actual engine. One SLURM array task = one
   instance, solves root node only (presolve on, no heuristics/cuts, node_limit=1),
   dumps a `task_<i>.csv` with nVars/nBin/nInt/nCont/status/rootTime for that one
   instance. Kicked off with `filter_array.sh` via `sbatch --export=ALL,RUN_ID=k`.
   240 instances = 240 tasks.

2. `merge_single.sh` just glues all 240 `task_*.csv` from one run into one
   `filter_report_run<k>.csv` - header from the first file, then row 2 of every
   other task file.

3. `aggregate_filter.jl` takes several `filter_report_run<k>.csv` (i.e. several
   repeats of the same 240 instances) and lines them up side by side per instance -
   rootTime for each run, mean/min/max, how many times it hit the time limit. This
   is the thing that actually lets us judge if an instance is stable or not, since a
   single run doesn't tell you that.

So: engine -> per-run merge -> cross-run aggregate.

Raw per-task CSVs and SLURM logs go to `misc/` (gitignored, scratch only).
The merged and aggregated reports used in the thesis live in `compResult/filtering/`,
which has its own README describing each set of runs.
