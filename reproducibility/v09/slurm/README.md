# Slurm job scripts

The scripts whose name starts with `shaheen_` are the ones to use. They hold no account, user path or log path:
pass the account with `-A` (or set `SBATCH_ACCOUNT`), the log file with `-o`, and the folders in the environment
(`--export=ALL,TREE=...`). Each script states its exact command in its header. `make sweeps` prints the order.

| Script | What it does |
|---|---|
| `shaheen_tasks.sbatch` | writes the task lists of the eight designs at the sample sizes of the run record (`reviews/v09/uq/run_record.json`) |
| `shaheen_sweep.sbatch` | one whole node runs one shard of a task list (real-weather and independent-settings designs); resumable |
| `shaheen_sign.sbatch` | sign-stability replicates of the levels whose majority sign holds in 90 to 99 % of runs |
| `shaheen_regen.sbatch` | gathers the raw sweep files and regenerates every summary, table, figure and macro file, then runs the number checker |
| `shaheen_pilot.sbatch` | short pilot of every level that measures the seconds per model evaluation (for sizing the sweep) |
| `shaheen_pytest.sbatch` | the test suite in a copy of the tree |

The scripts in `archive/` are records of the runs of release 0.9 on other clusters and are kept so that the run record can
be traced. They contain the account, partitions and paths of those clusters and are not maintained:

| Script | Record of |
|---|---|
| `uq_array_unimatrix.sbatch`, `uq_array_unimatrix_parallel.sbatch`, `wx_array_unimatrix.sbatch`, `regen_unimatrix.sbatch` | the v0.9 sweeps and their regeneration on the unimatrix cluster |
| `sweep.sh`, `uq_array.sbatch`, `regen.sbatch`, `reason.sbatch`, `setup_ibex.sbatch`, `pytest.sbatch` | the v0.8 and v0.9 sweeps, reasoner runs and tests on IBEX |

The analyses outside the sweeps have their own job scripts: `reproducibility/v10/state/run.sbatch` (resampling
analyses of the biological state), `reproducibility/v10/boundary/slurm/*.sbatch` with `reproducibility/v10/boundary/run.sh`
(retention-exponent boundary) and `reproducibility/revision_20261124/holdout/*.sbatch` (mapping of the first 10 million
read pairs of each library to the campaign catalogues). `make analyses` submits the first two.
