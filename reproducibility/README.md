# Reproducibility (`reproducibility/`)

The entry point is the `Makefile` in the repository root (`make env`, `make numbers`, `make verify`, `make test`,
`make paper`); see the section "Reproduce the paper" of the top-level README. The folders are stages of one workflow.

## Contents

- `v06/`, `v07/` - evidence, ontology classification, external tests, composition chains; `v06/verify_manuscript.py` is the number checker of the manuscript.
- `v08/` - question catalogue and the first uncertainty design.
- `v09/` - scenario settings, capacity states, energy budget, real-weather designs, conditions; `v09/slurm/` holds the cluster job scripts.
- `v10/state/` - retrospective replay of the biological state, gates under two mappings, variance partition; `v10/boundary/` - sign boundaries in the retention exponent.
- `revision_20261124/` - mapping scripts and endpoint construction of the replay (used by `v10/state/`).
- `v03/` - v0.3/v0.4 pipeline stages (evidence rebuild, audit, website export, ontology design audit) invoked by the v0.5 workflow.
- `v05/` - v0.5 workflow: `reproduce.py`, `external_transfer.py`, `primary_connection.py`, `audit.py`, `figures.py`, `fetch_pmc_cloud.py`.
- `data/`, `outputs/`, `independent_reference.py` - bundled reference tables and generated outputs retained from earlier versions.

## Legacy material

The earlier v0.2 exploratory model, its `reproduce_all.py` pipeline, the 205-assertion numerical verifier and the old Figures 1-3 are archived under `legacy/` for provenance only. They do not describe the model in the current manuscript and are not run in CI.
