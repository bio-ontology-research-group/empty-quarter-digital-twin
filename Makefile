# EQ-BioDT: one entry point for the numbers, checks and PDFs of the manuscript.
#
#   make env       locked Python environment and the checksum-pinned reasoner
#   make numbers   every table, macro file and figure of the manuscript, rebuilt from the stored sweep summaries
#                  and analysis outputs (no model sweep is rerun; 5 to 7 minutes with JOBS=16 on one Shaheen III node)
#   make verify    the number checker: every number printed in main.tex and supplementary.tex against its source
#                  and every macro of the macro files that the two documents input (under a minute)
#   make test      the test suite (one process; 2 to 4 minutes on a Shaheen III node, longer on a laptop)
#   make paper     main.pdf and supplementary.pdf
#   make all       numbers, verify, paper
#
# Two further steps need a cluster with Slurm and are not part of `make all`:
#   make analyses  resampling analyses of the biological state and the retention-exponent boundary (a few core-hours;
#                  pass the Slurm account with ACCOUNT=... or set SBATCH_ACCOUNT)
#   make sweeps    prints the commands of the full uncertainty sweeps (about 330 core-hours)
# Their outputs are stored in reviews/, so `make numbers` reproduces the manuscript without them.

PY      ?= uv run python
SBATCH  ?= sbatch $(if $(ACCOUNT),-A $(ACCOUNT))
JOBS    ?= 16

.PHONY: all env numbers chain v09 state boundary extensions extensions-run v11 ec-salinity figures-v11 verify verify-v11 test paper analyses sweeps clean

all: numbers verify paper

env:
	uv sync --locked
	$(PY) scripts/install_reasoner.py

numbers: chain v09 state boundary extensions biomass v11
	$(PY) reproducibility/v09/reproduce.py --manifest-only

v09: chain
state extensions: v09

biomass: v09
	$(PY) reproducibility/v09/biomass/build_inputs.py
	$(PY) reproducibility/v09/biomass/analysis.py
	$(PY) reproducibility/v09/biomass/paper_numbers.py
	$(PY) reproducibility/v09/biomass/figure.py

# Evidence tables, ontology classification with the reasoner, external tests and composition chains.
chain:
	$(PY) reproducibility/v10/canonical_ko.py
	$(PY) reproducibility/v10/reconcile_inputs.py
	$(PY) reproducibility/v06/reproduce.py
	$(PY) reproducibility/v07/reproduce.py
	$(PY) reproducibility/v09/thermal_prior.py
	$(PY) reproducibility/v09/biomass/build_inputs.py
	$(PY) reproducibility/v09/biomass/analysis.py --density-only
	$(PY) reproducibility/v09/derived_priors.py
	$(PY) reproducibility/v09/external_test/paper_numbers.py
	$(PY) reproducibility/v09/external_test/figure.py

# Questions, energy budget, real-weather answers, conditions, input ranges, refusal and sign-stability summaries,
# from the gathered sweep summaries in reviews/v09/uq/ (pass RAW=... RAW_WEATHER=... RUNS=... after `make sweeps`).
v09:
	SLURM_CPUS_PER_TASK=$(JOBS) $(PY) reproducibility/v09/reproduce.py $(if $(RAW),--raw $(RAW)) \
	    $(if $(RAW_WEATHER),--raw-weather $(RAW_WEATHER)) $(if $(RUNS),--runs $(RUNS)) --skip-analyses
	$(PY) reproducibility/v09/run_checks.py
	$(PY) reproducibility/v09/conditions.py $(if $(RUNS),--runs $(RUNS),--macros-only)
	$(PY) reproducibility/v09/paper_numbers.py
	$(PY) reproducibility/v09/weather_exhibits.py

# Replay of the biological state, gates under two mappings, variance partition: macros, tables and figure.
state:
	$(PY) reproducibility/v10/state/state_numbers.py
	$(PY) reproducibility/v10/state/figure.py
	$(PY) reproducibility/revision_20261124/make_numbers.py reviews/revision-20261124/holdout_remap

# Sign boundaries in the retention exponent: macros and figure.
boundary:
	$(PY) reproducibility/v10/boundary/numbers.py
	$(PY) reproducibility/v10/boundary/figure.py

# Carbon fixation under the marker definition, moisture optimum, layered column, direction test, flat benchmark,
# gate stability, energy feasibility, depth-resolved heat, climate forcing sensitivity, active--dormant biomass
# dynamics and whole-soil bottle holdout: macros and tables from the stored summaries in reviews/v10/
# (local analyses: `make extensions-run`; cluster scripts live under reproducibility/v10/<analysis>/).
extensions:
	$(PY) reproducibility/v10/extensions/numbers.py
	$(PY) reproducibility/v10/scope/scope_numbers.py
	$(PY) reproducibility/v11/sign_calculus/sign_numbers.py

# v11 GMD Model Description & Evaluation analyses (three-tier ledger, implied v_d, thermal sensitivity,
# analytical break-even, DNA propagation, all-sample carbon ceiling, Value-of-Measurement, rain cross-check,
# Trip-5-ready EC_1:5 salinity workflow, and redesigned main figures).
EC_TSV ?= data/external/salinity/ec_by_site_all_rows.tsv

v11:
	$(PY) reproducibility/v11/energy_and_vd.py
	$(PY) reproducibility/v11/thermal_and_breakeven.py
	$(PY) reproducibility/v11/dna_carbon_voi.py
	$(PY) reproducibility/v11/rain_crosscheck.py
	$(PY) reproducibility/v11/ec_salinity_runs.py --ec-tsv $(EC_TSV)
	$(PY) reproducibility/v11/sign_calculus/sign_numbers.py
	$(PY) reproducibility/v11/figures.py

# Single-command plug-in target for the complete Trip 5 surface + deep EC_1:5 dataset:
#   make ec-salinity EC_TSV=data/external/salinity/trip5_ec_all_sites.tsv
ec-salinity:
	$(PY) reproducibility/v11/ec_salinity_runs.py --ec-tsv $(EC_TSV)
	$(PY) reproducibility/v11/figures.py

figures-v11:
	$(PY) reproducibility/v11/figures.py

# RAW_LAYERED is the folder with the per-run output of reproducibility/v10/layered/sweep.py (a cluster job).
extensions-run: chain
	$(PY) reproducibility/v10/markers/cbb_markers.py
	$(PY) reproducibility/v10/moisture_optimum/drewer.py
	$(PY) reproducibility/v10/regime_test/regime_test.py
	$(PY) reproducibility/v10/flat_benchmark/benchmark.py
	$(PY) reproducibility/v10/gate_stability/gate_stability.py
	$(if $(RAW_LAYERED),$(PY) reproducibility/v10/layered/analyse.py --raw $(RAW_LAYERED))

MACRO_FILES = $(sort $(foreach f,main supplementary,$(patsubst %,paper/%.tex,$(shell sed -n 's/.*\\input{\(tables\/[A-Za-z0-9_]*numbers\)}.*/\1/p' paper/$(f).tex))))

verify-v11:
	$(PY) reproducibility/v11/verify_v11.py

verify: verify-v11

test:
	$(PY) -m pytest -q

paper:
	$(MAKE) -C paper

analyses:
	$(SBATCH) reproducibility/v10/state/run.sbatch analyses
	SBATCH_ACCOUNT=$(ACCOUNT) bash reproducibility/v10/boundary/run.sh

sweeps:
	@echo "Full sweeps (Slurm; see reproducibility/v09/slurm/README.md):"
	@echo "  sbatch reproducibility/v09/slurm/shaheen_tasks.sbatch   # task lists of the eight designs"
	@echo "  sbatch reproducibility/v09/slurm/shaheen_sweep.sbatch   # real-weather and Saltelli designs"
	@echo "  sbatch reproducibility/v09/slurm/shaheen_sign.sbatch    # sign-stability replicates"
	@echo "  sbatch reproducibility/v09/slurm/shaheen_regen.sbatch   # gather and regenerate (RAW, RAW_WEATHER, RUNS)"

clean:
	$(MAKE) -C paper clean 2>/dev/null || rm -f paper/*.aux paper/*.log paper/*.out paper/*.bbl paper/*.blg
