# EQ-BioDT

EQ-BioDT is an ontology-typed structural causal model of the trace-gas energy and
carbon economy of soil communities in the Rub' al-Khali, the world's largest
continuous sand sea. It ingests genomic capacities and DNA-derived densities from
the companion metagenomic survey, trains its own ProtT5 optimal growth temperature
predictor, and incorporates staged soil electrical conductivity ($EC_{1:5}$)
measurements alongside four years of hourly desert weather (264 site-years) to
apply soil-water, gas-diffusion, enzyme-kinetics, and gross in-situ Gibbs energetics
equations, quantifying supportable microbial populations, carbon-fixation upper
bounds, thermal decoupling, and value-of-measurement identifiability.

The manuscript is **`eq-biodt` v0.11: an ontology-typed structural causal model and multi-dataset evaluation of atmospheric trace-gas energetics in hyperarid desert soils** (`paper/main.tex`, `paper/supplementary.tex`), prepared as a *Geoscientific Model Development* (GMD) Model Description and Evaluation paper.

Reproducing the `v11` GMD evaluation analyses and figures (including the 59-site / 118-layer measured soil $EC_{1:5}$ dataset under `data/external/salinity/` and the tracked Bay et al. 2021 Negev Table S8 extract under `data/external/trace_gas_external/bay2021_negev_table_s8.tsv`):

```bash
make v11                                       # three-tier ledger, v_d bracket, thermal/break-even, DNA/carbon/VoI, rain check, 59-site EC salinity, 4 main figures
make ec-salinity EC_TSV=path/to/ec_table.tsv   # drop-in regeneration from any standardized site-by-layer EC_1:5 table
make verify-v11                                # verify all v11 + legacy macros, tables, word counts, monotonicity, and PDF logs
make paper                                     # build paper/supplementary.pdf and paper/main.pdf
```

What the model is and is not:

- The biological state (which genomes carry which capacity in which sample) is
  deduced from the survey data and is updated with each sampling campaign.
- The physical state (soil water, temperature) is simulated from reanalysis
  weather and assumed soil properties; no field measurement of soil moisture
  or gas flux from the Rub’ al-Khali enters it. EQ-BioDT is therefore a
  scenario model with an updated biological state, not an operational digital
  twin.
- A capacity gate has three values. It is *open* when a carrier genome is mapped
  in a sample, *unresolved* when marker reads are present without a mapped
  carrier genome, and *closed* only when neither is present. A closed gate is an
  additional admission rule on the evidence, not an entailment of absence by the
  reasoner. No sample in the release has a closed gate.

Inputs: 551 metagenome libraries (550 with mapped reads), 5,438 species
representative genomes with their annotations, read-level marker counts, extract
DNA concentrations and site metadata of the companion data descriptor and
ecology study; daily weather of the sites for 2022 to 2025 (Open-Meteo archive);
published external measurements used as tests. All are bundled under
[data/sources](data/sources/README.md) and [data/external](data/external/README.md).
Primary shotgun reads are deposited under
[PRJEB125153](https://www.ebi.ac.uk/ena/browser/view/PRJEB125153).

## Use it online

The twin runs in the browser at <https://rubalkhali.science/model> (also linked
from the version banner at <https://rubalkhali.science>), with no installation.
The released `process.py`, `theory.py`, and `salinity.py` run there through
self-hosted Pyodide, and the page verifies each file against `manifest.json`
(version `0.11.0`, with optional site-measured $EC_{1:5}$ initialization across
59 of 60 core sites).

- **Catalogue** (`/model`) organizes the 14 audited questions into five themes,
  with plain-language (`/model/q/<slug>`) and scientific
  (`/model/q/<slug>/science`) views of every question.
- **Method pages** (`/model/how/<topic>` and `/model/how/<topic>/science`)
  document the mechanisms, genome gates, transfer benchmarks, and parameter
  bounds.
- **Try it yourself** (`/model/try`) runs live paired `do()` regimes directly in
  the browser via Pyodide.
- **Guide & glossary** (`/model/guide`) documents model scope, citation, and
  terminology.

The page data are exported by `scripts/web/export_web_bundle.py`, which records
the source commit; `tests/test_web_bundle.py` checks the export against the
analysis outputs and the manuscript.

## Chained what-ifs (v0.7)

The twin answers management questions it cannot answer alone by chaining
itself with published models: an **upstream** model turns an action into twin
inputs (water, salt, temperature, evaporation, porosity, atmospheric H₂/CO, an
inoculated community), and a **downstream** model turns twin outputs into an
endpoint such as crop relative yield or an upper bound on carbon fixed.

- `src/eq_biodt/v03/composition.py` runs a chain. Ports are typed with the
  twin's ontology terms and units; inputs outside a model's validity domain are
  refused; a downstream model gated on an ontology class returns zero *by
  deduction* when the capacity gate of that class is closed in the community; chains
  must be acyclic; every value carries its provenance (`twin`,
  `external:<model>`, `deduced`) and a low–high range from moving one literature
  constant at a time.
- `src/eq_biodt/v03/external_models.py` holds the external models (FAO-29
  leaching, Maas–Hoffman crop salt tolerance, FAO-56 water demand and mulch,
  knallgas stoichiometry, solar-park microclimate, cloud seeding, off-road
  compaction, warming, SA187 inoculation benefit).
- `data/external/composition_constants.json` is the only place literature
  constants live. Each has a value, range, source and a status:
  `verified_in_source` (25), `modeller_assumption` (9), `literature_bounded_assumption` (1), or `source_not_checked` (7).
- Two twin extensions: atmospheric H₂/CO are exogenous intervention targets,
  and inoculation is a constitutive intervention (ontology and evidence fixed,
  deduction recomputed for a hypothetical community; `community.inoculate`).
  See section 7 of [the theory note](docs/causal-ontological-theory.md).

Twelve experiments (brackish irrigation, drip vs flood, mulch and shade nets,
biochar, inoculation, carbon-fixation bound, hydrogen leakage, solar parks,
cloud seeding, compaction, warming, and SA187-inoculated alfalfa under saline
irrigation) are in `reproducibility/v07/composition.py`, with results in
[reviews/v07/composition](reviews/v07/composition/IMPLEMENTATION_NOTES.md).
The alfalfa experiment uses the KSA field trial of de Zélicourt et al. 2018
(PLoS Genet 14:e1007273), digitised by `reproducibility/v07/digitise_fig1.py`
from the pinned figure and checked against its printed percentages.

```bash
uv run python reproducibility/v07/reproduce.py   # digitise, 12 experiments, figure, table, digests
```

Two runs give byte-identical outputs; digests are in
`reviews/v07/reproducibility.json`. Plant yields and carbon are the external
models' numbers, never the twin's; the experiments use the v0.6 14-day
single-pulse baseline.

## Uncertainty and question pages (v0.8)

Version 0.8 propagates joint parameter uncertainty across 14 management and
community questions (`rain-pattern`, `drip-or-flood`, `cloud-seeding`,
`salty-water`, `alfalfa-bacterium`, `hotter`, `mulch-shade`, `solar-park`,
`compaction`, `biochar`, `missing-co-genes`, `adding-microbes`, `air-hydrogen`
and `carbon-fixation`; 111 scenario levels, 1,383 evaluated outputs and
2,285,568 model evaluations) and exports paired plain-language and scientific
question records for the public web pages.

- `data/external/twin_parameter_ranges.json` registers the 13 uncertain twin
  process parameters (`k_h2_s`, `k_co_s`, `psi_entry_mpa`, `retention_b`,
  `wet_activation_mpa`, `dry_threshold_mpa`, `activation_shape`, `q10`,
  `d_h2_m2_s`, `d_co_m2_s`, `drainage_fraction_day`,
  `field_capacity_fraction`, `porosity`), all with status `modeller_assumption`.
- `src/eq_biodt/v03/uq_inputs.py`, `src/eq_biodt/v03/questions.py` and
  `src/eq_biodt/v03/uq.py` combine each level's external constants (triangular)
  and non-clamped twin parameters into a scrambled Sobol' Saltelli design
  ($N=1,024$ base samples, $N=2,048$ convergence reruns) and compute joint
  5–95 % intervals, medians, Saltelli (2010) first-order ($S_1$) and Jansen
  (1999) total-order ($S_T$) Sobol' indices with 500-draw bootstrap 95 %
  confidence intervals, and status-group indices (`verified_in_source`,
  `modeller_assumption`, `source_not_checked`).
- `reviews/v08/uq/` holds the gathered UQ summaries (rounded to 6 significant
  digits for cross-machine invariance) and `run_record.json`;
  `reviews/v08/questions/` holds the 14 `question-1` JSON files and `index.json`
  with plain-language and scientific narratives, trajectories, model chains and
  scope notes.

```bash
uv run python reproducibility/v08/reproduce.py              # rebuild question files, tables, figure and manifest
# Historical v0.8 commands are outside the manuscript rebuild.
```

Two runs of the default reproduction command give byte-identical outputs;
digests are recorded in `reviews/v08/reproducibility.json`.

## Scenario settings, capacity states and dry-soil activity (v0.9)

- **Scenario inputs.** The 14-day baseline of the questions samples soil temperature, evaporative demand, the air-dry
  starting water (vapour equilibrium with the measured humidity, through each run's retention curve), pressure-scaled
  H2/CO and the rain event depth from site measurements and reanalysis
  (`data/external/twin_scenario_ranges.json`, `src/eq_biodt/v03/scenario.py`). Every question is answered at the v0.8
  reference scenario, jointly over parameters and scenario settings, and per scenario stratum
  (`reviews/v09/uq/<design>/`, `reviews/v09/questions/`, `reviews/v09/answers.json`). Shares are shares of model runs
  under the sampled assumptions, not probabilities.
- **Capacity states.** A CO or H2 gate is closed only where no carrier genome is mapped and the read-level marker is
  zero; otherwise a MAG-empty sample is "capacity detected in reads, carrier genome unresolved" and its community factor
  is an interval from zero (`community.state_of`, `community.gamma_interval`, `intervene(...)["capacity"]`).
- **Dry soil** keeps a residual activity `a0` (`dry_activity_floor`), constrained by dry-to-wet bottle rate ratios.
- **v0.8 special case.** `inputs_for_spec(spec, release="0.8")`, `evaluate(spec, closure="mag_only")` and no scenario
  reproduce the v0.8.3 numbers when paired with the immutable historical mapping snapshot (`tests/test_v09_v08_special_case.py`). Current soil analyses exclude the probable laboratory contaminant.

```bash
uv run python reproducibility/v09/reason.py        # reasoner stage only (after a TBox change)
uv run python reproducibility/v09/uq.py tasks --n 1024 --out tasks.json   # then the Slurm array in reproducibility/v09/slurm
uv run python reproducibility/v09/reproduce.py --raw RAW_DIR               # gather, question files, tables, figures
```

Run durations and exact task counts are recorded in `reviews/v09/uq/run_record.json` and `reviews/v10/raw_audit/`. Run tests after regeneration finishes because regeneration rewrites the evidence manifest. The episode audit can be repeated on a cluster with `python reproducibility/v10/threshold_audit.py --runs RUNS`, where `RUNS/weather` contains the archived per-run parquet tables. It checks the thermal thresholds independently and records how adding individual episodes changes the optimum.

## Install and open the tool

Install [uv](https://docs.astral.sh/uv/getting-started/installation/), then:

```bash
git clone https://github.com/bio-ontology-research-group/empty-quarter-digital-twin.git
cd empty-quarter-digital-twin
git checkout main
uv sync --locked
uv run eq-biodt serve --port 8000
```

Open <http://127.0.0.1:8000> for scenarios and evidence inspection, or
<http://127.0.0.1:8000/docs> for the interactive API. The default server binds
to localhost. Python 3.13 is the tested reproduction environment; package
metadata permits Python 3.10 or later.

The default manuscript branch is `main`; the final local revision is on `revision-20261202`. Build from the selected checkout with the commands below; a public archival release remains an author action.

## Run calculations

```bash
uv run eq-biodt contract
uv run eq-biodt simulate --input data/v03/example_scenario.json
uv run eq-biodt compare --input data/v03/example_comparison.json
uv run eq-biodt intervene --input data/v03/example_intervention.json
uv run eq-biodt resource-ceiling --input data/v03/example_resource.json
uv run eq-biodt backtest
```

`simulate` integrates a supplied water/NaCl history and conditional gas uptake.
`compare` evaluates four explicit objectives across a 24-member sensitivity
grid. `intervene` evaluates paired regimes with shared initial state and fixed
definitions; see [intervention semantics](docs/causal-design.md).
`resource-ceiling` uses a MAG's verified reasoner entailments to admit each
reaction. It requires independent substrate and energy bounds.

The console allows selection of every reference MAG and downloads complete
scenario inputs, assumptions and outputs. The API exposes the same calculations:
`/v3/simulate`, `/v3/compare`, `/v3/intervene`, `/v3/resource-ceiling`,
`/v3/evidence`, `/v3/mags`, `/v3/ontology` and `/v3/contract`.
The API additionally exposes `/v3/graph`, `/v3/community/{sample}`,
`/v3/version-relevance`, `/v3/experiment` and `/v3/carbon-account`.
The `/v3` API paths, the `eq_biodt.v03` Python package and the `data/v03`
directory keep their names across v0.4 to v0.6 for compatibility; they do not
denote the model version.

## Causal–ontological design

The full statement is in [docs/causal-ontological-theory.md](docs/causal-ontological-theory.md);
the endpoint reference is [docs/causal-design.md](docs/causal-design.md).

- **Three kinds of change.** An observation update changes evidence, a model
  revision changes the ontology or a mechanism, and an intervention changes only
  exogenous inputs or designated physical states. Choosing a community (a sample
  or site visit) selects evidence; it conditions the twin and is not an intervention.
- **Two zones.** The ontological zone holds the OWL classes, evidence, reasoner
  entailments and constitutive definitions (for example `theta = W/(1000 L)`). The
  causal zone holds the mechanisms for water, salt, activation and uptake. An
  intervention replaces causal-zone assignments only.
- **Admissible targets.** Forcing inputs, prescribed soil parameters
  (`porosity`, `psi_entry_mpa`, `retention_b`) and the states `water_mm` and
  `nacl_mol_m2`. `theta` is translated to `water_mm`; `psi_mpa` needs a named
  version (`matric` or `osmotic`). Ontology, evidence, entailments, activation,
  rate coefficients and uptake cannot be set, and infeasible regimes (for example
  stored water above pore capacity) are rejected with a zone-specific error.
- **Community coupling.** `reference` (default) leaves rate coefficients unchanged;
  `gate` sets a gas's coefficient to zero when the selected community has no
  reasoner-entailed carrier (`H2CarrierMAG`, `COCarrierMAG`) and no marker reads, and to
  the interval [0, 1] when reads detect the marker; `proportional` scales
  it by the carrier's read-weighted share relative to the median sample. The
  proportional scaling is an assumption, not a validated law.
- **Version relevance.** Whether a constituted target such as `psi` has a
  version-dependent effect on an outcome is decided from the graph: it does if some
  physical handle reaches the outcome by a path that avoids the target.
- **Deductive null effects.** A gate closes only when no carrier is entailed and the
  read-level marker is zero; then uptake of that gas is zero in every admissible regime,
  reported as `zero_by_deduction` with its derivation. Absent entailment with marker
  reads is reported as unresolved capacity, an interval from zero.

Worked examples (inputs in [docs/examples](docs/examples)):

```bash
# stratified graph: nodes with zone, manipulability and equation; edges with kind
uv run eq-biodt graph | head
curl -s http://127.0.0.1:8000/v3/graph | head -c 400

# reasoner-entailed carrier shares and coupling factors for one sample
uv run eq-biodt community --sample 51PRr3
curl -s http://127.0.0.1:8000/v3/community/51PRr3

# is the effect of do(psi) on H2 uptake version-dependent?
curl -s -X POST http://127.0.0.1:8000/v3/version-relevance \
  -H 'content-type: application/json' -d @docs/examples/version_relevance.json

# paired intervention on a selected community with gate coupling
uv run eq-biodt intervene --input docs/examples/intervention_community_gate.json
curl -s -X POST http://127.0.0.1:8000/v3/intervene \
  -H 'content-type: application/json' -d @docs/examples/intervention_community_gate.json
```

State interventions and a ψ target use the same request, for example
`"state": {"0": {"psi_mpa": -2.0, "version": "matric"}}` (also `water_mm`, `theta`,
`nacl_mol_m2`). `POST /v3/compare` accepts `community`, `coupling` and reports the
treatment-version block.

For new observations, issue a forecast with a future target date:

```bash
uv run eq-biodt freeze --target-date YYYY-MM-DD --output forecast.json
uv run eq-biodt score --forecast forecast.json --observations new_observations.tsv
```

Replace `YYYY-MM-DD` with a date after issuance. A forecast cannot overwrite
an existing file. Validation observations require `site`, `compartment`,
`collection_date`, and `total_h2_marker_ge`; matching observations must occur
after issuance and within the forecast's target window. These predictions
concern marker genome equivalents, not gas flux. The nominal 90% intervals
are empirical training-residual intervals, with no guaranteed coverage under
campaign shift.

## Reproduce the paper

The analysis starts from the released genome annotations, mapping summaries,
marker counts and curated metadata. It does not rerun sequencing, assembly or
primary annotation. On Linux x86_64, with `uv`, `make`, `pdflatex` and `bibtex`:

```bash
make env       # locked Python environment and the checksum-pinned reasoner (Kobayashi-MaRust v1.5.3); under a minute with a warm cache
make numbers   # run inside a Slurm compute job; rebuild evidence, DNA inputs, summaries and exhibits
make verify    # number checker: every number printed in the manuscript and every input macro against its source; under a minute
make test      # test suite, one process; 2 to 4 minutes on a Shaheen III node, longer on a laptop
make paper     # paper/main.pdf and paper/supplementary.pdf; about a minute
```

`make all` runs `numbers`, `verify` and `paper`. Run analysis targets inside a compute allocation. `make paper` alone is suitable for a local LaTeX build. `make numbers` includes the biomass inputs, all specimen concentration states, thermal transfer, and density-to-energy comparisons. It reads immutable canonical sources and fails on stale source hashes or missing identifiers. The complete primary concentration extract, the fixed descriptor ledger snapshot and the canonical annotation comparison are bundled. The primary extract includes later campaigns absent from the descriptor package snapshot.

To retrain the proteome growth-temperature regression from the bundled embeddings and TEMPURA labels, run `uv run python reproducibility/v10/thermal/train.py --workers 18` in a compute job. It writes genus-held-out predictions, fitted weights and a comparison with the stored target predictions. Protein-sequence embedding inference is upstream of this rebuild.

`make numbers` rebuilds from **stored summaries**: the gathered results of the
uncertainty sweeps (`reviews/v09/uq/`), the outputs of the resampling analyses
(`reviews/v10/`) and the per-library tables of the replay mapping
(`reviews/revision-20261124/holdout_remap/`). It does not rerun the sweeps.
Three steps need a cluster and are documented with their job scripts:

| Step | Where | Size |
|---|---|---|
| Uncertainty sweeps of the eight designs and their regeneration | `reproducibility/v09/slurm/shaheen_*.sbatch` (`make sweeps` prints the order) | about 330 core-hours |
| Resampling analyses of the biological state; retention-exponent boundary | `make analyses` (`reproducibility/v10/state/run.sbatch`, `reproducibility/v10/boundary/run.sh`) | a few core-hours |
| Layered soil column against the one-layer bucket (32,768 paired runs, five variants); marker, optimum, direction, benchmark and gate analyses | `reproducibility/v10/layered/sweep.py` as a Slurm job, then `make extensions-run RAW_LAYERED=<folder>` | about 40 core-hours |
| Mapping of the first 10 million read pairs to the three campaign catalogues | `reproducibility/v10/state/README.md` (needs the reads; per-library tables archived separately) | 1,647 mapping tables |

The run record of the sweeps (cluster, job numbers, sample sizes, convergence
and raw-output hashes) is `reviews/v09/uq/run_record.json`.

For platforms other than Linux x86_64, build the same
[km release](https://github.com/bio-ontology-research-group/kobayashi-marust/releases/tag/v1.5.3)
and set `KM_BIN` to its executable.

For a separate output directory, `eq-biodt rebuild-evidence --output DIR`
recreates the evidence tables from bundled inputs without overwriting the
installed package. `eq-biodt reason --ofn FILE` regenerates and classifies the
ontology in a user-selected location. For alternative datasets,
`eq-biodt build-evidence --help` lists all explicit required inputs.

## Scientific scope

- Logical classification establishes consequences of supplied annotations
  and axioms. A separately implemented KEGG-expression parser gives identical
  pathway calls with the same information.
- Physical kinetics and retention parameters are supplied assumptions until
  locally measured. The software is a digital-twin prototype without an
  automated field-state assimilation loop.
- Hydrogen uptake is integrated within each day. Wetting rankings can reverse
  across the parameter grid; there is no universally preferred schedule.
- A published bottle dataset tests a moisture envelope, with its threshold
  informed by that same study. It does not validate the complete soil simulator.
- High-salinity gas outputs and unsupported genomic resource ceilings return
  unavailable. Water and salt ledgers remain explicit.
- Net carbon removal requires independently measured stocks, sources,
  counterfactual change and lifecycle emissions.

See [the scientific audit](reviews/v03/report.md),
[changes in v0.6](CHANGELOG.md) and [the manuscript](paper/main.tex).
The earlier v0.2 exploratory model is retained for provenance under
[legacy/](legacy/README.md). It is neither packaged nor tested, and its heuristic
intervention endpoints return HTTP 410 from the current server.

Code is [MIT licensed](LICENSE). External data and standards retain their
original terms; source attribution is in the snapshot README. Cite this release
using [CITATION.cff](CITATION.cff).

## Source and run audit

The complete original-extraction concentration extract is `data/sources/specimen_dna_complete.tsv`; its provenance identifies the three source workbooks by SHA256 and each retained record by sheet and row. It records 437 positive, 33 zero, one negative and 80 absent concentrations among the 551 libraries. The negative reading is retained as invalid; 436 positive records have a mapped genome length and enter the density calculation. Raw laboratory workbooks are outside the package; the small specimen-only extract is the immutable reproduction input.

The full rerun comprises 8,864,256 Saltelli design rows in 9,007 tasks and 2,131,968 weather draws in 2,208 tasks. Before gathering raw outputs, run `reproducibility/v10/audit_sweeps.py --tasks TASKS --raw RAW --weather-tasks WEATHER_TASKS --raw-weather WEATHER_RAW` in a compute job. It fails on missing or extra files, changed metadata or input hashes, and truncated outputs. The bundled per-file manifests identify all raw outputs. Five independent sign replicates add 983,040 draws. Historical run records remain separately identified in the audit directory.

The manuscript rebuild uses the bundled summaries. Rebuilding the full raw arrays and retraining the growth-temperature network are separate, documented compute jobs. The manuscript's public-archive todo covers depositing raw arrays and replay mapping tables; this local revision has no new public release.
