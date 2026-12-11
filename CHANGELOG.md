# v0.11.0 — 59-site measured soil EC_1:5 salinity integration and runtime initialization — 11 December 2026

- Staged 59 of 60 core Rub' al-Khali sites (118 confirmed 0–5 cm surface and 5–10 cm subsurface site-layers; core site 17
  unmeasured) from `soil_ec_marwa_20261210_1413.xlsx` (Oakton PC 700, 1:5 w/v extracts at 25 °C; meter ranges 0.2–60 mS/cm
  independently verified) via `reproducibility/v11/build_ec_tables.py` with SHA-256 provenance under `data/external/salinity/`.
- Primary dataset (`ec_by_site_primary.tsv`, routine `r1` as-is readings plus 40 °C dried `48D` as its sole reading):
  95 non-saline layers across 49 sites (<500 µS/cm, median 54 µS/cm; 100% dilute at saturation, 98% dilute on day 0 after
  a 12 mm pulse, median day-0 H₂ uptake 97% of zero-salt), 12 moderately saline layers (500–5,000 µS/cm), and 11 hypersaline
  layers (≥5,000 µS/cm, 3 exceeding 6.15 M halite solubility at sites 52, 55, and 59). Shows that landform labels alone do
  not predict dilute admissibility (9/18 mapped saline-pan layers in the western/central transect are non-saline, while 6/86
  sand-dune layers including deep seif dune 45D and eastern megabarchans 57–58 exceed 0.1 M and trigger abstention).
- Updated Supplement Table S7 with six QA sensitivities (primary `r1` as-is, all rows incl. Batch B11 40 °C drying,
  prefer dried homogenized `r2`, excl. post-CCV rows [56/109], strict QC [49/92], and +15% low-range `r2` bias stress) and
  grouped `aeolian lake` (site 54) with pans and oases (`pan_oasis_lake`).
- Added pure-stdlib runtime module `src/eq_biodt/v03/salinity.py` (bundled in the wheel and copied verbatim into the Pyodide
  web runtime), FastAPI endpoints `GET /v3/salinity` and `GET /v3/salinity/{site}`, optional `use_site_salinity` flag on
  `POST /v3/intervene`, `site_salinity` export in `bundle.json`, and `site_ec_uS_cm` initialization in `live_scenario.py`.

# v0.10.1 — layered soil column, external direction and optimum tests, benchmark of the formal layer, gate stability — 3 December 2026

- Layered soil column (`src/eq_biodt/v03/layered.py`, `tests/test_layered.py`): a stack of layers with the mechanisms and
  parameters of the one-layer bucket (saturation cascade, drainage above field capacity with the bucket's flux law,
  drying front, per-layer diffusivity and activation, admittance recursion for the gas flux). One layer reproduces
  `process.simulate`. Paired sweep bucket against column over 32,768 runs of the site-weather design and five column
  variants (`reproducibility/v10/layered/`); summary in `reviews/v10/layered/layered.json`. The paper's energy budget
  and supportable population stay on the bucket.
- Carbon fixation under the marker definition of the ecology study, rbcL and prk (`reproducibility/v10/markers/`).
- Moisture optimum against the 11 optima printed by Drewer et al. 2026 (`data/external/drewer2026/`,
  `reproducibility/v10/moisture_optimum/`).
- Direction of the moisture response in published soils against three baselines (`reproducibility/v10/regime_test/`).
- Benchmark of the formal layer against a flat implementation with 26 erroneous requests
  (`reproducibility/v10/flat_benchmark/`).
- Stability of the capacity gates across mapping depth and catalogue, with a leave-one-site-out logistic score
  (`reproducibility/v10/gate_stability/`).
- Macros and tables of these analyses: `reproducibility/v10/extensions/numbers.py` (`make extensions`), registered in
  the number checker; the analyses run with `make extensions-run` and the layered sweep as a Slurm job.
- Model contract clause C5 and two figure labels reworded without version labels.

# v0.10.0 — layer depth and evaporation demand sampled; baseline porosity of relative treatments; conditional Sobol indices; sign stability — 2 December 2026

- Layer depth (`depth_m`) is a sampled input of every design (real-weather `weather`, `weather_daily`, `weather_dry`,
  `annual`; Saltelli `process`, `joint12`, `joint`, `joint_nasa`): log-uniform 0.02-0.20 m around the 0.10 m layer of
  v0.8/v0.9, status modeller assumption. A 3 mm shower wets one to two centimetres of sand; the fixed 10 cm layer decided
  the sign of the rain-splitting answer. Water above the pore capacity of a thin layer leaves it on arrival (outflow, as
  drainage); new outputs `baseline_overflow_mm` and `overflow_mm` give it per arm, so the share of runs in which rain
  exceeded the capacity is reported. The initial water of the reference scenario is held as volumetric content
  (1.8 mm in 10 cm). The library of real rain-event windows is unchanged (its event threshold is defined with the 10 cm
  reference layer).
- Evaporation demand factor (`evaporation_demand_factor`): triangular 0.6 / 1.0 / 1.3 on the evaporative demand of every
  day (ET0 of the reanalysis in the real-weather designs and their spin-up, the scenario value otherwise), applied to the
  baseline forcing before any intervention, so both arms of a paired comparison carry it (FAO-56 chapter 7 ceiling of
  wet bare-soil evaporation; reanalysis ET0 error, Pelosi et al. 2020). Not a process parameter (registry field
  `applies_to: forcing`).
- Baseline porosity of the relative treatments: vehicle passes (`offroad_compaction`) and biochar (`biochar_porosity`)
  compute the treated porosity from the baseline porosity, which v0.8/v0.9 held at 0.40 (the sampled value was
  discarded). The sampled baseline now flows through both arms (`LevelSpec.relative_params`); the absolute clamp to
  porosity 0.30 stays an absolute clamp. At reference parameters 50 passes change 14-day uptake by -12.3 %, -1.5 % and
  +10.6 % at baseline porosity 0.35, 0.40 and 0.50 (reviewer check confirmed; regression test).
- Saltelli analysis records per output the share of dropped columns (`dropped_column_fraction`) and the flag
  `conditional_on_valid_runs`; `reproducibility/v09/refusal_sobol.py` lists the affected outputs (JSON and supplement table).
- Sign stability: answers of the primary real-weather design whose majority-sign share lies in [90 %, 99 %) are rerun in
  five further independent replicates (`rep` in `uq_weather`, `reproducibility/v09/sign_stability.py`).
- Backward compatibility: `release="0.8"` and `release="0.9"` rebuild the earlier input spaces and the earlier treatment
  of relative interventions; depth 0.10 m and factor 1 reproduce the v0.9 values exactly (tests/test_v010_inputs.py).
- Shaheen III job scripts without private paths (`reproducibility/v09/slurm/shaheen_*.sbatch`, node pool
  `reproducibility/v09/run_tasks.py`); hard-coded home paths removed from the earlier job scripts.

# v0.9.0 — scenario settings as sampled inputs; read-licensed capacity gates; dry-soil activity — 11 November 2026

- Scenario layer. The 14-day question baseline takes its settings from site measurements and reanalysis at the sampled
  sites (`data/external/scenario_ranges.json` -> `data/external/twin_scenario_ranges.json`, built by
  `reproducibility/v09/scenario_registry.py`; statuses `measured_at_site_visits`, `reanalysis_at_sites`,
  `derived_from_measurement`): soil temperature (reanalysis 0-7 cm), evaporative demand (FAO-56 reference
  evapotranspiration, removed only while water is available), initial water in vapour equilibrium with air of the
  measured humidity (Kelvin potential through the run's own retention curve), H2 and CO concentrations scaled by measured
  pressure and temperature, and the event depth from observed wet days (second rain product as a sensitivity). Ranges are
  p05-p95. `src/eq_biodt/v03/scenario.py`; omitting a setting gives the v0.8 value.
- Uncertainty designs `process` (v0.8 reference scenario), `joint12` (scenario sampled, 12 mm event), `joint` (event depth
  sampled) and `joint_nasa`; Sobol indices include the scenario inputs (group `scenario`); answers are reported jointly and
  per scenario stratum (hot and fast-drying / mild and slow-drying, dry / wetter start, small / large event). Direction
  shares are shares of model runs under the sampled assumptions; "determined" means at least 95 % of runs share a sign.
- Dry-soil activity floor: activation `A = a0 + (1 - a0) ramp(psi)` (`dry_activity_floor`, log-uniform 1/1031 to 1/19.4,
  from dry-to-wet H2 oxidation ratios of Jordaan et al. 2020 and two Namib sites of Tribbia et al. 2026; `a0 = 0` gives
  the earlier activation). Dry soil is reaction-limited, with deposition velocity `k a0 L`.
- Capacity gates are three-valued. A gate is closed (community factor exactly zero) only when no carrier MAG is entailed
  and the read-level marker was measured as zero; without a mapped carrier but with marker reads the state is "capacity
  detected in reads, carrier genome unresolved" and the community factor is the interval `[0, GE x Q95(q/GE)]`
  (cohort ratio through the origin). The twin evaluates both ends (`capacity` block of `intervene`). The ontology
  declares the community states, with the closure premise `ReadMarkerAbsentCommunity`. `closure="mag_only"` gives the
  earlier closed-world rule.
- Hydrogenase groups 1l, 1h and 2a are carrier subclasses (`H2Group1l/1h/2aCarrierMAG`); one uptake pathway is kept;
  `reproducibility/v09/hydrogenase_groups.py` decomposes the community factor and the compartment contrasts by group.
- Optional quality gates (GUNC, bona fide form I/II RuBisCO with PRK) on the carbon-fixation candidate classes, with a
  sensitivity table (`data/sources/cbb_candidates`, `reproducibility/v09/candidate_gates.py`); the KEGG module classes
  remain the default.
- External Sonoran test: out-of-fold R2, paired and campaign-clustered intervals, sign-flip test and leave-plot-out
  comparison (`reproducibility/v09/sonoran_stats.py`, `paper/tables/v09_sonoran_numbers.tex`).
- Assumed closures (Campbell retention, osmotic potential, Millington-Quirk diffusivity, energy yields) are mechanisms of
  the causal zone; definitions are water content, pore capacity, total potential and shares.
- Names follow the companion papers: shallow subsurface soil (data code `Deep`), root-adjacent soil (`PlantRoot`), soil
  rather than sand; the >=90 %/<5 % screen is stated by its thresholds. The Darwin Core XRF records no longer assert a unit.
- Reasoner justifications are cached by content (`EQ_BIODT_KM_CACHE`), retried, and run on relocatable scratch
  (`EQ_BIODT_REASONER_WORKDIR`, `EQ_BIODT_KM_WORKERS`); `reproducibility/v09/reason.py` runs the stage alone.
- Reproduction: `reproducibility/v09/reproduce.py`, sweep `reproducibility/v09/uq.py` with
  `reproducibility/v09/slurm/uq_array.sbatch`; outputs in `reviews/v09/`, `paper/tables/v09_*`, `paper/figures/v09_*`.
  The v0.8 settings (`release="0.8"` inputs, no scenario, `closure="mag_only"`) reproduce every v0.8.3 central value.

# v0.8.3 — direction probabilities; universality claims corrected — 1 November 2026

- Add direction probabilities (`frac_neg`, `frac_zero`, `frac_pos`) to every UQ output summary and question outcome;
  correct universality claims in plain and scientific texts where direction fraction < 1; fix compaction porosity
  series label; add `reproducibility/v08/paper_numbers.py` and `paper/tables/v08_numbers.tex`.

# v0.8.2 — Median core numbers on question pages — 1 November 2026

- Core numbers on question pages are the median across parameter draws.

# v0.8.1 — Science-page prose and zero-variance UQ reporting — 1 November 2026

- Science-page texts rewritten as scientific prose; zero-variance outputs reported without sensitivity indices.

# v0.8.0 — Full uncertainty analysis and question catalogue — 1 November 2026

- Add the twin process-parameter uncertainty registry `data/external/twin_parameter_ranges.json` (13 parameters,
  all `modeller_assumption`) and `src/eq_biodt/v03/uq_inputs.py` to merge external constants (`triangular` over
  `[low, value, high]`) and non-clamped twin parameters into a deterministic input vector per scenario level.
- Add the unified 14-question catalogue `src/eq_biodt/v03/questions.py` (111 scenario levels across 12 composed
  what-if chains plus rainfall splitting and the deductive CO gate).
- Add Saltelli (2010) / Jansen (1999) quasi-Monte Carlo uncertainty and global sensitivity analysis in
  `src/eq_biodt/v03/uq.py`: scrambled Sobol' design with individual and verification-status group re-sampling
  blocks (`verified_in_source`, `modeller_assumption`, `source_not_checked`), 500-draw bootstrap CIs, paired
  per-row contrasts and percentage changes, refusal indicator sensitivity when refusals reach 5 %, exact
  deductive zeros (`[0, 0]`) for closed ontological gates, and $N/2$ vs $N$ quantile convergence checks.
- Add cluster array task runner and deterministic 6-significant-digit gatherer (`reproducibility/v08/{tasks,uq_task,gather}.py`)
  with full $N=1,024$ and $N=2,048$ rerun summaries in `reviews/v08/uq/` and cluster execution metadata in
  `reviews/v08/uq/run_record.json` (2,285,568 base evaluations + 171 rerun tasks).
- Add paired plain-language and scientific question builders (`reproducibility/v08/{texts,questions}.py`,
  `reviews/v08/questions/*.json`), paper sensitivity figure and tables (`reproducibility/v08/figures.py`,
  `paper/figures/v08_sensitivity.pdf`, `paper/tables/v08_{parameters,uq}.tex`), and `reproducibility/v08/reproduce.py`
  (`reviews/v08/reproducibility.json`).
- Update `scripts/web/export_web_bundle.py` to copy `reviews/v08/questions/*.json` into `data/questions/` of the
  web bundle, and extend `reproducibility/v06/verify_manuscript.py` to verify all v0.8 manuscript numbers and tables.

# v0.7.0 — Chained what-ifs: composition with external models — 31 October 2026

- Add `composition.py` and `external_models.py`: chained what-ifs `action -> upstream -> twin -> downstream`
  with typed ports, validity domains as refusals, deductive gates carried through, acyclicity check and
  one-at-a-time low/high envelopes. Values carry provenance (`twin`, `external:<id>`, `deduced`).
- Add the registry of literature constants `data/external/composition_constants.json`; each entry was checked
  independently and carries a status (23 verified in source, 10 modeller assumptions, 9 source not checked).
  Corrections: H2 background DOI, tomato slope (9.5, range 9.0–9.9), alfalfa slope cited to FAO-56, FAO-29
  leaching range 1.0–2.1, evaporation scaling bound.
- Add twelve experiments (`reproducibility/v07/composition.py`, `reviews/v07/composition/`), figure, table and
  `reproducibility/v07/reproduce.py` with input/output digests; two runs are byte-identical.
- Add a reproducible digitisation of the SA187 alfalfa field trial (de Zélicourt et al. 2018, Fig 1), pinned by
  hash and checked against the printed percentages; fit of the root-zone/irrigation salinity factor.
- v0.6 scripts read a v0.6 view of the graph (`reproducibility/v06/v06_graph.py`) so v0.6 outputs are unchanged;
  the d-connecting witness path is now deterministic.
- Atmospheric H2 and CO concentrations (`h2_mol_m3`, `co_mol_m3`) are exogenous forcing targets, per day,
  defaulting to the Parameters value; new graph nodes `C_h2`, `C_co`. v0.6 results are unchanged when the keys
  are absent.
- Add `community.inoculate` and an `inoculation` intervention key: a constitutive intervention on the community
  (K and E unchanged, D_K recomputed for a counterfactual unit).
- Theory note section 7 "Composition with external models" (scope is now section 8).

# v0.6.0 — Stratified causal–ontological twin — 30 October 2026

- Add the stratified causal–ontological graph (`theory.py`, `GET /v3/graph`,
  `eq-biodt graph`): every node carries its zone, manipulability and equation.
  The theory is stated in `docs/causal-ontological-theory.md`.
- Couple rate coefficients to the selected community through reasoner-entailed
  carrier shares (`community.py`; `reference`, `gate`, `proportional`;
  `GET /v3/community/{sample}`, `eq-biodt community`).
- Check admissibility of interventions, with zone-specific errors for ontology,
  evidence, entailment, constituted and outcome targets and for infeasible regimes.
- Add state interventions (`water_mm`, `theta`, `psi_mpa` with a matric or osmotic
  version, `nacl_mol_m2`), version relevance (`POST /v3/version-relevance`) and a
  treatment-version block in `compare`.
- Replace hard-coded invariance flags by runtime checks of memberships, shares,
  constitutive identities and balances in both arms; report deductive null effects.
- `eq-biodt intervene` now accepts top-level `community`, `coupling` and `state`
  as the API does.
- Ontology: verified GO/ChEBI/ENVO/PATO/UO/SIO annotation mappings
  (`data/v03/ontology_mappings.tsv`), measurement endpoint classes and declared
  observation maps (`observation_maps.json`), runtime verification of ontology and
  reasoner digests, and justifications for all 136 candidates and 198 CO carriers.
- Add do-calculus identification with deductive value closure
  (`identification.py`, `POST /v3/identify`, `GET|POST /v3/closure`,
  `eq-biodt identify`). It derives the deductive CO null as Rule 3, the
  independence of hydrogen uptake from the CO pathway where no CO carrier is
  mapped, and back-door identification of the water effect under a latent season.
- Rebuild the local console around the pipeline. It adds paired regimes,
  treatment versions, a sampling map, reasoner justifications, a ψ-version
  example, an admissibility explorer, transfer tests and a glossary. New
  endpoints are `/v3/mags/{id}`, `/v3/transfer` and `/v3/admissibility`.
- Check every number in the manuscript against the outputs
  (`reproducibility/v06/verify_manuscript.py`, also run in CI).
- Export the public web page bundle (`scripts/web/export_web_bundle.py`). The
  page at https://rubalkhali.science/model has a plain-language "What if…?"
  view, a research view, and a guide with a glossary at `/model/guide`.
- Move the v0.2 exploratory model to `legacy/` and remove it from the package.
- Add `reproducibility/v06` analyses and figures; revise the manuscript.
- Model version reported by the API, contract and outputs now comes from package
  metadata. `/v3` paths, `eq_biodt.v03` and `data/v03` keep their names.

## v0.5.0 — Causal–ontological desert twin and external transfer

- Reframe the manuscript around ontological deduction, causal intervention
  mechanisms, primary Rub’ al-Khali data and independent environmental tests.
- Add verified Namib and Sonoran numerical datasets, campaign-held-out field
  prediction, held-soil temperate tests and descriptive cross-desert marker data.
- Preserve failures of the frozen parameterization and distinguish environmental
  calibration from transfer without calibration. Publish all held-out predictions.
- Trace primary sampling coverage, genome-linked overlap bounds and a worked
  deductive reaction-admission calculation, with a same-information flat control.
- Add three publication figures, expanded supplementary methods, a single offline
  reproduction command and an independent numerical audit.
- Confirm ENA PRJEB125153; raw-read public release is scheduled for late November
  2026. Derived inputs remain available for reproduction.
- Retain v03 Python and API paths. Process equations and default parameters are
  unchanged from v0.4; release metadata advances to v0.5.

# Changes

## v0.4.0 — 28 October 2026

- Implement the full KEGG M00165 alternative regeneration branch. Counts change
  from 83 to 232 CBB candidates, 23 to 136 hydrogenase-plus-CBB candidates, and
  20 to 100 in the declared quality subset. An independent expression parser
  verifies all 5,438 assignments against the pinned module definition.
- Replace unsupported biological false-positive and archaeal Rubisco-function
  claims with annotation-support comparisons. Two archaeal Rubisco-positive
  MAGs also have phosphoribulokinase annotations.
- Use verified exported OWL memberships for resource admission and independently
  gate CO oxidation. Reject stale or modified classification artifacts.
- Integrate gas uptake at subdaily midpoints. Short pulses have positive uptake;
  single-versus-four-pulse rankings reverse across parameter settings. Verify
  the reversal at four times the default temporal resolution.
- Add paired, version-specific intervention queries with immutable evidence and
  definitions, input validation, and same-input flat-calculation checks.
- Report empirical residual intervals without a distribution-free guarantee.
  Add paired site-bootstrap forecast comparisons, compartment coverage and
  matched site--campaign ecological contrasts.
- Bundle all current analysis inputs; pin the reasoner binary and Python lock;
  add CI, package release metadata, installation instructions and source attribution.
- Regenerate the manuscript, tables and figures and state the experimental
  validation and analysis-reproduction boundaries explicitly.

The earlier v0.2 implementations and their reproduction material are kept under `legacy/` (unpackaged, untested).
The local v0.3 manuscript and implementation are preserved in commit `06347de`.
