# Reverse outline for Results and Discussion, v0.9 application framing

Date: 2026-11-11. Author-facing planning document; nothing here is manuscript text.
Line references are to `paper/main.tex` on branch `v0.9-application` as of this date
(Results start at line 39, Discussion at line 143). Numbers named below exist in the
current text or in the companion readings (`reviews/review-2026-11-10/companions/*.md`);
v0.9 numbers (a0 floor, site-measured scenarios, three-valued gates, 1h/1l/2a subclasses)
are left as placeholders for the engineer's generated macros.

Central claim of the paper under the new framing: applying the observations of the three
companion studies to an explicit causal model of soil water, salt, temperature and gas
transport gives the direction of the response of microbial H2 uptake to management
interventions in Rub' al-Khali soils, names the soil measurements that decide the
directions it cannot give, and bounds two quantities (hydrogen-supported carbon fixation
and dry-state supply) from the observations alone.

One claim per paragraph. "Exhibit" lists what the paragraph points to; "new" marks an
exhibit that does not exist yet.

## Results

### (a) The state the model takes from the observations

a1. The model's biological state is the companion cohort and catalogue: 551 metagenomes,
217 site-campaign visits, three compartments (surface, shallow subsurface, root-adjacent
soil), 5,438 species-representative MAGs, mapped against the catalogue in 550 samples
(cite data descriptor; state the 550 versus 546 cohort difference from the ecology study).
Exhibit: Fig. 1a,b (map, campaign by compartment); Suppl. Table S(campaigns).

a2. Each companion supplies a different part of the state: the data descriptor supplies the
cohort, catalogue, read mapping and the site measurements used for scenarios; the ecology
study supplies the hydrogenase group (1h, 1l, 2a) and form-I CoxL calls, the read-level
genome equivalents and the compartment and environment associations of group 1l; the
proteome study supplies the occurrence of the subsurface Thermoplasmatota and their near
absence from the trace-gas guild (17 of 237 carry group 1l), which marks a heterotrophic
population outside the model. Exhibit: new Table 1 "What the model takes from each
companion" (rows: quantity, source paper, how it enters the model, fixed or sampled).

a3. Capacity enters the model through a gate with three values, set from two disjoint
evidence endpoints: closed when the genome-level carrier class is empty and the read-level
marker is zero, open when the class is non-empty, and "detected in reads, carrier genome
unresolved" otherwise. State how many samples fall in each value for H2 (per subclass) and
CO [v0.9 macros]. The eight former CO "exact zeros" fall in the third value, because every
sample has read-level form-I CoxL. Exhibit: new Fig. 2a (samples by gate value and gas, by
compartment); Methods equation for gamma updated by the engineer.

a4. The candidate classes are defined by ontology axioms and filtered by declared quality
gates: CBB support by the full KEGG M00165 definition (232; Rubisco alone admits 1,078),
hydrogenase-plus-CBB (136, with the split by group 1h, 1l, 2a [v0.9]), and the CO
conjunction (34); the quality gate is completeness at least 90% and contamination below 5%
(100 of 136), with GUNC status and RuBisCO form as further gates if the engineer adds them.
Genome linkage fixes the share carrying both pathways where marginal shares leave an
interval of median width 6.13 points. Exhibit: Fig. 2b (overlap interval versus genome
resolved value, current Fig. 2a); new Suppl. Table (candidate counts by gate, taxonomy at
order level).

### (b) The mechanisms and the site-measured scenario

b1. The mechanisms are assumed relations with parameters (retention, osmotic potential,
activation with dry-state floor a0, Millington-Quirk diffusivity, first-order uptake), and
the definitions (water content, pore capacity, total potential, shares) hold in every
regime; an intervention replaces a mechanism or an input and leaves definitions and
deduced capacity fixed. Keep only the admissible-target count and one sentence on
ambiguous targets (do(psi) has matric and osmotic versions). Exhibit: Fig. 3 (stratified
graph, redrawn with retention, diffusivity and power as mechanisms).

b2. Each intervention is evaluated in a scenario drawn from the site measurements and
reanalysis (air temperature, humidity, pressure, rainfall events and evaporative demand)
of the sampled sites, so a question has a distribution of answers over sites and seasons
rather than one baseline. Report the scenario strata (for example hot and dry antecedent
conditions versus cool or recently wetted) [v0.9 macros]. Exhibit: new Fig. 4a (scenario
distributions per stratum against the former fixed baseline); Suppl. Table of scenario
ranges from `data/external/scenario_ranges.json`.

b3. A water addition names several interventions until its schedule is given; across the
parameter grid a single pulse exceeds four pulses in some members and not in others, so
every question fixes its schedule. Shorten the current paragraph to two sentences.
Exhibit: Suppl. Fig. S(scenarios)A.

### (c) The external test

c1. Independent hydration experiments in the Namib and Sonoran deserts reproduce the
direction of the moisture response (wetting dry soil increases uptake), with the
exceptions that define its limits: direction reverses near saturation at high bulk
density, and the Sonoran incubation shape is wrong between 0.10 and 0.20 g/g. With the a0
floor, report whether the Namib dry rates are now matched in order of magnitude [v0.9].
Exhibit: Fig. 5a,b (current Fig. 3a,b).

c2. Quantitatively, the calibrated model predicts Sonoran field uptake at the level of the
training mean (RMSE 0.69 against 0.79, difference not distinguishable from zero, R2 below
zero for both, effective sample of four campaigns), and grid-edge selection makes the
calibrated values unstable. State this as the result. Exhibit: Table 2 (current Table 1)
extended with out-of-fold R2 and the paired bootstrap interval of the model-minus-mean
difference (new columns, engineer).

c3. The model is therefore used for the direction of a response and for naming the
measurements that decide it, and its absolute uptake values are reported only as
conditional scale. Temperate soils in one sentence (fit on two, predict the third; worse
for meadow). Exhibit: Fig. 5c,d.

### (d) Consequences for interventions, by scenario stratum

d1. Absolute 14-day uptake spans an order of magnitude and is dominated by the assumed rate
constant, which cancels in paired percentage changes; the questions are therefore answered
as directions of paired change. Exhibit: Table 3 (answers), now with one column per
scenario stratum.

d2. Interventions whose direction is determined in every scenario stratum (expected from
v0.8.3: rain splitting and drizzle reduce uptake; mulch and evaporation-reducing covers
increase it; confirm per stratum [v0.9]). Exhibit: new Fig. 6a (share of draws decreasing,
per intervention by stratum, small multiples).

d3. Interventions whose direction is conditional on the scenario (the review found rain
splitting and mulch reverse in cool or recently wetted conditions; climate warming,
biochar, compaction and irrigation interval depend on parameters). Name for each the
stratum and the parameter that decides it. Exhibit: Fig. 6a; Fig. 6b (Sobol indices,
current Fig. 4c).

d4. Answers that follow from the functional form or from a prior are listed as model
properties, outside the determined set: warming at fixed moisture (Q10 sampled on [1,2]),
doubling atmospheric H2 (first order), cloud seeding with an assumed +10%, shade that only
cools. Exhibit: a footnote column in Table 3.

d5. The decisive measurements are the retention curve (b, psi_e) for water-timing
questions and the temperature response (Q10) for warming, and modeller-assumed inputs
carry at least 0.85 of the variance in 13 of 14 headline outputs (current macro). Merge of
current R6.1 and R6.2. Exhibit: Fig. 6b.

### (e) Bounds that follow from the observations

e1. Hydrogen-supported carbon fixation is bounded by uptake times the knallgas
stoichiometry: in the sample with the highest autotroph share the bound is about 0.05 g C
m-2 yr-1, about 0.5% of a biocrust reference flux; the bound applies to the group-specific
candidate classes [v0.9: report by hydrogenase subclass]. Exhibit: new Fig. 7a (bound per
sample, by compartment, against the biocrust reference).

e2. The dry-state floor a0 bounds the supply of hydrogen to dry soil, so the model now
gives a non-zero dry-state uptake whose magnitude is constrained by the Namib dry-to-wet
ratios and by diffusion through dry pores [v0.9]. Exhibit: new Fig. 7b (dry-state uptake
versus a0 with the Namib constraint band).

e3. Inoculation and the gate: introducing a catalogued carrier into a closed-gate community
opens it, and under proportional coupling a 1% inoculum changes CO uptake by the current
macro; one short paragraph. The compartment uptake contrast under proportionality is the
ecology study's group-1l contrast carried through an assumed coupling; keep one sentence
with the ecology citation and move the numbers to the supplement. Exhibit: Suppl. Fig.
S(scenarios)B,C.

### (f) Composition with external models (shortened)

f1. Typed ports with ontology terms, units, validity intervals and provenance tags let the
model be chained to agronomic, stoichiometric and microclimate models, with refusals
outside declared domains; state the constant audit (23 verified, 10 assumed, 9 unchecked)
and the plan to resolve the 9. Exhibit: Fig. 8a (current composition panel a).

f2. One worked chain: the Hada Al-Sham alfalfa trial, where one parameter (the leaching
factor) was fitted to one observed yield ratio, so the inoculated-yield prediction returns
the trial's own result and the agreement with measured soil conductivity is a single
point. The site lies outside the Rub' al-Khali and the chain uses no metagenome evidence.
Exhibit: Suppl. Fig. (current Fig. 6b,c moved to the supplement).

## Discussion

D1. What was applied from each companion: from the data descriptor, the cohort, catalogue
and the site measurements that now define the scenarios; from the ecology study, the
group-resolved hydrogenase and CoxL calls and read-level capacity that set the gates; from
the proteome study, the evidence that the dominant subsurface archaeal lineage lies outside
the trace-gas guild. The model adds the consequences under intervention that none of the
three can state.

D2. The model holds community composition fixed under intervention. The ecology study
associates group 1l with drier and less green sites (lower group 1l with higher NDVI and
with higher mean annual precipitation, and lower within site after wetter 90-day periods),
with lineage replacement as the mechanism. For long-horizon irrigation and cropping this
gives a sign expectation: carrier share of group 1l falls, so the model's irrigation
answers are upper estimates of uptake over horizons long enough for replacement; the 14-day
answers are unaffected to first order. State as a prediction to test.

D3. Limits: no Rub' al-Khali process measurement constrains any parameter; the external
test supports direction only; uncertainty intervals are a sensitivity analysis over
assumed ranges at fixed structure; one well-mixed 10 cm layer for two sampled depths; NaCl
only, with eastern evaporite soils outside the dilute domain; digital twin in the sense of
de Koning et al. requires data assimilation, which the model lacks (state this once).

D4. Experiments: controlled wetting of archived Rub' al-Khali soils with measured retention
curves, Q10 and simultaneous H2 uptake (decides the conditional answers); dry-state uptake
assays to fix a0; uptake resolved by carrier share and by hydrogenase group to test the
coupling; field manipulations of rain timing and cover; forecasts frozen before the next
campaign.

## Mapping of existing paragraphs (main.tex as of 2026-11-11)

| Existing paragraph | Line | Destination |
|---|---|---|
| Cohort: 551 metagenomes, visits, compartments, mapping | 41 | a1 (shorten; cohort detail to data descriptor) |
| OWL classification, M00165, Rubisco-alone count, overlap interval | 43 | a4 |
| Resource ceiling, 7.42-fold ablation, flat implementation, CBB compartment contrast | 45 | Cut from Results. Ablation and flat implementation to Supplement S1; CBB compartment contrast to Supplement S2 (or hand to the ecology study) |
| Stratified graph, admissible targets, rejected clamps | 60 | b1 (shorten) |
| Ambiguous do(psi) versions and water schedules | 62 | b1 (one sentence) and b3 |
| Deduced invariance, CO zero, Rule 3 derivation, back-door set | 64 | Cut from Results. CO gate replaced by a3; Rule 3 and back-door to Supplement S3 |
| Namib hydration | 73 | c1 |
| Sonoran incubation, field RMSE, temperate | 75 | c2 and c3 |
| "transfers in direction ... unmeasured" conclusion | 77 | c3 |
| Composition ports and constant audit | 97 | f1 |
| Hada Al-Sham trial and leaching fit | 99 | f2 (main text one paragraph; numbers to Supplement S4) |
| Fitted chain, SA187 inoculated yield | 101 | f2 (one sentence) and Supplement S4 |
| 14 questions, design, baseline | 110 | d1 (baseline replaced by site scenario, b2) |
| Absolute uptake poorly constrained | 112 | d1 |
| Seven determined interventions | 114 | d2 and d4 (split built-in answers out) |
| Parameter-dependent interventions | 116 | d3 |
| Variance decomposition | 132 | d5 |
| Assumptions dominate | 134 | d5 |
| CO question, closed and open gates | 137 | a3 (gate states) and Supplement S5 (open-gate CO numbers) |
| Inoculation, proportional compartment contrast | 139 | e3 |
| Carbon bound and H2 doubling | 141 | e1 (carbon); H2 doubling to d4 |
| Discussion: three classes of answers | 144 | Rewrite as opening of D1 with the new claim |
| Discussion: method connects models, Hada | 146 | Shorten into D1 (one sentence on typed composition); Hada to f2 |
| Discussion: ontology contributes definitions, localizes failures | 148 | D1 (one sentence) and Methods |
| Discussion: management readings | 150 | Cut "water should arrive in large events"; keep carbon reading in D1; management readings only for stratum-robust directions |
| Discussion: limits | 152 | D3 |
| Discussion: experiments | 154 | D4 |

## Exhibits per slot

| Slot | Exhibit | Status |
|---|---|---|
| a1 | Fig. 1a,b map and campaign by compartment | exists (v06_primary_twin.pdf; relabel "Subsurface" as "Shallow subsurface") |
| a2 | Table 1 companion inputs | new |
| a3 | Fig. 2a gate values by gas and compartment | new |
| a4 | Fig. 2b overlap interval versus genome-resolved value | exists (v05_deduction.pdf panel a); panel b moves to Supplement |
| a4 | Suppl. table of candidate counts by quality gate and order | new |
| b1 | Fig. 3 stratified graph | exists (v06_graph.pdf), must be redrawn: retention, diffusivity and power as mechanisms; a0 in activation |
| b2 | Fig. 4 scenario distributions by stratum | new |
| b3 | Suppl. Fig. S(scenarios)A | exists |
| c1-c3 | Fig. 5 external tests | exists (v05_external_transfer.pdf) |
| c2 | Table 2 transfer with R2 and paired interval | exists, needs two new columns |
| d1-d4 | Table 3 answers by stratum | exists (v08_answers.tex), needs stratum columns and a model-property flag |
| d2-d3 | Fig. 6a direction share by intervention and stratum | new (replaces v08_answers.pdf panels a,b) |
| d5 | Fig. 6b Sobol indices | exists (v08_answers.pdf panel c) |
| e1 | Fig. 7a carbon bound by sample and compartment | new |
| e2 | Fig. 7b dry-state uptake versus a0 with Namib band | new |
| e3 | Suppl. Fig. S(scenarios)B,C | exists |
| f1 | Fig. 8 composition schematic | exists (v08_composition_main.pdf panel a) |
| f2 | Suppl. figure of Hada Al-Sham comparison | move panels b,c of v08_composition_main.pdf |
