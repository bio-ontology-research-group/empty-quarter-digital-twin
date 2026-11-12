"""Write derived/external_test/external_test_results.md from the statistics and inputs TSVs (every number is looked up).

Usage: uv run python -I reproducibility/v09/external_test/memo.py   (after external_test.py)
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
OUT = ROOT / "data/external/trace_gas_external/derived/external_test"
S = pd.read_csv(OUT / "external_test_statistics.tsv", sep="\t", dtype={"temperature_c": str})
I = pd.read_csv(OUT / "external_test_inputs.tsv", sep="\t")


def row(**kw):
    d = S
    for k, v in kw.items():
        if k == "temp_prefix":
            d = d.loc[d.temperature_c.fillna("").str.startswith(v)]
        elif k == "pred":
            d = d.loc[d.predictor.fillna("").str.startswith(v)]
        elif k == "stat_prefix":
            d = d.loc[d.statistic.fillna("").str.startswith(v)]
        elif k == "subset_prefix":
            d = d.loc[d.subset.fillna("").str.startswith(v)]
        else:
            d = d.loc[d[k].astype(str) == str(v)]
    if len(d) != 1:
        raise KeyError(f"{kw}: {len(d)} rows")
    return d.iloc[0]


def f(x, nd=2):
    return f"{x:.{nd}f}"


def p(x):
    return f"{x:.2g}" if x >= .001 else f"{x:.1e}"


def rank_cell(**kw):
    r = row(section="rank", **kw)
    return f"{f(r.estimate)} ({p(r.p_two_sided)})"


def rank_table(gas):
    preds = [("(a)", "gamma"), ("(b)", "gamma x cells"), ("(c)", "16S")] + \
            ([("(d) group 1l", "1l GE"), ("(d) group 1h", "1h GE")] if gas == "h2" else [])
    sets = [("Hutchinson2026", "all 8 soils", "10", "Hutchinson, 10 °C"),
            ("Hutchinson2026", "excluding BH (5 soils)", "10", "Hutchinson, 10 °C, excl. BH"),
            ("Hutchinson2026", "all 8 soils", "region", "Hutchinson, region optimum"),
            ("Hutchinson2026", "excluding BH (5 soils)", "region", "Hutchinson, region optimum, excl. BH")]
    if gas == "h2":
        sets += [("Ortiz2021", "16 soils", "10", "Ortiz, 10 °C"), ("Ray2022", "6 site means", "10", "Ray, 10 °C, site means"),
                 ("Ray2022", "6 site means, Ridge/Svalbard rates swapped", "10", "Ray, Ridge/Svalbard swapped")]
    else:
        nd = S.loc[(S.section == "rank") & (S.study == "Ortiz2021") & (S.gas == "co")].subset.unique()
        sets += [("Ortiz2021", s, "10", "Ortiz, 10 °C, " + ("ND tied lowest" if "tied" in s else "ND excluded")) for s in nd]
    lines = ["| data | n | " + " | ".join(lab for _, lab in preds) + " |", "|---|---|" + "---|" * len(preds)]
    for study, sub, t, lab in sets:
        n = int(row(section="rank", gas=gas, study=study, subset=sub, temp_prefix=t, pred="(a)").n)
        cells = [rank_cell(gas=gas, study=study, subset=sub, temp_prefix=t, pred=pp) for pp, _ in preds]
        lines.append(f"| {lab} | {n} | " + " | ".join(cells) + " |")
    pooled = S.loc[(S.section == "pooled") & (S.gas == gas)]
    for sub in pooled.subset.unique():
        d = pooled.loc[pooled.subset == sub]
        n = int(d.n.iloc[0])
        cells = []
        for pp, _ in preds:
            r = d.loc[d.predictor.str.startswith(pp)].iloc[0]
            cells.append(f"{f(r.estimate)} ({p(r.p_two_sided)})")
        lines.append(f"| pooled within-study ranks, {sub} ({d.study.iloc[0].split('(')[-1].rstrip(')')}) | {n} | "
                     + " | ".join(cells) + " |")
    return "\n".join(lines)


def mag(study, gas, stat):
    return row(section="magnitude", study=study, gas=gas, stat_prefix=stat).estimate


def mag_table():
    lines = ["| study, gas | n | median pred/meas | range | median implied k_ref (s⁻¹) | soils with implied k in prior [1e-4, 1e-2] |",
             "|---|---|---|---|---|---|"]
    for study, gas in (("Hutchinson2026", "h2"), ("Ortiz2021", "h2"), ("Ray2022", "h2"), ("Hutchinson2026", "co"),
                       ("Ortiz2021", "co")):
        n = int(row(section="magnitude", study=study, gas=gas, stat_prefix="median ratio").n)
        lines.append(f"| {study} {gas.upper()} | {n} | {mag(study, gas, 'median ratio'):.3g} | "
                     f"{mag(study, gas, 'min ratio'):.3g} to {mag(study, gas, 'max ratio'):.3g} | "
                     f"{mag(study, gas, 'median implied'):.2g} | {int(mag(study, gas, 'soils with'))} of {n} |")
    return "\n".join(lines)


def temp_table():
    T = S.loc[(S.section == "temperature") & (S.study == "Hutchinson2026")]
    soils = [s for s in T.subset.unique() if not s.startswith("pooled")]
    lines = ["| soil | gas | Topt (°C, grid) | Q10, 0 °C to Topt [95% CI] (n) | Q10 incl. sub-zero [95% CI] (n) | "
             "rate at 42 °C / max | rate at 50 °C / max | first T > Topt below 10 % of max | rate(41.6)/rate(18.6) |",
             "|---|---|---|---|---|---|---|---|---|"]
    for gas in ("h2", "co"):
        for s in soils:
            g = T.loc[(T.subset == s) & (T.gas == gas)]
            val = dict(zip(g.statistic, g.estimate))

            def q(win):
                r = g.loc[g.statistic == f"Q10 fit below optimum ({win})"]
                if not len(r):
                    return "n/a (< 3 points)"
                r = r.iloc[0]
                return f"{f(r.estimate)} [{f(r.ci_low)}, {r.ci_high:.3g}] ({int(r.n)})"
            t10 = val["t_below_10pct"]
            lines.append(f"| {s} | {gas.upper()} | {val['topt']:g} | {q('0C_to_Topt')} | {q('all_sub_Topt')} | "
                         f"{f(val['frac42'])} | {f(val['frac50'])} | {'none' if np.isnan(t10) else f'{t10:g}'} | "
                         f"{val['ratio_rak']:.3g} |")
    return "\n".join(lines)


def main():
    gh = row(section="model", gas="h2").estimate
    gc = row(section="model", gas="co").estimate
    note_h, note_c = row(section="model", gas="h2").note, row(section="model", gas="co").note
    opt = {g: ", ".join(f"{r.subset} {float(r.estimate):g} °C" for _, r in
                        S.loc[(S.section == "data") & (S.gas == g) & S.statistic.str.startswith("region optimum")].iterrows())
           for g in ("h2", "co")}
    cells16 = row(section="data", study="Hutchinson2026", stat_prefix="authors' cells")
    odev = row(section="data", study="Ortiz2021", stat_prefix="max relative deviation")
    nray = row(section="data", study="Ray2022", stat_prefix="headspace").estimate
    nd_soils = I.loc[(I.study == "Ortiz2021") & (I.gas == "co") & (I.nd == True), "unit_id"].tolist()  # noqa: E712
    Tm = S.loc[(S.section == "temperature") & (S.study == "Hutchinson2026")]
    pq = {(g, w): row(section="temperature", gas=g, subset_prefix="pooled", stat_prefix=f"Q10 fit below optimum ({w}), common")
          for g in ("h2", "co") for w in ("0C_to_Topt", "all_sub_Topt")}
    model_factor = row(section="temperature", study="model").estimate
    rak = {g: Tm.loc[(Tm.gas == g) & (Tm.statistic == "ratio_rak")].estimate for g in ("h2", "co")}
    topt = {g: Tm.loc[(Tm.gas == g) & (Tm.statistic == "topt")].estimate for g in ("h2", "co")}
    f42 = {g: Tm.loc[(Tm.gas == g) & (Tm.statistic == "frac42")].estimate for g in ("h2", "co")}
    allopt = pd.concat([topt["h2"], topt["co"]])
    q = {p["id"]: p for p in json.loads((ROOT / "data/external/twin_scenario_ranges.json").read_text())["inputs"]}
    lo_t, hi_t = q["temp_c"]["quantiles"]["p05"], q["temp_c"]["quantiles"]["p95"]
    n_opt, n_in = len(allopt), int(((allopt >= lo_t) & (allopt <= hi_t)).sum())
    n_below, n_above = int((allopt < lo_t).sum()), int((allopt > hi_t).sum())

    def rr(**kw):
        r = row(section="rank", **kw)
        return f"ρ = {f(r.estimate)}, p = {p(r.p_two_sided)}, n = {int(r.n)}"

    def pl(gas, sub, pred):
        r = row(section="pooled", gas=gas, subset=sub, pred=pred)
        return f"r = {f(r.estimate)}, p = {p(r.p_two_sided)}, n = {int(r.n)}"

    H = dict(study="Hutchinson2026", subset="all 8 soils")
    hi = I.loc[(I.study == "Hutchinson2026") & (I.gas == "h2")]
    hs16, hge = hi.s16.max() / hi.s16.min(), hi.ge_h2_total.max() / hi.ge_h2_total.min()
    md = f"""# External test of the capacity-to-rate link (EQ-BioDT v0.9)

Generated by `reproducibility/v09/external_test/memo.py` from
[external_test_statistics.tsv](external_test_statistics.tsv) (every statistic) and
[external_test_inputs.tsv](external_test_inputs.tsv) (per-soil predictors, measured and predicted rates).
Code: `reproducibility/v09/external_test/external_test.py`. Figure: [external_test_figure.png](external_test_figure.png).

## 1. What the model calls capacity

The process model (`src/eq_biodt/v03/process.py`, `gas_exchange`) uses the first-order uptake coefficient
`k_g = k_g_s · γ_g · A(ψ) · Q10^((T − 25)/10)` inside the diffusion–reaction flux. `γ_g` is set by
`community.gamma` (`src/eq_biodt/v03/community.py`) under one of three couplings:

* `reference`: γ = 1;
* `gate`: γ = 1 if q > 0, else 0;
* `proportional`: γ = q / median(q).

Here q is the **mapped-read share of the reasoner-entailed carrier class**: CoverM read-mapping weights of the EQ
reference MAGs summed over members of `H2CarrierMAG` (MAGs carrying a group 1l, 1h or 2a [NiFe]-hydrogenase
classification; `evidence.py` labels `h2_1l`, `h2_1h`, `h2_2a`, union `h2_carrier_union`) or `COCarrierMAG` (form-I
coxL, assignment `form_I|AYxCSFR`), divided by the total mapped weight; the median is over the 550-sample EQ panel.
Read-level genome equivalents from `data/v03/sample_evidence.tsv` (`total_h2_marker_ge` = hydB_1l + hydB_1h +
hydB_2a, and `coxL_formI`, both at the 60 % identity floor) do not enter γ directly. They enter (i) the closure
premise (a gate is closed only if the MAG share and the marker reads are both zero) and (ii) the bridge between reads
and share, `community.cohort_relation`: q ≈ GE × ratio, with the median ratio as central value and Q95 as the upper bound
for read-positive, MAG-empty samples.

External soils have no mapping to the EQ MAG catalogue. Their γ is therefore computed through the model's own bridge
with the central ratio, under proportional coupling:

* γ_H2 = (hydB_1l + hydB_1h + hydB_2a GE) × {gh:.4f}  ({note_h})
* γ_CO = coxL_formI GE × {gc:.4f}  ({note_c})

γ is a linear function of GE, so every rank result for γ is also the result for total capacity in GE. Gate coupling
gives γ = 1 for every external soil (all have marker reads), so it cannot rank soils, and reference coupling ignores
community. GE values come from `derived/*_gene_capacity.tsv` at id_floor 60.

## 2. Data and conversions

* **Hutchinson 2026**: 8 soils with metagenomes (RR1–3, DML1–2, BH1–3). DML3 has no reads and is used only in the
  temperature analysis (9 soils). Rates are bulk H2 and CO oxidation in nmol h⁻¹ g⁻¹ dry soil (supplement sheet 6) and 16S
  copies per g come from sheet 3. The supplement files available here do not state the mixing ratio the rates refer to. For the
  magnitude check I assume atmospheric levels (0.53 ppmv H2 and 0.1 ppmv CO, the reference lines in their Figs S4 and S6).
  The authors' cell-specific rates equal bulk / (16S × {f(cells16.estimate, 3)}) (range {f(cells16.ci_low, 3)} to {f(cells16.ci_high, 3)} over
  8 soils), so they did not apply a copy-number correction. Region optima (the grid temperature with the highest mean of
  per-soil normalised rates, metagenome soils): H2 {opt['h2']}; CO {opt['co']}.
* **Ortiz 2021**: 16 soils at 10 °C. Bulk rates at atmospheric mixing ratio were computed as k (heat-killed corrected,
  h⁻¹) × C_atm × V / m with 2 g of soil, a 0.12 L vial and C_atm = 22.8 nM H2 and 3.88 nM CO (SI methods and the preprint
  `media-9.xlsx` "Correction factor" sheet). Our values match the authors' "Bulk oxidation rate at atmo conc" column
  (maximum relative deviation {odev.estimate:.1e}, {odev.note}). Units are nmol h⁻¹ g⁻¹ **wet** soil, so 16S per g wet soil
  is used. For CO, the soils {', '.join(nd_soils)} were at the level of the heat-killed controls (non-detects). The primary
  analysis ties them below every detected rate, and a sensitivity analysis excludes them. Mean of the two replicates.
* **Ray 2022**: 6 site means of H2 oxidation at 10 °C, reported as "nmol/mol/h/g" (first-order constant × 530 ppbv per g,
  Supplementary 21). I read nmol/mol as ppbv of the 114 mL headspace and convert to nmol h⁻¹ g⁻¹ with
  {nray:.4g} mol of gas (114 mL, 1 atm, 10 °C). This unit interpretation is mine. It gives rates of the same order as Ortiz
  (same laboratory protocol). Capacity, 16S and γ × cells are means over the 3 soils of each site. The Results sentence
  assigns 9.4 to The Ridge, but the figure caption gives 9.4 to Svalbard and 41.1 to The Ridge, and the Supplementary 18 time courses
  show Svalbard as the slowest H2 consumer. The primary analysis follows the caption, and a swapped sensitivity analysis is
  reported. Ray has no tabulated CO rates.
* **Cell density** for predictor (b): cells per g = 16S copies per g / 4.2 (the mean 16S copies per genome used by Ortiz,
  after Větrovský and Baldrian 2013). A constant copy-number correction does not change within-study or within-study-pooled ranks.
  Per-taxon copy-number correction is not possible from qPCR totals.

**Statistics.** Spearman ρ with a two-sided permutation p. For n ≤ 9 the p is exact by enumeration. For n = 13 and 16 without ties,
it is exact from the null distribution over all n! permutations (a dynamic programme over Σ(i − π(i))²; it agrees with enumeration for
n = 6, 8, 9). With ties (Ortiz CO with non-detects) it is a Monte Carlo permutation p (10⁶ permutations). The pooled analysis uses the
Pearson correlation of within-study scaled ranks (rank − 0.5)/n, with rates permuted within study (10⁶ stratified permutations).
H2 pooling uses Hutchinson 10 °C + Ortiz + Ray. CO pooling uses Hutchinson 10 °C + Ortiz. P-values are not corrected for the
many tests run here.

## 3. Rank test: does capacity predict measured rate across soils?

Cells give Spearman ρ (two-sided permutation p). Predictors: (a) γ, as the model uses it; (b) γ × cells per g; (c) 16S
copies per g alone (null); (d) group 1l GE and group 1h GE alone.

**H2**

{rank_table('h2')}

**CO (form-I coxL)**

{rank_table('co')}

* H2: γ_H2 does not predict H2 uptake rate in any study. Hutchinson at 10 °C gives {rr(gas='h2', **H, temp_prefix='10', pred='(a)')}
  and at the region optimum {rr(gas='h2', **H, temp_prefix='region', pred='(a)')}. Ortiz gives
  {rr(gas='h2', study='Ortiz2021', subset='16 soils', pred='(a)')}. Ray gives
  {rr(gas='h2', study='Ray2022', subset='6 site means', pred='(a)')}, which becomes
  {rr(gas='h2', study='Ray2022', subset='6 site means, Ridge/Svalbard rates swapped', pred='(a)')} under the
  Results-text assignment. Pooled: {pl('h2', 'all', '(a)')}.
* In Hutchinson the per-gram analogue and the 16S null both reach
  {rr(gas='h2', **H, temp_prefix='10', pred='(c)')}, because 16S varies far more than GE (16S spans {hs16:.0f}-fold,
  total H2 GE {hge:.1f}-fold across the 8 soils). They do not carry over to Ortiz
  ({rr(gas='h2', study='Ortiz2021', subset='16 soils', pred='(c)')} for 16S) or Ray
  ({rr(gas='h2', study='Ray2022', subset='6 site means', pred='(c)')}). Pooled, γ × cells gives {pl('h2', 'all', '(b)')} and
  16S gives {pl('h2', 'all', '(c)')}. No predictor is consistent across studies.
* In Hutchinson, group 1h and group 1l point in opposite directions: 1h {rr(gas='h2', **H, temp_prefix='10', pred='(d) group 1h')},
  1l {rr(gas='h2', **H, temp_prefix='10', pred='(d) group 1l')}. γ_H2 sums the groups. This pattern does not recur in
  Ortiz (1h {rr(gas='h2', study='Ortiz2021', subset='16 soils', pred='(d) group 1h')}). With this many tests and n = 8,
  it is a lead, not a finding.
* CO: γ_CO ranks the Hutchinson soils ({rr(gas='co', **H, temp_prefix='10', pred='(a)')} at 10 °C;
  {rr(gas='co', **H, temp_prefix='region', pred='(a)')} at the region optimum). The 16S null does nearly as well
  ({rr(gas='co', **H, temp_prefix='10', pred='(c)')}). Without BH: {rr(gas='co', study='Hutchinson2026', subset='excluding BH (5 soils)', temp_prefix='10', pred='(a)')}.
  In Ortiz, γ_CO does not predict CO rates (see table). Pooled: {pl('co', 'all', '(a)')}, and
  {pl('co', 'below detection excluded', '(a)')} with non-detects excluded.

## 4. Magnitude (order-of-magnitude check, not a fit)

Predicted rate per g = k_ref · γ · A · Q10^((T − 25)/10) · C_gas / ρ_b with the parameter-file defaults k_h2_s = k_co_s =
0.001 s⁻¹ (`data/external/twin_parameter_ranges.json`), Q10 = 2 about 25 °C and T = 10 °C. A = 1 (saturated activation:
water potential at or above the −0.1 MPa wet-activation threshold). C_gas is the atmospheric mixing ratio at 10 °C and 1 atm.
ρ_b = (1 − porosity) × 2.65 g cm⁻³ = 1.59 g cm⁻³ (porosity 0.4 is the model default; the particle density is my assumption,
because the model has no bulk density). The model's k multiplies the gas-phase concentration per bulk volume (`deposition_flux`).
The comparison uses only the reaction term, since the soil layer in a headspace microcosm is thin and well mixed.

**Water status.** A = 1 is the brief's assumption. It is likely an upper bound. Ortiz soils were incubated at field moisture,
0.26–6.7 % gravimetric (Dataset S01), and the Hutchinson DML soils had 0.34–2.29 % in the 4 °C experiment (sheet 2). No wetting
step is described in the files available here. Under the model's own retention curve and activation ramp such soils would have
A < 1, which would lower every prediction below.

{mag_table()}

The implied k_ref is the k at which prediction equals measurement for each soil, given its γ. At the median, the defaults
underpredict H2 by a factor of {1 / mag('Ortiz2021', 'h2', 'median ratio'):.2g}–{1 / mag('Hutchinson2026', 'h2', 'median ratio'):.2g}
and overpredict CO by a factor of {mag('Hutchinson2026', 'co', 'median ratio'):.2g}–{mag('Ortiz2021', 'co', 'median ratio'):.2g}.
Both are within about one order of magnitude, but the soil-to-soil spread spans two or more orders, because the measured rates
vary much more than γ (see Section 3). Ortiz Pegtop Mountain, whose H2 rate barely exceeds the controls, sets the Ortiz H2 maximum.

## 5. Temperature response (Hutchinson curves)

The model uses a monotone Q10 = 2 about 25 °C (parameter range 1–2; domain 0–50 °C). Per soil, ln(rate) was regressed on T/10
below the soil's grid optimum, using positive rates from 4 °C up to the optimum (primary; inside the model's 0–50 °C domain) or
also including −8 and −20 °C (sensitivity). The pooled fit has a common slope with soil intercepts.

* Pooled Q10, 0 °C to optimum: H2 {f(pq[('h2', '0C_to_Topt')].estimate)} [{f(pq[('h2', '0C_to_Topt')].ci_low)}, {f(pq[('h2', '0C_to_Topt')].ci_high)}]
  (n = {int(pq[('h2', '0C_to_Topt')].n)} points), CO {f(pq[('co', '0C_to_Topt')].estimate)} [{f(pq[('co', '0C_to_Topt')].ci_low)}, {f(pq[('co', '0C_to_Topt')].ci_high)}]
  (n = {int(pq[('co', '0C_to_Topt')].n)}). The H2 interval contains the default 2. The CO interval lies below 2.
* Including sub-zero temperatures: H2 {f(pq[('h2', 'all_sub_Topt')].estimate)} [{f(pq[('h2', 'all_sub_Topt')].ci_low)}, {f(pq[('h2', 'all_sub_Topt')].ci_high)}],
  CO {f(pq[('co', 'all_sub_Topt')].estimate)} [{f(pq[('co', 'all_sub_Topt')].ci_low)}, {f(pq[('co', 'all_sub_Topt')].ci_high)}].
  Rates fall steeply on freezing, which the model does not represent (it refuses T < 0 °C).
* Optima (grid): H2 {topt['h2'].min():g}–{topt['h2'].max():g} °C (median {topt['h2'].median():g}), CO {topt['co'].min():g}–{topt['co'].max():g} °C
  (median {topt['co'].median():g}). Above the optimum the rates collapse, which the model lacks. At 42 °C, H2 is at
  {f(f42['h2'].min())}–{f(f42['h2'].max())} of each soil's maximum (median {f(f42['h2'].median())}), and CO is zero in
  {int((f42['co'] == 0).sum())} of {len(f42['co'])} soils.
* Rub' al-Khali range: the model's Q10 = 2 raises k by a factor of {model_factor:.2f} from the soil-temperature p05 to p95
  (18.6 to 41.6 °C; `data/external/twin_scenario_ranges.json`). The Antarctic curves give a measured rate(41.6 °C)/rate(18.6 °C),
  by linear interpolation, of {rak['h2'].min():.3g}–{rak['h2'].max():.3g} for H2 (median {rak['h2'].median():.3g}) and
  {rak['co'].min():.3g}–{rak['co'].max():.3g} for CO (median {rak['co'].median():.3g}). Of the {n_opt} soil-and-gas
  optima, {n_in} lie inside that range, {n_below} below it and {n_above} above it. If desert communities had similar optima, the monotone Q10 would overstate uptake at the warm end and the gain
  from warming by up to the factor above, and it would get the sign wrong above the optimum. Desert communities may have higher optima.
  No temperature–rate curve has been measured for Rub' al-Khali soils, so this remains an open question, not a correction to apply.

{temp_table()}

## 6. Conclusions

What this external test supports:

* Order of magnitude: with the default k (0.001 s⁻¹) and γ from read-level capacity, predicted per-gram rates at 10 °C are within
  about one order of magnitude of measured Antarctic and Arctic rates at the median. H2 is underpredicted and CO
  overpredicted. Because A = 1 is probably an upper bound for these dry soils, the H2 shortfall is probably larger than shown.
* Below the optimum, a Q10 near 2 is not contradicted for H2 (pooled 0 °C-to-optimum interval includes 2). For CO the fitted
  value is lower.
* CO capacity (form-I coxL) ranks the 8 Hutchinson soils, though the 16S null does almost as well there.

What it does not support:

* γ_H2, the model's read-level hydrogenase capacity share, does not predict between-soil differences in measured H2 uptake
  in any of the three studies or in the pooled analysis. Multiplying by cell density does not give a consistent improvement
  either. The capacity link for H2 should therefore be treated as untested at best, and as unsupported by these data.
* γ_CO does not predict CO rates in the Ortiz soils, so the Hutchinson CO result does not generalise across studies.
* The monotone Q10: every measured curve has an optimum (H2 {topt['h2'].min():g}–{topt['h2'].max():g} °C, CO
  {topt['co'].min():g}–{topt['co'].max():g} °C) followed by a sharp decline inside the model's 0–50 °C domain.

Limits: all soils are polar or alpine, incubated ex situ at 10 °C (or on a temperature series), not desert soils in situ.
n is 5–16 per study, many tests were run, and none is corrected for multiplicity. External γ uses the GE-to-share bridge
calibrated on the EQ cohort, not the MAG-mapping path the model uses for EQ samples. The Hutchinson concentration basis, the
Ray unit and ρ_b are assumptions stated above. BH sample-to-run mapping is medium-low confidence (sensitivity analyses
excluding BH are in the tables). The test says nothing about desert communities' temperature optima.
"""
    (OUT / "external_test_results.md").write_text(md)
    print("wrote", OUT / "external_test_results.md")


if __name__ == "__main__":
    main()
