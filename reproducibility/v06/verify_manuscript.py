"""Verify every hard-coded number in paper/main.tex and paper/supplementary.tex against the generated outputs.

Usage: uv run python reproducibility/v06/verify_manuscript.py [-v] [--list-literals]

Design
------
1. Both .tex files are normalised (comments, equations, citations, labels, column specs removed; `~` and `\\%` resolved).
2. Every numeric literal in the remaining prose, captions and table headers is extracted (`manuscript_text.NUM`),
   after blanking equation constants, identifiers (C14-2, K01100, M00165, S1), years, dates, DOIs and sub/superscripts.
3. REGISTRY maps a context template (text around the number, `[[x]]` marks a literal) to a computation path
   (an expression on the generated files) and the rounding rule: the literal is compared with the computed value
   rounded half-up to the literal's own number of decimals (so "6.13" must equal round(value, 2); "1,078" an integer;
   "8.61%" is read as 8.61).  A registry entry that no longer matches the text fails (stale registry); a mismatch fails.
4. ALLOW lists literals that are not outputs: fixed design inputs, definitions and arithmetic constants.  Each entry carries
   a reason, and, where the input is defined in code or in the model contract, a cross-check against that definition.
5. Any numeric literal in the text covered by neither list fails.
6. Every \\macro used in the .tex files must be defined (paper/tables/*.tex or the preamble), and every value macro
   used in the text is recomputed independently from the generated outputs (MACROS).  The generated row tables
   (contrasts, paired errors, external transfer, campaigns) are cross-checked against their sources.

7. Statements that depend on the outputs without being numeric literals (which interventions have a direction shared by at
   least 95% of draws, "in every draw" claims, the Sonoran comparison against the training mean) are checked by
   `derived_checks`; the generated row tables of the main text (Table 2) and of the supplement (constants, envelopes) are
   cross-checked against their sources by `table_checks`.

Not covered: numbers written as words ("five campaigns", "two auxiliary locations", "ten sites"), the generated
paper/assumptions.tex (rendered from the executable contract by reproducibility/v03/reproduce.py), and the bibliography.
"""
import argparse
import ast
import json
import os
import re
import sys
from decimal import InvalidOperation, ROUND_HALF_EVEN, ROUND_HALF_UP, Decimal
from itertools import product
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))
from manuscript_text import NUM, NUMP, macros_used, mask, normalise  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
PAPER = ROOT / "paper"
FILES = ("main.tex", "supplementary.tex")
UM = 1e6   # mol m-2 -> umol m-2
NM = 1e9   # mol m-2 s-1 -> nmol m-2 s-1


# ----------------------------------------------------------------------------------------------- sources

def _ledger_core_sites():
    """Numbered core sites in the March 2023 field ledger (the full transect)."""
    import csv
    rows = csv.DictReader(open(ROOT / "data/sources/trip1-field-ledger.tsv"), delimiter="\t")
    return {int(r["site"]) for r in rows if r["site"].isdigit()}


def _missing_core_sites(d):
    """Ledger core sites without a metagenome in the released cohort."""
    import csv
    have = {int(r["site"]) for r in csv.DictReader(open(ROOT / "data/v03/sample_evidence.tsv"), delimiter="\t") if r["site"].isdigit()}
    return sorted(_ledger_core_sites() - have)

def J(p):
    return json.loads((ROOT / p).read_text())


def T(p):
    return pd.read_csv(ROOT / p, sep="\t")


class D:
    """Generated outputs and design sources, loaded once."""
    def __init__(self):
        self.res = J("reviews/v03/results.json")
        self.aud = J("reviews/v03/audit.json")
        self.ont = J("data/v03/ontology_report.json")
        self.jus = J("data/v03/justifications.json")
        self.con = J("data/v03/model_contract.json")
        self.ev = T("data/v03/sample_evidence.tsv")
        self.pc = J("reviews/v05/primary_connection.json")
        self.ext = J("reviews/v05/external_transfer.json")
        self.trace = J("reviews/v05/deduction_causal_trace.json")
        self.nam_c = T("reviews/v05/namib_hydration_contrasts.tsv")
        self.nam_p = T("reviews/v05/namib_conditional_predictions.tsv")
        self.nam_o = T("reviews/v05/namib_observations.tsv")
        self.son_h = T("reviews/v05/sonoran_hydration_contrasts.tsv")
        self.son_p = T("reviews/v05/sonoran_field_predictions.tsv")
        self.camp = T("reviews/v05/primary_campaigns.tsv")
        self.v6 = J("reviews/v06/results.json")
        self.psum = J("reviews/v06/paired_regimes_summary.json")
        self.tvj = J("reviews/v06/treatment_versions.json")
        self.tvt = T("reviews/v06/treatment_versions.tsv")
        self.vr = J("reviews/v06/version_relevance.json")
        self.adm = T("reviews/v06/admissibility.tsv")
        self.ps = T("reviews/v06/paired_regimes_by_sample.tsv")
        self.defaults = self.con["parameter_defaults"]
        self.clauses = {c["id"]: c["statement"] for c in self.con["clauses"]}
        self.src = {p: (ROOT / p).read_text() for p in (
            "reproducibility/v06/analyse.py", "reproducibility/v05/external_transfer.py", "src/eq_biodt/v03/resources.py",
            "reproducibility/v07/digitise_fig1.py", "reproducibility/v07/composition.py",
            "src/eq_biodt/v03/uq.py", "reproducibility/v08/gather.py", "reproducibility/v08/paper_figures.py",
            "reproducibility/v08/paper_numbers.py", "reproducibility/v09/uq.py")}
        self.src_cbb = (ROOT / "data/sources/cbb_candidates/scripts/04_rubisco_calls.py").read_text()
        self.src_q = (ROOT / "src/eq_biodt/v03/questions.py").read_text()
        self.v7_sum = J("reviews/v07/composition/summary.json")
        self.v7 = {r["id"]: J(f"reviews/v07/composition/{r['id']}.json") for r in self.v7_sum["experiments"]}
        self.v7_reg = {c["id"]: c for c in J("data/external/composition_constants.json")["constants"]}
        self.v7_fig1 = J("data/external/de_zelicourt_2018/fig1_digitised.json")
        self.v8_params_list = J("data/external/twin_parameter_ranges.json")["parameters"]
        self.v8_params = {p["id"]: p for p in self.v8_params_list}
        # the question macros are checked against the release whose macro file the manuscript inputs (v0.9 or v0.8)
        rel = "v09" if any("v09_numbers" in str(f) for f in _input_tables()) else "v08"
        self.qrel = rel
        self.v8_run = J(f"reviews/{rel}/uq/run_record.json")
        self.v8_idx = J(f"reviews/{rel}/questions/index.json")
        self.v8_q = {q["slug"]: J(f"reviews/{rel}/questions/{q['slug']}.json") for q in self.v8_idx["questions"]}
        uqdir = "reviews/v09/uq/joint" if rel == "v09" else "reviews/v08/uq"
        self.v8_uq = {q["slug"]: J(f"{uqdir}/{q['slug']}.json") for q in self.v8_idx["questions"]}
        if rel == "v09":
            self.v9_ex = J("reviews/v09/exhibits.json")
            self.v9_cg = J("reviews/v09/candidate_gates.json")
            self.v9_hg = J("reviews/v09/hydrogenase_groups.json")
            self.v9_son = J("reviews/v09/sonoran_stats.json")
            self.v9_cand = T("data/sources/cbb_candidates/cbb_candidate_evidence.tsv")
            self.v9_mag = T("data/v03/mag_evidence.tsv")
            self.v9_fs = J("reviews/v09/floor_share.json")

    def v7_lvl(self, exp, **kw):
        return next(l for l in self.v7[exp]["levels"] if all(l.get(k, l.get("action", {}).get(k)) == v for k, v in kw.items()))

    def v7_head(self, exp):
        return self.v7[exp]["headline"][0]

    def v7_const(self, cid, field="value"):
        return self.v7_reg[cid][field]

    def v7_status_count(self, status):
        return sum(1 for c in self.v7_reg.values() if c["status"] == status)

    def v8_param(self, pid, field="value"):
        return self.v8_params[pid][field]

    def v8_q_lvl(self, slug, series_id, level_idx):
        ser = next(s for s in self.v8_q[slug]["series"] if s["id"] == series_id)
        return ser["levels"][level_idx]

    def v08_view(self):
        """A copy whose question data are the stored v0.8.3 files (for tables generated by the v0.8 code)."""
        import copy
        v = copy.copy(self)
        v.v8_idx = J("reviews/v08/questions/index.json")
        v.v8_q = {q["slug"]: J(f"reviews/v08/questions/{q['slug']}.json") for q in v.v8_idx["questions"]}
        v.v8_uq = {q["slug"]: J(f"reviews/v08/uq/{q['slug']}.json") for q in v.v8_idx["questions"]}
        v.v8_run = J("reviews/v08/uq/run_record.json")
        return v

    def v8_q_out(self, slug, series_id, level_idx, out_key):
        return self.v8_q_lvl(slug, series_id, level_idx)["outcomes"][out_key]

    def v8_uq_lvl(self, slug, series_id, level_idx):
        ser = next(s for s in self.v8_uq[slug]["series"] if s["id"] == series_id)
        return next(l for l in ser["levels"] if l["level"] == level_idx)

    def v8_uq_out(self, slug, series_id, level_idx, out_key):
        return self.v8_uq_lvl(slug, series_id, level_idx)["outputs"][out_key]

    def v8_total_levels(self):
        return sum(len(s["levels"]) for u in self.v8_uq.values() for s in u["series"])

    def v8_all_outputs(self):
        return [o for u in self.v8_uq.values() for s in u["series"] for l in s["levels"] for o in l["outputs"].values()]

    def v8_total_outputs(self):
        return len(self.v8_all_outputs())

    def v8_flagged_shifts_pct(self):
        return [o["convergence"]["half_n_shift_frac"] * 100 for o in self.v8_all_outputs() if o.get("convergence", {}).get("flagged")]

    # derived helpers -------------------------------------------------------------------------------------------
    def cl(self, cid, rx):
        m = re.search(rx, self.clauses[cid])
        assert m, f"contract clause {cid} does not match {rx!r}"
        return float(m.group(1))

    def nc(self, scenario, steps="96"):
        return next(r for r in self.aud["numerical_convergence"] if r["scenario"] == scenario)["h2_uptake_by_steps"][steps]

    def comp(self, c):
        return self.ev[self.ev.compartment == c]

    def conv_max_rel_pct(self):
        return max(r["relative_error_96_vs_384"] for r in self.aud["numerical_convergence"]) * 100

    def contrast(self, rx):
        return next(c for c in self.aud["matched_compartment_contrasts"] if re.fullmatch(rx, c["endpoint"] + "|" + c["contrast"]))

    def aud_contrast(self, endpoint, contrast):
        return next(c for c in self.aud["matched_compartment_contrasts"]
                    if c["endpoint"] == endpoint and c["contrast"] == contrast)

    def fit_values(self, key):
        return [f["tuned"][key] for f in self.ext["sonoran"]["fits"]]

    def sonoran_model(self, name):
        return next(m for m in self.ext["sonoran"]["field_metrics"] if m["model"] == name)

    def namib(self, site):
        return self.nam_c[self.nam_c.site == site].iloc[0]

    def sonoran_range(self, lo, hi):
        d = self.son_h[(self.son_h.dry_gwc.round(3) == lo) & (self.son_h.wet_gwc.round(3) == hi)]
        return d.difference.min(), d.difference.max()

    def grid(self):
        m = re.search(r"product\((\[[^\]]*\]),\s*(\[[^\]]*\]),\s*(\[[^\]]*\]),\s*(\[[^\]]*\])\)", self.src["reproducibility/v05/external_transfer.py"])
        return [ast.literal_eval(g) for g in m.groups()]

    def four_pulse_days(self):
        assert "int(i * 14 / n) for i in range(n)" in self.src["reproducibility/v06/analyse.py"]
        return sorted({int(i * 14 / 4) for i in range(4)})

    def matched_contrast(self, a, b, col):
        """Deep-minus-root style contrast: replicate means within site x campaign x compartment, matched pairs."""
        ps = self.ps.copy()
        g = ps.groupby(["site", "trip", "compartment"])[col].mean().unstack("compartment")
        d = (g[a] - g[b]).dropna()
        return d.mean(), len(d), d.index.get_level_values("site").nunique()


# ----------------------------------------------------------------------------------------------- comparison
def dec_places(lit):
    core = lit.replace(r"\ensuremath{-}", "-").replace(",", "").rstrip("%")
    return len(core.split(".")[1]) if "." in core else 0


MACRO_VALUES = {}


def resolve(lit):
    """A placeholder may hold a value macro (\\Name{}); it is replaced by its definition in paper/tables/*.tex."""
    if lit.startswith("\\"):
        name = lit[1:].split("{")[0]
        assert name in MACRO_VALUES, f"macro \\{name} is not defined in paper/tables/*.tex"
        return re.sub(r"^\\ensuremath\{(-?[\d.]+)\\times10\^\{(-?\d+)\}\}$", r"\1E\2",
                      MACRO_VALUES[name].replace("\\%", "%").replace("{,}", ","))
    return lit


def parse(lit):
    core = lit.replace(r"\ensuremath{-}", "-").replace(",", "").rstrip("%")
    return Decimal(core.replace("E", "e"))


def rounded(value, places):
    q = Decimal(1).scaleb(-places)
    return Decimal(repr(round(float(value), 9))).quantize(q, rounding=ROUND_HALF_UP)


ABSTAINS = "abstains"          # macro value of an output for which the twin abstains in every run (v0.9)


def literal_matches(lit, value):
    lit = lit.replace(r"\ensuremath{-}", "-")
    if isinstance(value, str):
        value = value.replace(r"\ensuremath{-}", "-")
    if isinstance(value, str) or lit.strip() == ABSTAINS:
        return isinstance(value, str) and lit.strip() == value
    if value is None or (isinstance(value, float) and not np.isfinite(value)):
        return False
    try:
        if "E" in lit:
            return float(parse(lit)) == float(value)
        places = dec_places(lit)
        if rounded(value, places) == parse(lit):
            return True
        # an exact tie (31.25 printed to one decimal) may be printed by Python's round-half-even formatting
        exact = Decimal(repr(round(float(value), 9)))
        return (exact * 2 * Decimal(10) ** places) % 2 == 1 and exact.quantize(Decimal(1).scaleb(-places), rounding=ROUND_HALF_EVEN) == parse(lit)
    except (InvalidOperation, ValueError):       # a non-numeric literal (for example a dash) is a mismatch, not a crash
        return False


class OneOf:
    """The literal must equal (after rounding) one of a set computed from the outputs."""
    def __init__(self, fn):
        self.fn = fn


def template_regex(t):
    parts = re.split(r"\[\[(\w+)\]\]", t)
    rx = ""
    for i, p in enumerate(parts):
        if i % 2 == 0:
            rx += re.escape(p).replace(r"\ ", r"\s+")
        else:
            rx += f"(?P<{p}>{NUMP}|\\\\[A-Za-z]+\\{{\\}})"
    return re.compile(rx)


CTX = int(os.environ.get("VERIFY_CONTEXT", "50"))   # characters of context printed around an unregistered literal
REGISTRY = []   # (template, {group: expr}, min_matches)
ALLOW = []      # (template, reason, check, min_matches)


def chk(template, n=1, **exprs):
    REGISTRY.append((template, exprs, n))


def allow(template, reason, check=None, n=1):
    ALLOW.append((template, reason, check, n))


DESIGN = "design input, see process/contract"


# ----------------------------------------------------------------------------------------------- registry
def build_registry():
    # ---- abstract

    # ---- results: primary observations


    # ---- results: deduction
    chk("a carbohydrate-carbon ceiling of [[a]] nmol",
        a=lambda d: d.trace["ontology_supported"]["fluxes"]["carbohydrate_c"] * NM)
    chk("genome-resolved intersection, for [[a]] samples", a=lambda d: d.pc["mapping_overlap_samples"])

    # ---- results: compartments
    chk("is [[a]] in shallow subsurface soil, [[b]] in surface soil and [[c]] in root-adjacent soil",
        a=lambda d: d.comp("Deep").cbb_all_steps_detected_share_mapped.median() * 100,
        b=lambda d: d.comp("Surface").cbb_all_steps_detected_share_mapped.median() * 100,
        c=lambda d: d.comp("PlantRoot").cbb_all_steps_detected_share_mapped.median() * 100)
    chk("resample sites with all paired visits ([[a]] draws)", a=lambda d: d.aud["bootstrap_draws"])
    chk("visits at [[a]] sites, geographic and seasonal ridge regression reduced RMSE relative to persistence by [[b]] on the",
        a=lambda d: next(c for c in d.aud["forecast_paired_comparisons"] if c["baseline"] == "persistence")["sites"],
        b=lambda d: -next(c for c in d.aud["forecast_paired_comparisons"] if c["baseline"] == "persistence")["rmse_difference_ridge_minus_baseline"])
    chk("with a site-bootstrap interval of [[a]]--[[b]]. Its difference",
        a=lambda d: -next(c for c in d.aud["forecast_paired_comparisons"] if c["baseline"] == "persistence")["site_bootstrap_95_percentile"][1],
        b=lambda d: -next(c for c in d.aud["forecast_paired_comparisons"] if c["baseline"] == "persistence")["site_bootstrap_95_percentile"][0])
    chk("and nominal [[a]] residual intervals covered", a=lambda d: d.cl("F3", r"(\d+)-percent"))

    # ---- results: cross-desert tests
    chk("Mean wet-to-dry ratios were [[a]] (within-site bootstrap 95% interval [[b]]--[[c]]) at C14-2 and [[e]] ([[f]]--[[g]]) at C14-4",
        a=lambda d: d.namib("C14-2").fold, b=lambda d: d.namib("C14-2").fold_lcl, c=lambda d: d.namib("C14-2").fold_ucl,
        e=lambda d: d.namib("C14-4").fold, f=lambda d: d.namib("C14-4").fold_lcl, g=lambda d: d.namib("C14-4").fold_ucl)
    chk("at bulk densities of [[a]] and [[b]] g cm$^{-3}$", a=OneOf(lambda d: set(d.nam_p.assumed_bulk_density_g_cm3)),
        b=OneOf(lambda d: set(d.nam_p.assumed_bulk_density_g_cm3)))
    chk("At [[a]] g cm$^{-3}$, hydrated C14-2 soil nearly fills", a=OneOf(lambda d: set(d.nam_p.assumed_bulk_density_g_cm3)))
    chk("increasing gravimetric water content from [[a]] to [[b]] g g$^{-1}$ increased mean hydrogen uptake by [[c]]--[[d]] nmol",
        a=lambda d: 0.02, b=lambda d: 0.20, c=lambda d: d.sonoran_range(0.02, 0.2)[0], d=lambda d: d.sonoran_range(0.02, 0.2)[1])
    chk("Uptake also increased from [[a]] to [[b]] g g$^{-1}$ in every plot, by [[c]]--[[d]] nmol",
        a=lambda d: 0.10, b=lambda d: 0.20, c=lambda d: d.sonoran_range(0.1, 0.2)[0], d=lambda d: d.sonoran_range(0.1, 0.2)[1])
    chk("against [[a]] Sonoran field measurements, aggregated into [[b]] plot--campaign means",
        a=lambda d: d.ext["sonoran"]["field_collars"], b=lambda d: d.ext["sonoran"]["field_plot_campaign_means"])
    chk("no-temperature-amplification member, $Q_{10}=[[a]]$", a=lambda d: _unique(d.fit_values("q10")))
    chk("computed on [[a]] plot--campaign means", a=lambda d: d.ext["sonoran"]["field_plot_campaign_means"])

    # ---- results: interventions
    chk("Daily additions totalling [[a]] mm yield [[b]] $\\mu$mol H$_2$ m$^{-2}$ at the reference parameters",
        a=lambda d: d.v6["treatment_versions"]["total_water_mm"], b=lambda d: d.nc("daily_pulses") * UM)
    chk("increasing integration resolution from [[a]] to [[b]] steps per day changes reference-schedule uptake by at most [[c]]",
        a=OneOf(lambda d: set(d.aud["numerical_convergence"][1]["h2_uptake_by_steps"])),
        b=OneOf(lambda d: set(d.aud["numerical_convergence"][1]["h2_uptake_by_steps"])),
        c=lambda d: d.conv_max_rel_pct())
    chk("each add [[a]] mm of water and for the untreated control, across [[b]] parameter members",
        a=lambda d: d.v6["treatment_versions"]["total_water_mm"], b=lambda d: d.v6["treatment_versions"]["members"])

    # ---- methods: evidence inputs
    chk("the [[a]] core-site reference coordinates", a=lambda d: d.pc["core_sites"])
    chk("with a [[a]] identity floor", a=lambda d: d.cl("M4", r"(\d+)-percent identity"))
    chk("implements the [[a]] conjunctive requirements of KEGG", a=lambda d: d.cl("M2", r"the (\d+) KEGG M00165"))
    # ---- methods: process model
    chk("The day is divided into $n=[[a]]$ substeps", a=lambda d: d.defaults["integration_steps_per_day"])
    chk("dilute domain, default [[a]] mol L$^{-1}$", a=lambda d: d.defaults["osmotic_domain_mol_l"])
    chk("Three schedules add [[a]] mm as one pulse, four pulses or daily pulses", a=lambda d: d.v6["treatment_versions"]["total_water_mm"])
    chk("Pulses fall on days [[a]], [[b]], [[c]] and [[e]] for the four-pulse schedule and on day [[f]] for the single pulse",
        a=OneOf(lambda d: set(d.four_pulse_days())), b=OneOf(lambda d: set(d.four_pulse_days())),
        c=OneOf(lambda d: set(d.four_pulse_days())), e=OneOf(lambda d: set(d.four_pulse_days())),
        f=lambda d: 0 if _src_num(d, "analyse.py", r"\"water_mm\": 12\. if d == (\d)") == 0 else None)
    chk("Ridge regression with penalty [[a]] predicts", a=lambda d: d.cl("F2", r"alpha=(\d+)"))
    chk("Nominal [[a]] intervals use absolute residuals from up to five site-held-out training folds",
        a=lambda d: d.cl("F3", r"(\d+)-percent"))
    chk("using [[a]] percentile-bootstrap draws and seed [[b]]", a=lambda d: d.aud["bootstrap_draws"], b=lambda d: d.aud["seed"])
    # ---- methods: external datasets
    chk("at three moisture levels ([[a]] bottles)", a=lambda d: d.ext["sonoran"]["lab_bottles"])
    chk("sensitivity values [[a]], [[b]] and [[c]] g cm$^{-3}$", a=OneOf(lambda d: set(d.nam_p.assumed_bulk_density_g_cm3)),
        b=OneOf(lambda d: set(d.nam_p.assumed_bulk_density_g_cm3)), c=OneOf(lambda d: set(d.nam_p.assumed_bulk_density_g_cm3)))
    chk("are evaluated against [[a]] plot--campaign means", a=lambda d: d.ext["sonoran"]["field_plot_campaign_means"])
    chk("additionally searches porosity $\\{[[a]],[[b]],[[c]]\\}$, retention exponent $\\{[[e]],[[f]],[[g]]\\}$, entry potentials of $[[h]]$, $[[i]]$ and $[[j]]$ MPa and $Q_{10}\\in\\{[[k]],[[l]]\\}$",
        a=lambda d: d.grid()[0][0], b=lambda d: d.grid()[0][1], c=lambda d: d.grid()[0][2],
        e=lambda d: d.grid()[1][0], f=lambda d: d.grid()[1][1], g=lambda d: d.grid()[1][2],
        h=lambda d: d.grid()[2][0], i=lambda d: d.grid()[2][1], j=lambda d: d.grid()[2][2],
        k=lambda d: d.grid()[3][0], l=lambda d: d.grid()[3][1])
    chk("The kinetic search is bounded between $[[a]]$ and $[[b]]$ s$^{-1}$",
        a=lambda d: 10.0 ** _src_tuple(d, "external_transfer.py", r"bounds=\((-?\d+),(-?\d+)\)")[0],
        b=lambda d: 10.0 ** _src_tuple(d, "external_transfer.py", r"bounds=\((-?\d+),(-?\d+)\)")[1])
    chk("provide [[a]] wet and ten dry atmospheric oxidation rates", a=lambda d: int(((d.nam_o.state == "wet")).sum()))
    chk("to each of [[a]] dilution-corrected bottle time series", a=lambda d: d.res["external_bottles"])
    chk("at $\\psi_d=-[[a]]$ MPa", a=lambda d: -d.defaults["dry_threshold_mpa"])

    # ---- supplement
    chk("Gas uptake integrates midpoint rates over [[a]] within-day steps by default", a=lambda d: d.defaults["integration_steps_per_day"])
    chk("compares [[a]], [[b]] and [[c]] steps for the four reference schedules",
        a=OneOf(lambda d: set(d.aud["numerical_convergence"][1]["h2_uptake_by_steps"])),
        b=OneOf(lambda d: set(d.aud["numerical_convergence"][1]["h2_uptake_by_steps"])),
        c=OneOf(lambda d: set(d.aud["numerical_convergence"][1]["h2_uptake_by_steps"])))
    chk("across the [[a]]-member grid at [[b]] and [[c]] steps", a=lambda d: d.v6["treatment_versions"]["members"],
        b=OneOf(lambda d: set(d.aud["numerical_convergence"][1]["h2_uptake_by_steps"])),
        c=OneOf(lambda d: set(d.aud["numerical_convergence"][1]["h2_uptake_by_steps"])))
    chk("module support as a conjunction of [[a]] requirements", a=lambda d: d.cl("M2", r"the (\d+) KEGG M00165"))
    chk("for all [[a]] hydrogenase-plus-CBB candidates and all [[b]] CO-carrier MAGs",
        a=lambda d: d.jus["counts"]["H2AutotrophicCandidateMAG"], b=lambda d: d.jus["counts"]["COCarrierMAG"])
    chk("maintenance divided by [[a]], and $[[b]]$. Constraint", a=lambda d: d.cl("C7", r"(\d+) and \d+ kJ/mol") * 1000,
        b=lambda d: 1e-20 if "1e-20" in d.src["src/eq_biodt/v03/resources.py"] else None)
    chk("checked at $[[a]]$ times the flux scale and resource violations at $[[b]]$ times that scale",
        a=lambda d: 1e-10 if "1e-10*scale" in d.src["src/eq_biodt/v03/resources.py"] else None,
        b=lambda d: 1e-7 if "1e-7*scale" in d.src["src/eq_biodt/v03/resources.py"] else None)
    chk("The released cohort contains [[a]] metagenomes at [[b]] sites, including [[c]] of the [[g]] core transect sites and two auxiliary locations (sites [[e]] and [[f]]). Core site [[h]] belongs",
        a=lambda d: d.pc["samples"], b=lambda d: d.pc["sites"], c=lambda d: d.pc["core_sites"],
        g=lambda d: len(_ledger_core_sites()), h=lambda d: _missing_core_sites(d)[0],
        e=OneOf(lambda d: set(d.pc["auxiliary_sites"])), f=OneOf(lambda d: set(d.pc["auxiliary_sites"])))
    chk("covers all [[a]] core sites; no metagenome is available from site [[b]]", a=lambda d: len(_ledger_core_sites()),
        b=lambda d: _missing_core_sites(d)[0])
    chk("the Rub' al-Khali entry summarizes [[a]] samples", a=lambda d: d.pc["usable_mapping_samples"])
    chk("holds for every sample and in every regime; the release checks nine such inequalities over all [[a]] mapped samples",
        a=lambda d: d.psum["samples"])
    chk("with nominal [[a]] interval coverage for ridge regression", a=lambda d: d.cl("F3", r"(\d+)-percent"))
    chk("The Sonoran field grid contains [[a]] combinations", a=lambda d: len(list(product(*d.grid()))))
    chk("have porosity [[a]], retention exponent [[b]] and $Q_{10}=[[c]]$; entry potential is $[[e]]$ MPa when June is held out and $[[f]]$ MPa in the other folds",
        a=lambda d: _unique(d.fit_values("phi")), b=lambda d: _unique(d.fit_values("b")), c=lambda d: _unique(d.fit_values("q10")),
        e=lambda d: _unique([f["tuned"]["entry"] for f in d.ext["sonoran"]["fits"] if f["heldout_campaign"].startswith("2018-06")]),
        f=lambda d: _unique([f["tuned"]["entry"] for f in d.ext["sonoran"]["fits"] if not f["heldout_campaign"].startswith("2018-06")]))
    chk("At [[a]] and [[b]] g cm$^{-3}$ the reference model predicts higher hydrated than dry uptake",
        a=OneOf(lambda d: set(d.nam_p.assumed_bulk_density_g_cm3)), b=OneOf(lambda d: set(d.nam_p.assumed_bulk_density_g_cm3)))
    chk("At [[a]] g cm$^{-3}$, the hydrated C14-2 soil (gravimetric water content [[b]] g g$^{-1}$) reaches a volumetric water content of [[c]] against porosity [[e]]; the predicted dry flux ([[f]]) then exceeds the hydrated flux ([[g]], both",
        a=OneOf(lambda d: set(d.nam_p.assumed_bulk_density_g_cm3)),
        b=lambda d: _namib_row(d).wet_gwc, c=lambda d: _namib_row(d).wet_gwc * _namib_row(d).assumed_bulk_density_g_cm3,
        e=lambda d: d.defaults["porosity"], f=lambda d: _namib_row(d).dry_reference_flux, g=lambda d: _namib_row(d).wet_reference_flux)
    chk("recomputes all [[a]] Sonoran field predictions", a=lambda d: len(d.son_p))

    # ---- v0.7 composition: main.tex Results & Discussion
    chk("Adding irrigation water ([[a]] mm day$^{-1}$ seasonal demand",
        a=lambda d: d.v7_const("crop_etc_mm_per_day"))

    # ---- v0.7 composition: supplementary.tex Section S8
    chk("Summary of the [[a]] management what-if compositions on the [[b]]-day single-pulse reference baseline",
        a=lambda d: len(d.v7_sum["experiments"]),
        b=lambda d: d.v7["drip_vs_flood"]["baseline"]["period_days"])
    chk("Small-multiples summary of the [[a]] management what-if compositions on the [[b]]-day single-pulse reference baseline",
        a=lambda d: len(d.v7_sum["experiments"]),
        b=lambda d: d.v7["drip_vs_flood"]["baseline"]["period_days"])
    chk("evaporation reduction and [[a]]-day wash pulses across panel cover fractions",
        a=lambda d: d.v7_const("panel_wash_interval_days"))
    chk("against all [[a]] SA187 percentage increases printed on the figure (+[[b]] and +[[c]] fresh and +[[e]] and +[[f]] dry at [[g]] dS m$^{-1}$; +[[h]] and +[[i]] fresh and +[[j]] and +[[k]] dry at [[l]] dS m$^{-1}$) reproduces all [[m]] printed percentages within [[o]] percentage points (maximum relative difference [[p]])",
        a=lambda d: len(d.v7_fig1["check_against_printed_percentages"]),
        b=lambda d: d.v7_fig1["check_against_printed_percentages"]["low_3.12/fresh_s1"]["printed"] * 100,
        c=lambda d: d.v7_fig1["check_against_printed_percentages"]["low_3.12/fresh_s2"]["printed"] * 100,
        e=lambda d: d.v7_fig1["check_against_printed_percentages"]["low_3.12/dry_s1"]["printed"] * 100,
        f=lambda d: d.v7_fig1["check_against_printed_percentages"]["low_3.12/dry_s2"]["printed"] * 100,
        g=lambda d: d.v7_const("sa187_ecw_low_dS_m"),
        h=lambda d: d.v7_fig1["check_against_printed_percentages"]["high_7.81/fresh_s1"]["printed"] * 100,
        i=lambda d: d.v7_fig1["check_against_printed_percentages"]["high_7.81/fresh_s2"]["printed"] * 100,
        j=lambda d: d.v7_fig1["check_against_printed_percentages"]["high_7.81/dry_s1"]["printed"] * 100,
        k=lambda d: d.v7_fig1["check_against_printed_percentages"]["high_7.81/dry_s2"]["printed"] * 100,
        l=lambda d: d.v7_const("sa187_ecw_high_dS_m"),
        m=lambda d: len(d.v7_fig1["check_against_printed_percentages"]),
        o=lambda d: d.v7["inoculated_alfalfa_salinity"]["digitisation_error"]["relative"] * 100,
        p=lambda d: d.v7["inoculated_alfalfa_salinity"]["digitisation_error"]["relative"])
    chk("Digitised season-[[a]] mock yields at [[b]] and [[c]] dS m$^{-1}$ are [[e]] and [[f]] t ha$^{-1}$ for fresh weight (high-to-low ratio [[g]], digitisation envelope [[h]] to [[i]]) and [[j]] and [[k]] t ha$^{-1}$ for dry biomass (ratio [[l]], [[m]] to [[o]])",
        a=lambda d: 1,
        b=lambda d: d.v7_const("sa187_ecw_low_dS_m"),
        c=lambda d: d.v7_const("sa187_ecw_high_dS_m"),
        e=lambda d: d.v7["inoculated_alfalfa_salinity"]["observed"]["fresh"]["yields_t_ha"]["low"],
        f=lambda d: d.v7["inoculated_alfalfa_salinity"]["observed"]["fresh"]["yields_t_ha"]["high"],
        g=lambda d: d.v7["inoculated_alfalfa_salinity"]["observed"]["fresh"]["value"],
        h=lambda d: d.v7["inoculated_alfalfa_salinity"]["observed"]["fresh"]["low"],
        i=lambda d: d.v7["inoculated_alfalfa_salinity"]["observed"]["fresh"]["high"],
        j=lambda d: d.v7["inoculated_alfalfa_salinity"]["observed"]["dry"]["yields_t_ha"]["low"],
        k=lambda d: d.v7["inoculated_alfalfa_salinity"]["observed"]["dry"]["yields_t_ha"]["high"],
        l=lambda d: d.v7["inoculated_alfalfa_salinity"]["observed"]["dry"]["value"],
        m=lambda d: d.v7["inoculated_alfalfa_salinity"]["observed"]["dry"]["low"],
        o=lambda d: d.v7["inoculated_alfalfa_salinity"]["observed"]["dry"]["high"])
    chk("Three root-zone salinity formulations were chained to the Maas--Hoffman alfalfa response (threshold [[a]] dS m$^{-1}$, slope [[b]] dS$^{-1}$ m) and the SA187 yield multiplier ($b=[[c]]$, range [[e]] to [[f]])",
        a=lambda d: d.v7_const("mh_alfalfa_threshold_dS_m"),
        b=lambda d: d.v7_const("mh_alfalfa_slope_pct_per_dS_m"),
        c=lambda d: d.v7_const("sa187_benefit_b"),
        e=lambda d: d.v7_const("sa187_benefit_b", "low"),
        f=lambda d: d.v7_const("sa187_benefit_b", "high"))

    # ---- v0.8 uncertainty quantification: main.tex Results, Methods, Discussion

    # ---- v0.8 uncertainty quantification: supplementary.tex Section S6


def _unique(vals):
    vals = {round(float(v), 9) for v in vals}
    assert len(vals) == 1, f"expected a single value, got {sorted(vals)}"
    return vals.pop()


def _namib_row(d):
    r = d.nam_p[(d.nam_p.site == "C14-2") & (d.nam_p.assumed_bulk_density_g_cm3 == 1.8)]
    return r.iloc[0]


def _src_num(d, fname, rx):
    path = {"analyse.py": "reproducibility/v06/analyse.py", "external_transfer.py": "reproducibility/v05/external_transfer.py"}[fname]
    m = re.search(rx, d.src[path])
    assert m, f"{path}: {rx!r} not found"
    return float(m.group(1))


def _src_tuple(d, fname, rx):
    path = {"analyse.py": "reproducibility/v06/analyse.py", "external_transfer.py": "reproducibility/v05/external_transfer.py"}[fname]
    m = re.search(rx, d.src[path])
    assert m, f"{path}: {rx!r} not found"
    return tuple(int(g) for g in m.groups())


# ----------------------------------------------------------------------------------------------- registry, restructured manuscript
def _tw(d):
    return d.v6["treatment_versions"]["total_water_mm"]


def _days(d):
    return d.v7["drip_vs_flood"]["baseline"]["period_days"]


def _bd(d):
    return set(d.nam_p.assumed_bulk_density_g_cm3)


def _fresh_alf(d):
    return d.v7["inoculated_alfalfa_salinity"]


def _lvl_x(d, slug, series, level):
    return d.v8_q_lvl(slug, series, level)["x"]


def build_registry_restructured():
    """Numbers of the restructured manuscript (main text and supplement), tied to generated outputs."""
    nq = lambda d: len(d.v8_idx["questions"])
    # ---- abstract and introduction
    # ---- results 1: primary observations and deduction
    chk(r"The data descriptor provides [[a]] shotgun metagenomes from [[b]] site visits in five campaigns",
        a=lambda d: d.pc["samples"], b=lambda d: d.pc["site_campaigns"])
    chk(r"a screen for Rubisco alone admits [[a]] MAGs", a=lambda d: d.ont["entailed_class_counts"]["RuBisCOMAG"])
    chk(r"(median width [[a]] percentage points)", a=lambda d: d.pc["median_overlap_interval_percentage_points"])
    chk(r"raises the ceiling [[a]]-fold, to [[b]]",
        a=lambda d: d.trace["unsupported_CO_admission"]["fluxes"]["carbohydrate_c"] / d.trace["ontology_supported"]["fluxes"]["carbohydrate_c"],
        b=lambda d: d.trace["unsupported_CO_admission"]["fluxes"]["carbohydrate_c"] * NM)
    _gc = lambda d: {k: g["downstream_lower"]["contrast_cbb_share_shallow_subsurface_minus_root_adjacent"]
                     for k, g in d.v9_cg["gates"].items()}
    # range over the optional gates; None (a failed check) unless every gated site-bootstrap interval excludes zero
    _gr = lambda d, f: (f(c["mean_pp"] for k, c in _gc(d).items() if k != "none")
                        if all(c["ci95_pp"][0] > 0 for c in _gc(d).values()) else None)
    chk(r"in mapped CBB carrier share, by [[a]] to [[b]] percentage points across gates, with site-bootstrap intervals that exclude zero ([[c]] percentage points without a gate",
        a=lambda d: _gr(d, min), b=lambda d: _gr(d, max), c=lambda d: _gc(d)["none"]["mean_pp"])
    chk(r"Site reference coordinates between [[a]] and [[b]]$^\circ$E and [[c]] and [[d]]$^\circ$N",
        a=lambda d: d.ev.lon.min(), b=lambda d: d.ev.lon.max(), c=lambda d: d.ev.lat.min(), d=lambda d: d.ev.lat.max())
    # ---- results 2: interventions
    chk(r"After a [[a]] mm pulse, both versions of $\mathrm{do}(\psi=-[[b]] \mathrm{MPa})$ give the same activation",
        a=_tw, b=lambda d: abs(d.vr["targets"][1]["psi_mpa"]))
    chk(r"such as adding [[a]] mm of water is ambiguous", a=_tw)
    # ---- results 3: external desert measurements
    chk(r"mean wet-to-dry ratios of [[a]] at C14-2 and [[b]] at C14-4",
        a=lambda d: d.namib("C14-2").fold, b=lambda d: d.namib("C14-4").fold)
    chk(r"uptake increased from [[a]] to [[b]] g g$^{-1}$ gravimetric water content in every plot, by [[c]]--[[d]] nmol",
        a=lambda d: 0.10, b=lambda d: 0.20, c=lambda d: d.sonoran_range(0.1, 0.2)[0], d=lambda d: d.sonoran_range(0.1, 0.2)[1])
    # ---- results 4: composition and the Hada Al-Sham trial
    chk(r"in the Hada Al-Sham trial ([[a]] versus [[b]] dS m$^{-1}$)",
        a=lambda d: d.v7_const("sa187_ecw_high_dS_m"), b=lambda d: d.v7_const("sa187_ecw_low_dS_m"))
    # ---- results 5-7: joint uncertainty
    chk(r"We posed [[a]] questions about desert land management", a=nq)
    chk(r"the yield of [[a]]/[[b]] mol CO$_2$ per mol H$_2$ measured for a knallgas",
        a=lambda d: 1, b=lambda d: 1.0 / d.v7_const("knallgas_co2_per_h2"))
    chk(r"of a [[a]] g C m$^{-2}$ yr$^{-1}$ dryland biocrust reference flux", a=lambda d: d.v7_const("biocrust_net_c_fixation_g_c_m2_yr"))
    chk(r"above the [[a]] ppm background", a=lambda d: d.v7_const("h2_background_ppm"))
    # ---- methods
    chk(r"; [[a]] supported genomes use the transaldolase route", a=lambda d: d.aud["pathway_audit"]["transaldolase_route_without_sbpase"])
    chk(r"at least [[a]] complete and under [[b]] contaminated", n=4,
        a=lambda d: d.cl("M5", r"at least (\d+) percent"), b=lambda d: d.cl("M5", r"below (\d+) percent"))
    chk(r"Increasing the resolution from [[a]] to [[b]] substeps per day changes reference-schedule uptake by at most [[c]]",
        a=OneOf(lambda d: set(d.aud["numerical_convergence"][1]["h2_uptake_by_steps"])),
        b=OneOf(lambda d: set(d.aud["numerical_convergence"][1]["h2_uptake_by_steps"])), c=lambda d: d.conv_max_rel_pct())
    chk(r"The schedule comparison crosses $b\in\{[[a]],[[b]]\}$, $\psi_d\in\{-[[c]],-[[d]]\}$ MPa, $a\in\{[[e]],[[f]]\}$ and kinetic multipliers $\{[[g]],[[h]],[[i]]\}$",
        a=OneOf(lambda d: set(d.tvt.retention_b)), b=OneOf(lambda d: set(d.tvt.retention_b)),
        c=OneOf(lambda d: set(-d.tvt.dry_threshold_mpa)), d=OneOf(lambda d: set(-d.tvt.dry_threshold_mpa)),
        e=OneOf(lambda d: set(d.tvt.activation_shape)), f=OneOf(lambda d: set(d.tvt.activation_shape)),
        g=OneOf(lambda d: set(d.tvt.k_h2_s / 1e-3)), h=OneOf(lambda d: set(d.tvt.k_h2_s / 1e-3)), i=OneOf(lambda d: set(d.tvt.k_h2_s / 1e-3)))
    chk(r"The schedules use a [[a]]-day horizon, initial water [[b]] mm, temperature $[[c]] ^\circ$C and evaporation [[e]] mm day$^{-1}$",
        a=lambda d: _src_num(d, "analyse.py", r"for day in range\((\d+)\)"),
        b=lambda d: _src_num(d, "analyse.py", r"State\(([\d.]+)\), s\[\"forcing\"\]"),
        c=lambda d: _src_num(d, "analyse.py", r"\"temp_c\": ([\d.]+)"),
        e=lambda d: _src_num(d, "analyse.py", r"\"evaporation_mm\": ([\d.]+)"))
    chk(r"Three schedules add [[a]] mm as one pulse, four pulses or daily pulses", a=_tw)
    chk(r"reproduces the printed percentages to within [[a]] percentage points",
        a=lambda d: d.v7["inoculated_alfalfa_salinity"]["digitisation_error"]["relative"] * 100)
    chk(r"Each of the [[a]] questions is a set of composed chains evaluated against a [[b]]-day baseline in which a single rain event falls on the first day",
        a=nq, b=_days)
    chk(r"with initial water storage of [[a]] mm, and samples the process parameters and chain constants",
        a=lambda d: d.v7["drip_vs_flood"]["baseline"]["initial_water_mm"])
    chk(r"irrigation intervals of [[a]], [[b]] and [[c]] days",
        a=OneOf(lambda d: {l["x"] for l in d.v8_q["drip-or-flood"]["series"][0]["levels"]}),
        b=OneOf(lambda d: {l["x"] for l in d.v8_q["drip-or-flood"]["series"][0]["levels"]}),
        c=OneOf(lambda d: {l["x"] for l in d.v8_q["drip-or-flood"]["series"][0]["levels"]}))
    chk(r"follow log-uniform distributions on $[[[a]],[[b]]]$ s$^{-1}$ around $[[c]]$ s$^{-1}$; $\psi_e$ and $\psi_w$ follow log-uniform distributions on magnitude over $[-[[e]],-[[f]]]$ and $[-[[g]],-[[h]]]$ MPa; $Q_{10}$ is uniform on $[[[i]],[[j]]]$; $a_0$ is log-uniform over the range of Table",
        a=lambda d: d.v8_param("k_h2_s", "low"), b=lambda d: d.v8_param("k_h2_s", "high"), c=lambda d: d.v8_param("k_h2_s", "value"),
        e=lambda d: -d.v8_param("psi_entry_mpa", "low"), f=lambda d: -d.v8_param("psi_entry_mpa", "high"),
        g=lambda d: -d.v8_param("wet_activation_mpa", "low"), h=lambda d: -d.v8_param("wet_activation_mpa", "high"),
        i=lambda d: d.v8_param("q10", "low"), j=lambda d: d.v8_param("q10", "high"))
    chk(r"; and $b\in[[[k]],[[l]]]$, $\psi_d\in[-[[m]],-[[w]]]$ MPa, $a\in[[[o]],[[p]]]$, $D_{\mathrm{H_2}}$, $D_{\mathrm{CO}}$, $d\in[[[q]],[[r]]]$ day$^{-1}$, $f\in[[[s]],[[t]]]$, $\phi\in[[[u]],[[v]]]$ and $W_c$ are triangular around their contract defaults",
        k=lambda d: d.v8_param("retention_b", "low"), l=lambda d: d.v8_param("retention_b", "high"),
        m=lambda d: -d.v8_param("dry_threshold_mpa", "low"), w=lambda d: -d.v8_param("dry_threshold_mpa", "high"),
        o=lambda d: d.v8_param("activation_shape", "low"), p=lambda d: d.v8_param("activation_shape", "high"),
        q=lambda d: d.v8_param("drainage_fraction_day", "low"), r=lambda d: d.v8_param("drainage_fraction_day", "high"),
        s=lambda d: d.v8_param("field_capacity_fraction", "low"), t=lambda d: d.v8_param("field_capacity_fraction", "high"),
        u=lambda d: d.v8_param("porosity", "low"), v=lambda d: d.v8_param("porosity", "high"))
    allow(r"generates $N(d+[[a]]+g)$ runs per level", "definition: the two base matrices A and B of the Saltelli design (src/eq_biodt/v03/uq.py design)")
    chk(r"with [[a]] percentile-bootstrap draws (95% intervals; seed derived from the question, series and level)",
        a=lambda d: int(re.search(r"boot:\s*int\s*=\s*(\d+)", d.src["src/eq_biodt/v03/uq.py"]).group(1)))
    chk(r"When fewer than [[a]] of draws violate a validity or osmotic domain, quantiles and indices are computed on admitted draws and the refusal fraction is reported; when at least [[b]] are refused",
        a=lambda d: d.v8_q["hotter"]["methods"]["admissibility"]["refusal_threshold_fraction"] * 100,
        b=lambda d: d.v8_q["hotter"]["methods"]["admissibility"]["refusal_threshold_fraction"] * 100)
    chk(r"and the [[a]] questions can be explored interactively", a=nq)


def build_allow_restructured():
    thr = lambda d: "frac_neg >= 0.95" in d.src["reproducibility/v08/paper_figures.py"] and "frac_pos >= 0.95" in d.src["reproducibility/v08/paper_figures.py"] \
        or "fn >= 0.95" in d.src["reproducibility/v08/paper_figures.py"]
    allow(r"\setcounter{table}{[[a]]}", "LaTeX counter reset, not a quantity")
    allow("the intervention by Rule [[a]].", "name of do-calculus rule 3, not a quantity")
    allow("We digitised Fig. [[a]] of de Z", "figure number in the cited article, see data/external/de_zelicourt_2018/fig1_digitised.json",
          lambda d: "Fig 1" in d.v7_fig1["source"])
    allow("group total-order index of at least [[a]]", "threshold of the count UQHeadlinesAssumGeEightyFive, defined in reproducibility/v08/paper_numbers.py",
          lambda d: "0.85" in d.src["reproducibility/v08/paper_numbers.py"])
    allow("exact zero with interval $[[[a]],[[b]]]$ and deduced provenance", "definition: closed deductive gate returns exact zero [0, 0] (see src/eq_biodt/v03/uq.py)")




# ----------------------------------------------------------------------------------------------- registry, supplement
def _axis(d, exp, key):
    return {l["action"][key] for l in d.v7[exp]["levels"] if key in l["action"]}


def _pc(d, exp, **kw):
    return d.v7_lvl(exp, **kw)["difference_vs_baseline"]["h2_uptake_mol_m2"]["percent"]


def build_registry_supplement():
    """Numbers of the supplementary information, tied to generated outputs."""
    A = lambda d: d.v7["inoculated_alfalfa_salinity"]
    nq = lambda d: len(d.v8_idx["questions"])
    # ---- genome evidence and compartments
    chk("A screen for Rubisco alone admits [[a]] MAGs, and Rubisco together with phosphoribulokinase admits [[b]].",
        a=lambda d: d.ont["entailed_class_counts"]["RuBisCOMAG"], b=lambda d: d.ont["entailed_class_counts"]["RuBisCOPRKMAG"])
    chk("Shallow subsurface soil exceeds root-adjacent soil by [[a]] percentage points across [[b]] matched groups, with a site-bootstrap 95% interval of [[c]]--[[d]] points",
        a=lambda d: d.aud_contrast("cbb_all_steps_detected_share_mapped", "Deep minus PlantRoot")["mean_difference_percentage_points"],
        b=lambda d: d.aud_contrast("cbb_all_steps_detected_share_mapped", "Deep minus PlantRoot")["matched_site_campaigns"],
        c=lambda d: d.aud_contrast("cbb_all_steps_detected_share_mapped", "Deep minus PlantRoot")["site_bootstrap_95_percentile"][0],
        d=lambda d: d.aud_contrast("cbb_all_steps_detected_share_mapped", "Deep minus PlantRoot")["site_bootstrap_95_percentile"][1])
    # ---- invariance, versions and schedules
    chk(r"After a [[a]] mm pulse, $\mathrm{do}(\psi=-[[b]] \mathrm{MPa})$ is realized by", a=_tw, b=lambda d: abs(d.vr["targets"][0]["psi_mpa"]))
    chk("At $-[[a]]$ MPa, where both versions are valid", a=lambda d: abs(d.vr["targets"][1]["psi_mpa"]))
    chk("Adding [[a]] mm of water therefore names several interventions", a=_tw)
    chk("which is set to [[a]] m$^2$ for each wetting schedule", a=lambda d: _src_num(d, "analyse.py", r"0\. if n == 0 else ([\d.]+)"))
    # ---- composition: overview and registry
    chk(r"The composition runner evaluates [[a]] management what-if chains against the [[b]]-day single-pulse rain baseline ([[c]] mm rain on day [[e]], initial water storage [[f]] mm, soil temperature $[[g]] ^\circ$C, potential evaporation [[h]] mm day$^{-1}$; reference uptake [[i]] $\mu$mol H$_2$ m$^{-2}$ and [[j]] $\mu$mol CO m$^{-2}$)",
        a=lambda d: len(d.v7_sum["experiments"]), b=_days, c=_tw, e=lambda d: 0,
        f=lambda d: d.v7["drip_vs_flood"]["baseline"]["initial_water_mm"],
        g=lambda d: _src_num(d, "analyse.py", r"\"temp_c\": ([\d.]+)"), h=lambda d: _src_num(d, "analyse.py", r"\"evaporation_mm\": ([\d.]+)"),
        i=lambda d: d.v7["drip_vs_flood"]["levels"][0]["twin_baseline"]["h2_uptake_mol_m2"] * UM,
        j=lambda d: d.v7["drip_vs_flood"]["levels"][0]["twin_baseline"]["co_uptake_mol_m2"] * UM)
    chk("summarize all [[a]] experiments with their one-at-a-time envelopes", a=lambda d: len(d.v7_sum["experiments"]))
    chk("Summary of the [[a]] management what-if compositions on the [[b]]-day single-pulse reference baseline",
        a=lambda d: len(d.v7_sum["experiments"]), b=_days)
    chk("Small-multiples summary of the [[a]] management what-if compositions on the [[b]]-day single-pulse reference baseline",
        a=lambda d: len(d.v7_sum["experiments"]), b=_days)
    chk("All [[a]] external constants used in the composition layer are recorded in a registry",
        a=lambda d: len(d.v7_reg))
    chk("for the background hydrogen mixing ratio ([[a]] ppm) was corrected to", a=lambda d: d.v7_const("h2_background_ppm"))
    chk("The tomato salinity slope was re-centred to [[a]] dS$^{-1}$ m with bounds [[b]] to [[c]] dS$^{-1}$ m",
        a=lambda d: d.v7_const("mh_tomato_slope_pct_per_dS_m"), b=lambda d: d.v7_const("mh_tomato_slope_pct_per_dS_m", "low"),
        c=lambda d: d.v7_const("mh_tomato_slope_pct_per_dS_m", "high"))
    chk("slopes of alfalfa ([[a]] dS$^{-1}$ m), date palm ([[b]] dS$^{-1}$ m) and barley ([[c]] dS$^{-1}$ m)",
        a=lambda d: d.v7_const("mh_alfalfa_slope_pct_per_dS_m"), b=lambda d: d.v7_const("mh_date_palm_slope_pct_per_dS_m"),
        c=lambda d: d.v7_const("mh_barley_slope_pct_per_dS_m"))
    chk("The low and high bounds of the leaching concentration factor (central [[a]]) were set to [[b]] and [[c]] from the concentration factors for [[e]] and [[f]] leaching fractions",
        a=lambda d: d.v7_const("fao29_ece_per_ecw"), b=lambda d: d.v7_const("fao29_ece_per_ecw", "low"),
        c=lambda d: d.v7_const("fao29_ece_per_ecw", "high"), e=lambda d: 30, f=lambda d: 10)
    chk("The upper bound of the evaporation scaling per degree (central [[a]] $^\\circ$C$^{-1}$) was adjusted to [[b]] $^\\circ$C$^{-1}$ to match",
        a=lambda d: d.v7_const("evap_scaling_per_c"), b=lambda d: d.v7_const("evap_scaling_per_c", "high"))
    chk("The citation for the mulch evaporation reduction ([[a]]) was corrected to", a=lambda d: d.v7_const("mulch_evap_reduction_frac"))
    # ---- composition: chain specifications
    chk("add a generic crop water demand ([[a]] mm day$^{-1}$)", a=lambda d: d.v7_const("crop_etc_mm_per_day"))
    chk("across irrigation conductivities of [[a]], [[b]], [[c]] and [[e]] dS m$^{-1}$. Downstream",
        a=OneOf(lambda d: _axis(d, "brackish_irrigation", "ec_w_dS_m")), b=OneOf(lambda d: _axis(d, "brackish_irrigation", "ec_w_dS_m")),
        c=OneOf(lambda d: _axis(d, "brackish_irrigation", "ec_w_dS_m")), e=OneOf(lambda d: _axis(d, "brackish_irrigation", "ec_w_dS_m")))
    chk("The high-salinity constant-envelope runs at [[a]] dS m$^{-1}$ exceed the [[b]] mol L$^{-1}$ dilute osmotic domain",
        a=lambda d: d.v7_lvl("brackish_irrigation", ec_w_dS_m=8)["action"]["ec_w_dS_m"], b=lambda d: d.defaults["osmotic_domain_mol_l"])
    chk("across mulch fractions of [[a]], [[b]] and [[c]] and shade levels of [[e]], [[f]] and [[g]]; full mulch with shade increases [[h]]-day hydrogen uptake by [[i]] ($[[j]]$ to [[k]])",
        a=OneOf(lambda d: _axis(d, "mulch_shade", "mulch_cover_fraction")), b=OneOf(lambda d: _axis(d, "mulch_shade", "mulch_cover_fraction")),
        c=OneOf(lambda d: _axis(d, "mulch_shade", "mulch_cover_fraction")),
        e=OneOf(lambda d: _axis(d, "mulch_shade", "shade_net_cover_fraction")), f=OneOf(lambda d: _axis(d, "mulch_shade", "shade_net_cover_fraction")),
        g=OneOf(lambda d: _axis(d, "mulch_shade", "shade_net_cover_fraction")), h=lambda d: d.v7["mulch_shade"]["baseline"]["period_days"],
        i=lambda d: _pc(d, "mulch_shade", mulch_cover_fraction=1, shade_net_cover_fraction=1)["value"],
        j=lambda d: _pc(d, "mulch_shade", mulch_cover_fraction=1, shade_net_cover_fraction=1)["low"],
        k=lambda d: _pc(d, "mulch_shade", mulch_cover_fraction=1, shade_net_cover_fraction=1)["high"])
    chk("an upstream model adds [[a]] to soil porosity per percentage point w/w across [[b]], [[c]], [[e]] and [[f]] biochar, which raises $\\phi$ from [[g]] to [[h]] at [[i]] w/w",
        a=lambda d: d.v7_const("biochar_porosity_increase_per_pct"),
        b=OneOf(lambda d: _axis(d, "biochar", "biochar_dose_pct_w_w")), c=OneOf(lambda d: _axis(d, "biochar", "biochar_dose_pct_w_w")),
        e=OneOf(lambda d: _axis(d, "biochar", "biochar_dose_pct_w_w")), f=OneOf(lambda d: _axis(d, "biochar", "biochar_dose_pct_w_w")),
        g=lambda d: d.defaults["porosity"], h=lambda d: d.v7_lvl("biochar", biochar_dose_pct_w_w=5)["upstream"]["biochar_porosity"]["porosity"]["value"],
        i=lambda d: d.v7_lvl("biochar", biochar_dose_pct_w_w=5)["action"]["biochar_dose_pct_w_w"])
    chk("a non-carrier MAG at shares of [[a]], [[b]] and [[c]] into a sample",
        a=OneOf(lambda d: {s * 100 for s in _axis(d, "inoculation", "inoculum_share")}), b=OneOf(lambda d: {s * 100 for s in _axis(d, "inoculation", "inoculum_share")}),
        c=OneOf(lambda d: {s * 100 for s in _axis(d, "inoculation", "inoculum_share")}))
    chk("uses the stoichiometry of [[a]]/[[b]] mol CO$_2$ per mol H$_2$ of Bongers", a=lambda d: 1, b=lambda d: 1.0 / d.v7_const("knallgas_co2_per_h2"))
    chk("across [[a]], [[b]], [[c]] and [[e]] times the [[f]] ppm background",
        a=OneOf(lambda d: _axis(d, "h2_leakage", "h2_multiplier")), b=OneOf(lambda d: _axis(d, "h2_leakage", "h2_multiplier")),
        c=OneOf(lambda d: _axis(d, "h2_leakage", "h2_multiplier")), e=OneOf(lambda d: _axis(d, "h2_leakage", "h2_multiplier")),
        f=lambda d: d.v7_const("h2_background_ppm"))
    chk("increases bulk density from [[a]] g cm$^{-3}$ toward an asymptotic increment of [[b]] g cm$^{-3}$ across [[c]], [[e]], [[f]] and [[g]] vehicle passes",
        a=lambda d: (1.0 - d.defaults["porosity"]) * d.v7_const("particle_density_g_cm3"), b=lambda d: d.v7_const("offroad_bd_max_increase_g_cm3"),
        c=OneOf(lambda d: _axis(d, "compaction", "offroad_passes")), e=OneOf(lambda d: _axis(d, "compaction", "offroad_passes")),
        f=OneOf(lambda d: _axis(d, "compaction", "offroad_passes")), g=OneOf(lambda d: _axis(d, "compaction", "offroad_passes")))
    chk("at a quartz particle density of [[a]] g cm$^{-3}$", a=lambda d: d.v7_const("particle_density_g_cm3"))
    chk("crosses air warming offsets of [[a]], [[b]], [[c]] and [[e]] $^\\circ$C with rainfall scaling of $[[f]]$, [[g]] and $+[[h]]$, and scales potential evaporation by [[i]] $^\\circ$C$^{-1}$",
        a=OneOf(lambda d: _axis(d, "warming", "warming_c")), b=OneOf(lambda d: _axis(d, "warming", "warming_c")),
        c=OneOf(lambda d: _axis(d, "warming", "warming_c")), e=OneOf(lambda d: _axis(d, "warming", "warming_c")),
        f=OneOf(lambda d: {r * 100 for r in _axis(d, "warming", "rain_change_frac")}), g=OneOf(lambda d: {r * 100 for r in _axis(d, "warming", "rain_change_frac")}),
        h=OneOf(lambda d: {r * 100 for r in _axis(d, "warming", "rain_change_frac")}), i=lambda d: d.v7_const("evap_scaling_per_c") * 100)
    chk("across irrigation conductivities of [[a]], [[b]], [[c]], [[e]], [[f]], [[g]] and [[h]] dS m$^{-1}$.",
        a=OneOf(lambda d: _axis(d, "inoculated_alfalfa_salinity", "ec_w_dS_m")), b=OneOf(lambda d: _axis(d, "inoculated_alfalfa_salinity", "ec_w_dS_m")),
        c=OneOf(lambda d: _axis(d, "inoculated_alfalfa_salinity", "ec_w_dS_m")), e=OneOf(lambda d: _axis(d, "inoculated_alfalfa_salinity", "ec_w_dS_m")),
        f=OneOf(lambda d: _axis(d, "inoculated_alfalfa_salinity", "ec_w_dS_m")), g=OneOf(lambda d: _axis(d, "inoculated_alfalfa_salinity", "ec_w_dS_m")),
        h=OneOf(lambda d: _axis(d, "inoculated_alfalfa_salinity", "ec_w_dS_m")))
    # ---- composition: one-at-a-time results
    chk("Adding irrigation water ([[a]] mm day$^{-1}$ seasonal demand)", a=lambda d: d.v7_const("crop_etc_mm_per_day"))
    chk("daily drip irrigation changes [[a]]-day hydrogen uptake by $[[b]]$ (one-at-a-time constant envelope $[[c]]$ to $[[e]]$), compared with $[[f]]$ for [[g]]-day pulses and $[[h]]$ for [[i]]-day flood pulses",
        a=_days, b=lambda d: _pc(d, "drip_vs_flood", irrigation_interval_days=1)["value"],
        c=lambda d: _pc(d, "drip_vs_flood", irrigation_interval_days=1)["low"], e=lambda d: _pc(d, "drip_vs_flood", irrigation_interval_days=1)["high"],
        f=lambda d: _pc(d, "drip_vs_flood", irrigation_interval_days=3)["value"], g=lambda d: d.v7_lvl("drip_vs_flood", irrigation_interval_days=3)["action"]["irrigation_interval_days"],
        h=lambda d: _pc(d, "drip_vs_flood", irrigation_interval_days=10)["value"], i=lambda d: d.v7_lvl("drip_vs_flood", irrigation_interval_days=10)["action"]["irrigation_interval_days"])
    chk("full organic mulch changes [[a]]-day hydrogen uptake by [[b]], solar-panel cover with [[c]]-day washing by [[e]], cloud seeding (+[[f]] rain on rain days) by [[g]], +[[h]] $^\\circ$C warming at unchanged rainfall by [[i]], shade-net cooling ($-[[j]] ^\\circ$C) by $[[k]]$, [[l]] w/w biochar by $[[m]]$ and [[o]] off-road vehicle passes by $[[p]]$",
        a=lambda d: d.v7["mulch_shade"]["baseline"]["period_days"], b=lambda d: d.v7_head("mulch_shade")["value"],
        c=lambda d: d.v7_const("panel_wash_interval_days"), e=lambda d: d.v7_head("solar_park")["value"],
        f=lambda d: d.v7_const("cloud_seeding_rain_increase_frac") * 100, g=lambda d: d.v7_head("cloud_seeding")["value"],
        h=lambda d: d.v7_lvl("warming", warming_c=4, rain_change_frac=0.0)["action"]["warming_c"], i=lambda d: d.v7_head("warming")["value"],
        j=lambda d: d.v7_const("shade_net_soil_temp_reduction_c"),
        k=lambda d: _pc(d, "mulch_shade", mulch_cover_fraction=0, shade_net_cover_fraction=1)["value"],
        l=lambda d: d.v7_lvl("biochar", biochar_dose_pct_w_w=5)["action"]["biochar_dose_pct_w_w"], m=lambda d: d.v7_head("biochar")["value"],
        o=lambda d: d.v7_lvl("compaction", offroad_passes=50)["action"]["offroad_passes"], p=lambda d: d.v7_head("compaction")["value"])
    chk("Perturbing atmospheric hydrogen above the [[a]] ppm background scales the [[b]]-day soil hydrogen sink linearly across [[c]], [[e]] and [[f]] times background (+[[g]], +[[h]] and +[[i]] uptake, reaching [[j]] $\\mu$mol m$^{-2}$ at [[k]] ppm), because first-order reaction--diffusion is proportional to surface concentration. Peak oxygen demand reaches only [[l]] of diffusive oxygen supply, which leaves oxygen unlimiting and CO uptake unchanged at [[m]] $\\mu$mol m$^{-2}$",
        a=lambda d: d.v7_const("h2_background_ppm"), b=lambda d: d.v7["h2_leakage"]["baseline"]["period_days"],
        c=lambda d: d.v7_lvl("h2_leakage", h2_multiplier=1.5)["action"]["h2_multiplier"], e=lambda d: d.v7_lvl("h2_leakage", h2_multiplier=2)["action"]["h2_multiplier"],
        f=lambda d: d.v7_lvl("h2_leakage", h2_multiplier=10)["action"]["h2_multiplier"],
        g=lambda d: _pc(d, "h2_leakage", h2_multiplier=1.5)["value"], h=lambda d: _pc(d, "h2_leakage", h2_multiplier=2)["value"],
        i=lambda d: _pc(d, "h2_leakage", h2_multiplier=10)["value"],
        j=lambda d: d.v7_lvl("h2_leakage", h2_multiplier=10)["twin"]["h2_uptake_mol_m2"]["value"] * UM,
        k=lambda d: d.v7_lvl("h2_leakage", h2_multiplier=10)["upstream_ppm"]["value"],
        l=lambda d: d.v7_lvl("h2_leakage", h2_multiplier=10)["oxygen_used_over_supply_max"] * 100,
        m=lambda d: d.v7_lvl("h2_leakage", h2_multiplier=10)["twin"]["co_uptake_mol_m2"]["value"] * UM)
    chk("knallgas CBB stoichiometry ([[a]]/[[b]] mol CO$_2$ per mol H$_2$) under the deductive gate gives an annualised gross carbon fixation at the culture yield in the sample with the highest autotroph share ([[c]] autotroph share) of [[e]] g C m$^{-2}$ yr$^{-1}$ (envelope [[f]] to [[g]] g C m$^{-2}$ yr$^{-1}$; [[h]] $\\mu$mol CO$_2$ m$^{-2}$ over [[i]] days), equivalent to [[j]] of a [[k]] g C m$^{-2}$ yr$^{-1}$ dryland biocrust reference flux",
        a=lambda d: 1, b=lambda d: 1.0 / d.v7_const("knallgas_co2_per_h2"),
        c=lambda d: d.v7_lvl("carbon_fixation_bound", sample="F14Dr1", scenario="baseline (12 mm pulse)")["h2_autotroph_share"] * 100,
        e=lambda d: d.v7_head("carbon_fixation_bound")["value"] / 1e6, f=lambda d: d.v7_head("carbon_fixation_bound")["low"] / 1e6,
        g=lambda d: d.v7_head("carbon_fixation_bound")["high"] / 1e6,
        h=lambda d: d.v7_lvl("carbon_fixation_bound", sample="F14Dr1", scenario="baseline (12 mm pulse)")["co2_fixed_upper_bound"]["per_period_umol_m2"]["value"],
        i=lambda d: d.v7["carbon_fixation_bound"]["baseline"]["period_days"],
        j=lambda d: d.v7_lvl("carbon_fixation_bound", sample="F14Dr1", scenario="baseline (12 mm pulse)")["bound_over_context"] * 100,
        k=lambda d: d.v7_const("biocrust_net_c_fixation_g_c_m2_yr"))
    chk("In a sample with [[a]] mapped CO-carrier share, evaluated at the lower end of its unresolved CO gate ([[b]] $\\mu$mol m$^{-2}$ uptake), introducing a CO-carrier MAG at [[c]], [[e]] or [[f]] share opens the gate and increases [[g]]-day CO uptake to [[h]] $\\mu$mol m$^{-2}$ under gate coupling, or to [[i]], [[j]] and [[k]] $\\mu$mol m$^{-2}$ under proportional coupling",
        a=lambda d: float(d.ps[d.ps["sample"] == "51PRr3"].q_co.iloc[0]) * 100, b=lambda d: d.v7["inoculation"]["gate"]["co_uptake_before_umol_m2"],
        c=lambda d: d.v7_lvl("inoculation", sample="51PRr3", coupling="gate", share=0.001)["share"] * 100,
        e=lambda d: d.v7_lvl("inoculation", sample="51PRr3", coupling="gate", share=0.01)["share"] * 100,
        f=lambda d: d.v7_lvl("inoculation", sample="51PRr3", coupling="gate", share=0.05)["share"] * 100,
        g=lambda d: d.v7["inoculation"]["baseline"]["period_days"], h=lambda d: d.v7["inoculation"]["gate"]["co_uptake_after_umol_m2"],
        i=lambda d: d.v7_lvl("inoculation", sample="51PRr3", coupling="proportional", share=0.001, mag_id="11Dr3__single_SemiBin_57")["twin"]["co_uptake_mol_m2"]["value"] * UM,
        j=lambda d: d.v7_lvl("inoculation", sample="51PRr3", coupling="proportional", share=0.01, mag_id="11Dr3__single_SemiBin_57")["twin"]["co_uptake_mol_m2"]["value"] * UM,
        k=lambda d: d.v7_lvl("inoculation", sample="51PRr3", coupling="proportional", share=0.05, mag_id="11Dr3__single_SemiBin_57")["twin"]["co_uptake_mol_m2"]["value"] * UM)
    chk("keeps CO uptake at [[a]] $\\mu$mol m$^{-2}$. Introducing the CO carrier into a sample whose gate is already open ([[b]] initial share) gives [[c]] change under gate coupling and raises proportional CO uptake from [[e]] to [[f]], [[g]] and [[h]] $\\mu$mol m$^{-2}$ across the same shares",
        a=lambda d: d.v7["inoculation"]["gate"]["negative_control_co_change_gate_umol_m2"],
        b=lambda d: float(d.ps[d.ps["sample"] == "V53PRr2"].q_co.iloc[0]) * 100, c=lambda d: d.v7["inoculation"]["gate"]["open_sample_co_change_gate_umol_m2"],
        e=lambda d: d.v7_lvl("inoculation", sample="V53PRr2", coupling="proportional", share=0.001)["difference_vs_baseline"]["co_uptake_mol_m2"]["baseline"] * UM,
        f=lambda d: d.v7_lvl("inoculation", sample="V53PRr2", coupling="proportional", share=0.001)["twin"]["co_uptake_mol_m2"]["value"] * UM,
        g=lambda d: d.v7_lvl("inoculation", sample="V53PRr2", coupling="proportional", share=0.01)["twin"]["co_uptake_mol_m2"]["value"] * UM,
        h=lambda d: d.v7_lvl("inoculation", sample="V53PRr2", coupling="proportional", share=0.05)["twin"]["co_uptake_mol_m2"]["value"] * UM)
    # ---- composition: Hada Al-Sham
    chk("Hada Al-Sham alfalfa field trial irrigated at [[a]] and [[b]] dS m$^{-1}$",
        a=lambda d: d.v7_const("sa187_ecw_low_dS_m"), b=lambda d: d.v7_const("sa187_ecw_high_dS_m"))
    chk("With the fitted fresh-weight leaching factor and the [[a]] ([[b]] to [[c]]) SA187 yield multiplier, the predicted inoculated relative yield at [[e]] dS m$^{-1}$ is [[f]] (one-at-a-time envelope [[g]] to [[h]]). A single trial at two salinities identifies the SA187 benefit only as a constant multiplier across the tested [[i]] to [[j]] dS m$^{-1}$ range",
        a=lambda d: d.v7_const("sa187_benefit_b") * 100, b=lambda d: d.v7_const("sa187_benefit_b", "low") * 100,
        c=lambda d: d.v7_const("sa187_benefit_b", "high") * 100, e=lambda d: d.v7_const("sa187_ecw_high_dS_m"),
        f=lambda d: d.v7_head("inoculated_alfalfa_salinity")["value"], g=lambda d: d.v7_head("inoculated_alfalfa_salinity")["low"],
        h=lambda d: d.v7_head("inoculated_alfalfa_salinity")["high"], i=lambda d: d.v7_const("sa187_ecw_low_dS_m"),
        j=lambda d: d.v7_const("sa187_ecw_high_dS_m"))
    # ---- uncertainty quantification
    chk("evaluate [[a]] management and community questions across [[b]] scenario levels and [[c]] output series", a=nq,
        b=lambda d: d.v8_total_levels(), c=lambda d: d.v8_total_outputs())
    chk("[[a]] constants in total, each assigned a triangular distribution", a=lambda d: len(d.v7_reg))
    # ---- Hada Al-Sham digitisation and salinity models (copied from the earlier composition text, unchanged numbers)
    chk("In each panel, the digitiser detects the horizontal y-axis tick marks from [[a]] to [[b]] t ha$^{-1}$ (step [[c]] t ha$^{-1}$) at pixel column $x=[[e]]$ and fits a linear pixel-to-yield calibration by ordinary least squares, with a maximum calibration residual of [[f]] t ha$^{-1}$ in the low-salinity panel and [[g]] t ha$^{-1}$ in the high-salinity panel",
            a=lambda d: 0,
            b=lambda d: 14,
            c=lambda d: 2,
            e=lambda d: int(re.search(r"x=(\d+)", d.v7_fig1["method"]).group(1)),
            f=lambda d: d.v7_fig1["values"]["low_3.12/calibration_max_residual_t_ha"],
            g=lambda d: d.v7_fig1["values"]["high_7.81/calibration_max_residual_t_ha"])
    chk("Model A uses the standard fixed leaching factor $\\mathrm{EC_e}=[[a]] \\mathrm{EC_w}$ (range [[b]] to [[c]] across [[e]] to [[f]] leaching fractions). At [[g]] and [[h]] dS m$^{-1}$, implied $\\mathrm{EC_e}$ is [[i]] and [[j]] dS m$^{-1}$, predicting a mock high-to-low yield ratio of [[k]] ([[l]] to [[m]]; gap $[[o]]$ fresh and $[[p]]$ dry) and an inoculated relative yield at [[q]] dS m$^{-1}$ of [[r]] ([[s]] to [[t]])",
            a=lambda d: d.v7_const("fao29_ece_per_ecw"),
            b=lambda d: d.v7_const("fao29_ece_per_ecw", "low"),
            c=lambda d: d.v7_const("fao29_ece_per_ecw", "high"),
            e=lambda d: 30,
            f=lambda d: 10,
            g=lambda d: d.v7_const("sa187_ecw_low_dS_m"),
            h=lambda d: d.v7_const("sa187_ecw_high_dS_m"),
            i=lambda d: d.v7["inoculated_alfalfa_salinity"]["fitted_leaching"]["comparison_with_measured_soil_ec"]["A_1.5x3.12"],
            j=lambda d: d.v7_const("fao29_ece_per_ecw") * d.v7_const("sa187_ecw_high_dS_m"),
            k=lambda d: d.v7["inoculated_alfalfa_salinity"]["validation_mock_ratio"]["A_fao_fixed_leaching"]["predicted_ratio"]["value"],
            l=lambda d: d.v7["inoculated_alfalfa_salinity"]["validation_mock_ratio"]["A_fao_fixed_leaching"]["predicted_ratio"]["low"],
            m=lambda d: d.v7["inoculated_alfalfa_salinity"]["validation_mock_ratio"]["A_fao_fixed_leaching"]["predicted_ratio"]["high"],
            o=lambda d: d.v7["inoculated_alfalfa_salinity"]["validation_mock_ratio"]["A_fao_fixed_leaching"]["gap_to_observed_fresh"],
            p=lambda d: d.v7["inoculated_alfalfa_salinity"]["validation_mock_ratio"]["A_fao_fixed_leaching"]["gap_to_observed_dry"],
            q=lambda d: d.v7_const("sa187_ecw_high_dS_m"),
            r=lambda d: d.v7["inoculated_alfalfa_salinity"]["headline_other_models"]["A_fao_fixed_leaching"]["value"],
            s=lambda d: d.v7["inoculated_alfalfa_salinity"]["headline_other_models"]["A_fao_fixed_leaching"]["low"],
            t=lambda d: d.v7["inoculated_alfalfa_salinity"]["headline_other_models"]["A_fao_fixed_leaching"]["high"])
    chk("Model C fits $f$ in $\\mathrm{EC_e}=f \\mathrm{EC_w}$ so that the Maas--Hoffman mock yield ratio between [[a]] and [[b]] dS m$^{-1}$ matches the digitised first-season mock ratio, yielding $f=[[c]]$ ([[e]] to [[f]]) for fresh weight and $f=[[g]]$ ([[h]] to [[i]]) for dry biomass. At $\\mathrm{EC_w}=[[j]]$ dS m$^{-1}$, these fitted factors imply root-zone $\\mathrm{EC_e}=[[k]]$ dS m$^{-1}$ ([[l]] to [[m]] dS m$^{-1}$, fresh) and $[[o]]$ dS m$^{-1}$ ([[p]] to [[q]] dS m$^{-1}$, dry), which is compatible with the soil conductivity of [[r]] dS m$^{-1}$ that the trial reports as a descriptor of the site, and predict inoculated relative yields at [[s]] dS m$^{-1}$ of [[t]] ([[u]] to [[v]]) for fresh weight and [[w]] ([[x]] to [[y]]) for dry biomass",
            a=lambda d: d.v7_const("sa187_ecw_high_dS_m"),
            b=lambda d: d.v7_const("sa187_ecw_low_dS_m"),
            c=lambda d: d.v7["inoculated_alfalfa_salinity"]["fitted_leaching"]["fresh"]["f_central"],
            e=lambda d: d.v7["inoculated_alfalfa_salinity"]["fitted_leaching"]["fresh"]["f_range_from_digitisation_error"][0],
            f=lambda d: d.v7["inoculated_alfalfa_salinity"]["fitted_leaching"]["fresh"]["f_range_from_digitisation_error"][1],
            g=lambda d: d.v7["inoculated_alfalfa_salinity"]["fitted_leaching"]["dry"]["f_central"],
            h=lambda d: d.v7["inoculated_alfalfa_salinity"]["fitted_leaching"]["dry"]["f_range_from_digitisation_error"][0],
            i=lambda d: d.v7["inoculated_alfalfa_salinity"]["fitted_leaching"]["dry"]["f_range_from_digitisation_error"][1],
            j=lambda d: d.v7_const("sa187_ecw_low_dS_m"),
            k=lambda d: d.v7["inoculated_alfalfa_salinity"]["fitted_leaching"]["fresh"]["ece_at_3_12_dS_m"],
            l=lambda d: d.v7["inoculated_alfalfa_salinity"]["fitted_leaching"]["fresh"]["ece_at_3_12_range"][0],
            m=lambda d: d.v7["inoculated_alfalfa_salinity"]["fitted_leaching"]["fresh"]["ece_at_3_12_range"][1],
            o=lambda d: d.v7["inoculated_alfalfa_salinity"]["fitted_leaching"]["dry"]["ece_at_3_12_dS_m"],
            p=lambda d: d.v7["inoculated_alfalfa_salinity"]["fitted_leaching"]["dry"]["ece_at_3_12_range"][0],
            q=lambda d: d.v7["inoculated_alfalfa_salinity"]["fitted_leaching"]["dry"]["ece_at_3_12_range"][1],
            r=lambda d: d.v7_const("sa187_soil_ec_dS_m"),
            s=lambda d: d.v7_const("sa187_ecw_high_dS_m"),
            t=lambda d: d.v7_head("inoculated_alfalfa_salinity")["value"],
            u=lambda d: d.v7_head("inoculated_alfalfa_salinity")["low"],
            v=lambda d: d.v7_head("inoculated_alfalfa_salinity")["high"],
            w=lambda d: d.v7["inoculated_alfalfa_salinity"]["headline_other_models"]["C_fitted_dry"]["value"],
            x=lambda d: d.v7["inoculated_alfalfa_salinity"]["headline_other_models"]["C_fitted_dry"]["low"],
            y=lambda d: d.v7["inoculated_alfalfa_salinity"]["headline_other_models"]["C_fitted_dry"]["high"])


def build_registry_recovered():
    """Supplement sentences of v0.8 whose wording changed from twin to model (v0.9 second writing pass)."""
    chk("an assumed bulk density of [[a]] g cm$^{-3}$, the model instead", a=lambda d: d.ext["sonoran"]["lab_default_assumed_density_g_cm3"])
    chk("a generic crop water demand ([[a]] mm day$^{-1}$) and an irrigation schedule deliver equal seasonal water demand on [[b]]-, [[c]]- or [[e]]-day intervals on top of the [[f]] mm rain pulse, and the model integrates [[g]]-day hydrogen and CO uptake",
        a=lambda d: d.v7_const("crop_etc_mm_per_day"),
        b=OneOf(lambda d: _axis(d, "drip_vs_flood", "irrigation_interval_days")), c=OneOf(lambda d: _axis(d, "drip_vs_flood", "irrigation_interval_days")),
        e=OneOf(lambda d: _axis(d, "drip_vs_flood", "irrigation_interval_days")), f=_tw, g=_days)
    chk("In the carbon fixation experiment, model [[a]]-day hydrogen and CO uptake feed", a=lambda d: d.v7["carbon_fixation_bound"]["baseline"]["period_days"])
    chk("and [[a]]-day wash pulses across panel cover fractions of [[b]], [[c]] and [[e]] before the model runs",
        a=lambda d: d.v7_const("panel_wash_interval_days"),
        b=OneOf(lambda d: _axis(d, "solar_park", "panel_cover_fraction")), c=OneOf(lambda d: _axis(d, "solar_park", "panel_cover_fraction")),
        e=OneOf(lambda d: _axis(d, "solar_park", "panel_cover_fraction")))
    chk("Under daily brackish irrigation from [[a]] to [[b]] dS m$^{-1}$, model hydrogen uptake declines by [[c]] to [[e]] as accumulated salt lowers osmotic potential, and the high-salinity envelope runs at [[f]] dS m$^{-1}$ exceed the [[g]] mol L$^{-1}$ dilute domain. Downstream Maas--Hoffman relative yield at [[h]] dS m$^{-1}$ is [[i]] ([[j]] to [[k]]) for alfalfa, [[l]] for barley, [[m]] ([[o]] to [[p]]) for date palm and [[q]] ([[r]] to [[s]]) for tomato",
        a=lambda d: d.v7_lvl("brackish_irrigation", ec_w_dS_m=0.5)["action"]["ec_w_dS_m"], b=lambda d: d.v7_lvl("brackish_irrigation", ec_w_dS_m=8)["action"]["ec_w_dS_m"],
        c=lambda d: -_pc(d, "brackish_irrigation", ec_w_dS_m=0.5)["value"], e=lambda d: -_pc(d, "brackish_irrigation", ec_w_dS_m=8)["value"],
        f=lambda d: d.v7_lvl("brackish_irrigation", ec_w_dS_m=8)["action"]["ec_w_dS_m"], g=lambda d: d.defaults["osmotic_domain_mol_l"],
        h=lambda d: d.v7_lvl("brackish_irrigation", ec_w_dS_m=8)["action"]["ec_w_dS_m"],
        i=lambda d: d.v7_lvl("brackish_irrigation", ec_w_dS_m=8)["downstream"]["maas_hoffman_alfalfa"]["relative_yield_alfalfa"]["value"],
        j=lambda d: d.v7_lvl("brackish_irrigation", ec_w_dS_m=8)["downstream"]["maas_hoffman_alfalfa"]["relative_yield_alfalfa"]["low"],
        k=lambda d: d.v7_lvl("brackish_irrigation", ec_w_dS_m=8)["downstream"]["maas_hoffman_alfalfa"]["relative_yield_alfalfa"]["high"],
        l=lambda d: d.v7_lvl("brackish_irrigation", ec_w_dS_m=8)["downstream"]["maas_hoffman_barley"]["relative_yield_barley"]["value"],
        m=lambda d: d.v7_lvl("brackish_irrigation", ec_w_dS_m=8)["downstream"]["maas_hoffman_date_palm"]["relative_yield_date_palm"]["value"],
        o=lambda d: d.v7_lvl("brackish_irrigation", ec_w_dS_m=8)["downstream"]["maas_hoffman_date_palm"]["relative_yield_date_palm"]["low"],
        p=lambda d: d.v7_lvl("brackish_irrigation", ec_w_dS_m=8)["downstream"]["maas_hoffman_date_palm"]["relative_yield_date_palm"]["high"],
        q=lambda d: d.v7_lvl("brackish_irrigation", ec_w_dS_m=8)["downstream"]["maas_hoffman_tomato"]["relative_yield_tomato"]["value"],
        r=lambda d: d.v7_lvl("brackish_irrigation", ec_w_dS_m=8)["downstream"]["maas_hoffman_tomato"]["relative_yield_tomato"]["low"],
        s=lambda d: d.v7_lvl("brackish_irrigation", ec_w_dS_m=8)["downstream"]["maas_hoffman_tomato"]["relative_yield_tomato"]["high"])
    chk("In a sample where the entailed hydrogen-autotroph share is [[a]], the downstream deductive gate returns [[b]] fixed carbon with deduced provenance while model hydrogen oxidation continues ([[c]] $\\mu$mol m$^{-2}$ under the gate). Coupled CO oxidation converts CO to CO$_2$ in equimolar stoichiometry with [[e]] net change in atmospheric carbon atoms",
        a=lambda d: d.v7_lvl("carbon_fixation_bound", sample="14PRr2", scenario="baseline (12 mm pulse)")["h2_autotroph_share"] * 100,
        b=lambda d: d.v7_lvl("carbon_fixation_bound", sample="14PRr2", scenario="baseline (12 mm pulse)")["c_fixed_upper_bound"]["per_year_ug_c_m2"]["value"],
        c=lambda d: d.v7_lvl("carbon_fixation_bound", sample="14PRr2", scenario="baseline (12 mm pulse)")["twin"]["h2_uptake_mol_m2"]["value"] * UM,
        e=lambda d: d.v7_lvl("carbon_fixation_bound", sample="F14Dr1", scenario="baseline (12 mm pulse)")["co_oxidation"]["net_atmospheric_c_change_mol_m2"])
    chk("Model B runs the model's bare-soil water and salt balance under daily irrigation at [[a]] mm day$^{-1}$ and converts mean soil-water conductivity via $\\mathrm{EC_e}=\\mathrm{EC_{sw}}/2$. With [[b]] mm day$^{-1}$ bare-soil evaporation and no crop transpiration, drainage keeps implied $\\mathrm{EC_e}$ at [[c]] dS m$^{-1}$ for $\\mathrm{EC_w}=[[e]]$ dS m$^{-1}$, predicting a mock yield ratio of [[f]] ([[g]] to [[h]]; gap +[[i]] fresh and +[[j]] dry) and an inoculated relative yield at [[k]] dS m$^{-1}$ of [[l]] ([[m]] to [[o]]), while model gas uptake abstains at $\\mathrm{EC_w}=[[p]]$ dS m$^{-1}$ outside the [[q]] mol L$^{-1}$ dilute NaCl domain",
            a=lambda d: d.v7_const("alfalfa_etc_mm_per_day"),
            b=lambda d: _src_num(d, "analyse.py", r"\"evaporation_mm\": ([\d.]+)"),
            c=lambda d: d.v7["inoculated_alfalfa_salinity"]["fitted_leaching"]["comparison_with_measured_soil_ec"]["B_twin_ece_at_3.12"],
            e=lambda d: d.v7_const("sa187_ecw_low_dS_m"),
            f=lambda d: d.v7["inoculated_alfalfa_salinity"]["validation_mock_ratio"]["B_twin_physics"]["predicted_ratio"]["value"],
            g=lambda d: d.v7["inoculated_alfalfa_salinity"]["validation_mock_ratio"]["B_twin_physics"]["predicted_ratio"]["low"],
            h=lambda d: d.v7["inoculated_alfalfa_salinity"]["validation_mock_ratio"]["B_twin_physics"]["predicted_ratio"]["high"],
            i=lambda d: d.v7["inoculated_alfalfa_salinity"]["validation_mock_ratio"]["B_twin_physics"]["gap_to_observed_fresh"],
            j=lambda d: d.v7["inoculated_alfalfa_salinity"]["validation_mock_ratio"]["B_twin_physics"]["gap_to_observed_dry"],
            k=lambda d: d.v7_const("sa187_ecw_high_dS_m"),
            l=lambda d: d.v7["inoculated_alfalfa_salinity"]["headline_other_models"]["B_twin_physics"]["value"],
            m=lambda d: d.v7["inoculated_alfalfa_salinity"]["headline_other_models"]["B_twin_physics"]["low"],
            o=lambda d: d.v7["inoculated_alfalfa_salinity"]["headline_other_models"]["B_twin_physics"]["high"],
            p=lambda d: d.v7_lvl("inoculated_alfalfa_salinity", ec_w_dS_m=12)["action"]["ec_w_dS_m"],
            q=lambda d: d.defaults["osmotic_domain_mol_l"])

def build_registry_v09_results():
    """v0.9 second writing pass: schedule and dose descriptors, design wording and run descriptors."""
    X = _lvl_x
    nq = lambda d: len(d.v8_idx["questions"])
    det = lambda d: float(re.search(r"DETERMINED\s*=\s*([\d.]+)", d.src["reproducibility/v09/uq.py"]).group(1)) * 100
    days4 = lambda d, i: [int(x) + 1 for x in re.search(r"FOUR_SHOWER_DAYS = \(([\d, ]+)\)", d.src_q).group(1).split(",")][i]
    wc0 = lambda d, i: json.loads((ROOT / "reviews/v10/raw_audit/historical_run_record.json").read_text())["joint_wc0_rerun"]["four_shower_days"][i]
    sig_digits = lambda d: int(re.search(r"SIG_DIGITS(?::\s*int)?\s*=\s*(\d+)", d.src["reproducibility/v08/gather.py"]).group(1))
    fs = lambda d, k: round(100 * d.v9_fs["floor_share_of_uptake"][k])
    allow(r"[[a]]--[[b]] range", "quantile levels of every reported range (q05 and q95 in src/eq_biodt/v03/uq.py summaries)",
          lambda d: "q05" in d.src["src/eq_biodt/v03/uq.py"] and "q95" in d.src["src/eq_biodt/v03/uq.py"], n=5)
    allow(r"Median [[[a]]--[[b]]]", "table header: quantile levels q05 and q95", None)
    allow(r"and the [[a]] intervals of the inverse ratios", "interval level (reviews/v05/namib_hydration_contrasts.tsv)")
    chk(r"Each question compares [[a]] days with an intervention against the same [[b]] days without it", a=_days, b=_days)
    chk(r"poorly constrained: [[a]]-day hydrogen uptake", a=_days)
    chk(r"call a direction determined when at least [[a]] of runs share it", a=det)
    chk(r"Irrigation every [[a]] days at a seasonal demand of [[b]] mm day$^{-1}$ increased [[c]]-day uptake",
        a=lambda d: X(d, "drip-or-flood", "irrigation-interval", 2), b=lambda d: d.v7_const("crop_etc_mm_per_day"), c=_days)
    chk(r"a [[a]] inoculum of a CO-carrier MAG", a=lambda d: X(d, "adding-microbes", "V53PRr2-proportional", 1))
    chk(r"four showers on days [[a]], [[b]], [[c]] and [[e]] decreased uptake",
        a=lambda d: days4(d, 0), b=lambda d: days4(d, 1), c=lambda d: days4(d, 2), e=lambda d: days4(d, 3))
    chk(r"[[a]] off-road vehicle passes in", a=lambda d: X(d, "compaction", "offroad-passes", 3))
    chk(r"biochar at [[a]] w/w decreased it", a=lambda d: X(d, "biochar", "biochar-dose", 3))
    chk(r"Warming the air by [[a]] $^\circ$C, with the evaporative demand", a=lambda d: X(d, "hotter", "warmer-climate", 3))
    chk(r"irrigation with brackish water at [[a]] dS m$^{-1}$ the model abstains", a=lambda d: X(d, "salty-water", "daily-irrigation", 3))
    chk(r"For daily brackish irrigation at [[a]] dS m$^{-1}$ the model", n=2, a=lambda d: X(d, "salty-water", "daily-irrigation", 3))
    chk(r"osmotic relation within the [[a]] days", a=_days)
    chk(r"supplies a median of \FloorShareMedian% of the [[a]]-day uptake after a single event", a=_days)
    chk(r"Direction of the change in [[a]]-day hydrogen uptake", a=_days)
    chk(r"Dotted lines mark [[a]] of runs", a=det)
    chk(r"mark a direction shared by at least [[a]] of runs", a=det)
    chk(r"sampled scenario settings with a [[a]] mm event (Joint, [[b]] mm)", a=_tw, b=_tw)
    allow(r"evaporation at the full demand until the layer is empty, $W_c=[[a]]$ (Joint, $W_c{=}[[b]]$)",
          "definition: the W_c = 0 limiting case of the two-stage loss (run_record.json joint_wc0_rerun)",
          lambda d: json.loads((ROOT / "reviews/v10/raw_audit/historical_run_record.json").read_text())["joint_wc0_rerun"]["four_shower_days"] == [1, 4, 8, 11])
    chk(r"of the [[a]] headline outputs", a=nq)
    chk(r"Indices of at least [[a]] are printed", a=lambda d: float(re.search(r"if mat\[i, j\] >= ([\d.]+):", (ROOT / "reproducibility/v09/uq_exhibits.py").read_text()).group(1)))
    chk(r"(V53PRr2), [[a]]-day CO uptake", a=_days)
    chk(r"annualized from the [[a]]-day window", a=_days)
    chk(r"For alfalfa irrigated at [[a]] dS m$^{-1}$ with the inoculant", a=lambda d: d.v7_const("sa187_ecw_high_dS_m"))
    cb = lambda d: d.v9_ex["carbon_bound"]["coupling"]
    chk(r"from [[a]]-day hydrogen uptake under proportional coupling", a=_days)
    chk(r"a [[a]] mm event every [[b]] days. Lines",
        a=lambda d: float(re.search(r"(\d+) mm every", cb(d)).group(1)), b=lambda d: float(re.search(r"every (\d+) days", cb(d)).group(1)))
    chk(r"written for a [[a]] mm event and are scaled by the ratio of the sampled event depth to [[b]] mm", a=_tw, b=_tw)
    conv = lambda d: float(re.search(r">\s*([\d.]+)\s*%", d.v8_run["convergence"]["rule"]).group(1))
    chk(r"shifted by more than [[a]] of the interval width", a=conv)
    chk(r"had an endpoint shift of more than [[a]] of the interval width", a=conv)
    chk(r"published summaries are rounded to [[a]] significant digits", n=2, a=sig_digits)
    chk(r"evaporable water for sand in an evaporating layer of [[a]] cm in FAO-", a=lambda d: d.defaults["depth_m"] * 100)
    allow(r"(Table [[a]]); the", "table number in FAO Irrigation and Drainage Paper 56 (data/external/twin_parameter_ranges.json source)",
          lambda d: "Table 19" in d.v8_params["evaporable_water_stage2_mm"]["source"]["page_or_table"])
    chk(r"Absolute [[a]]-day hydrogen uptake after a", a=_days)
    chk(r"the indices refer to the paired [[a]]-day uptake contrast", a=_days)
    chk(r"Headline outputs of the [[a]] questions in the independent-settings design", a=nq)
    # headline table of the supplement (row descriptors)
    chk(r"Irrigation every [[a]] days (%)", a=lambda d: X(d, "drip-or-flood", "irrigation-interval", 2))
    chk(r"+[[a]] rain (%)", a=lambda d: 100 * d.v7_const("cloud_seeding_rain_increase_frac") * X(d, "cloud-seeding", "seeding-intensity", 2))
    chk(r"Daily irrigation, [[a]] dS m$^{-1}$ (%)", a=lambda d: X(d, "salty-water", "daily-irrigation", 3))
    chk(r"+[[a]] $^\circ$C air, faster drying", a=lambda d: X(d, "hotter", "warmer-climate", 3))
    chk(r"+[[a]] $^\circ$C soil, fixed demand", a=lambda d: X(d, "hotter", "warmer-soil-only", 4))
    chk(r"[[a]] vehicle passes (%)", a=lambda d: X(d, "compaction", "offroad-passes", 3))
    chk(r"Biochar & [[a]] w/w (%)", a=lambda d: X(d, "biochar", "biochar-dose", 3))
    chk(r"[[a]] CO carrier, proportional", a=lambda d: X(d, "adding-microbes", "V53PRr2-proportional", 1))


def build_registry_v09_energy():
    """v0.9 D9/D10 text: energy budget, high-temperature inactivation, external test, revised constant statuses."""
    X = _lvl_x
    from eq_biodt.v03 import energy as _en
    from eq_biodt.v03.scenario import load_scenario_ranges
    enreg = _en.registry()
    tq = lambda d: load_scenario_ranges()["temp_c"]["quantiles"]
    sr = lambda d: json.loads((ROOT / "data/external/scenario_ranges.json").read_text())
    ed = lambda d: json.loads((ROOT / "reviews/v09/energy.json").read_text())["d10"]
    st = lambda d, s_: sum(1 for c in d.v7_reg.values() if c["status"] == s_)
    chk(r"column with a wetting front, and irrigation every [[a]] days in", a=lambda d: X(d, "drip-or-flood", "irrigation-interval", 2))
    chk(r"Irrigation every [[a]] days raised uptake in \LyIrrigLayeredUp", a=lambda d: X(d, "drip-or-flood", "irrigation-interval", 2))
    chk(r"Irrigation every [[a]] days increased uptake in", a=lambda d: X(d, "drip-or-flood", "irrigation-interval", 2))
    chk(r"The [[a]] constants of the external models are recorded with their sources; we verified [[b]] against the cited source, [[c]] are modeller assumptions, [[e]] is an assumption bounded by the literature and [[f]] could not be checked",
        a=lambda d: len(d.v7_reg), b=lambda d: st(d, "verified_in_source"), c=lambda d: st(d, "modeller_assumption"),
        e=lambda d: st(d, "literature_bounded_assumption"), f=lambda d: st(d, "source_not_checked"))
    chk(r"[[a]] constants are verified in source, [[b]] are modeller assumptions, [[c]] is a literature-bounded assumption and [[e]] have a source that was not checked",
        a=lambda d: st(d, "verified_in_source"), b=lambda d: st(d, "modeller_assumption"),
        c=lambda d: st(d, "literature_bounded_assumption"), e=lambda d: st(d, "source_not_checked"))
    allow(r"Between [[a]] $^\circ$C and the optimum of each soil", "fit window of the pooled Q10 (statistic 'Q10 fit below optimum (0C_to_Topt)', external_test_statistics.tsv)",
          lambda d: (ROOT / "data/external/trace_gas_external/derived/external_test/external_test_statistics.tsv").read_text().count("0C_to_Topt") > 0)
    allow(r"\ExtQtenHtwo{} ([[a]] interval", "interval level of the pooled Q10 fit (external_test_statistics.tsv ci_low/ci_high)")
    chk(r"A monotone $Q_{10}$ response at $Q_{10}=[[a]]$ raises the rate coefficient \ExtModelRatioScen-fold between [[b]] and [[c]] $^\circ$C, the 5th and 95th percentiles of soil temperature",
        a=lambda d: d.v8_params["q10"]["value"], b=lambda d: tq(d)["p05"], c=lambda d: tq(d)["p95"])
    chk(r"the measured hydrogen uptake at [[a]] $^\circ$C was a median \ExtRatioScenHtwo{} of that at [[b]] $^\circ$C",
        a=lambda d: tq(d)["p95"], b=lambda d: tq(d)["p05"])
    chk(r"$Q_{10}$ between [[a]] and [[b]]", a=lambda d: d.v8_params["q10"]["low"], b=lambda d: d.v8_params["q10"]["high"])
    chk(r"This range lies below the [[a]] $^\circ$C at which",
        a=lambda d: float(re.search(r"formed colonies at (\d+) C", d.v8_params["high_temp_h2_c"]["culture_context"]).group(1)))
    allow(r"Sonoran incubation response between [[a]] and [[b]] g g$^{-1}$", "moisture levels of the cited Sonoran incubation (Buzzard et al.)")
    chk(r"which adds [[a]] to each rain event", a=lambda d: 100 * d.v7_const("cloud_seeding_rain_increase_frac") * X(d, "cloud-seeding", "seeding-intensity", 2))
    chk(r"Raising soil temperature by [[a]] $^\circ$C at fixed evaporative demand", a=lambda d: X(d, "hotter", "warmer-soil-only", 4))
    b0 = lambda d, i: ed(d)["plus4_by_temperature"][0]["temp_c"][i]
    b1 = lambda d, i: ed(d)["plus4_by_temperature"][-1]["temp_c"][i]
    n0 = lambda d, i: ed(d)["nstar_by_temperature"][0]["temp_c"][i]
    n1 = lambda d, i: ed(d)["nstar_by_temperature"][-1]["temp_c"][i]
    chk(r"\HotterFourBandCoolUptake% in runs with soil at [[a]] to [[b]] $^\circ$C to \HotterFourBandHotUptake% at [[c]] to [[e]] $^\circ$C",
        a=lambda d: b0(d, 0), b=lambda d: b0(d, 1), c=lambda d: b1(d, 0), e=lambda d: b1(d, 1))
    chk(r"\NstarCultureCool{} cells per gram in runs with soil at [[a]] to [[b]] $^\circ$C to \NstarCultureHot{} at [[c]] to [[e]] $^\circ$C",
        a=lambda d: n0(d, 0), b=lambda d: n0(d, 1), c=lambda d: n1(d, 0), e=lambda d: n1(d, 1))
    allow(r"At [[a]] $^\circ$C and ambient mixing ratios, the Gibbs energy", "comparison condition of Ji et al. 2017 (Methods: 10 C, ambient gas concentrations); tests/test_v09_energy.py")
    allow(r"agrees with the $-[[a]]$ kJ mol$^{-1}$ reported by Ji", "value reported by Ji et al. 2017 (Methods), doi 10.1038/nature25014")
    chk(r"Averaged over the [[a]] days after one rain event", a=_days)
    chk(r"\EnergyPCulture W per cell at [[a]] $^\circ$C", a=lambda d: enreg["maintenance"]["reference_temperature_c"])
    chk(r"irrigation every [[a]] days in \QDripTenDayNstarPpos% of runs", a=lambda d: X(d, "drip-or-flood", "irrigation-interval", 2))
    ea = enreg["maintenance"]["activation_energy_kj_mol"]
    chk(r"activation energy between [[a]] and [[b]] kJ mol$^{-1}$", a=lambda d: ea["low"], b=lambda d: ea["high"])
    chk(r"activation energy sampled uniformly between [[a]] kJ mol$^{-1}$ and [[b]] kJ mol$^{-1}$", a=lambda d: ea["low"], b=lambda d: ea["high"])
    chk(r"Warming the air by [[a]] $^\circ$C increased uptake", a=lambda d: X(d, "hotter", "warmer-climate", 3))
    chk(r"Warming the soil by [[a]] $^\circ$C decreased $N^\ast$", a=lambda d: X(d, "hotter", "warmer-soil-only", 4))
    chk(r"Chemical power is averaged over the [[a]] days after one rain event or over [[b]] days without rain", a=_days, b=_days)
    chk(r"Lines join medians in [[a]] $^\circ$C bins", a=lambda d: ed(d)["nstar_by_temperature"][0]["temp_c"][1] - ed(d)["nstar_by_temperature"][0]["temp_c"][0])
    allow(r"uptake assays of Rub' al-Khali soil between [[a]] and [[b]] $^\circ$C", "proposed experiment spanning the sampled soil temperatures and the upper bound of T_h (60 C)",
          lambda d: d.v8_params["high_temp_h2_c"]["previous_range"]["high"] == 60)
    chk(r"soils of Hutchinson et al.\ between [[a]] and [[b]] $^\circ$C, separately for hydrogen and CO",
        a=lambda d: float(re.search(r"(\d+)-(\d+) C", json.loads((ROOT / "reviews/v09/thermal_fit.json").read_text())["model"]).group(1)),
        b=lambda d: float(re.search(r"(\d+)-(\d+) C", json.loads((ROOT / "reviews/v09/thermal_fit.json").read_text())["model"]).group(2)))
    chk(r"formation data at [[a]] K", a=lambda d: enreg["thermodynamics"]["reference_temperature_k"])
    chk(r"mixing ratios of the run ([[a]] ppmv H$_2$, [[b]] ppbv CO, [[c]] O$_2$",
        a=lambda d: enreg["atmosphere"]["h2_mixing_ratio"]["value"] * 1e6,
        b=lambda d: d.defaults["co_mol_m3"] / _en.N_AIR_REF * 1e9, c=lambda d: enreg["atmosphere"]["o2_mixing_ratio"]["value"] * 100)
    chk(r"captured over the [[a]]-day trajectory", a=_days)
    allow(r"Culture maintenance is [[a]] kJ per C-mol of biomass per hour at [[b]] $^\circ$C", "Ji et al. 2017 (main text and Methods; Tijhuis et al. 1993), data/external/energy_parameters.json")
    chk(r"Arrhenius relation referenced at [[a]] $^\circ$C", a=lambda d: enreg["maintenance"]["reference_temperature_c"])
    chk(r"a capture fraction of [[a]] and a synthesis cost of [[b]] kJ per mol of carbon",
        a=lambda d: d.defaults["energy_capture_fraction"], b=lambda d: enreg["synthesis_cost_j_mol_c"]["value"] / 1e3)
    chk(r"moved by more than [[a]] of its 5--95", a=lambda d: float(re.search(r">\s*([\d.]+)\s*%", d.v8_run["energy_convergence"]["rule"]).group(1)))
    allow(r"we downloaded [[a]] shotgun metagenome runs of Ortiz et al.\ ([[b]] soils), Ray et al.\ ([[c]] soils at six sites)",
          "external-test read sets (data/external/trace_gas_external/sample_run_crosswalk.tsv; Ortiz et al. 2021, Ray et al. 2022)")
    allow(r"subsamples [[a]] million reads", "read-screen design of the ecology study pipeline (external_reads, commit c0d5670)")
    allow(r"at a minimum identity of [[a]], and expresses", "identity floor of the read screen (contract clause M4: 60-percent identity floor)",
          lambda d: d.cl("M4", r"(\d+)-percent identity") == 60)
    allow(r"divided by the median of [[a]] single-copy genes", "single-copy-gene normalisation of the ecology study pipeline")
    allow(r"Spearman's $\rho$ between [[a]] and [[b]]. External soils", "concordance with published abundances (data/external/trace_gas_external/derived/concordance_spearman.tsv)")
    chk(r"uptake measured at [[a]] $^\circ$C (Hutchinson, Ortiz)",
        a=lambda d: float(pd.read_csv(ROOT / "data/external/trace_gas_external/derived/external_test/external_test_inputs.tsv", sep="\t").temperature_c.unique()[0]))
    allow(r"a bulk density of [[a]] g cm$^{-3}$.", "rho_b = (1 - 0.4) x 2.65 g cm-3 (external-test memo section 4)",
          lambda d: abs((1 - d.defaults["porosity"]) * d.v7_const("particle_density_g_cm3") - 1.59) < 0.005)




def build_registry_v09_short():
    """Numbers of the shortened main text and of the supplement sections on site weather, decision conditions,
    biomass and Sentinel-2 (v0.9)."""
    X = _lvl_x
    from eq_biodt.v03 import energy as _en
    from eq_biodt.v03 import process as _pr
    R = lambda rel: (ROOT / rel).read_text()
    JS = lambda rel: json.loads(R(rel))
    bio = lambda d: JS("data/external/biomass/biomass_results.json")["constants"]
    ea = _en.registry()["maintenance"]["activation_energy_kj_mol"]
    q10 = lambda d, k: d.v8_params["q10"][k]
    upper = lambda d: JS("data/external/scenario_ranges.json")["model_domain"]["temp_c"][1]
    seed = lambda d: 100 * d.v7_const("cloud_seeding_rain_increase_frac") * X(d, "cloud-seeding", "seeding-intensity", 2)

    # windows and durations
    for t in (r"we simulated the [[a]] days from the event", r"a spin-up over the preceding [[a]] days",
              r"\WxDryWindows{} [[a]]-day windows without rain", r"in the [[a]] days from an event",
              r"$\mu$mol m$^{-2}$ in [[a]] days without rain", r"falls within [[a]] days after an event",
              r"and in [[a]] days without rain", r"Each compares the [[a]] days from a real rain event",
              r"changes in [[a]]-day hydrogen uptake", r"is run through the [[a]] days before the event",
              r"Dry windows are [[a]]-day periods", r"in a real [[a]]-day event window",
              r"a complete record for the [[a]] preceding", r"Dry windows (\WxDryWindows) are [[a]]-day periods",
              r"runs through the [[a]] days before the event", r"on the first of [[a]] days at a constant",
              r"Under site weather, [[a]]-day CO uptake"):
        chk(t, a=_days)
    chk(r"in the [[a]] days from a rain event", n=4, a=_days)
    allow(r"and the [[a]] that follow with their recorded rain", "window length minus the event day", check=lambda d: _days(d) == 14)
    allow(r"preceding and the [[a]] following days", "window length minus the event day", check=lambda d: _days(d) == 14)
    allow(r"An event window starts on a day with at least [[a]] mm of rain", "event threshold of the scenario registry",
          check=lambda d: "2.34" in R("reproducibility/v09/scenario_registry.py"), n=2)
    allow(r"periods without a day of [[a]] mm or more", "definition of a dry day in the weather library")
    allow(r"starts air-dry on [[a]] January", "calendar date", n=1)
    allow(r"start air-dry on [[a]] January", "calendar date", n=1)
    allow(r"each local day from 2022 to [[a]],", "years of the weather library",
          check=lambda d: JS("data/external/weather_library/weather_library.provenance.json")["days"] == 1461)
    allow(r"and the [[a]] hourly soil temperatures", "hours of a day")
    allow(r"the hourly temperature of the top [[a]] cm of soil", "depth of the Open-Meteo soil temperature layer (0 to 7 cm)")
    allow(r"the soil temperature is that of the top [[a]] cm", "depth of the Open-Meteo soil temperature layer (0 to 7 cm)")
    allow(r"hourly soil temperature at [[a]]--[[b]] cm", "depth of the Open-Meteo soil temperature layer (0 to 7 cm)")
    allow(r"hourly soil temperatures at [[a]]--[[b]] cm", "depth of the Open-Meteo soil temperature layer (0 to 7 cm)")
    allow(r"no hour is below [[a]] $^\circ$C", "lower end of the model domain", check=lambda d: _pr.TEMP_DOMAIN_INACTIVATION_C == 70.)

    # temperature domain and sensitivities
    for t in (r"The soil exceeds [[a]] $^\circ$C at some hour", r"cm, and above [[a]] $^\circ$C the $Q_{10}$",
              r"have an hour with soil above [[a]] $^\circ$C", r"are admitted; above [[a]] $^\circ$C the $Q_{10}$ relation",
              r"the presence of an hour above [[a]] $^\circ$C"):
        chk(t, a=upper)
    allow(r"temperatures between [[a]] and [[b]] $^\circ$C are admitted", "temperature domain with inactivation (process.py)",
          check=lambda d: _pr.TEMP_DOMAIN_INACTIVATION_C == 70., n=2)
    allow(r"soils of Hutchinson et al.\ between [[a]] and [[b]] $^\circ$C", "incubation temperatures of the cited study")
    allow(r"was fitted to measurements up to [[a]] $^\circ$C", "highest incubation temperature of the cited study")
    allow(r"Between [[a]] and [[b]] $^\circ$C the published activation energies", "interval over which the two Q10 values are compared",
          check=lambda d: "25" in R("reproducibility/v09/conditions.py") and "35" in R("reproducibility/v09/conditions.py"))
    chk(r"activation energies of maintenance, [[a]] to [[b]] kJ mol$^{-1}$", a=lambda d: ea["low"], b=lambda d: ea["high"])
    chk(r"activation energy sampled between [[a]] and [[b]] kJ mol$^{-1}$", a=lambda d: ea["low"], b=lambda d: ea["high"])
    chk(r"$Q_{10}$ is sampled between [[a]] and [[b]]", n=2, a=lambda d: q10(d, "low"), b=lambda d: q10(d, "high"))
    chk(r"the inactivation of uptake about [[a]] $^\circ$C above that of polar soils",
        a=lambda d: JS("data/external/thermal_prior/thermal_prior.json")["th_prior"]["h2"]["shift_c"])
    chk(r"A day has [[a]] substeps", a=lambda d: d.defaults["integration_steps_per_day"])

    # interventions (levels of the question files)
    chk(r"Warming the soil by [[a]] $^\circ$C raised uptake", a=lambda d: X(d, "hotter", "warmer-soil-only", 4))
    chk(r"For air warming by [[a]] $^\circ$C the same margin", a=lambda d: X(d, "hotter", "warmer-climate", 3))
    chk(r"under air warming by [[a]] $^\circ$C. Lines join", a=lambda d: X(d, "hotter", "warmer-climate", 3))
    chk(r"Cloud seeding at its central efficacy of [[a]] more rain", a=seed)
    chk(r"Compaction by [[a]] vehicle passes", a=lambda d: X(d, "compaction", "offroad-passes", 3))
    chk(r"Compaction, [[a]] passes", a=lambda d: X(d, "compaction", "offroad-passes", 3))
    chk(r"biochar at [[a]] w/w did the reverse", a=lambda d: X(d, "biochar", "biochar-dose", 3))
    chk(r"Biochar, [[a]] w/w & rain in the window", a=lambda d: X(d, "biochar", "biochar-dose", 3))
    allow(r"one plus its efficacy ([[a]], [[b]] and [[c]] in the annual design)", "efficacies of cloud seeding in the annual design")
    allow(r"and the [[a]] mm storm of the carbon-fixation question", "storm depth of the carbon-fixation question (question file)")
    chk(r"a dryland biocrust reference of [[a]] g C m$^{-2}$ yr$^{-1}$", a=lambda d: d.v7_const("biocrust_net_c_fixation_g_c_m2_yr"))

    # decision conditions and convergence
    cond_ok = lambda d: "minor >= 0.05" in R("reproducibility/v09/conditions.py") and ">= 0.3)" in R("reproducibility/v09/conditions.py")
    allow(r"both of its sides hold at least [[a]] of the runs and their shares of increasing runs differ by at least [[b]] percentage points",
          "criterion for reporting a threshold (conditions.py)", check=cond_ok)
    allow(r"each side holds at least [[a]] of the runs and the shares of increasing runs differ by at least [[b]] percentage points",
          "criterion for reporting a threshold (conditions.py)", check=cond_ok)
    allow(r"all runs of a level, against [[a]] of the 5--95% range", "tolerance of the half-sample check",
          check=lambda d: "SHIFT_LIMIT = 0.05" in R("reproducibility/v09/weather_sweep.py"))

    # biomass from extract DNA
    chk(r"Of the [[a]] libraries, \BioNPositive{}", n=2, a=lambda d: d.pc["samples"])
    chk(r"DNA was extracted from [[a]]--[[b]] g of soil and eluted in [[c]] $\mu$L", n=2,
        a=lambda d: bio(d)["soil_mass_range_g"][0], b=lambda d: bio(d)["soil_mass_range_g"][1], c=lambda d: bio(d)["elution_ul"])
    chk(r"a soil mass $m$ of [[a]] g", n=2, a=lambda d: bio(d)["soil_mass_g"])
    allow(r"$w=[[a]]$ g mol$^{-1}$ per base pair", "molar mass of a base pair", n=2,
          check=lambda d: abs(bio(d)["ng_per_bp"] - 650.0 / 6.02214076e23 * 1e9) < 1e-20)
    chk(r"changes the value by a factor between [[a]] and [[b]]",
        a=lambda d: bio(d)["soil_mass_factor_range"][0], b=lambda d: bio(d)["soil_mass_factor_range"][1])
    chk(r"with a pseudocount of [[a]] for genome equivalents", a=lambda d: bio(d)["pseudocount_ge"])
    chk(r"intervals from [[a]] bootstrap resamples of sites. Restricting", n=2, a=lambda d: bio(d)["bootstrap"])
    allow(r"then across sites, with [[a]] intervals from", "confidence level", n=2)

    # literature and companion values
    chk(r"increased atmospheric hydrogen oxidation [[a]]- to [[b]]-fold", a=lambda d: d.namib("C14-4").fold, b=lambda d: d.namib("C14-2").fold)
    allow(r"uptake increased between [[a]] and [[b]] g g$^{-1}$ gravimetric water content", "moisture levels of the cited Sonoran incubation (Buzzard et al.)")
    allow(r"we processed [[a]] shotgun metagenome runs", "runs downloaded for the external test (data/external/trace_gas_external/ena_run_metadata)")
    allow(r"Spearman's $\rho$ between [[a]] and [[b]]), converted", "concordance with published abundances (data/external/trace_gas_external/derived/concordance_spearman.tsv)")
    chk(r"The registry of the [[a]] external constants", a=lambda d: len(d.v7_reg))

    # Sentinel-2 summary
    sdef = lambda d: JS("reviews/v09/sentinel_greening.json")["definition"]
    allow(r"in Sentinel-[[a]] surface reflectance of a [[b]] km window", "name of the satellite and the window of the extraction",
          check=lambda d: "2 km window" in sdef(d))
    allow(r"rain events of at least [[a]] mm at \SentSites{} sites", "event definition of the summary", check=lambda d: "at least 5 mm" in sdef(d))
    allow(r"in the [[a]] days before an event, and its median changed by \SentChange{} in the [[b]] days after ([[c]] interval",
          "periods and confidence level of the summary", check=lambda d: "90 days after" in sdef(d))
    allow(r"it rose by more than [[a]] after", "threshold of the summary", check=lambda d: "share_events_change_above_0p02" in JS("reviews/v09/sentinel_greening.json"))


def build_allow_supplement():
    allow("(Table [[a]])", "table number in the cited FAO evapotranspiration paper (source page of the alfalfa slope in the constants registry)",
          lambda d: "Table 23" in d.v7_reg["mh_alfalfa_slope_pct_per_dS_m"]["source"]["authors"], n=1)
    allow("corrected to Chapter [[a]] of the FAO", "chapter number in the cited FAO evapotranspiration paper (source page of the mulch constant)",
          lambda d: "Chapter 9" in d.v7_reg["mulch_evap_reduction_frac"]["source"]["page_or_table"])
    allow("linear extrapolation of the [[a]] evaporation reduction per [[b]] organic-mulch cover rule",
          "the FAO rule of 5% evaporation reduction per 10% organic-mulch cover, quoted in the registry source page",
          lambda d: "by about 5% for each 10%" in d.v7_reg["mulch_evap_reduction_frac"]["source"]["page_or_table"])
    allow("we digitised Fig. [[a]] of the published article", "figure number in the cited article, see data/external/de_zelicourt_2018/fig1_digitised.json",
          lambda d: "Fig 1" in d.v7_fig1["source"])


# ----------------------------------------------------------------------------------------------- registry, v0.10 text
def build_registry_v10():
    """Literals of the v0.10 text: replay of the biological state (campaign indices, mapping depth and rules, resampling),
    sign stability, abstention rule, retention boundary, baseline porosity and the sources cited in the revision."""
    X = _lvl_x
    R = lambda rel: (ROOT / rel).read_text()
    camp = lambda d: sorted(int(x) for x in d.ev.trip_num.unique()) == [1, 2, 3, 4, 5]
    CAMP = "campaign index (campaigns 1 to 5 of the data descriptor; trip_num in data/v03/sample_evidence.tsv)"
    pairs_m = lambda d: int(re.search(r"head -n (\d+)", R("reproducibility/revision_20261124/holdout/map_chunk.sbatch")).group(1)) / 4 / 1e6
    ident = lambda d: float(re.search(r"--min-read-percent-identity (\d+)", R("reproducibility/revision_20261124/holdout/map_chunk.sbatch")).group(1))
    mincov = lambda d: 100 * json.loads(R("reviews/revision-20261124/holdout_remap/holdout_summary.json"))["min_covered_fraction"]
    boot = lambda d, k: int(re.search(rf"^{k}\s*=\s*(\d+)", R("reproducibility/v10/state/common.py"), re.M).group(1))
    det = lambda d: float(re.search(r"DETERMINED\s*=\s*([\d.]+)", d.src["reproducibility/v09/uq.py"]).group(1)) * 100
    ss = lambda: json.loads(R("reviews/v09/uq/sign_stability.json"))
    band = lambda d, i: [90.0, 99.0][i] if "[0.9, 0.99)" in ss()["rule"] else None
    reg = lambda d, pid, k: d.v8_params[pid][k]
    bsw = lambda d, var, fn: fn(float(r["value"]) for r in pd.read_csv(ROOT / "reviews/v10/boundary/boundary_sweeps.tsv", sep="\t").to_dict("records") if r["varied"] == var)

    def sign_shift(d):
        """Largest move of the majority-sign share of a replicate away from the primary design (percentage points)."""
        worst = 0.0
        for x in ss()["levels"]:
            doc = json.loads(R(f"reviews/v09/uq/weather/{x['slug']}.json"))
            l = next(l for s_ in doc["series"] if s_["id"] == x["series"] for l in s_["levels"] if int(l["level"]) == x["level"])
            j = l["joint"]["h2_uptake_change_pct"]
            p = max(j["frac_neg"], j["frac_pos"])
            worst = max(worst, max(abs(r["share"] - p) for r in x["replicates"]))
        return 100 * worst

    allow(r"under the weather that the sites had from 2022 to [[a]],", "years of the weather library",
          lambda d: json.loads(R("data/external/weather_library/weather_library.provenance.json"))["days"] == 1461)
    # ---- main text: replay of the biological state
    chk(r"a genome counts as present when reads cover at least [[a]] of its length", a=mincov)
    chk(r"When only the first [[a]] million read pairs of a library are mapped", a=pairs_m)
    allow(r"the species with a genome bin from campaigns [[a]] to $k$", CAMP, camp)
    allow(r"in campaign $k+1$, for $k=[[a]]$ and $k=[[b]]$", CAMP, camp)
    allow(r"carries the shift between campaign [[a]] and the earlier campaigns forward to campaign [[b]];", CAMP, camp)
    allow(r"visits of campaign [[a]], the root-mean-square error", CAMP, camp)
    allow(r"for the compartment mean of campaigns [[a]] to [[b]] (difference", CAMP, camp)
    allow(r"Every predictor was too low for campaigns [[a]] and [[b]] (bias", CAMP, camp)
    allow(r"times higher in campaigns [[a]] and [[b]] than in campaigns [[c]] to [[e]] (", CAMP, camp)
    allow(r"Campaigns [[a]] and [[b]] differ from the earlier ones", CAMP, camp)
    allow(r"clusters at [[a]] average nucleotide identity of the genome bins",
          "species definition of the data descriptor (dRep clusters at 95% ANI; reproducibility/revision_20261124/holdout/README.md)",
          lambda d: "dRep clusters" in R("reproducibility/revision_20261124/holdout/README.md"))
    allow(r"with at least one bin from campaigns [[a]] to $k$", CAMP, camp)
    allow(r"species for $k=[[a]]$, [[b]] and [[c]])", CAMP, camp)
    chk(r"The first [[a]] million read pairs of every library were mapped", a=pairs_m)
    chk(r"through CoverM v0.6.1 at [[a]] identity, and a genome was counted in a library when at least [[b]] of its length was covered",
        a=ident, b=mincov)
    allow(r"between the visits of campaign [[a]] and the state of campaigns [[b]] to [[c]] and adds it to the prediction for campaign [[e]].", CAMP, camp)
    chk(r"come from [[a]] bootstrap resamples of sites with all their visits, and from [[b]] resamples of six blocks",
        a=lambda d: boot(d, "B_SITE"), b=lambda d: boot(d, "B_BLOCK"))
    # ---- main text: revision additions
    allow(r"Drying experiments on topsoils from [[a]] sites place the peak of hydrogen uptake at intermediate moisture, with lower uptake",
          "constant of the cited source (Drewer et al. 2026, abstract: 11 sites)")
    allow(r"of draws place it between [[a]] and [[b]]. The optima",
          "interval of the cited source (Drewer et al. 2026, abstract: peak between 10 and 40% water-filled pore space)")
    # ---- analyses of 3 December 2026: layered column, moisture optimum, direction test, benchmark, gate stability
    jl = lambda rel: json.loads(R(rel))
    lyc = lambda d, k: float(re.search(rf"^{k}\s*=\s*([\d.]+)", R("src/eq_biodt/v03/layered.py"), re.M).group(1))
    var = lambda d, k, key: float(re.search(rf'"{k}":\s*\{{"{key}":\s*([\d.]+)', R("reproducibility/v10/layered/sweep.py")).group(1))
    dw = lambda d, k: jl("reviews/v10/moisture_optimum/drewer.json")[k]
    rd = lambda d: jl("reviews/v10/regime_test/regime_test.json")
    chk(r"that are open at [[a]] million read pairs are open when all reads", a=pairs_m)
    chk(r"gates detected in reads alone at [[a]] million read pairs", a=pairs_m)
    chk(r"under the mapping of the first [[a]] million read pairs, and all \GsOpenBoth", a=pairs_m)
    allow(r"gates of the libraries of campaigns [[a]] and [[b]] kept their value", CAMP, camp)
    chk(r"with a column of [[a]] m in which rain enters", a=lambda d: lyc(d, "COLUMN_M"))
    chk(r"one mixed layer and a layered column of [[a]] m. Share of runs", a=lambda d: lyc(d, "COLUMN_M"))
    chk(r"divides the top [[a]] m of soil into layers of [[b]] cm down to [[c]] cm and of [[e]] cm below",
        a=lambda d: lyc(d, "COLUMN_M"), b=lambda d: 100 * lyc(d, "FINE_M"), c=lambda d: 100 * lyc(d, "FINE_TO_M"), e=lambda d: 100 * lyc(d, "COARSE_M"))
    for t in (r"with a depth of [[a]] or [[b]] m, upper layers of [[c]] mm, or evaporation drawn from the top [[e]] or [[f]] cm",
              r"Five variants change the column depth to [[a]] and [[b]] m, the thickness of the upper layers to [[c]] mm, and the evaporation depth to [[e]] and [[f]] cm",
              r"variants (column depth [[a]] and [[b]] m, upper layers of [[c]] mm, evaporation depth [[e]] and [[f]] cm)"):
        chk(t, a=lambda d: var(d, "column05", "column_m"), b=lambda d: var(d, "column2", "column_m"), c=lambda d: 1000 * var(d, "fine5mm", "fine_m"),
            e=lambda d: 100 * var(d, "evap10cm", "evap"), f=lambda d: 100 * var(d, "evap15cm", "evap"))
    for t in (r"Uptake in the [[a]] days from the event was", r"the column was spun up over the [[a]] days before the event",
              r"site-weather design its [[a]]-day uptake of both gases", r"with an increase in [[a]]-day hydrogen uptake for each action under the mixed layer"):
        allow(t, "length of the event window and of its spin-up (14 days; design input of the site-weather design)")
    allow(r"the temperature of the top [[a]] cm at every depth", "depth of the Open-Meteo soil temperature layer (0 to 7 cm)")
    chk(r"in a soil core [[a]] cm high at [[b]] $^\circ$C is largest", a=lambda d: 100 * dw(d, "core_m"), b=lambda d: dw(d, "temp_c"))
    chk(r"maximum uptake in a core [[a]] cm high at [[b]] $^\circ$C. The model optimum", a=lambda d: 100 * dw(d, "core_m"), b=lambda d: dw(d, "temp_c"))
    allow(r"located on a grid of [[a]] for \DwDraws", "grid step of the optimum search (0.5 percent of water-filled pore space; grid_step_pct of the stored output)",
          lambda d: dw(d, "grid_step_pct") == 0.5)
    chk(r"compared with the optima printed for [[a]] soils", a=lambda d: dw(d, "n_soils"))
    chk(r"dried repacked cores of [[a]] topsoils", a=lambda d: dw(d, "n_soils"))
    chk(r"at [[a]] g cm$^{-3}$ in place of [[b]], the more frequent", a=lambda d: min(float(k) for k in rd(d)["by_bulk_density"]),
        b=lambda d: rd(d)["primary_bulk_density_g_cm3"])
    chk(r"with a bulk density of [[a]] g cm$^{-3}$ ([[b]] and [[c]] as alternatives) and a particle density of [[e]] g cm$^{-3}$",
        a=lambda d: rd(d)["primary_bulk_density_g_cm3"], b=lambda d: min(float(k) for k in rd(d)["by_bulk_density"]),
        c=lambda d: max(float(k) for k in rd(d)["by_bulk_density"]), e=lambda d: rd(d)["particle_density_g_cm3"])
    chk(r"At an assumed bulk density of [[a]] g cm$^{-3}$ the reference model predicted", a=lambda d: min(float(k) for k in rd(d)["by_bulk_density"]))
    chk(r"\RdMajorityLight; at [[a]] g cm$^{-3}$ they predicted", a=lambda d: max(float(k) for k in rd(d)["by_bulk_density"]))
    chk(r"whose more frequent sign held in [[a]] to [[b]] of runs", n=2, a=lambda d: band(d, 0), b=lambda d: band(d, 1))
    chk(r"moved the share by at most [[a]] percentage points", a=sign_shift)
    chk(r"In a reference scenario with one [[a]] mm event, four showers", a=_tw)
    chk(r"outer quantiles moved by more than [[a]] of their 5--95% range",
        a=lambda d: 100 * float(re.search(r"SHIFT_LIMIT = ([\d.]+)", R("reproducibility/v09/weather_sweep.py")).group(1)))
    # ---- supplement: reproduction, replay and state
    chk(r"and the mapping of the first [[a]] million read pairs of each library to the three campaign catalogues", a=pairs_m)
    allow(r"restricts the catalogue to the species known after campaigns [[a]] to [[b]] and [[c]] to [[e]] and predicts", CAMP, camp)
    allow(r"update, the same with the shift of campaign [[a]] carried forward; compartment means of campaigns [[b]] to [[c]], of campaigns [[e]] to [[f]] and of the latest campaign",
          CAMP, camp)
    allow(r"\cmidrule(lr){[[a]]-[[b]]}", "column range of a table rule (definition of the table layout)", n=3)
    allow(r"& Site state & Update & [[a]]--[[b]] & [[c]]--[[e]] & latest & Target", CAMP, camp)
    allow(r"between the site state and the compartment mean of campaigns [[a]] to [[b]], and between the updated state and the compartment mean of campaigns [[c]] to [[e]], with [[f]] intervals",
          CAMP + "; interval level of the percentile bootstrap (reproducibility/v10/state/holdout.py)", camp)
    chk(r"intervals from [[a]] bootstrap resamples of sites and of blocks of neighbouring sites", a=lambda d: boot(d, "B_SITE"))
    chk(r"explains about as much variance as the site, a factor with [[a]] levels", a=lambda d: d.ev.site.astype(str).nunique())
    chk(r"Under the mapping of the first [[a]] million read pairs, the counts for the", a=pairs_m)
    allow(r"Adding the genomes of campaign [[a]] to the catalogue opened the CO gate", CAMP, camp)
    allow(r"adding the genomes of campaign [[a]] opened \StGateCoOpenedFive{} CO gates", CAMP, camp)
    chk(r"Cohort ([[a]] libraries), catalogue of", a=lambda d: d.pc["samples"])
    allow(r"the mapping of all read pairs with the [[a]] covered-fraction rule (",
          "coverage rule of the mapping product of the data descriptor (genomes with at least 10% of their length covered); "
          "the replay applies the same rule (holdout_summary.json min_covered_fraction)", lambda d: mincov(d) == 10)
    chk(r"Mapping of the first [[a]] million read pairs to the catalogues", a=pairs_m)
    allow(r"to the catalogues of campaigns [[a]]--[[b]], [[c]]--[[e]] and [[f]]--[[g]] (", CAMP, camp)
    allow(r"contribute [[a]] libraries in all, and the companion ecology study analyses the [[b]] mapped libraries among them",
          "cohort crosswalk of the data descriptor (reconciliation table): 551 libraries minus four from the auxiliary locations; "
          "the 546 mapped core-transect libraries minus F45PRr3, which has no read-depth metadata")
    chk(r"Of the mapped libraries, [[a]] come from the core transect",
        a=lambda d: int(d.ps.site.astype(int).isin(_ledger_core_sites()).sum()))
    allow(r"genomes with at least [[a]] of their length covered), read-screen",
          "coverage rule of the mapping product of the data descriptor; the replay applies the same rule", lambda d: mincov(d) == 10)
    allow(r"far below the water potential of about $-[[a]]$ MPa at which heterotrophic activity ceases",
          "constant of the cited source (Manzoni et al. 2012, abstract: about -14 MPa in mineral soils)")
    # ---- supplement: abstention mark of the generated weather tables
    chk(r"marks abstention in more than [[a]] of runs, with the share of abstaining runs", n=2,
        a=lambda d: 100 * float(re.search(r"^ABSTAIN = ([\d.]+)", R("reproducibility/v09/uq_exhibits.py"), re.M).group(1)))
    # ---- supplement: retention boundary
    chk(r"The Campbell retention exponent $b$ is sampled between [[a]] and [[b]], and several",
        a=lambda d: reg(d, "retention_b", "low"), b=lambda d: reg(d, "retention_b", "high"))
    chk(r"the boundary $b^\ast$ at which the change in [[a]]-day hydrogen uptake is zero", a=_days)
    chk(r"in the reference scenario of one [[a]] mm event: four showers", a=_tw)
    chk(r"Across layer depths between [[a]] and [[b]] cm it lies",
        a=lambda d: 100 * bsw(d, "depth_m", min), b=lambda d: 100 * bsw(d, "depth_m", max))
    chk(r"Across event depths between [[a]] and [[b]] mm it lies", a=lambda d: bsw(d, "event_mm", min), b=lambda d: bsw(d, "event_mm", max))
    chk(r"at which the change in [[a]]-day hydrogen uptake is zero in the reference scenario", a=_days)
    chk(r"the sign does not change between [[a]] and [[b]], and horizontal lines",
        a=lambda d: reg(d, "retention_b", "low"), b=lambda d: reg(d, "retention_b", "high"))
    # ---- supplement: baseline porosity, sign stability
    chk(r"at reference parameters, [[a]] vehicle passes change [[b]]-day uptake by", a=lambda d: X(d, "compaction", "offroad-passes", 3), b=_days)
    chk(r"at baseline porosities of [[a]], [[b]] and [[c]], and biochar at [[e]] w/w by",
        a=lambda d: reg(d, "porosity", "low"), b=lambda d: reg(d, "porosity", "value"), c=lambda d: reg(d, "porosity", "high"),
        e=lambda d: X(d, "biochar", "biochar-dose", 3))
    chk(r"A share near the [[a]] line can cross it by sampling alone", a=det)
    chk(r"The share crossed [[a]] for \SignStabCrossing{} answer, daily irrigation with water of [[b]] dS m$^{-1}$",
        a=det, b=lambda d: X(d, "salty-water", "daily-irrigation", 0))
    chk(r"for irrigation every [[a]] days the share ranged from", a=lambda d: X(d, "drip-or-flood", "irrigation-interval", 2))
    allow(r"A 5--95% range across runs contains [[a]] of the runs", "arithmetic: the 95th minus the 5th percentile")
    chk(r"whose direction is determined by the [[a]] rule", a=det)


# ----------------------------------------------------------------------------------------------- allow-list
def build_allow():
    # Literals that are definitions, arithmetic constants or fixed inputs of the cited experiments or the sampling programme.
    # v0.9: companion-paper literals (not computed by the twin)
    # ---- v0.9 Results (a): capacity gates, hydrogenase groups, candidate gates (reviews/v09/*.json)
    gs = lambda d, c, st: d.v9_ex["gate_states"]["state_counts"][c][st]
    chk(r"The CO-carrier gate is open in [[a]] samples and unresolved in [[b]], each of which",
        a=lambda d: gs(d, "COCarrierMAG", "open"), b=lambda d: gs(d, "COCarrierMAG", "unresolved"))
    chk(r"carbon-fixation candidates is open in [[a]] samples and unresolved in [[b]].",
        a=lambda d: gs(d, "H2AutotrophicCandidateMAG", "open"), b=lambda d: gs(d, "H2AutotrophicCandidateMAG", "unresolved"))
    hl = lambda d: d.v9_hg["contrasts_mapped_share_pp"]["h2_1l"]["shallow_subsurface_minus_root_adjacent"]
    chk(r"the share of group 1l carriers is [[a]] percentage points higher in shallow subsurface soil (site-bootstrap 95% interval [[b]]--[[c]])",
        a=lambda d: hl(d)["mean_pp"], b=lambda d: hl(d)["ci95_pp"][0], c=lambda d: hl(d)["ci95_pp"][1])
    cg = lambda d, k: d.v9_cg["gates"][k]
    chk(r"keeps [[a]] of the \HtwoCBB{} hydrogen-oxidizing candidates", a=lambda d: cg(d, "gunc_pass")["counts_lower"]["136"])
    chk(r"together with phosphoribulokinase keeps between [[a]] and [[b]];",
        a=lambda d: cg(d, "bona_fide_rubisco")["counts_lower"]["136"], b=lambda d: cg(d, "bona_fide_rubisco")["counts_upper"]["136"])
    chk(r"Hydrogenase and RuBisCO genes share a contig in [[a]] of the", a=lambda d: int((d.v9_cand.in_136.astype(bool) &
        d.v9_cand.same_contig_h2ase_rubisco.astype(str).str.lower().eq("true")).sum()))
    chk(r"The model's cohort is the full release of the descriptor: [[a]] libraries", a=lambda d: d.pc["samples"])
    allow(r"auxiliary locations [[a]] and [[b]]", "site identifiers of the two auxiliary locations (data descriptor; reviews/review-2026-11-10/companions/ecology.md)")
    chk(r"(at least [[a]] identity over at least [[b]] of the query)",
        a=lambda d: int(re.search(r"pident >= (\d+)", d.src_cbb).group(1)), b=lambda d: int(re.search(r"qcovhsp >= (\d+)", d.src_cbb).group(1)))
    # ---- v0.9 Methods: scenarios, dry-state floor, two-stage evaporation, designs
    allow(r"FAO-[[a]]", "name of the cited guideline (FAO Irrigation and Drainage Paper 56)", n=4)
    allow(r"the daily mean soil temperature of the [[a]]--[[b]] cm layer", "layer of the Open-Meteo soil_temperature_0_to_7cm variable (reproducibility/v09/scenario_registry.py)",
          lambda d: "soil_temperature_0_to_7cm" in (ROOT / "reproducibility/v09/scenario_registry.py").read_text()
          or "0_to_7" in (ROOT / "data/external/scenario_ranges.json").read_text())
    allow(r"Soil temperature (daily mean, [[a]]--[[b]] cm)", "layer of the Open-Meteo soil_temperature_0_to_7cm variable", None)
    allow(r"With $W_c=[[a]]$ and $W_r=[[b]]$ the loss reduces", "definition: the v0.8 special case of the two-stage loss (tests/test_v09_falling_rate.py)")
    allow(r"A point value $\gamma_g=[[a]]$ requires a closed gate", "definition: zero community factor")
    allow(r"The gate is closed when $G_s=[[a]]$", "definition: closed capacity gate")
    allow(r"Wetting raised hydrogen oxidation [[a]]-fold in South Australian desert microcosms and [[b]]-fold in pooled Namib, Gobi and Mojave soils, as reported in the text of Jordaan et al.",
          "literature values quoted from Jordaan et al. (text); they set the lower end of the a0 range in data/external/twin_parameter_ranges.json",
          lambda d: abs(d.v8_params["dry_activity_floor"]["low"] - 1 / 1031) < 1e-5)
    chk(r"and [[a]]-fold at the Namib site C14-4", a=lambda d: d.namib("C14-4").fold)
    chk(r"(\SonoranVNinePairedDraws{} draws, seed [[a]])",
        a=lambda d: int(re.search(r"SEED\s*=\s*(\d+)", (ROOT / "reproducibility/v09/sonoran_stats.py").read_text()).group(1)))
    allow(r"([[a]] interval \SonoranVNineCampaignRmseDiffLow{}", "interval level of the Sonoran bootstrap (reviews/v09/sonoran_stats.json)")
    allow(r"with its [[a]] campaign-cluster bootstrap interval", "interval level of the Sonoran bootstrap (reviews/v09/sonoran_stats.json)")
    allow(r"Difference [[[a]] interval]", "table header: interval level", None)
    chk(r"and pressure with a [[a]] mm event", a=_tw)
    chk(r"A direction is called determined when at least [[a]] of runs share its sign",
        a=lambda d: float(re.search(r"DETERMINED\s*=\s*([\d.]+)", d.src["reproducibility/v09/uq.py"]).group(1)) * 100)
    nd = lambda d, k: d.v8_run["designs"][k]["n"]
    allow("a closed capacity gate entails $\\gamma_g=[[a]]$, $k_g=[[b]]$ and $J_g=[[c]]$, and $\\psi\\leq\\psi_d$ entails $A=a_[[e]]$",
          "definition: zero propagation rules of the deductive closure (identification.closure)")
    allow("site-bootstrap [[a]] interval", "interval level; key site_bootstrap_95_percentile in the audit outputs",
          lambda d: all("site_bootstrap_95_percentile" in c for c in d.aud["matched_compartment_contrasts"]))
    allow("within-site bootstrap [[a]] interval", "interval level; percentile bootstrap, see reviews/v05/namib_hydration_contrasts.tsv")
    allow("Endpoint & Contrast & Pairs & Mean difference & [[a]] interval", "table header: interval level; percentile bootstrap, see audit.json",
          lambda d: True)
    allow("Ridge-minus-baseline RMSE differences with site-bootstrap [[a]] intervals", "interval level; percentile bootstrap, see audit.json",
          lambda d: True)
    allow("In Namib Desert microcosms, [[a]] $\\mu$L of added water", "design input of the cited Namib experiment (Tribbia et al.), see reviews/v05/external-evaluation-protocol.md")
    allow("over [[a]] days, using a shared initial state", "design input, see process/contract: 14-day horizon fixed in reproducibility/v06/analyse.py",
          lambda d: _src_num(d, "analyse.py", r"for day in range\((\d+)\)") == 14)
    allow("bulk subsurface soil at a nominal depth of [[a]]--[[b]] cm", "sampling protocol of the primary programme; not an analysis output")
    allow("percentages to $[[a]]\\pm[[b]]%$", "closure tolerance of the evidence builder, see src/eq_biodt/v03/evidence.py")
    allow("and [[a]] g soil mass", "design input of the cited Namib experiment (Tribbia et al.), see reviews/v05/external-evaluation-protocol.md")
    allow("Hydration contrasts match the source batch, and uncertainty resamples the four source batches within each plot ([[a]] draws)",
          "design input, see process/contract: bootstrap draws in reproducibility/v05/external_transfer.py",
          lambda d: "(5000," in d.src["reproducibility/v05/external_transfer.py"].replace(" ", ""))
    allow("translates uniquely to $\\mathrm{do}(W=[[a]]L\\theta^*)$", "definition: water content to storage, theta = W/(1000 L)")
    allow("The reference scenarios use $\\gamma_g=[[a]]$", "definition: reference community factor of the model (Methods eq. for gamma)")
    allow("Third, if $\\gamma_g=[[a]]$ for a community", "definition: closed deductive gate, see Methods")
    allow("sets $v_{CO}=[[a]]$ without CO-carrier entailment", "definition of the admission gate, see Methods and src/eq_biodt/v03/resources.py")
    allow("If $\\gamma_g=[[a]]$, then $k_g=[[b]]$ and $J_g=[[c]]$ in every regime", "definition: consequences of the closed deductive gate, see Methods")
    allow("so their sum is free to differ from [[a]] in", "arithmetic constant (percentages)")
    allow("[[a]]--[[b]] interval", "quantile interval level (5th to 95th percentile, q05 and q95 in reviews/v08/uq/*.json)",
          lambda d: all("q05" in o and "q95" in o for o in d.v8_all_outputs()))
    allow("[[a]] intervals; seed derived", "bootstrap confidence interval level (95%, see src/eq_biodt/v03/uq.py)")


# ----------------------------------------------------------------------------------------------- macros
def macro_expectations():
    """Independent recomputation of every value macro that the text uses (name -> callable giving the value)."""
    E = {}
    E["ReferenceMAGs"] = lambda d: d.res["reference_MAGs"]
    E["CBBFull"] = lambda d: d.ont["entailed_class_counts"]["CBBCompleteMAG"]
    E["HtwoCBB"] = lambda d: d.ont["entailed_class_counts"]["H2AutotrophicCandidateMAG"]
    E["HtwoCBBStrict"] = lambda d: d.ont["entailed_class_counts"]["HighQualityH2AutotrophicCandidateMAG"]
    E["DualHtwoCO"] = lambda d: d.ont["entailed_class_counts"]["DualH2COAutotrophicCandidateMAG"]
    E["AmbiguousSamples"] = lambda d: d.pc["ambiguous_marginals"]
    E["TestVisits"] = lambda d: d.res["test_visits"]
    E["ConformalCoverage"] = lambda d: d.res["conformal_90_coverage_ridge"] * 100
    E["MappedSamples"] = lambda d: d.pc["usable_mapping_samples"]
    E["ClosedCOGates"] = lambda d: int((d.ps.q_co == 0).sum())
    E["ClosedCOZeroEffects"] = lambda d: int((d.ps.q_co == 0).sum()) * 3 * 2   # samples x schedules x couplings
    E["VersionMembers"] = lambda d: len(d.tvt)
    E["VersionSingleFirst"] = lambda d: int((d.tvt.uptake_single_pulse > d.tvt.uptake_four_pulses).sum())
    E["VersionFourFirst"] = lambda d: int((d.tvt.uptake_four_pulses > d.tvt.uptake_single_pulse).sum())
    E["VersionEffectSingleLow"] = lambda d: (d.tvt.uptake_single_pulse - d.tvt.control).min() * UM
    E["VersionEffectSingleHigh"] = lambda d: (d.tvt.uptake_single_pulse - d.tvt.control).max() * UM
    E["RefHtwoSingle"] = lambda d: d.nc("single_pulse") * UM
    E["RefHtwoFour"] = lambda d: d.nc("four_pulses") * UM
    for comp, name in (("Surface", "Surface"), ("Deep", "Deep"), ("PlantRoot", "Root")):
        E[f"HtwoPropSingleMedian{name}"] = (lambda c: lambda d: d.ps[d.ps.compartment == c].h2eff_proportional_single_pulse.median() * UM)(comp)
    E["GraphNodes"] = lambda d: len(d.adm)
    E["AdmissibleNodes"] = lambda d: int((d.adm.verdict == "admissible").sum())
    E["AdmissibleInputs"] = lambda d: int(((d.adm.verdict == "admissible") & (d.adm.zone == "exogenous_manipulable")).sum())
    E["AdmissibleStates"] = lambda d: int(((d.adm.verdict == "admissible") & (d.adm.zone == "causal")).sum())
    # matched contrast, proportional coupling, single pulse: Deep minus root
    E["ContrastDeepRootEst"] = lambda d: d.matched_contrast("Deep", "PlantRoot", "h2eff_proportional_single_pulse")[0] * UM
    E["ContrastDeepRootVisits"] = lambda d: d.matched_contrast("Deep", "PlantRoot", "h2eff_proportional_single_pulse")[1]
    E["ContrastDeepSurfaceVisits"] = lambda d: d.matched_contrast("Deep", "Surface", "h2eff_proportional_single_pulse")[1]
    ci = lambda d: next(c for c in d.v6["paired"]["contrasts"] if c["coupling"] == "proportional" and c["contrast"] == "Deep minus PlantRoot")
    E["ContrastDeepRootLow"] = lambda d: ci(d)["site_bootstrap_95_percentile"][0] * UM
    E["ContrastDeepRootHigh"] = lambda d: ci(d)["site_bootstrap_95_percentile"][1] * UM
    # version relevance demonstration
    def vt(d, psi):
        return next(t for t in d.vr["targets"] if t["psi_mpa"] == psi)
    for tag, psi in (("Strong", -1.0), ("Mild", -0.4)):
        for ver, vt_ in (("matric", "Matric"), ("osmotic", "Osmotic")):
            E[f"Psi{tag}{vt_}A"] = (lambda p, v: lambda d: vt(d, p)["versions"][v]["A"])(psi, ver)
            E[f"Psi{tag}{vt_}JHtwo"] = (lambda p, v: lambda d: vt(d, p)["versions"][v]["J_h2_mol_m2_s"] * NM)(psi, ver)
            E[f"Psi{tag}{vt_}Water"] = (lambda p, v: lambda d: vt(d, p)["versions"][v]["water_mm"])(psi, ver)
            E[f"Psi{tag}{vt_}Salt"] = (lambda p, v: lambda d: vt(d, p)["versions"][v]["salt_mol_m2"] / vt(d, p)["versions"][v]["water_mm"])(psi, ver)
    E["PsiMildUptakeMatric"] = lambda d: vt(d, -0.4)["versions"]["matric"]["h2_uptake_3d_mol_m2"] * UM
    E["PsiMildUptakeOsmotic"] = lambda d: vt(d, -0.4)["versions"]["osmotic"]["h2_uptake_3d_mol_m2"] * UM
    E = v8_macro_expectations(E)
    return {k: v for k, v in E.items() if v is not None}


# ----------------------------------------------------------------------------------------------- v0.8 macros (reviews/v08/questions)
def sig(value, digits):
    """Round to a number of significant digits (the precision of a generated macro)."""
    return 0.0 if value == 0 else float(f"{float(value):.{digits - 1}e}")


def pct_sig(value):
    """Percentage-change macros carry 3 significant digits from 10 upwards and 2 below; None (abstention) -> 'abstains'."""
    if value is None:
        return ABSTAINS
    return sig(value, 3 if abs(sig(value, 2)) >= 10 else 2)


# macro prefix -> (question, series, level index, output): the sampled levels that the text reports
V8_PCT_LEVELS = {
    "QRainFour": ("rain-pattern", "rain-schedule", 2, "h2_uptake_change_pct"),
    "QRainDrizzle": ("rain-pattern", "rain-schedule", 3, "h2_uptake_change_pct"),
    "QDripDaily": ("drip-or-flood", "irrigation-interval", 0, "h2_uptake_change_pct"),
    "QDripThreeDay": ("drip-or-flood", "irrigation-interval", 1, "h2_uptake_change_pct"),
    "QDripTenDay": ("drip-or-flood", "irrigation-interval", 2, "h2_uptake_change_pct"),
    "QCloudFive": ("cloud-seeding", "seeding-intensity", 1, "h2_uptake_change_pct"),
    "QCloudTen": ("cloud-seeding", "seeding-intensity", 2, "h2_uptake_change_pct"),
    "QCloudTwenty": ("cloud-seeding", "seeding-intensity", 3, "h2_uptake_change_pct"),
    "QSaltyFreshDaily": ("salty-water", "daily-irrigation", 0, "h2_uptake_change_pct"),
    "QSaltyTwo": ("salty-water", "daily-irrigation", 1, "h2_uptake_change_pct"),
    "QSaltyFour": ("salty-water", "daily-irrigation", 2, "h2_uptake_change_pct"),
    "QSaltyEight": ("salty-water", "daily-irrigation", 3, "h2_uptake_change_pct"),
    "QHotterFour": ("hotter", "warmer-climate", 3, "h2_uptake_change_pct"),
    "QHotterSoilFour": ("hotter", "warmer-soil-only", 3, "h2_uptake_change_pct"),
    "QHotterSoilTen": ("hotter", "warmer-soil-only", 4, "h2_uptake_change_pct"),
    "QMulchHalf": ("mulch-shade", "mulch-only", 1, "h2_uptake_change_pct"),
    "QMulchFull": ("mulch-shade", "mulch-only", 2, "h2_uptake_change_pct"),
    "QShadeHalf": ("mulch-shade", "shade-only", 1, "h2_uptake_change_pct"),
    "QShadeFull": ("mulch-shade", "shade-only", 2, "h2_uptake_change_pct"),
    "QMulchShadeFull": ("mulch-shade", "mulch-and-shade", 2, "h2_uptake_change_pct"),
    "QSolarHalf": ("solar-park", "panel-cover", 1, "h2_uptake_change_pct"),
    "QSolarFull": ("solar-park", "panel-cover", 2, "h2_uptake_change_pct"),
    "QCompactionOne": ("compaction", "offroad-passes", 1, "h2_uptake_change_pct"),
    "QCompactionTen": ("compaction", "offroad-passes", 2, "h2_uptake_change_pct"),
    "QCompactionFifty": ("compaction", "offroad-passes", 3, "h2_uptake_change_pct"),
    "QCompactionDirect": ("compaction", "direct-porosity-v06", 0, "h2_uptake_change_pct"),
    "QBiocharOne": ("biochar", "biochar-dose", 1, "h2_uptake_change_pct"),
    "QBiocharTwo": ("biochar", "biochar-dose", 2, "h2_uptake_change_pct"),
    "QBiocharFive": ("biochar", "biochar-dose", 3, "h2_uptake_change_pct"),
    "QAirHtwoOneHalf": ("air-hydrogen", "h2-multiplier", 1, "h2_uptake_change_pct"),
    "QAirHtwoDouble": ("air-hydrogen", "h2-multiplier", 2, "h2_uptake_change_pct"),
    "QAirHtwoTen": ("air-hydrogen", "h2-multiplier", 3, "h2_uptake_change_pct"),
    "QAddingOnePct": ("adding-microbes", "V53PRr2-proportional", 1, "co_uptake_change_pct"),
    "QAddingFivePct": ("adding-microbes", "V53PRr2-proportional", 2, "co_uptake_change_pct"),
}
# macro prefix -> question whose headline inputs rank the S_T macros
V8_HEADLINES = {"QRainFour": "rain-pattern", "QDripTenDay": "drip-or-flood", "QCloudTen": "cloud-seeding",
                "QSaltyEight": "salty-water", "QAlfalfaSa": "alfalfa-bacterium", "QHotterFour": "hotter",
                "QMulchFull": "mulch-shade", "QSolarFull": "solar-park", "QCompactionFifty": "compaction",
                "QBiocharFive": "biochar", "QMissingCOOpen": "missing-co-genes", "QAddingOnePct": "adding-microbes",
                "QAirHtwoDouble": "air-hydrogen", "QCarbonBound": "carbon-fixation"}


V9_ANSWER_NAMES = {"reference_scenario": "RefScen", "joint_12mm": "JointTwelve", "joint_wc0": "JointWcZero", "joint_nasa": "JointNasa"}
V9_STRATUM_NAMES = {"hot_fast": "HotFast", "mild_slow": "MildSlow", "dry_start": "DryStart", "wet_start": "WetStart",
                    "small_event": "SmallEvent", "large_event": "LargeEvent"}


def v8_macro_expectations(E):
    """Independent recomputation of the macros of paper/tables/v08_numbers.tex from reviews/v08/questions/*.json."""
    for prefix, (slug, series, lvl, key) in V8_PCT_LEVELS.items():
        o = lambda d, s=slug, r=series, l=lvl, k=key: d.v8_q_out(s, r, l, k)
        E[prefix + "Median"] = lambda d, o=o: pct_sig(o(d)["median"])
        E[prefix + "Low"] = lambda d, o=o: pct_sig(o(d)["q05"])
        E[prefix + "High"] = lambda d, o=o: pct_sig(o(d)["q95"])
        E[prefix + "Ref"] = lambda d, o=o: pct_sig(o(d)["reference"])
        E[prefix + "Pneg"] = lambda d, o=o: ABSTAINS if o(d)["frac_neg"] is None else o(d)["frac_neg"] * 100
        E[prefix + "Ppos"] = lambda d, o=o: ABSTAINS if o(d)["frac_pos"] is None else o(d)["frac_pos"] * 100
        # v0.9: answers of the other input designs and of the scenario strata (question JSON "answers" block)
        for key, name in list(V9_ANSWER_NAMES.items()) + list(V9_STRATUM_NAMES.items()):
            b = lambda d, o=o, k=key: (o(d).get("answers") or {}).get(k) or ((o(d).get("answers") or {}).get("strata") or {}).get(k)
            E[prefix + name + "Median"] = lambda d, b=b: pct_sig(b(d)["median"])
            E[prefix + name + "Pneg"] = lambda d, b=b: b(d)["frac_neg"] * 100
            E[prefix + name + "Ppos"] = lambda d, b=b: b(d)["frac_pos"] * 100
    E["UQQuestions"] = lambda d: len(d.v8_idx["questions"])
    E["UQLevels"] = lambda d: d.v8_total_levels()
    E["UQOutputs"] = lambda d: d.v8_total_outputs()
    E["UQEvaluations"] = lambda d: d.v8_run.get("evaluations") or d.v8_run["full_run"]["evaluations"]
    E["UQHeadlinesAssumGeEightyFive"] = lambda d: sum(1 for q in d.v8_q.values() if q["uncertainty"]["group_ST"]["modeller_assumption"][0] >= 0.85)
    base = lambda d: d.v8_q_out("rain-pattern", "rain-schedule", 1, "h2_uptake_umol_m2")
    E["QBaseHtwoMedian"] = lambda d: sig(base(d)["median"], 3)
    E["QBaseHtwoLow"] = lambda d: sig(base(d)["q05"], 3)
    E["QBaseHtwoHigh"] = lambda d: sig(base(d)["q95"], 3)
    E["QBaseHtwoRef"] = lambda d: sig(base(d)["reference"], 4)
    E["QBaseHtwoSTkHtwo"] = lambda d: d.v8_q["rain-pattern"]["uncertainty"]["baseline_h2_ST"]["k_h2_s"][0]
    E["QBaseHtwoSTb"] = lambda d: d.v8_q["rain-pattern"]["uncertainty"]["baseline_h2_ST"]["retention_b"][0]
    E["QSaltyEightRefusalPct"] = lambda d: sig(d.v8_q_out("salty-water", "daily-irrigation", 3, "h2_uptake_change_pct")["refusal_fraction"] * 100, 2)
    cf = lambda d: d.v8_q_out("carbon-fixation", "baseline-12mm", 1, "c_fixed_upper_bound_g_m2_yr")
    E["QCarbonBoundMedian"] = lambda d: sig(cf(d)["median"], 2)
    E["QCarbonBoundLow"] = lambda d: sig(cf(d)["q05"], 2)
    E["QCarbonBoundHigh"] = lambda d: sig(cf(d)["q95"], 2)
    E["QCarbonBoundRef"] = lambda d: sig(cf(d)["reference"], 2)
    E["QCarbonBoundPctTen"] = lambda d: sig(100.0 * cf(d)["median"] / 10.0, 2)
    co = lambda d: d.v8_q_out("missing-co-genes", "co-gate-samples", 6, "co_uptake_umol_m2")
    E["QMissingCOOpenMedian"] = lambda d: sig(co(d)["median"], 3)
    E["QMissingCOOpenLow"] = lambda d: sig(co(d)["q05"], 3)
    E["QMissingCOOpenHigh"] = lambda d: sig(co(d)["q95"], 3)
    E["QMissingCOOpenSamples"] = lambda d: sum(
        1 for l in d.v8_q["missing-co-genes"]["series"][0]["levels"]
        if float(d.ps[d.ps["sample"] == l["x"]].q_co.iloc[0]) > 0.0)
    E["QMissingCOClosedSamples"] = lambda d: sum(
        1 for l in d.v8_q["missing-co-genes"]["series"][0]["levels"]
        if float(d.ps[d.ps["sample"] == l["x"]].q_co.iloc[0]) == 0.0)
    alf = lambda d: d.v8_q_out("alfalfa-bacterium", "C_fitted_fresh", 4, "relative_yield_alfalfa_sa187")
    E["QAlfalfaSaMedian"] = lambda d: sig(alf(d)["median"], 3)
    E["QAlfalfaSaLow"] = lambda d: sig(alf(d)["q05"], 3)
    E["QAlfalfaSaHigh"] = lambda d: sig(alf(d)["q95"], 3)
    for pre, src in (("QAlfalfaSa", alf), ("QCarbonBound", cf), ("QMissingCOOpen", co)):
        E[pre + "Pneg"] = lambda d, f=src: f(d)["frac_neg"] * 100
        E[pre + "Ppos"] = lambda d, f=src: f(d)["frac_pos"] * 100
    E["QAlfalfaVerifiedGroupST"] = lambda d: d.v8_q["alfalfa-bacterium"]["uncertainty"]["group_ST"]["verified_in_source"][0]
    E["QAlfalfaVerifiedGroupSTPct"] = lambda d: pct_sig(100.0 * d.v8_q["alfalfa-bacterium"]["uncertainty"]["group_ST"]["verified_in_source"][0])
    for prefix, slug in V8_HEADLINES.items():
        def ranked(d, s=slug):
            return sorted(d.v8_q[s]["uncertainty"]["ST"].items(), key=lambda kv: (-kv[1][0], kv[0]))
        E[prefix + "STOne"] = lambda d, r=ranked: r(d)[0][1][0]
        E[prefix + "STTwo"] = lambda d, r=ranked: r(d)[1][1][0]
        E[prefix + "GroupSTAssum"] = lambda d, s=slug: d.v8_q[s]["uncertainty"]["group_ST"]["modeller_assumption"][0]
    return v9_macro_expectations(E)


def v9_macro_expectations(E):
    """Independent sources of the v0.9 macros (gate states, designs, candidate gates, groups, Sonoran statistics)."""
    gs = lambda d: d.v9_ex["gate_states"]
    for cls, tag in (("COCarrierMAG", "CO"), ("H2CarrierMAG", "Htwo"), ("H2AutotrophicCandidateMAG", "Cand")):
        for st, nm in (("open", "Open"), ("closed", "Closed"), ("unresolved", "Unresolved")):
            E[f"Gate{tag}{nm}"] = lambda d, c=cls, s=st: gs(d)["state_counts"][c][s]
    E["GateCOUnresolvedRootAdjacent"] = lambda d: gs(d)["by_compartment"]["COCarrierMAG"]["PlantRoot"]["unresolved"]
    E["GateCandUnresolvedRootAdjacent"] = lambda d: gs(d)["by_compartment"]["H2AutotrophicCandidateMAG"]["PlantRoot"]["unresolved"]
    E["CandSameContig"] = lambda d: int((d.v9_cand.in_136.astype(bool) &
                                         d.v9_cand.same_contig_h2ase_rubisco.astype(str).str.lower().eq("true")).sum())
    ph = lambda d: d.v9_mag[d.v9_mag.phylum.fillna("").ne("")]
    E["PhylaLegacy"] = lambda d: ph(d).phylum.nunique()
    E["PhylaLegacyBacteria"] = lambda d: ph(d)[ph(d).domain == "Bacteria"].phylum.nunique()
    E["PhylaLegacyArchaea"] = lambda d: ph(d)[ph(d).domain == "Archaea"].phylum.nunique()
    for des, nm in (("process", "Process"), ("joint12", "JointTwelve"), ("joint", "Joint"), ("joint_nasa", "JointNasa")):
        E[f"UQN{nm}"] = lambda d, x=des: d.v8_run["designs"][x]["n"]
    E["UQTasks"] = lambda d: d.v8_run["tasks"]
    E["UQConvLevelsFlagged"] = lambda d: d.v8_run["convergence"]["levels_flagged"]
    E["UQConvOutputsFlagged"] = lambda d: d.v8_run["convergence"]["outputs_flagged"]
    E["UQConvLevelsChecked"] = lambda d: d.v8_run["convergence"]["levels_checked"]
    E["UQCrossTasks"] = lambda d: d.v8_run["cross_machine"]["tasks"]
    E["UQCrossValues"] = lambda d: d.v8_run["cross_machine"]["values"]
    E["UQCrossMaxRelDiff"] = lambda d: f"{d.v8_run['cross_machine']['max_relative_difference']:.1e}"
    hl = lambda d, k: d.v9_hg["contrasts_mapped_share_pp"][k]["shallow_subsurface_minus_root_adjacent"]
    E["HydOneLContrast"] = lambda d: hl(d, "h2_1l")["mean_pp"]
    E["HydOneLContrastLow"] = lambda d: hl(d, "h2_1l")["ci95_pp"][0]
    E["HydOneLContrastHigh"] = lambda d: hl(d, "h2_1l")["ci95_pp"][1]
    g = lambda d, k: d.v9_cg["gates"][k]
    E["CandGuncPassHtwo"] = lambda d: g(d, "gunc_pass")["counts_lower"]["136"]
    E["CandBonaFideHtwo"] = lambda d: g(d, "bona_fide_rubisco")["counts_lower"]["136"]
    E["CandBonaFideHtwoUpper"] = lambda d: g(d, "bona_fide_rubisco")["counts_upper"]["136"]
    cc = lambda d, k: g(d, k)["downstream_lower"]["contrast_cbb_share_shallow_subsurface_minus_root_adjacent"]
    E["CandStrictContrast"] = lambda d: cc(d, "strict")["mean_pp"]
    E["CandNotFailContrast"] = lambda d: cc(d, "gunc_not_fail")["mean_pp"]
    fs = lambda d: d.v9_fs["floor_share_of_uptake"]
    E["FloorShareMedian"] = lambda d: round(100 * fs(d)["median"])
    E["FloorShareLow"] = lambda d: round(100 * fs(d)["q05"])
    E["FloorShareHigh"] = lambda d: round(100 * fs(d)["q95"])
    tr = lambda d, c: d.v9_mag[c].astype(str).eq("True")
    for grp, nm in (("h2_1l", "OneL"), ("h2_1h", "OneH"), ("h2_2a", "TwoA")):
        E["CBBGroup" + nm] = lambda d, grp=grp: int((tr(d, "cbb_all_steps_detected") & tr(d, grp)).sum())
    E["QCarbonBoundSampleShare"] = lambda d: 100 * float(d.ev.set_index("sample").at["F14Dr1", "h2_cbb_all_steps_share_mapped"])
    E["QCarbonBoundRefScenMedian"] = lambda d: sig(next(l for s in d.v8_q["carbon-fixation"]["series"] if s["id"] == "baseline-12mm"
                                                       for l in s["levels"] if l["sample"] == "F14Dr1")
                                                  ["outcomes"]["c_fixed_upper_bound_g_m2_yr"]["answers"]["reference_scenario"]["median"], 2)
    co_lv = lambda d: d.v8_q["missing-co-genes"]["series"][0]["levels"]
    E["QMissingCOUnresolvedSamples"] = lambda d: sum("genome not resolved" in l["label"] for l in co_lv(d))
    E["QMissingCOMappedSamples"] = lambda d: sum("genome mapped" in l["label"] for l in co_lv(d))
    # energy budget (v0.9 D9): from the gathered joint-design levels (reviews/v09/uq/joint/<slug>.json, key 'energy')
    def en_lvl(d, slug, sid, li):
        doc = json.loads((ROOT / f"reviews/v09/uq/joint/{slug}.json").read_text())
        return next(l for s_ in doc["series"] if s_["id"] == sid for l in s_["levels"] if int(l["level"]) == li)["energy"]["joint"]
    epre = {"QRainFour": ("rain-pattern", "rain-schedule", 2), "QRainDrizzle": ("rain-pattern", "rain-schedule", 3),
            "QDripTenDay": ("drip-or-flood", "irrigation-interval", 2), "QCloudTen": ("cloud-seeding", "seeding-intensity", 2),
            "QHotterFour": ("hotter", "warmer-climate", 3), "QHotterSoilTen": ("hotter", "warmer-soil-only", 4),
            "QMulchFull": ("mulch-shade", "mulch-only", 2), "QShadeFull": ("mulch-shade", "shade-only", 2),
            "QSolarFull": ("solar-park", "panel-cover", 2), "QCompactionFifty": ("compaction", "offroad-passes", 3),
            "QBiocharFive": ("biochar", "biochar-dose", 3), "QAddingOnePct": ("adding-microbes", "V53PRr2-proportional", 1),
            "QAirHtwoDouble": ("air-hydrogen", "h2-multiplier", 2)}
    for pre, loc in epre.items():
        for k, tag in (("power_change_pct", "Power"), ("nstar_change_pct", "Nstar"), ("maintenance_change_pct", "Maint")):
            E[pre + tag + "Median"] = lambda d, loc=loc, k=k: pct_sig(en_lvl(d, *loc)[k]["median"])
            E[pre + tag + "Pneg"] = lambda d, loc=loc, k=k: en_lvl(d, *loc)[k]["frac_neg"] * 100
            E[pre + tag + "Ppos"] = lambda d, loc=loc, k=k: en_lvl(d, *loc)[k]["frac_pos"] * 100
    for name, li in (("Base", 1), ("Dry", 0)):
        for out, tag in (("power_h2_w_m2", "PowerHtwo"), ("power_co_w_m2", "PowerCO"), ("nstar_culture_cells_g", "NstarCulture"),
                         ("nstar_basal_cells_g", "NstarBasal"), ("coverage_culture", "CoverageCulture"), ("coverage_basal", "CoverageBasal")):
            for q, qn in (("median", "Median"), ("q05", "Low"), ("q95", "High")):
                E[f"Energy{name}{tag}{qn}"] = lambda d, li=li, out=out, q=q: sig(en_lvl(d, "rain-pattern", "rain-schedule", li)[out][q], 2)
    # external test of the capacity-to-rate link (data/external/trace_gas_external/derived/external_test/*.tsv)
    def xs(d):
        if not hasattr(d, "_xs"):
            d._xs = pd.read_csv(ROOT / "data/external/trace_gas_external/derived/external_test/external_test_statistics.tsv",
                                sep="\t", dtype=str)
        return d._xs

    def xrow(d, section, gas, study, subset, pred, col):
        t = xs(d)
        r = t[(t.section == section) & (t.gas == gas) & (t.study == study) & (t.subset == subset) & (t.temperature_c == "10")
              & t.predictor.fillna("").str.startswith(pred)]
        assert len(r) == 1, (section, gas, study, subset, pred)
        return float(r.iloc[0][col])
    for name, args in {"ExtHutchHtwo": ("rank", "h2", "Hutchinson2026", "all 8 soils", "(a)"),
                       "ExtHutchSixteen": ("rank", "h2", "Hutchinson2026", "all 8 soils", "(c)"),
                       "ExtOrtizSixteen": ("rank", "h2", "Ortiz2021", "16 soils", "(c)"),
                       "ExtRaySixteen": ("rank", "h2", "Ray2022", "6 site means", "(c)"),
                       "ExtPooledSixteen": ("pooled", "h2", "pooled within-study ranks (H+O+R)", "all", "(c)"),
                       "ExtHutchDensity": ("rank", "h2", "Hutchinson2026", "all 8 soils", "(b)"),
                       "ExtOrtizDensity": ("rank", "h2", "Ortiz2021", "16 soils", "(b)"),
                       "ExtRayDensity": ("rank", "h2", "Ray2022", "6 site means", "(b)"),
                       "ExtPooledDensity": ("pooled", "h2", "pooled within-study ranks (H+O+R)", "all", "(b)"),
                       "ExtHutchCO": ("rank", "co", "Hutchinson2026", "all 8 soils", "(a)"),
                       "ExtOrtizHtwo": ("rank", "h2", "Ortiz2021", "16 soils", "(a)"),
                       "ExtOrtizCO": ("rank", "co", "Ortiz2021", "16 soils (3 below detection tied lowest)", "(a)"),
                       "ExtRayHtwo": ("rank", "h2", "Ray2022", "6 site means", "(a)"),
                       "ExtPooledHtwo": ("pooled", "h2", "pooled within-study ranks (H+O+R)", "all", "(a)"),
                       "ExtPooledCO": ("pooled", "co", "pooled within-study ranks (H+O)", "all", "(a)")}.items():
        E[name + "Rho"] = lambda d, a=args: xrow(d, *a, "estimate")
        E[name + "P"] = lambda d, a=args: xrow(d, *a, "p_two_sided")
    E["ExtHutchN"] = lambda d: xrow(d, "rank", "h2", "Hutchinson2026", "all 8 soils", "(a)", "n")
    E["ExtOrtizN"] = lambda d: xrow(d, "rank", "h2", "Ortiz2021", "16 soils", "(a)", "n")
    E["ExtRayN"] = lambda d: xrow(d, "rank", "h2", "Ray2022", "6 site means", "(a)", "n")
    E["ExtPooledHtwoN"] = lambda d: xrow(d, "pooled", "h2", "pooled within-study ranks (H+O+R)", "all", "(a)", "n")
    E["ExtPooledCON"] = lambda d: xrow(d, "pooled", "co", "pooled within-study ranks (H+O)", "all", "(a)", "n")

    def xmag(d, study, gas):
        t = xs(d)
        r = t[(t.section == "magnitude") & (t.study == study) & (t.gas == gas) & (t.statistic == "median ratio predicted/measured")]
        return float(r.iloc[0].estimate)
    for name, a in {"ExtRatioHtwoHutch": ("Hutchinson2026", "h2"), "ExtRatioHtwoOrtiz": ("Ortiz2021", "h2"), "ExtRatioHtwoRay": ("Ray2022", "h2"),
                    "ExtRatioCOHutch": ("Hutchinson2026", "co"), "ExtRatioCOOrtiz": ("Ortiz2021", "co")}.items():
        E[name] = lambda d, a=a: xmag(d, *a)

    def xq(d, gas, col):
        t = xs(d)
        r = t[(t.section == "temperature") & (t.gas == gas) & (t.subset == "pooled (9 soils)") & t.statistic.str.contains("0C_to_Topt")]
        return float(r.iloc[0][col])
    for name, gas in (("ExtQtenHtwo", "h2"), ("ExtQtenCO", "co")):
        E[name] = lambda d, g=gas: xq(d, g, "estimate")
        E[name + "Low"] = lambda d, g=gas: xq(d, g, "ci_low")
        E[name + "High"] = lambda d, g=gas: xq(d, g, "ci_high")

    def xper(d, gas, stat):
        t = xs(d)
        r = t[(t.section == "temperature") & (t.study == "Hutchinson2026") & (t.gas == gas) & (t.statistic == stat)]
        return r.estimate.astype(float)
    E["ExtOptHtwoLow"] = lambda d: xper(d, "h2", "topt").min()
    E["ExtOptHtwoHigh"] = lambda d: xper(d, "h2", "topt").max()
    E["ExtOptCOLow"] = lambda d: xper(d, "co", "topt").min()
    E["ExtOptCOHigh"] = lambda d: xper(d, "co", "topt").max()
    E["ExtTempSoils"] = lambda d: len(xper(d, "h2", "topt"))
    E["ExtRatioScenHtwo"] = lambda d: sig(float(xper(d, "h2", "ratio_rak").median()), 2)
    E["ExtRatioScenCO"] = lambda d: sig(float(xper(d, "co", "ratio_rak").median()), 2)
    E["ExtModelRatioScen"] = lambda d: float(xs(d)[xs(d).statistic.fillna("").str.startswith("model Q10 factor")].iloc[0].estimate)
    # D10: thermal fit and warming bands (reviews/v09/thermal_fit.json, reviews/v09/energy.json)
    tf = lambda d: json.loads((ROOT / "reviews/v09/thermal_fit.json").read_text())["summary"]
    for gas, tag in (("h2", "Htwo"), ("co", "CO")):
        E[f"ThFit{tag}Median"] = lambda d, gas=gas: tf(d)[gas]["th_c"]["median"]
        E[f"DHd{tag}Median"] = lambda d, gas=gas: tf(d)[gas]["dhd_kj_mol"]["median"]
        E[f"DHd{tag}Low"] = lambda d, gas=gas: tf(d)[gas]["dhd_kj_mol"]["q25"]
        E[f"DHd{tag}High"] = lambda d, gas=gas: tf(d)[gas]["dhd_kj_mol"]["q75"]
    E["ThLow"] = lambda d: d.v8_params["high_temp_h2_c"]["low"]
    E["ThHigh"] = lambda d: d.v8_params["high_temp_h2_c"]["high"]
    ed = lambda d: json.loads((ROOT / "reviews/v09/energy.json").read_text())["d10"]
    E["HotterFourBandCoolUptake"] = lambda d: pct_sig(ed(d)["plus4_by_temperature"][0]["h2_uptake_change_pct"]["median"])
    E["HotterFourBandHotUptake"] = lambda d: pct_sig(ed(d)["plus4_by_temperature"][-1]["h2_uptake_change_pct"]["median"])
    E["HotterFourBandCoolNstar"] = lambda d: pct_sig(ed(d)["plus4_by_temperature"][0]["nstar_change_pct"]["median"])
    E["HotterFourBandHotNstar"] = lambda d: pct_sig(ed(d)["plus4_by_temperature"][-1]["nstar_change_pct"]["median"])
    E["NstarCultureCool"] = lambda d: sig(ed(d)["nstar_by_temperature"][0]["nstar_culture_cells_g"]["median"], 2)
    E["NstarCultureHot"] = lambda d: sig(ed(d)["nstar_by_temperature"][-1]["nstar_culture_cells_g"]["median"], 2)
    E["HotterSoilTenAbstainPct"] = lambda d: 100 * ed(d)["plus10_soil"]["refusal_fraction"]
    hn = lambda d: json.loads((ROOT / "reviews/v09/energy_direction_halfn.json").read_text())
    E["EnergyDirHalfMinShare"] = lambda d: 100 * min(v["half_share"] for r in hn(d)["levels"].values() for v in r.values() if v["full_share"] >= .95)
    E["EnergyDirMaxShareDiff"] = lambda d: max(100 * abs(v["full_share"] - v["half_share"]) for r in hn(d)["levels"].values()
                                               for v in r.values() if v["full_share"] >= .95)
    E["EnergyConvLevelsFlagged"] = lambda d: d.v8_run["energy_convergence"]["levels_flagged"]
    E["EnergyConvLevelsChecked"] = lambda d: d.v8_run["energy_convergence"]["levels_checked"]
    # energy thermodynamics, tiers, ceiling (data/external/energy_parameters.json via src/eq_biodt/v03/energy.py; reviews/v09/energy.json)
    from eq_biodt.v03 import energy as _en
    E["EnergyDGHtwoTen"] = lambda d: sig(_en.dg("h2", 283.15, p_gas_bar=0.53e-6, p_o2_bar=0.2095) / 1e3, 4)
    E["EnergyDGHtwoTenStd"] = lambda d: sig(_en.dg("h2", 283.15, p_gas_bar=0.53e-6, p_o2_bar=0.2095, temperature_corrected=False) / 1e3, 4)
    E["EnergyPCulture"] = lambda d: sig(_en.registry()["maintenance"]["tiers"]["culture"]["power_w_cell"], 3)
    E["EnergyPBasal"] = lambda d: sig(_en.registry()["maintenance"]["tiers"]["basal"]["power_w_cell"], 2)
    eb = lambda d: json.loads((ROOT / "reviews/v09/energy.json").read_text())["budget"]["carbon_fixation_F14Dr1"]
    E["EnergyCeilingInfeasibleCulture"] = lambda d: 100 * eb(d)["infeasible_share"]["culture"]
    E["EnergyCeilingInfeasibleBasal"] = lambda d: 100 * eb(d)["infeasible_share"]["basal"]
    E["EnergyCeilingNetBasalMedian"] = lambda d: sig(eb(d)["net_ceiling_g_c_m2_yr"]["basal"]["median"], 2)
    E["EnergyCeilingNetCultureMedian"] = lambda d: sig(eb(d)["net_ceiling_g_c_m2_yr"]["culture"]["median"], 2)
    thermal_src = lambda d: re.search(r"CultureAllPositiveSixty = (\d+) of CultureAssayed = (\d+)",
                                      d.v8_params["high_temp_h2_c"]["source"]["page_or_table"])
    E["ThermalColonies"] = lambda d: int(thermal_src(d).group(1))
    E["ThermalCultures"] = lambda d: int(thermal_src(d).group(2))

    def peak_band(d):
        b = max(ed(d)["nstar_by_temperature"], key=lambda r: r["h2_uptake_umol_m2"]["median"])
        return f"{b['temp_c'][0]:g}--{b['temp_c'][1]:g}"
    E["UptakePeakBand"] = peak_band
    E["ScenSoilMaxAboveFiftyPct"] = lambda d: round(100 * next(e for e in json.loads((ROOT / "data/external/scenario_ranges.json").read_text())["settings"]
                                                          if e["id"] == "soil_temp_c_daily_max")["extra"]["fraction_above_50c"])
    E["NstarPmCount"] = lambda d: len(json.loads((ROOT / "reviews/v09/energy.json").read_text())["nstar_determined_every_stratum"])
    # Sonoran statistics (reviews/v09/sonoran_stats.json)
    lo = lambda d: d.v9_son["loco"]["models"]
    pc = lambda d: d.v9_son["calibrated_vs_training_mean"]
    E["SonoranVNineNumMeans"] = lambda d: d.v9_son["loco"]["n_means"]
    E["SonoranVNineNumCampaigns"] = lambda d: d.v9_son["loco"]["n_campaigns"]
    E["SonoranVNineRmseCalibrated"] = lambda d: lo(d)["calibrated_retention"]["rmse"]
    E["SonoranVNineRmseTrainingMean"] = lambda d: lo(d)["training_mean"]["rmse"]
    E["SonoranVNineRtwoCalibrated"] = lambda d: lo(d)["calibrated_retention"]["r2_oof"]
    E["SonoranVNineRtwoTrainingMean"] = lambda d: lo(d)["training_mean"]["r2_oof"]
    E["SonoranVNineRmseDiff"] = lambda d: pc(d)["observed"]["rmse_diff"]
    E["SonoranVNinePairedDraws"] = lambda d: pc(d)["paired_bootstrap_16"]["draws"]
    E["SonoranVNinePairedRmseDiffLow"] = lambda d: pc(d)["paired_bootstrap_16"]["rmse_diff_ci95"][0]
    E["SonoranVNinePairedRmseDiffHigh"] = lambda d: pc(d)["paired_bootstrap_16"]["rmse_diff_ci95"][1]
    E["SonoranVNineCampaignDraws"] = lambda d: pc(d)["campaign_cluster_bootstrap_exact_256"]["draws"]
    E["SonoranVNineCampaignRmseDiffLow"] = lambda d: pc(d)["campaign_cluster_bootstrap_exact_256"]["rmse_diff_ci95"][0]
    E["SonoranVNineCampaignRmseDiffHigh"] = lambda d: pc(d)["campaign_cluster_bootstrap_exact_256"]["rmse_diff_ci95"][1]
    E["SonoranVNineSignFlipP"] = lambda d: pc(d)["sign_flip_permutation_16_exact"]["p_two_sided_rmse"]
    E["SonoranVNineLopoRmseCalibrated"] = lambda d: d.v9_son["lopo"]["models"]["calibrated_retention"]["rmse"]
    E["SonoranVNineLopoRmseSameCampaignMean"] = lambda d: d.v9_son["lopo"]["models"]["same_campaign_training_mean"]["rmse"]
    v9_companion_macro_expectations(E)
    return v10_macro_expectations(v9_weather_macro_expectations(E))


def v9_companion_macro_expectations(E):
    """Macros of the biomass, thermal-prior, decision-condition and Sentinel-2 summaries (Bio..., Ogt..., Th..., Cond...,
    Sent...). Their generators format the values from stored result files (data/external/biomass/biomass_results.json,
    data/external/thermal_prior/thermal_prior.json, reviews/v09/conditions.json, data/external/sentinel2/
    diag_rain_events.tsv). The check regenerates each macro from those files and requires the text of the macro file to
    be identical, so a macro file that is older than its result file is caught. It does not recompute the result files:
    the per-run tables behind conditions.json are not in the repository."""
    sys.path.insert(0, str(ROOT))
    from reproducibility.v09.biomass.paper_numbers import M as bio
    from reproducibility.v09.conditions import macros as cond_macros
    from reproducibility.v09.sentinel2.greening_summary import m as sent
    cond = dict(re.findall(r"\\newcommand\{\\([A-Za-z]+)\}\{([^\n]*)\}", cond_macros(json.loads((ROOT / "reviews/v09/conditions.json").read_text()))))
    for src in (bio, cond, sent):
        for k, v in src.items():
            E[k] = lambda d, v=v: _as_macro_value(v)


def _as_macro_value(text):
    """A generated macro body in the form in which the verifier reads the macro file (compared as text)."""
    return text.replace("\\%", "%").replace("{,}", ",").strip()


def v9_weather_macro_expectations(E):
    """Sources of the real-weather macros (Wx..., Annual..., Sampled...): the gathered summaries reviews/v09/uq/{weather,
    weather_daily,weather_dry}/<slug>.json and reviews/v09/uq/annual/annual.json, the weather library and its provenance,
    and the registries. The macro names are those of reproducibility/v09/paper_numbers.py; the values are read here
    from the summaries, not from reviews/v09/weather.json."""
    sys.path.insert(0, str(ROOT))
    from reproducibility.v09.paper_numbers import (ANNUAL_BASE, ANNUAL_LEVELS, WX_BUDGET, WX_ENERGY, WX_PREFIXES, WX_STRATA)
    from reproducibility.v09.uq_exhibits import ITEMS
    cache = {}

    def J(rel):
        if rel not in cache:
            cache[rel] = json.loads((ROOT / rel).read_text())
        return cache[rel]

    def lvl(design, slug, sid, li):
        doc = J(f"reviews/v09/uq/{design}/{slug}.json")
        return next(l for s_ in doc["series"] if s_["id"] == sid for l in s_["levels"] if int(l["level"]) == int(li))

    def summ(design, loc, key, stratum=None):
        l = lvl(design, *loc)
        return (l["joint"] if stratum is None else l["strata"][stratum]["outputs"])[key]

    val = lambda key, v: pct_sig(v) if key.endswith("_pct") else sig(v, 3)
    prov = lambda: J("data/external/weather_library/weather_library.provenance.json")

    def lib():
        if "lib" not in cache:
            z = np.load(ROOT / "data/external/weather_library/weather_library.npz")
            cache["lib"] = {k: z[k] for k in z.files}
        return cache["lib"]
    soil_max = lambda: lib()["soil_temperature_dc"].max(axis=2) / 10.0
    E["WxSites"] = lambda d: len(lib()["sites"])
    E["WxSiteDays"] = lambda d: int(soil_max().size)
    E["WxEventWindows"] = lambda d: len(lib()["event_windows"])
    E["WxEventSites"] = lambda d: len(set(lib()["event_windows"][:, 0].tolist()))
    E["WxDryWindows"] = lambda d: len(lib()["dry_windows"])
    E["WxSiteYears"] = lambda d: len(lib()["site_years"])
    E["WxEventSoilAboveFiftyPct"] = lambda d: 100 * float(np.mean([(soil_max()[i, j:j + 14] > 50).any() for i, j in lib()["event_windows"]]))
    E["WxSiteDaysSoilAboveFiftyPct"] = lambda d: 100 * float((soil_max() > 50).mean())
    E["WxSiteDaysBelowZero"] = lambda d: int((lib()["soil_temperature_dc"].min(axis=2) < 0).sum())
    E["WxSoilMax"] = lambda d: float(lib()["soil_temperature_dc"].max()) / 10
    E["WxSoilMin"] = lambda d: float(lib()["soil_temperature_dc"].min()) / 10
    E["WxDailyRange"] = lambda d: float((lib()["soil_temperature_dc"].max(axis=2) - lib()["soil_temperature_dc"].min(axis=2)).mean()) / 10
    thp = lambda g: J("data/external/thermal_prior/thermal_prior.json")["th_prior"][g]
    for g, tag in (("h2", "Htwo"), ("co", "CO")):
        E[f"SampledTh{tag}Low"] = lambda d, g=g: thp(g)["th_q05"]
        E[f"SampledTh{tag}Mode"] = lambda d, g=g: thp(g)["th_median"]
        E[f"SampledTh{tag}High"] = lambda d, g=g: thp(g)["th_q95"]
    bio = lambda: J("data/external/biomass/biomass_results.json")["density"]["all"]["genomes_g"]
    E["SampledDensityLow"] = lambda d: sig(bio()["q05"], 2)
    E["SampledDensityMedian"] = lambda d: sig(bio()["median"], 2)
    E["SampledDensityHigh"] = lambda d: sig(bio()["q95"], 2)
    E["SampledDensitySamples"] = lambda d: bio()["n"]

    from reproducibility.v09.weather_sweep import convergence as _conv
    conv = lambda: cache.setdefault("conv", _conv(ROOT / "reviews/v09/uq"))
    for design, tag in (("weather", "Wx"), ("weather_daily", "WxDaily"), ("weather_dry", "WxDry")):
        E[f"{tag}N"] = lambda d, x=design: min(conv()[x]["n"])
        E[f"{tag}NMax"] = lambda d, x=design: max(conv()[x]["n"])
        E[f"{tag}ConvLevels"] = lambda d, x=design: conv()[x]["levels"]
        E[f"{tag}ConvOutputsChecked"] = lambda d, x=design: conv()[x]["outputs_checked"]
        E[f"{tag}ConvMedianFlagged"] = lambda d, x=design: len(conv()[x]["median_flagged"])
        E[f"{tag}ConvOuterFlagged"] = lambda d, x=design: len(conv()[x]["outer_flagged"])
        E[f"{tag}ConvLevelsOuterFlagged"] = lambda d, x=design: conv()[x]["levels_outer_flagged"]
    E["AnnualN"] = lambda d: J("reviews/v09/uq/annual/annual.json")["n"]
    E["AnnualConvOutputsChecked"] = lambda d: conv()["annual"]["outputs_checked"]
    E["AnnualConvMedianFlagged"] = lambda d: len(conv()["annual"]["median_flagged"])
    E["AnnualConvOuterFlagged"] = lambda d: len(conv()["annual"]["outer_flagged"])
    E["AnnualConvLevelsOuterFlagged"] = lambda d: len({x.split("|")[0] for x in conv()["annual"]["outer_flagged"]})

    def direction(b):
        if b.get("frac_neg") is None:            # the twin abstains in every run of this level
            return "not determined"
        if b.get("n") is not None and b.get("refused") is not None and b["refused"] > 0.99 * (b["n"] + b["refused"]):
            return "not determined"              # fewer than 1 % evaluable runs: an abstention, never a direction
        return "decrease" if b["frac_neg"] >= .95 else "increase" if b["frac_pos"] >= .95 else "not determined"
    items = [(slug, sid, li, key) for _, _, slug, sid, li, key, _ in ITEMS]
    E["WxItems"] = lambda d: len(items)
    E["WxDetermined"] = lambda d: sum(direction(summ("weather", it[:3], it[3])) != "not determined" for it in items)

    def every(it):
        return all(direction(b) != "not determined" for b in
                   [summ("weather", it[:3], it[3])] + [summ("weather", it[:3], it[3], st) for st in WX_STRATA])
    E["WxDeterminedEveryStratum"] = lambda d: sum(every(it) for it in items)

    def differs(it):
        j = lvl("joint", *it[:3])["joint"].get(it[3])
        return bool(j and j.get("frac_neg") is not None and direction(j) != direction(summ("weather", it[:3], it[3])))
    E["WxDisagreeSaltelli"] = lambda d: sum(differs(it) for it in items)
    key_of = {(slug, sid, li): key for slug, sid, li, key in items}
    for loc, pre in WX_PREFIXES.items():
        w, key = "Wx" + pre[1:], key_of[loc]
        E[w + "Median"] = lambda d, loc=loc, key=key: val(key, summ("weather", loc, key)["median"])
        E[w + "Low"] = lambda d, loc=loc, key=key: val(key, summ("weather", loc, key)["q05"])
        E[w + "High"] = lambda d, loc=loc, key=key: val(key, summ("weather", loc, key)["q95"])
        E[w + "Pneg"] = lambda d, loc=loc, key=key: 100 * summ("weather", loc, key)["frac_neg"]
        E[w + "Ppos"] = lambda d, loc=loc, key=key: 100 * summ("weather", loc, key)["frac_pos"]
        E[w + "AbstainPct"] = lambda d, loc=loc: 100 * lvl("weather", *loc)["refusal_fraction"]
        for st, sn in WX_STRATA.items():
            E[w + sn + "Median"] = lambda d, loc=loc, key=key, st=st: val(key, summ("weather", loc, key, st)["median"])
            E[w + sn + "Pneg"] = lambda d, loc=loc, key=key, st=st: 100 * summ("weather", loc, key, st)["frac_neg"]
            E[w + sn + "Ppos"] = lambda d, loc=loc, key=key, st=st: 100 * summ("weather", loc, key, st)["frac_pos"]
        for k, tag in WX_ENERGY.items():
            E[w + tag + "Median"] = lambda d, loc=loc, k=k: pct_sig(summ("weather", loc, k)["median"])
            E[w + tag + "Pneg"] = lambda d, loc=loc, k=k: 100 * summ("weather", loc, k)["frac_neg"]
            E[w + tag + "Ppos"] = lambda d, loc=loc, k=k: 100 * summ("weather", loc, k)["frac_pos"]
            if k == "nstar_change_pct":
                for st, sn in WX_STRATA.items():
                    E[w + tag + sn + "Median"] = lambda d, loc=loc, k=k, st=st: pct_sig(summ("weather", loc, k, st)["median"])
                    E[w + tag + sn + "Pneg"] = lambda d, loc=loc, k=k, st=st: 100 * summ("weather", loc, k, st)["frac_neg"]
                    E[w + tag + sn + "Ppos"] = lambda d, loc=loc, k=k, st=st: 100 * summ("weather", loc, k, st)["frac_pos"]
    base_loc = {"WxBase": ("weather", ("rain-pattern", "rain-schedule", 1)), "WxDry": ("weather_dry", ("baseline", "dry-window", 0))}
    for name, (design, loc) in base_loc.items():
        E[name + "AbstainPct"] = lambda d, design=design, loc=loc: 100 * lvl(design, *loc)["refusal_fraction"]
        for out, tag in WX_BUDGET.items():
            for q, qn in (("median", "Median"), ("q05", "Low"), ("q95", "High")):
                E[f"{name}{tag}{qn}"] = lambda d, design=design, loc=loc, out=out, q=q: sig(summ(design, loc, out)[q], 2)
            if out in ("nstar_culture_cells_g", "nstar_basal_cells_g", "h2_uptake_umol_m2"):
                for st, sn in WX_STRATA.items():
                    E[f"{name}{tag}{sn}Median"] = lambda d, design=design, loc=loc, out=out, st=st: sig(summ(design, loc, out, st)["median"], 2)
    from eq_biodt.v03 import energy as _en
    tiers = _en.registry()["maintenance"]["tiers"]
    E["WxBaseNstarBasalSensMedian"] = lambda d: sig(summ("weather", ("rain-pattern", "rain-schedule", 1), "nstar_basal_cells_g")["median"]
                                                      * tiers["basal"]["power_w_cell"] / tiers["basal_low_sensitivity"]["power_w_cell"], 2)
    cf = ("carbon-fixation", "baseline-12mm", 1)
    for t, tn in (("culture", "Culture"), ("basal", "Basal")):
        E[f"WxCeilingInfeasible{tn}"] = lambda d, t=t: 100 * summ("weather", cf, f"maintenance_exceeds_power_{t}")["frac_pos"]
        E[f"WxCeilingNet{tn}Median"] = lambda d, t=t: sig(summ("weather", cf, f"net_ceiling_{t}_g_c_m2_yr")["median"], 2)
    hot = ("hotter", "warmer-climate", 3)
    for design, tag in (("weather", "Hourly"), ("weather_daily", "DailyMean")):
        for k, kn in (("h2_uptake_change_pct", "Uptake"), ("nstar_change_pct", "Nstar")):
            E[f"WxHotterFour{tag}{kn}Median"] = lambda d, design=design, k=k: pct_sig(summ(design, hot, k)["median"])
            E[f"WxHotterFour{tag}{kn}Pneg"] = lambda d, design=design, k=k: 100 * summ(design, hot, k)["frac_neg"]
            E[f"WxHotterFour{tag}{kn}Ppos"] = lambda d, design=design, k=k: 100 * summ(design, hot, k)["frac_pos"]
        for k, kn in (("base_h2_umol_m2", "BaseUptake"), ("base_nstar_basal_cells_g", "BaseNstarBasal")):
            E[f"Wx{tag}{kn}Median"] = lambda d, design=design, k=k: sig(summ(design, hot, k)["median"], 2)

        def bins(design=design):
            return [b for b in lvl(design, *hot)["by_temperature"] if b["outputs"]["h2_uptake_change_pct"].get("median") is not None]
        band = lambda b: f"{b['temp_c'][0]:g}--{b['temp_c'][1]:g}"
        E[f"WxHotterFour{tag}CoolBand"] = lambda d, bins=bins: band(bins()[0])
        E[f"WxHotterFour{tag}HotBand"] = lambda d, bins=bins: band(bins()[-1])
        E[f"WxHotterFour{tag}CoolUptake"] = lambda d, bins=bins: pct_sig(bins()[0]["outputs"]["h2_uptake_change_pct"]["median"])
        E[f"WxHotterFour{tag}HotUptake"] = lambda d, bins=bins: pct_sig(bins()[-1]["outputs"]["h2_uptake_change_pct"]["median"])
        E[f"WxHotterFour{tag}CoolNstar"] = lambda d, bins=bins: pct_sig(bins()[0]["outputs"]["nstar_change_pct"]["median"])
        E[f"WxHotterFour{tag}HotNstar"] = lambda d, bins=bins: pct_sig(bins()[-1]["outputs"]["nstar_change_pct"]["median"])
    ann = lambda: J("reviews/v09/uq/annual/annual.json")
    E["AnnualSiteYears"] = lambda d: len(lib()["site_years"])
    E["AnnualAbstainPct"] = lambda d: 100 * ann()["baseline_refusal_fraction"]
    for k, (tag, scale) in ANNUAL_BASE.items():
        for q, qn in (("median", "Median"), ("q05", "Low"), ("q95", "High")):
            E[f"Annual{tag}{qn}"] = lambda d, k=k, q=q, scale=scale: sig(ann()["baseline"][k][q] * scale, 2)
    for name, tag in ANNUAL_LEVELS.items():
        E[f"Annual{tag}AbstainPct"] = lambda d, name=name: 100 * ann()["levels"][name]["refusal_fraction"]
        for k, kn in (("h2_change_pct", "Uptake"), ("nstar_change_pct", "Nstar")):
            o = lambda name=name, k=k: ann()["levels"][name]["outputs"][k]
            E[f"Annual{tag}{kn}Median"] = lambda d, o=o: pct_sig(o()["median"])
            E[f"Annual{tag}{kn}Low"] = lambda d, o=o: pct_sig(o()["q05"])
            E[f"Annual{tag}{kn}High"] = lambda d, o=o: pct_sig(o()["q95"])
            E[f"Annual{tag}{kn}Pneg"] = lambda d, o=o: 100 * o()["frac_neg"]
            E[f"Annual{tag}{kn}Ppos"] = lambda d, o=o: 100 * o()["frac_pos"]
    site = lambda k: [s[k]["median"] for s in ann()["per_site"] if s[k].get("median") is not None]
    E["AnnualSites"] = lambda d: len(site("nstar_basal_cells_g"))
    E["AnnualSiteNstarBasalMin"] = lambda d: sig(min(site("nstar_basal_cells_g")), 2)
    E["AnnualSiteNstarBasalMax"] = lambda d: sig(max(site("nstar_basal_cells_g")), 2)
    E["AnnualSiteHtwoMin"] = lambda d: sig(min(site("h2_mmol_m2_yr")), 2)
    E["AnnualSiteHtwoMax"] = lambda d: sig(max(site("h2_mmol_m2_yr")), 2)
    return E


def v10_macro_expectations(E):
    """Sources of the v0.10 macros: v09_inputs_numbers.tex (registry ranges, overflow shares from the gathered rain-pattern
    summaries, compaction and biochar at three baseline porosities recomputed with the model), v09_refusal_conditional_numbers.tex
    (recounted from the gathered Saltelli summaries) and v09_sign_stability_numbers.tex (reviews/v09/uq/sign_stability.json,
    whose primary shares are checked against the gathered weather design)."""
    sys.path.insert(0, str(ROOT))
    sys.path.insert(0, str(ROOT / "src"))
    cache = {}

    def J(rel):
        if rel not in cache:
            cache[rel] = json.loads((ROOT / rel).read_text())
        return cache[rel]

    reg = lambda pid: next(e for e in J("data/external/twin_parameter_ranges.json")["parameters"] if e["id"] == pid)
    E["LayerDepthLowCm"] = lambda d: 100 * reg("depth_m")["low"]
    E["LayerDepthRefCm"] = lambda d: 100 * reg("depth_m")["value"]
    E["LayerDepthHighCm"] = lambda d: 100 * reg("depth_m")["high"]
    E["EvapFactorLow"] = lambda d: reg("evaporation_demand_factor")["low"]
    E["EvapFactorMode"] = lambda d: reg("evaporation_demand_factor")["value"]
    E["EvapFactorHigh"] = lambda d: reg("evaporation_demand_factor")["high"]

    def por(slug, sid, x, phi):
        if (slug, phi) not in cache:
            from eq_biodt.v03.questions import evaluate
            from eq_biodt.v03.uq import level_of
            r = evaluate(level_of(slug, series=sid, x=x), params={"porosity": phi})
            cache[(slug, phi)] = 100 * r["h2_uptake_contrast_umol_m2"] / (r["h2_uptake_umol_m2"] - r["h2_uptake_contrast_umol_m2"])
        return cache[(slug, phi)]
    for slug, sid, x, tag in (("compaction", "offroad-passes", 50.0, "Compaction"), ("biochar", "biochar-dose", 5.0, "Biochar")):
        for k, phi in (("Low", 0.35), ("Ref", 0.40), ("High", 0.50)):
            E[f"PorosityBase{tag}{k}Pct"] = lambda d, a=(slug, sid, x, phi): por(*a)

    def rain(design, li, key):
        doc = J(f"reviews/v09/uq/{design}/rain-pattern.json")
        lvl = next(l for l in doc["series"][0]["levels"] if int(l["level"]) == li)
        return 100 * lvl["joint"][key]["frac_pos"]
    for dtag, design in (("Wx", "weather"), ("Joint", "joint"), ("RefScen", "process")):
        for name, li, key in (("Single", 2, "baseline_overflow_mm"), ("Four", 2, "overflow_mm"), ("Drizzle", 3, "overflow_mm")):
            E[f"{dtag}RainOverflow{name}Pct"] = lambda d, a=(design, li, key): rain(*a)

    def refusal():
        if "refusal" not in cache:
            n, levels, dmax, rmax = 0, 0, 0.0, 0.0
            for design in ("process", "joint12", "joint", "joint_nasa"):
                for f in sorted((ROOT / "reviews/v09/uq" / design).glob("*.json")):
                    for s_ in json.loads(f.read_text())["series"]:
                        for l in s_["levels"]:
                            hit = [o for o in l["outputs"].values() if o.get("conditional_on_valid_runs")]
                            n += len(hit)
                            levels += bool(hit)
                            for o in hit:
                                dmax = max(dmax, o["dropped_column_fraction"])
                                rmax = max(rmax, o["refusal_fraction"])
            cache["refusal"] = (n, levels, 100 * dmax, 100 * rmax)
        return cache["refusal"]
    E["RefusalCondOutputs"] = lambda d: refusal()[0]
    E["RefusalCondLevels"] = lambda d: refusal()[1]
    E["RefusalCondDroppedMaxPct"] = lambda d: refusal()[2]
    E["RefusalCondRefusedMaxPct"] = lambda d: refusal()[3]

    ss = lambda: J("reviews/v09/uq/sign_stability.json")

    def primary_share(x):
        doc = J(f"reviews/v09/uq/weather/{x['slug']}.json")
        lvl = next(l for s_ in doc["series"] if s_["id"] == x["series"] for l in s_["levels"] if int(l["level"]) == x["level"])
        j = lvl["joint"]["h2_uptake_change_pct"]
        return max(j["frac_neg"], j["frac_pos"])
    E["SignStabLevels"] = lambda d: len(ss()["levels"])
    E["SignStabReplicates"] = lambda d: ss()["replicates"]
    E["SignStabCrossing"] = lambda d: sum(min([primary_share(x)] + [r["share"] for r in x["replicates"]]) < 0.95
                                          <= max([primary_share(x)] + [r["share"] for r in x["replicates"]])
                                          for x in ss()["levels"])
    f = ROOT / "reviews/v09/uq/sign_stability.json"
    for x in (json.loads(f.read_text())["levels"] if f.exists() else []):
        E[f"{x['prefix']}SignShareMin"] = lambda d, x=x: 100 * min([primary_share(x)] + [r["share"] for r in x["replicates"]])
        E[f"{x['prefix']}SignShareMax"] = lambda d, x=x: 100 * max([primary_share(x)] + [r["share"] for r in x["replicates"]])
    return v10_module_expectations(unused_macro_expectations(E))


def unused_macro_expectations(E):
    """Sources of the macros that the macro files define for other exhibits or earlier drafts and that the text does
    not use; they are checked with --check-files. Each is recomputed from the same stored output as its generator
    reads (reproducibility/v03/reproduce.py, v06/tables.py, v09/paper_numbers.py, v09/sonoran_stats.py)."""
    from eq_biodt.v03 import energy as _en
    # v03_numbers.tex (reproducibility/v03/reproduce.py)
    E.setdefault("ArchaealRuBisCO", lambda d: d.ont["entailed_class_counts"]["ArchaealRuBisCOMAG"])
    E.setdefault("HtwoCarriers", lambda d: d.ont["entailed_class_counts"]["H2CarrierMAG"])
    E.setdefault("MultiHtwoMAGs", lambda d: d.ont["ablations"]["additive_hydrogenase_guilds_without_carrier_union"]["multi_hydrogenase_mags_double_counted"])
    E.setdefault("JustAxioms", lambda d: d.ont["example_candidate_justification"]["axiom_count"])
    E.setdefault("ForecastVisits", lambda d: d.res["forecast_visits"])
    E.setdefault("RankReversals", lambda d: d.res["uptake_rank_reversals"])
    # v09_sonoran_numbers.tex (reviews/v09/sonoran_stats.json)
    lo = lambda d: d.v9_son["loco"]["models"]
    pc = lambda d: d.v9_son["calibrated_vs_training_mean"]
    lp = lambda d: d.v9_son["lopo"]["models"]
    son = {"RtwoLinear": lambda d: lo(d)["linear_moisture_temperature"]["r2_oof"], "RtwoFrozen": lambda d: lo(d)["frozen_reference"]["r2_oof"],
           "MseDiff": lambda d: pc(d)["observed"]["mse_diff"], "MaeDiff": lambda d: pc(d)["observed"]["mae_diff"],
           "PairedMaeDiffLow": lambda d: pc(d)["paired_bootstrap_16"]["mae_diff_ci95"][0],
           "PairedMaeDiffHigh": lambda d: pc(d)["paired_bootstrap_16"]["mae_diff_ci95"][1],
           "CampaignMaeDiffLow": lambda d: pc(d)["campaign_cluster_bootstrap_exact_256"]["mae_diff_ci95"][0],
           "CampaignMaeDiffHigh": lambda d: pc(d)["campaign_cluster_bootstrap_exact_256"]["mae_diff_ci95"][1],
           "CampaignProbWorse": lambda d: pc(d)["campaign_cluster_bootstrap_exact_256"]["prob_cal_worse_or_equal"],
           "SignFlipPOneSided": lambda d: pc(d)["sign_flip_permutation_16_exact"]["p_one_sided_rmse"],
           "SignFlipPMae": lambda d: pc(d)["sign_flip_permutation_16_exact"]["p_two_sided_mae"],
           "CampaignSignFlipP": lambda d: pc(d)["sign_flip_permutation_4_campaigns_exact"]["p_two_sided_rmse"],
           "LopoRmseTrainingMean": lambda d: lp(d)["training_mean"]["rmse"],
           "LopoRtwoCalibrated": lambda d: lp(d)["calibrated_retention"]["r2_oof"],
           "LopoRtwoSameCampaignMean": lambda d: lp(d)["same_campaign_training_mean"]["r2_oof"]}
    for k, fn in son.items():
        E.setdefault("SonoranVNine" + k, fn)
    # v09_numbers.tex (reproducibility/v09/paper_numbers.py from reviews/v09/questions and reviews/v09/energy.json)
    s8 = lambda d, k: d.v8_q_out("salty-water", "daily-irrigation", 3, k)
    E.setdefault("QSaltyEightRefusedPct", lambda d: 100 * s8(d, "h2_uptake_change_pct")["refusal_fraction"])
    for q, qn in (("median", "Median"), ("q05", "Low"), ("q95", "High")):
        E.setdefault(f"QSaltyEightAlfalfa{qn}", lambda d, q=q: sig(s8(d, "relative_yield_alfalfa")[q], 3))
    cf = lambda d: d.v8_q_out("carbon-fixation", "baseline-12mm", 1, "c_fixed_upper_bound_g_m2_yr")
    E.setdefault("QCarbonBoundRefPctTen", lambda d: sig(100.0 * cf(d)["reference"] / 10.0, 2))
    E.setdefault("QMissingCOOpenRef", lambda d: sig(d.v8_q_out("missing-co-genes", "co-gate-samples", 6, "co_uptake_umol_m2")["reference"], 3))
    alf = lambda d, sid="C_fitted_fresh", k="relative_yield_alfalfa_sa187": d.v8_q_out("alfalfa-bacterium", sid, 4, k)
    E.setdefault("QAlfalfaSaRef", lambda d: sig(alf(d)["reference"], 3))
    for q, qn in (("median", "Median"), ("q05", "Low"), ("q95", "High"), ("reference", "Ref")):
        E.setdefault(f"QAlfalfaSaPct{qn}", lambda d, q=q: pct_sig(100.0 * alf(d)[q]))
    E.setdefault("QAlfalfaUninocPctMedian", lambda d: pct_sig(100.0 * alf(d, k="relative_yield_alfalfa")["median"]))
    E.setdefault("QAlfalfaModelAPctMedian", lambda d: pct_sig(100.0 * alf(d, sid="A_fao_fixed_leaching")["median"]))
    E.setdefault("QAlfalfaModelBPctMedian", lambda d: pct_sig(100.0 * alf(d, sid="B_twin_physics")["median"]))
    th = lambda d: json.loads((ROOT / "reviews/v09/energy.json").read_text())["thermodynamics"]
    E.setdefault("EnergyDGCOTen", lambda d: sig(_en.dg("co", 283.15, p_gas_bar=100e-9, p_o2_bar=0.2095,
                                                       p_co2_bar=_en.registry()["atmosphere"]["co2_mixing_ratio"]["value"]) / 1e3, 4))
    E.setdefault("EnergyCOppbvJi", lambda d: round(th(d)["co_ppbv_for_ji_minus_236_2_in_situ"]))
    E.setdefault("EnergyMaintPlusFourLow", lambda d: round(100 * (th(d)["maintenance_ratio_plus4c_from_10c"]["ea_69"] - 1)))
    E.setdefault("EnergyMaintPlusFourHigh", lambda d: round(100 * (th(d)["maintenance_ratio_plus4c_from_10c"]["ea_110"] - 1)))
    E.setdefault("EnergyBaseNstarBasalSensMedian", lambda d: sig(
        json.loads((ROOT / "reviews/v09/energy.json").read_text())["budget"]["baseline_single_event"]["basal_low_sensitivity_nstar"]["median"], 2))
    for k, fn in v06_expectations().items():
        E.setdefault(k, fn)
    return E


def v06_expectations() -> dict:
    """Every macro of paper/tables/v06_numbers.tex from reviews/v06/*.json (the rules of reproducibility/v06/tables.py)."""
    O = ROOT / "reviews/v06"
    jl = lambda n: json.loads((O / n).read_text())
    summ, tv, vr = jl("paired_regimes_summary.json"), jl("treatment_versions.json")["summary"], jl("version_relevance.json")
    adm = pd.read_csv(O / "admissibility.tsv", sep="\t", keep_default_na=False)
    comp = {"Surface": "Surface", "Deep": "Deep", "PlantRoot": "Root"}
    sched = {"single_pulse": "Single", "four_pulses": "Four", "daily_pulses": "Daily"}
    E = {}
    cg = summ["closed_gates"]
    E["MappedSamples"] = lambda d: summ["samples"]
    E["ClosedCOGates"] = lambda d: cg["co_closed_count"]
    E["ClosedHtwoGates"] = lambda d: cg["h2_closed_count"]
    E["ClosedCOAllZero"] = lambda d: "yes" if cg["co_effect_exactly_zero_all_schedules_gate_and_proportional"] else "NO"
    for key, v in summ["by_compartment"].items():
        gas, mode, sch, c = key.split("|")
        if sch not in sched:
            continue
        tag = {"h2": "Htwo", "co": "CO"}[gas] + {"gate": "Gate", "proportional": "Prop"}[mode] + sched[sch]
        for stat, name in (("median", "Median"), ("q1", "QOne"), ("q3", "QThree")):
            E[f"{tag}{name}{comp[c]}"] = lambda d, x=v[stat]: x * UM
        E[f"{tag}N{comp[c]}"] = lambda d, x=v["n"]: x
    for s_, name in sched.items():
        E[f"RefHtwo{name}"] = lambda d, x=summ["reference_uptake_mol_m2"][s_]["h2"]: x * UM
        E[f"RefCO{name}"] = lambda d, x=summ["reference_uptake_mol_m2"][s_]["co"]: x * UM
    names = {"Deep minus PlantRoot": "DeepRoot", "Deep minus Surface": "DeepSurface", "PlantRoot minus Surface": "RootSurface"}
    for c in summ["contrasts"]:
        n = names[c["contrast"]]
        if c["coupling"] == "proportional":
            E[f"Contrast{n}Est"] = lambda d, x=c["mean_difference_mol_m2"]: x * UM
            E[f"Contrast{n}Low"] = lambda d, x=c["site_bootstrap_95_percentile"][0]: x * UM
            E[f"Contrast{n}High"] = lambda d, x=c["site_bootstrap_95_percentile"][1]: x * UM
            E[f"Contrast{n}Visits"] = lambda d, x=c["matched_site_campaigns"]: x
            E[f"Contrast{n}Sites"] = lambda d, x=c["sites"]: x
        elif c["coupling"] == "gate":
            E[f"GateContrast{n}Est"] = lambda d, x=c["mean_difference_mol_m2"]: x * UM
    gq = summ["gamma_proportional_quantiles"]
    E["GammaPropMinCO"], E["GammaPropMaxCO"] = (lambda d: gq["co"][0]), (lambda d: gq["co"][4])
    E["GammaPropMinHtwo"], E["GammaPropMaxHtwo"] = (lambda d: gq["h2"][0]), (lambda d: gq["h2"][4])
    E["VersionMembers"] = lambda d: tv["members"]
    E["VersionSingleFirst"] = lambda d: tv["members_where_single_beats_four"]
    E["VersionFourFirst"] = lambda d: tv["members_where_four_beats_single"]
    E["VersionDailyLowest"] = lambda d: tv["members_where_daily_is_lowest"]
    E["VersionRankings"] = lambda d: len(tv["distinct_rankings"])
    E["VersionEffectLow"] = lambda d: tv["effect_vs_control_range_mol_m2"][0] * UM
    E["VersionEffectHigh"] = lambda d: tv["effect_vs_control_range_mol_m2"][1] * UM
    for v, tag in (("single_pulse", "Single"), ("four_pulses", "Four"), ("daily_pulses", "Daily")):
        E[f"VersionEffect{tag}Low"] = lambda d, v=v: tv["effect_range_by_version_mol_m2"][v][0] * UM
        E[f"VersionEffect{tag}High"] = lambda d, v=v: tv["effect_range_by_version_mol_m2"][v][1] * UM
    for t in vr["targets"]:
        tag = "Strong" if t["psi_mpa"] == -1.0 else "Mild"
        for ver, vtag in (("matric", "Matric"), ("osmotic", "Osmotic")):
            x = t["versions"][ver]
            E[f"Psi{tag}{vtag}A"] = lambda d, x=x: x["A"]
            E[f"Psi{tag}{vtag}DHtwo"] = lambda d, x=x: x["D_h2_m2_s"] * 1e6
            E[f"Psi{tag}{vtag}JHtwo"] = lambda d, x=x: x["J_h2_mol_m2_s"] * 1e9
            E[f"Psi{tag}{vtag}Water"] = lambda d, x=x: x["water_mm"]
            E[f"Psi{tag}{vtag}Salt"] = lambda d, x=x: x["nacl_mol_l"]
        E[f"Psi{tag}JRatio"] = lambda d, t=t: t["J_h2_ratio_matric_over_osmotic"]
        E[f"Psi{tag}AEqual"] = lambda d, t=t: "yes" if t["A_equal"] else "no"
        x = t["versions"]
        if all(x[v]["h2_uptake_3d_mol_m2"] is not None for v in x):
            E[f"Psi{tag}UptakeMatric"] = lambda d, x=x: x["matric"]["h2_uptake_3d_mol_m2"] * UM
            E[f"Psi{tag}UptakeOsmotic"] = lambda d, x=x: x["osmotic"]["h2_uptake_3d_mol_m2"] * UM
    E["PsiStateWater"] = lambda d: vr["state_entering_day_1"]["water_mm"]
    for k in ("A", "J_h2", "D_h2"):
        E["PsiRelevant" + k.replace("_h2", "Htwo").replace("_", "")] = lambda d, k=k: "yes" if vr["relevance"][k]["relevant"] else "no"
    E["GraphNodes"] = lambda d: len(adm)
    E["AdmissibleNodes"] = lambda d: int((adm.verdict == "admissible").sum())
    E["RefusedNodes"] = lambda d: int((adm.verdict == "refused").sum())
    E["AdmissibleInputs"] = lambda d: int(((adm.verdict == "admissible") & adm.zone.eq("exogenous_manipulable")).sum())
    E["AdmissibleStates"] = lambda d: int(((adm.verdict == "admissible") & adm.zone.eq("causal")).sum())
    return E


def _printed(v: str) -> str:
    """A printed macro value in the form in which the checker reads a macro definition (percent sign, thousands
    separator and scientific notation normalised as in `main`)."""
    lit = v.replace("\\%", "%").replace("{,}", ",")
    return re.sub(r"^\\ensuremath\{(-?[\d.]+)\\times10\^\{(-?\d+)\}\}$", r"\1E\2", lit)


def v10_module_expectations(E):
    """Sources of the macros of the two v0.10 modules and of the replay catalogue:
    \\St... (v10_state_numbers.tex): reproducibility/v10/state/state_numbers.expectations(), recomputed from reviews/v10/state/*.json;
    \\Bd... (v10_boundary_numbers.tex): reproducibility/v10/boundary/numbers.expectations(), recomputed from reviews/v10/boundary/;
    \\Mk, \\Dw, \\Ly, \\Rd, \\Fb, \\Gs (v10_extension_numbers.tex): reproducibility/v10/extensions/numbers.expectations(), recomputed from
    reviews/v10/{markers,moisture_optimum,layered,regime_test,flat_benchmark,gate_stability}/;
    \\Rh, \\Rk, \\Rb, \\Rg, \\Rq (r24_numbers.tex): recomputed here from reviews/revision-20261124/holdout_remap/holdout_summary.json,
    reviews/revision-20261124/{regime_summary,quality_sensitivity}.json and reviews/v10/state/genomic_ablation.json."""
    import importlib.util
    for rel in ("reproducibility/v10/state/state_numbers.py", "reproducibility/v10/boundary/numbers.py",
                "reproducibility/v10/extensions/numbers.py", "reproducibility/v10/scope/scope_numbers.py",
                "reproducibility/v11/sign_calculus/sign_numbers.py"):
        path = ROOT / rel
        sys.path.insert(0, str(path.parent))            # the modules import their own `common`
        sys.modules.pop("common", None)
        spec = importlib.util.spec_from_file_location(f"_v10_{path.parent.name}_numbers", path)
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        sys.path.remove(str(path.parent))
        sys.modules.pop("common", None)
        for k, v in mod.expectations().items():
            E[k] = lambda d, v=v: _printed(v)
    for k, v in r24_expectations().items():
        E[k] = lambda d, v=v: _printed(v)
    return E


def r24_expectations() -> dict:
    """Every macro of paper/tables/r24_numbers.tex, recomputed from the stored outputs of the 24 Nov 2026 revision and
    of the state module (the formatting rules of reproducibility/revision_20261124/make_numbers.py)."""
    R = ROOT / "reviews/revision-20261124"
    jl = lambda p: json.loads(Path(p).read_text())
    reg, ga, qs = jl(R / "regime_summary.json"), jl(ROOT / "reviews/v10/state/genomic_ablation.json"), jl(R / "quality_sensitivity.json")
    ho = jl(R / "holdout_remap/holdout_summary.json")
    f = lambda x, n=1: f"{x:.{n}f}"
    sg = lambda x, n=0: ("$-$" if x < 0 else "") + f"{abs(x):.{n}f}"
    M = {}
    kd, bf = reg["k_dependence"], reg["boundary_floor"]
    for tag, key in (("RkRainFour", "rain-pattern|rain-schedule|four"), ("RkMulch", "mulch-shade|mulch-only|1.0")):
        M[tag + "Low"], M[tag + "High"] = sg(kd[key]["min"]), sg(kd[key]["max"])
    for tag, key in (("RbRain", "rain-pattern|rain-schedule|four"), ("RbMulch", "mulch-shade|mulch-only|1.0"), ("RbSolar", "solar-park|panel-cover|1.0")):
        v = [bf[f"{key}|b={b}"]["floor_at_sign_change"] for b in (3, 4, 5, 6)]
        M[tag + "Low"], M[tag + "High"] = f(min(v), 2), f(max(v), 2)
    p = ga["proportional"]
    M["RgSamples"], M["RgBaseLow"], M["RgBaseHigh"] = str(ga["samples"]), f(p["base_h2"]["p5"], 0), f"{p['base_h2']['p95']:,.0f}"
    M["RgRainLow"], M["RgRainHigh"] = sg(p["rain_four_pct"]["min"]), sg(p["rain_four_pct"]["max"])
    M["RgMulchLow"], M["RgMulchHigh"] = sg(p["mulch_full_pct"]["min"]), sg(p["mulch_full_pct"]["max"])
    for k in ("pass", "flagged", "unscored"):
        M["Rq" + k.capitalize()] = f"{qs['status_counts'][k]:,}"
    for k, n in (("cbb", "Cbb"), ("h2cbb", "HtwoCbb"), ("co", "Co"), ("dual", "Dual"), ("h2cbb_hq", "HtwoCbbHq")):
        for st in ("pass", "flagged", "unscored"):
            M[f"Rq{n}{st.capitalize()}"] = str(qs["candidates"][k].get(st, 0))
    ct = qs["contrast"]["pass_only"]["deep_minus_root_cbb"]
    M["RqContrastPass"], M["RqContrastPassLow"], M["RqContrastPassHigh"] = f(ct["estimate"], 2), f(ct["lo"], 2), f(ct["hi"], 2)
    M["RqCoClosedAll"], M["RqCoClosedPass"] = str(qs["gates"]["all"]["co_closed"]), str(qs["gates"]["pass_only"]["co_closed"])
    words = {"3": "Three", "4": "Four", "5": "Five"}
    for k, w in words.items():
        x = ho["catalogue"]["C" + k]
        M[f"RhSpecies{w}"], M[f"RhLater{w}"] = f"{x['species']:,}", str(x["representative_from_later_campaign"])
        M[f"RhCbb{w}"], M[f"RhHtwoCbb{w}"], M[f"RhCo{w}"], M[f"RhHtwo{w}"] = str(x["cbb"]), str(x["h2cbb"]), str(x["co"]), f"{x['h2']:,}"
    for w, g in (("Four", ho["gates"]["campaign4_C3_to_C4"]), ("Five", ho["gates"]["campaign5_C4_to_C5"])):
        M[f"RhLib{w}"], M[f"RhMappedBefore{w}"], M[f"RhMappedAfter{w}"] = str(g["libraries"]), f(g["mapped_median_before"]), f(g["mapped_median_after"])
        M[f"RhCoClosedBefore{w}"], M[f"RhCoClosedAfter{w}"], M[f"RhCoOpened{w}"] = str(g["co_closed_before"]), str(g["co_closed_after"]), str(g["opened_by_update"])
        M[f"RhZeroBefore{w}"], M[f"RhZeroAfter{w}"] = str(g["h2cbb_zero_before"]), str(g["h2cbb_zero_after"])
        M[f"RhRhoLow{w}"] = f(min(g[k + "_spearman"] for k in ("h2", "cbb", "h2cbb", "co")), 2)
        M[f"RhCbbShift{w}"], M[f"RhHtwoShift{w}"] = sg(g["cbb_median_change_pp"], 2), sg(g["h2_median_change_pp"], 2)
    F = {(r["label"], r["endpoint"]): r for r in ho["forecast"]}
    U = {r["endpoint"]: r for r in ho["update_value"]}
    u = U["h2"]
    M["RhHtwoFrozen"], M["RhHtwoUpdated"], M["RhHtwoProtocol"] = f(u["rmse_frozen"]), f(u["rmse_updated"]), f(u["rmse_updated_protocol_term"])
    M["RhHtwoBiasFrozen"], M["RhHtwoBiasProtocol"] = sg(u["bias_frozen"], 1), sg(u["bias_updated_protocol_term"], 1)
    M["RhHtwoGainLow"], M["RhHtwoGainHigh"] = f(-u["protocol_minus_frozen_ci"][1], 1), f(-u["protocol_minus_frozen_ci"][0], 1)
    r = F[("twin3_predicts_4_own_terms", "h2")]
    M["RhHtwoFourTwin"], M["RhHtwoFourComp"] = f(r["twin"]["rmse"]), f(r["compartment_mean"]["rmse"])
    M["RhHtwoFourBias"], M["RhFourVisits"], M["RhFiveVisits"] = f(abs(r["twin"]["bias"]), 1), str(r["twin"]["n"]), str(u["n"])
    cov = [x["coverage90"] for (lab, e), x in F.items() if "coverage90" in x and lab in ("twin3_predicts_4_own_terms", "twin4_predicts_5_own_terms")]
    M["RhCoverageLow"], M["RhCoverageHigh"] = f(100 * min(cov), 0), f(100 * max(cov), 0)
    M["RhUpdatesImproved"] = str(sum(U[e]["protocol_minus_frozen_ci"][1] < 0 for e in ("h2", "cbb", "h2cbb", "co")))
    stt = ho["state"]["deep_minus_root_cbb"]
    for k, n in (("twin3_campaigns_1_3", "Train"), ("campaign4_under_C3", "Four"), ("campaign5_under_C4", "Five"), ("all_under_C5", "All")):
        M[f"RhContrast{n}"], M[f"RhContrast{n}Low"], M[f"RhContrast{n}High"] = f(stt[k]["estimate"], 2), f(stt[k]["lo"], 2), f(stt[k]["hi"], 2)
        M[f"RhContrast{n}N"] = str(stt[k]["n"])
    strict = ho["catalogue"].get("C3_strict")
    M["RhStrictRhoLow"] = f(min(v for k, v in strict.items() if "spearman" in k), 2) if strict else "0.00"
    M["RhDiscussionSentence"] = ("The hold-out shows what this cycle does and does not buy: the state of a site carried no information "
                                 "beyond the mean of its compartment, while the update that carried the shift of the new campaign forward "
                                 f"lowered the error of the next campaign by {M['RhHtwoGainLow']} to {M['RhHtwoGainHigh']} points of "
                                 "hydrogenase-carrier share, so the value of the cycle here lies in tracking the level of the whole survey "
                                 "rather than the trajectory of individual sites.")
    return M


def derived_checks(d):
    """Statements of the text that are not numeric literals but depend on the outputs (directions, counts, orderings)."""
    bad, n = [], 0

    def out(slug, series, lvl, key="h2_uptake_change_pct"):
        return d.v8_q_out(slug, series, lvl, key)

    def claim(ok, text):
        nonlocal n
        n += 1
        if not ok:
            bad.append(f"DERIVED claim not supported by the outputs: {text}")

    def ans(o, k):          # answer of another design or a scenario stratum of the same level (v0.9)
        a = o.get("answers") or {}
        return a.get(k) or (a.get("strata") or {}).get(k)

    sites = ("joint", "joint_12mm", "joint_nasa", "hot_fast", "mild_slow", "dry_start", "wet_start", "small_event", "large_event")
    det = float(re.search(r"DETERMINED\s*=\s*([\d.]+)", d.src["reproducibility/v09/uq.py"]).group(1))
    # Supplement, independent settings: "Two management actions have a determined direction in every scenario stratum ...
    # hold for hot and mild scenarios, drier and wetter initial states, small and large events and with the second rain product"
    for name, o in (("irrigation every 10 days", out("drip-or-flood", "irrigation-interval", 2)),
                    ("full organic mulch", out("mulch-shade", "mulch-only", 2))):
        claim(all(ans(o, k) and ans(o, k)["frac_pos"] >= det for k in sites),
              f"{name} increases uptake in at least 95% of runs of every site-condition design and stratum")
    # the two consistency checks that follow from the structure hold in every run of the primary design
    for name, o, sign in (("doubling atmospheric H2", out("air-hydrogen", "h2-multiplier", 2), +1),
                          ("a 1% CO-carrier inoculum", out("adding-microbes", "V53PRr2-proportional", 1, "co_uptake_change_pct"), +1)):
        claim((o["frac_pos"] if sign > 0 else o["frac_neg"]) == 1.0, f"{name}: the text states 'in every run'")
    # cloud seeding is not a structural direction (v0.10): it decreases uptake in some runs and is not determined
    cs = out("cloud-seeding", "seeding-intensity", 2)
    claim(cs["frac_neg"] > 0 and max(cs["frac_neg"], cs["frac_pos"]) < det,
          "cloud seeding decreases uptake in some runs and has no determined direction (independent settings)")
    claim(out("air-hydrogen", "h2-multiplier", 2)["q05"] == out("air-hydrogen", "h2-multiplier", 2)["q95"] == 100.0,
          "doubling atmospheric hydrogen doubles uptake in every draw")
    # D9: N* changes stated "in every run" (joint design; energy outputs of reviews/v09/uq/joint)
    def en_out(slug, series, lvl, key):
        doc = json.loads((ROOT / f"reviews/v09/uq/joint/{slug}.json").read_text())
        l = next(x for s_ in doc["series"] if s_["id"] == series for x in s_["levels"] if int(x["level"]) == lvl)
        return l["energy"]["joint"][key]
    for name, loc, sign in (("full mulch", ("mulch-shade", "mulch-only", 2), +1),
                            ("air warming of 4 C", ("hotter", "warmer-climate", 3), -1),
                            ("soil warming of 10 C (admitted runs)", ("hotter", "warmer-soil-only", 4), -1),
                            ("full shade net", ("mulch-shade", "shade-only", 2), +1),
                            ("full panel cover", ("solar-park", "panel-cover", 2), +1)):
        o = en_out(*loc, "nstar_change_pct")
        claim((o["frac_pos"] if sign > 0 else o["frac_neg"]) == 1.0, f"{name}: N* changes in the stated direction in every run")
    # six actions undetermined in the primary design
    for name, o in (("four showers", out("rain-pattern", "rain-schedule", 2)), ("daily drizzle", out("rain-pattern", "rain-schedule", 3)),
                    ("full panel cover", out("solar-park", "panel-cover", 2)), ("50 vehicle passes", out("compaction", "offroad-passes", 3)),
                    ("biochar 5%", out("biochar", "biochar-dose", 3)), ("air warming of 4 C", out("hotter", "warmer-climate", 3))):
        claim(o["frac_neg"] is not None and max(o["frac_neg"], o["frac_pos"]) < 0.95,
              f"{name} has no direction shared by 95% of runs in the primary design (shares {o['frac_neg']}, {o['frac_pos']})")
    # brackish irrigation at 8 dS/m: abstention in every run of the designs with sampled scenario settings
    o8 = out("salty-water", "daily-irrigation", 3)
    claim(o8["median"] is None and all(ans(o8, k) is None or ans(o8, k).get("median") is None for k in sites),
          "the model abstains in every run at 8 dS/m in the designs with sampled scenario settings")
    # capacity gates: no closed gate, unresolved counts as in the text
    sc = d.v9_ex["gate_states"]["state_counts"]
    claim(all(sc[c]["closed"] == 0 for c in sc), "no sample reaches the closed value for any of the three classes")
    claim(sc["H2CarrierMAG"]["open"] == len(d.ps) or sc["H2CarrierMAG"]["unresolved"] == 0, "the hydrogenase-carrier gate is open in all mapped samples")
    claim(d.v9_ex["gate_states"]["by_compartment"]["COCarrierMAG"]["PlantRoot"]["unresolved"] == 6
          and sc["COCarrierMAG"]["unresolved"] == 8, "six of the eight unresolved CO samples are root-adjacent")
    # carbon bound: "In sample F14Dr1, in which hydrogen-oxidizing carbon-fixation candidates make up \QCarbonBoundSampleShare%"
    cq = d.v8_q["carbon-fixation"]
    hl = next(s_ for s_ in cq["series"] if s_["id"] == cq["uncertainty"]["headline_series"])["levels"][cq["uncertainty"]["headline_level"]]
    cs = d.ev.set_index("sample")["h2_cbb_all_steps_share_mapped"]
    claim(hl["sample"] == "F14Dr1" and cs["F14Dr1"] > 0,
          f"the headline carbon bound is evaluated in sample F14Dr1, which carries mapped candidates (headline sample {hl['sample']})")
    claim(bool((d.ps.q_h2 > 0).all()), "every sampled community contains mapped hydrogenase carriers")
    claim(int((d.ps.q_co == 0).sum()) > 0 and all(o == 0 for o in d.ps[d.ps.q_co == 0].co_gate_single_pulse),
          "communities without CO carriers have zero CO response")
    # Sonoran: calibrated model against the training mean in each held campaign
    p = d.son_p
    wins, losses = [], []
    for c, g in p.groupby("campaign"):
        r = {m: float(np.sqrt(((x.observed - x.predicted) ** 2).mean())) for m, x in g.groupby("model")}
        (wins if r["calibrated_retention"] < r["training_mean"] else losses).append(c)
    claim(len(wins) == 3 and len(losses) == 1 and losses[0].startswith("2018-08"),
          "the calibrated model improves on the training mean in three of four held campaigns, with a larger error in August")
    # Namib: ten sites, two with quantified dry endpoint
    claim(d.nam_o[d.nam_o.state == "dry"].site.nunique() == 2 and len(d.nam_o[d.nam_o.state == "wet"].site.unique()) == 10,
          "dry rates are quantified for two of ten sites, wet rates for ten")
    # exception of the inoculated alfalfa yield among the headline outputs
    claim(d.v8_q["alfalfa-bacterium"]["uncertainty"]["group_ST"]["verified_in_source"][0] > 0.85, "alfalfa variance comes from constants verified in the trial publication")
    n2, bad2 = derived_checks_v10(d, det)
    return n + n2, bad + bad2


# display names of the inputs in the supplementary table of headline outputs (tab:uq) -> parameter or constant ids
ST_NAMES = {"layer depth": "depth_m", "event depth": "event_mm", "$a_0$": "dry_activity_floor",
            "seeding increase": "cloud_seeding_rain_increase_frac", "NaCl per dS~m$^{-1}$": "nacl_mol_l_per_dS_m",
            "soil temperature": "temp_c", "$T_h$": "high_temp_h2_c", "mulch evaporation reduction": "mulch_evap_reduction_frac",
            "$b$": "retention_b", "bulk-density increase": "offroad_bd_max_increase_g_cm3", "$k_{\\mathrm{CO}}$": "k_co_s",
            "$k_{\\mathrm{H_2}}$": "k_h2_s", "trial yield ratio": "sa187_mock_ratio_fresh", "SA187 benefit": "sa187_benefit_b"}
ST_PREFIX = {"QRainFour": "rain-pattern", "QDripTenDay": "drip-or-flood", "QCloudTen": "cloud-seeding", "QSaltyEight": "salty-water",
             "QAlfalfaSa": "alfalfa-bacterium", "QHotterFour": "hotter", "QMulchFull": "mulch-shade", "QSolarFull": "solar-park",
             "QCompactionFifty": "compaction", "QBiocharFive": "biochar", "QMissingCOOpen": "missing-co-genes",
             "QAddingOnePct": "adding-microbes", "QAirHtwoDouble": "air-hydrogen", "QCarbonBound": "carbon-fixation"}


def derived_checks_v10(d, det):
    """Claims of the v0.10 text: rankings of total-order indices, directions in every run under site weather, the
    abstention rule of the generated tables, convergence and conditional-index statements, coverage at culture maintenance."""
    bad, n = [], 0

    def claim(ok, text):
        nonlocal n
        n += 1
        if not ok:
            bad.append(f"DERIVED claim not supported by the outputs: {text}")

    jl = lambda rel: json.loads((ROOT / rel).read_text())

    def lvl(design, slug, sid, li):
        doc = jl(f"reviews/v09/uq/{design}/{slug}.json")
        return next(l for s_ in doc["series"] if s_["id"] == sid for l in s_["levels"] if int(l["level"]) == li)

    def ranked(design, slug, sid, li, key="h2_uptake_change_pct"):
        st = lvl(design, slug, sid, li)["outputs"][key]["ST"]
        return [k for k, _ in sorted(st.items(), key=lambda kv: (-kv[1][0], kv[0]))]

    # Supplementary Table tab:uq: the two inputs named beside each \Q...STOne / \Q...STTwo are the two largest S_T
    sup = (PAPER / "supplementary.tex").read_text()
    rows = re.findall(r"& (?:refusal: |contrast: )?([^&]+?) \\(Q[A-Za-z]+?)STOne; (.+?) \\(Q[A-Za-z]+?)STTwo\\\\", sup)
    claim(len(rows) == len(ST_PREFIX), f"tab:uq names two inputs for each of the {len(ST_PREFIX)} headline outputs (found {len(rows)})")
    for n1, p1, n2, p2 in rows:
        u = d.v8_q[ST_PREFIX[p1]]["uncertainty"]
        top = [k for k, _ in sorted(((k, float(v[0])) for k, v in u["ST"].items()), key=lambda kv: (-kv[1], kv[0]))][:2]
        claim(p1 == p2 and [ST_NAMES.get(n1.strip()), ST_NAMES.get(n2.strip())] == top,
              f"tab:uq row {p1}: the text names {n1.strip()!r} and {n2.strip()!r}, the two largest S_T are {top}")
    # main text and supplement: which inputs lead (independent-settings design)
    four = ranked("joint", "rain-pattern", "rain-schedule", 2)
    claim(four[:2] == ["depth_m", "event_mm"], f"four showers: layer depth, then event depth, have the largest S_T ({four[:2]})")
    claim(set(four[2:6]) == {"retention_b", "evaporable_water_stage2_mm", "psi_entry_mpa", "activation_shape"},
          f"four showers: b, W_c, psi_e and a follow with smaller indices ({four[2:6]})")
    claim(set(ranked("joint", "rain-pattern", "rain-schedule", 3)[:2]) == {"depth_m", "event_mm"}, "daily drizzle: layer and event depth lead")
    comp = ranked("joint", "compaction", "offroad-passes", 3)
    claim(comp[:3] == ["retention_b", "offroad_bd_max_increase_g_cm3", "event_mm"], f"compaction: b, then bulk-density increase, then event depth ({comp[:3]})")
    claim(ranked("joint", "biochar", "biochar-dose", 3)[:2] == ["event_mm", "dry_activity_floor"], "biochar: event depth and a0 lead")
    claim(ranked("joint", "hotter", "warmer-climate", 3)[:2] == ["temp_c", "high_temp_h2_c"], "air warming: soil temperature ahead of T_h")
    claim(ranked("joint", "solar-park", "panel-cover", 2)[:2] == ["temp_c", "high_temp_h2_c"], "panel cover: soil temperature, then T_h")
    claim(ranked("joint", "mulch-shade", "shade-only", 2)[:2] == ["shade_net_soil_temp_reduction_c", "high_temp_h2_c"],
          "shade net: the cooling of the net, then T_h")
    # main text: N* in the site-weather design in every run
    for name, loc, sign in (("air warming of 4 C", ("hotter", "warmer-climate", 3), -1), ("soil warming of 10 C", ("hotter", "warmer-soil-only", 4), -1),
                            ("full shade net", ("mulch-shade", "shade-only", 2), +1), ("full panel cover", ("solar-park", "panel-cover", 2), +1)):
        o = lvl("weather", *loc)["joint"]["nstar_change_pct"]
        claim((o["frac_pos"] if sign > 0 else o["frac_neg"]) == 1.0, f"site weather, {name}: N* changes in the stated direction in every run")
    W = jl("reviews/v09/weather.json")
    wa = {(r["slug"], r["series"], r["level"]): r for r in W["answers"]}
    for key in (("drip-or-flood", "irrigation-interval", 2), ("mulch-shade", "mulch-only", 2)):
        claim(wa[key]["determined_in_every_stratum"], f"site weather: {key[0]} {key[1]} is determined in every stratum")
    claim(W["disagree_with_saltelli"] == ["Mulch or shade: Full shade net"],
          f"the two designs differ in direction only for the shade net ({W['disagree_with_saltelli']})")
    # abstention rule: a level with fewer than 1% evaluable runs carries the abstention mark, never a direction
    sw = wa[("salty-water", "daily-irrigation", 3)]["weather"]
    claim(sw["direction"] == "abstains" and sw["abstain_share"] > 0.99 and "abst.~" in (PAPER / "tables/v09_answers.tex").read_text(),
          "daily brackish irrigation at 8 dS/m is reported as an abstention in the site-weather tables")
    for r in W["answers"]:
        for a in [r["weather"], *r["strata"].values(), *(r.get("energy") or {}).values()]:
            if a and a.get("abstain_share", 0) > 0.99:
                claim(not a["determined"], f"{r['question']}, {r['change']}: a level with fewer than 1% evaluable runs is labelled determined")
    # main text: medians and outer quantiles that moved between half and full sample all lie at salinity and alfalfa levels
    cw = W["convergence"]["weather"]
    flagged = {tuple(x.split("|")[:3]) for x in cw["median_flagged"] + cw["outer_flagged"]}
    claim(all(s_ in ("salty-water", "alfalfa-bacterium") and lvl("weather", s_, sid, int(li))["refusal_fraction"] > 0.5
              for s_, sid, li in flagged), f"flagged convergence lies at abstaining salinity and alfalfa levels ({sorted(flagged)})")
    claim({tuple(x.split("|")[:3]) for x in cw["median_flagged"]} <= {tuple(x.split("|")[:3]) for x in cw["outer_flagged"]},
          "the levels with a flagged median are among the levels with flagged outer quantiles")
    # Methods: the conditional indices concern levels of the salinity questions only
    hits = set()
    for design in ("process", "joint12", "joint", "joint_nasa"):
        for f_ in sorted((ROOT / "reviews/v09/uq" / design).glob("*.json")):
            doc = json.loads(f_.read_text())
            for s_ in doc["series"]:
                for l in s_["levels"]:
                    if any(o.get("conditional_on_valid_runs") for o in l["outputs"].values()):
                        hits.add(doc["slug"])
    claim(hits == {"salty-water", "alfalfa-bacterium"}, f"indices conditional on a valid run occur only in the salinity and alfalfa questions ({sorted(hits)})")
    from reproducibility.v09.conditions import stability_table, fold_table, episode_diagnostics
    claim((PAPER / "tables/v10_condition_folds.tex").read_text() == fold_table(
          jl("reviews/v09/conditions.json"), jl("reviews/v10/layered/layered.json")),
          "each episode fold reports the selected predictor, threshold, accuracy and training-majority baseline")
    conditions = jl("reviews/v09/conditions.json")
    claim(conditions['episode_diagnostics'] == episode_diagnostics(conditions),
          "episode influence and temperature diagnostics match the frozen weather library")
    manifest = jl("reviews/v09/reproducibility.json")
    import hashlib
    claim(all((ROOT / name).is_file() and hashlib.sha256((ROOT / name).read_bytes()).hexdigest() == sha
              for kind in ('inputs', 'outputs') for name, sha in manifest[kind].items()),
          "reproducibility manifest matches final inputs and outputs")
    expected_stability = stability_table(jl("reviews/v09/conditions.json"))
    claim((PAPER / "tables/v10_condition_stability.tex").read_text() == expected_stability,
          "episode stability table matches all stored fold thresholds and accuracies")
    from reproducibility.v10.predictor_contracts import check as predictor_contracts
    semantic_errors = predictor_contracts(ROOT)
    claim(not semantic_errors, "threshold predictors, dimensions and prose agree: " + "; ".join(semantic_errors))
    # Recomputed biomass comparisons must use exactly the current DNA, evidence and weather.
    import hashlib
    layered = jl("reviews/v10/layered/layered.json")
    for path, digest in layered["source_sha256"].items():
        claim(hashlib.sha256((ROOT / path).read_bytes()).hexdigest() == digest,
              f"layered summary matches current source {path}")
    claim(layered["draws"] == 32768 and all(x["runs"] + x["refused"] == 32768
          for x in layered["levels"].values()), "all default layered draws have an audited outcome")
    biomass = jl("data/external/biomass/biomass_results.json")
    required_sources = {"data/external/biomass/sample_dna.tsv", "data/v03/sample_evidence.tsv", "reviews/v09/weather.json"}
    source_hashes = biomass.get("source_sha256", {})
    claim(set(source_hashes) == required_sources, "biomass provenance records every required input")
    for path in required_sources:
        claim(source_hashes.get(path) == hashlib.sha256((ROOT / path).read_bytes()).hexdigest(),
              f"biomass comparison matches current input {path}")
    raw_audit = jl("reviews/v10/raw_audit/summary.json")
    run_record = jl("reviews/v09/uq/run_record.json")
    claim(run_record["tasks"] == raw_audit["saltelli"]["tasks"] and
          run_record["evaluations"] == raw_audit["saltelli"]["evaluations"],
          "sweep totals match the complete raw-file audit")
    # main text: at culture maintenance the median annual N* is below one percent of the hydrogenase copies in every compartment
    bc = jl("data/external/biomass/biomass_results.json")["nstar_comparison"]
    cul = [v["coverage_h2_carriers_median"] for k, v in bc.items() if k.startswith("annual/culture/")]
    claim(len(cul) == 3 and max(cul) < 0.01, "annual coverage at culture maintenance below 1% in every compartment")
    # main text: the median site spans a smaller range than the runs at any one site
    ps = [x["nstar_basal_cells_g"] for x in W["annual"]["per_site"]]
    claim(max(x["median"] for x in ps) / min(x["median"] for x in ps) < min(x["q95"] / x["q05"] for x in ps),
          "the spread of site medians is smaller than the spread of runs at every site")
    # boundary: values with a zero dry-state floor round to the same b* as with the reference floor; the shade net never changes sign
    import csv
    ref = list(csv.DictReader(open(ROOT / "reviews/v10/boundary/boundary_reference.tsv"), delimiter="\t"))
    bstar = {(r["contrast"], r["a0"]): r["b_star"] for r in ref}
    claim(all(round(float(bstar[(c, "zero")]), 1) == round(float(bstar[(c, "reference")]), 1) for c in ("four",)),
          "the reference boundaries are the same with a dry-state floor of zero")
    claim(all(r["status"] == "always_negative" for r in ref if r["contrast"] == "shade"), "the shade net lowers uptake at every exponent")
    claim(all(r["status"] == "always_positive" for r in ref if r["contrast"] in ("mulch", "panel")), "mulch and panel cover raise uptake across the reference exponent range")
    # scope analyses: generated tables and core derived assertions
    import importlib.util
    _sp = importlib.util.spec_from_file_location("_v10_scope_numbers_chk", ROOT / "reproducibility/v10/scope/scope_numbers.py")
    _sm = importlib.util.module_from_spec(_sp)
    _sp.loader.exec_module(_sm)
    _sc = _sm.compute_all()
    for _tf, _expected in _sc["tables"].items():
        claim((PAPER / "tables" / _tf).is_file() and (PAPER / "tables" / _tf).read_text() == _expected,
              f"generated table paper/tables/{_tf} matches stored outputs")
    _hg = jl("reviews/v10/layered_heat/all_site_gate.json")
    claim(_hg["pass_gate"] and _hg["n_sites"] == 66 and _hg["max_rmse_c"] < 1.5,
          "all 66 sites pass the 1.5 C withheld-depth ERA5-Land heat gate")
    _ef = _sc["macros"]
    claim(_ef["EfBothSignsSites"] == "66" and _ef["LhPairRefugeGainPosPct"] == "100.0"
          and _ef["LhHeatWarmSubNstarNegPct"] == "100.0" and _ef["DyContDynWarmPosPct"] == "100.0",
          "energy-feasibility, depth-resolved heat and dynamic-biomass universal-direction claims match tables")
    return n, bad


def table_checks(d):
    """Generated row tables against their sources (the text cites these through \\ContrastRows etc.)."""
    out, bad = 0, []

    def rows(name):
        return [[c.strip() for c in ln.rstrip("\\ \n").split("&")] for ln in (PAPER / "tables" / name).read_text().splitlines() if "&" in ln]

    def cmp(label, lit, value):
        nonlocal out
        out += 1
        if not literal_matches(lit, value):
            bad.append(f"{label}: table has {lit}, source gives {value}")

    for r in rows("v04_contrasts.tex"):
        ep = {"CBB": "cbb_all_steps_detected_share_mapped"}.get(r[0], None) or "h2_cbb_all_steps_share_mapped"
        code = {"surface": "Surface", "shallow subsurface": "Deep", "root-adjacent": "PlantRoot"}   # v0.9 display names
        a_, b_ = r[1].split(" minus ")
        c = d.aud_contrast(ep, f"{code.get(a_.lower(), a_)} minus {code.get(b_.lower(), b_)}".replace(" minus Root", " minus PlantRoot")
                           if a_.lower() in code or b_.lower() in code else r[1].replace("Root", "PlantRoot"))
        cmp(f"contrast {r[0]} {r[1]} pairs", r[2], c["matched_site_campaigns"])
        cmp(f"contrast {r[0]} {r[1]} mean", r[3], c["mean_difference_percentage_points"])
        lo, hi = re.findall(NUMP, r[4])
        cmp(f"contrast {r[0]} {r[1]} lo", lo, c["site_bootstrap_95_percentile"][0])
        cmp(f"contrast {r[0]} {r[1]} hi", hi, c["site_bootstrap_95_percentile"][1])
    names = {"Frozen reference": "frozen_reference", "Kinetic coefficient calibrated": "calibrated_kinetics",
             "Diffusion-only coefficient calibrated": "calibrated_diffusion_only", "Training mean": "training_mean",
             "Linear moisture and temperature": "linear_moisture_temperature", "Soil-response parameters calibrated": "calibrated_retention"}
    for r in rows("v05_external.tex"):
        m = d.sonoran_model(names[r[0]])
        cmp(f"external {r[0]} RMSE", r[1], m["rmse"])
        cmp(f"external {r[0]} MAE", r[2], m["mae"])
    for r in rows("v05_campaigns.tex"):
        c = d.camp[d.camp.iloc[:, 0] == int(r[0])].iloc[0]
        cmp(f"campaign {r[0]} samples", r[1], c.iloc[1])
        cmp(f"campaign {r[0]} sites", r[2], c.iloc[2])
    base = {"persistence": "persistence", "compartment mean": "compartment_mean", "global mean": "global_mean"}
    for r in rows("v04_paired.tex"):
        c = next(c for c in d.aud["forecast_paired_comparisons"] if c["baseline"] == base[r[0]])
        cmp(f"paired {r[0]} diff", r[1], c["rmse_difference_ridge_minus_baseline"])
        lo, hi = re.findall(NUMP, r[2])
        cmp(f"paired {r[0]} lo", lo, c["site_bootstrap_95_percentile"][0])
        cmp(f"paired {r[0]} hi", hi, c["site_bootstrap_95_percentile"][1])
    adm = rows("v06_admissibility.tex")
    out += 1
    if len(adm) != len(d.adm):
        bad.append(f"admissibility table has {len(adm)} rows, admissibility.tsv has {len(d.adm)}")
    env_rows = [r for r in rows("v08_envelopes.tex") if r[0].isdigit()]
    out += 1
    if len(env_rows) != len(d.v7_sum["experiments"]):
        bad.append(f"v08_envelopes.tex has {len(env_rows)} rows, summary.json has {len(d.v7_sum['experiments'])}")
    for r, s in zip(env_rows, d.v7_sum["experiments"]):
        cmp(f"envelope row {s['id']} n", r[0], s["n"])
        h = s["headline"]
        scale = 1e6 if s["id"] == "carbon_fixation_bound" else 1.0   # table reports g C m-2 yr-1, summary.json ug C m-2 yr-1
        for tag, lit, val in zip(("value", "low", "high"), r[3].replace("[", ",").replace("]", "").split(","), (h["value"], h["low"], h["high"])):
            cmp(f"envelope row {s['id']} {tag}", lit.replace("$", "").strip(), val / scale)
    const_rows = [r for r in rows("v08_constants_rows.tex") if r[0].isdigit()]
    out += 1
    if len(const_rows) != len(d.v7_reg):
        bad.append(f"v08_constants_rows.tex has {len(const_rows)} rows, composition_constants.json has {len(d.v7_reg)}")
    status_text = {"verified_in_source": "verified in source", "modeller_assumption": "modeller assumption", "source_not_checked": "source not checked",
                   "literature_bounded_assumption": "bounded by literature"}
    for idx, (r, c) in enumerate(zip(const_rows, d.v7_reg.values()), start=1):
        cmp(f"constants row {c['id']} n", r[0], idx)
        for tag, lit, val in zip(("value", "low", "high"), r[2].replace("[", ",").replace("]", "").split(","), (c["value"], c["low"], c["high"])):
            cmp(f"constants row {c['id']} {tag}", lit.replace("$", "").strip(), val)
        out += 1
        if r[5] != status_text[c["status"]]:
            bad.append(f"constants row {c['id']}: status {r[5]!r} differs from the registry ({c['status']})")
    # Table 2 of the main text: the 14 answers
    answer_slugs = ["rain-pattern", "drip-or-flood", "cloud-seeding", "salty-water", "mulch-shade", "solar-park", "hotter",
                    "compaction", "biochar", "air-hydrogen", "missing-co-genes", "adding-microbes", "carbon-fixation", "alfalfa-bacterium"]
    d_cur, d = d, d.v08_view()          # v08_answers.tex is generated from the v0.8.3 question files
    ans = [r for r in rows("v08_answers.tex") if r[0] != "Question"]
    out += 1
    if len(ans) != len(answer_slugs):
        bad.append(f"v08_answers.tex has {len(ans)} rows, expected {len(answer_slugs)}")

    def clean(t):
        return t.replace("$-$", "-").replace("$", "").replace("\\%", "%").strip()

    def triple(cell):
        m = re.match(r"\s*([^\[]+)\[([^,\]]+),\s*([^\]]+)\]", clean(cell))
        return [x.strip().lstrip("+") for x in m.groups()]

    for r, slug in zip(ans, answer_slugs):
        u = d.v8_q[slug]["uncertainty"]
        if slug == "missing-co-genes":
            closed = d.v8_q_out(slug, "co-gate-samples", 0, "co_uptake_umol_m2")
            opn = d.v8_q_out(slug, "co-gate-samples", 6, "co_uptake_umol_m2")
            parts = r[3].split(";")
            for tag, lit, val in zip(("closed median", "closed q05", "closed q95"), triple(parts[0]), (closed["value"], closed["q05"], closed["q95"])):
                cmp(f"answers {slug} {tag}", lit, val)
            for tag, lit, val in zip(("open median", "open q05", "open q95"), triple(parts[1]), (opn["median"], opn["q05"], opn["q95"])):
                cmp(f"answers {slug} {tag}", lit, val)
            n_closed = sum(1 for l in d.v8_q[slug]["series"][0]["levels"] if float(d.ps[d.ps["sample"] == l["x"]].q_co.iloc[0]) == 0.0)
            cmp(f"answers {slug} closed samples", re.search(r"\((\d+) closed\)", r[3]).group(1), n_closed)
            cmp(f"answers {slug} closed samples (direction)", re.search(r"\((\d+) samples\)", r[4]).group(1), n_closed)
            out += 1
            if "all draws" not in r[4] or opn["frac_pos"] != 1.0 or opn["frac_neg"] != 0.0:
                bad.append(f"answers {slug}: direction text {r[4]!r} not supported by the open-gate output")
        else:
            for tag, lit, val in zip(("median", "q05", "q95"), triple(r[3]), (u["median"], u["q05"], u["q95"])):
                cmp(f"answers {slug} {tag}", lit, val)
            o = d.v8_q_out(slug, u["headline_series"], u["headline_level"], u["headline_output"])
            dtext = clean(r[4])
            m = re.search(r"(\d+(?:\.\d+)?)% (?:of draws|(increase|decrease))|(decrease|increase), (\d+(?:\.\d+)?)% of draws", dtext)
            out += 1
            if "all draws" in dtext and "constant" not in dtext:
                sign = "frac_pos" if ("increase" in dtext or "positive" in dtext) else "frac_neg"
                if o[sign] != 1.0:
                    bad.append(f"answers {slug}: {dtext!r} but {sign}={o[sign]}")
            elif "constant" in dtext:
                if not (o["q05"] == o["q95"] == o["median"] == 100.0):
                    bad.append(f"answers {slug}: {dtext!r} but the interval is not exactly +100%")
            else:
                mm = re.search(r"(\d+(?:\.\d+)?)% increase|(\d+(?:\.\d+)?)% decrease|(increase|decrease), (\d+(?:\.\d+)?)% of draws", dtext)
                pct = next(g for g in (mm.group(1), mm.group(2), mm.group(4)) if g)
                inc = ("increase" in dtext)
                cmp(f"answers {slug} direction share", pct, o["frac_pos" if inc else "frac_neg"] * 100)
        ranked = sorted(u["ST"].items(), key=lambda kv: (-kv[1][0], kv[0]))[:2]
        for (pname, st), lit in zip(ranked, re.findall(r"\((\d\.\d+)\)", r[5])):
            cmp(f"answers {slug} ST {pname}", lit, st[0])
    d = d_cur
    # v0.8 table: registry entries of release 0.8; v0.9 table (if generated): every entry
    v08_entries = [e for e in d.v8_params_list if e.get("since", "0.8") == "0.8"]
    v8p_rows = [r for r in rows("v08_parameters.tex") if r[0].isdigit()]
    out += 1
    if len(v8p_rows) != len(v08_entries):
        bad.append(f"v08_parameters.tex has {len(v8p_rows)} rows, twin_parameter_ranges.json has {len(v08_entries)} v0.8 entries")
    if (PAPER / "tables" / "v09_parameters.tex").exists():
        v9p_rows = [r for r in rows("v09_parameters.tex") if r[0].isdigit()]
        out += 1
        if len(v9p_rows) != len(d.v8_params_list):
            bad.append(f"v09_parameters.tex has {len(v9p_rows)} rows, twin_parameter_ranges.json has {len(d.v8_params_list)}")
    for idx, (r, p) in enumerate(zip(v8p_rows, d.v8_params_list), start=1):
        cmp(f"v08_parameters row {p['id']} n", r[0], idx)
        for tag, lit, val in zip(("value", "low", "high"), r[3].replace("[", ",").replace("]", "").split(","), (p["value"], p["low"], p["high"])):
            m = re.search(r"\\times10\^\{(-?\d+)\}", lit)
            if m:
                val = val / (10 ** int(m.group(1)))
                lit = lit[:m.start()]
            cmp(f"v08_parameters row {p['id']} {tag}", lit.replace("$", "").strip(), val)
    d = d.v08_view()                    # v08_uq.tex is generated from the v0.8.3 question files
    v8u_rows = [r for r in rows("v08_uq.tex") if r[0].isdigit()]
    out += 1
    if len(v8u_rows) != len(d.v8_idx["questions"]):
        bad.append(f"v08_uq.tex has {len(v8u_rows)} rows, index.json has {len(d.v8_idx['questions'])}")
    for idx, (r, qinfo) in enumerate(zip(v8u_rows, d.v8_idx["questions"]), start=1):
        slug = qinfo["slug"]
        doc = d.v8_q[slug]
        u = doc["uncertainty"]
        out_obj = d.v8_q_out(slug, u["headline_series"], u["headline_level"], u["headline_output"])
        cmp(f"v08_uq row {slug} n", r[0], idx)
        cmp(f"v08_uq row {slug} central", r[3].replace("$", "").strip(), out_obj["reference"])
        for tag, lit, val in zip(("median", "q05", "q95"), r[4].replace("[", ",").replace("]", "").split(","), (u["median"], u["q05"], u["q95"])):
            cmp(f"v08_uq row {slug} {tag}", lit.replace("$", "").strip(), val)
        ranked = sorted(u["ST"].items(), key=lambda kv: (-kv[1][0], kv[0]))[:2]
        top_lits = re.findall(r"\(([-+]?\d[^)]*)\)", r[5])
        for (pname, st), lit in zip(ranked, top_lits):
            cmp(f"v08_uq row {slug} ST {pname}", lit.replace("$", "").strip(), st[0])
        cmp(f"v08_uq row {slug} group_ST assum", r[6].replace("$", "").strip(), u["group_ST"]["modeller_assumption"][0])
    return out, bad


# ----------------------------------------------------------------------------------------------- driver
def _input_tables() -> list:
    """Macro files the manuscript actually inputs (\\input{tables/...}); v0.8 and v0.9 macro files share macro names,
    so only the files in use define the values checked against the outputs."""
    names = set()
    for tex in ("main.tex", "supplementary.tex"):
        f = PAPER / tex
        if f.exists():
            names |= set(re.findall(r"\\input\{tables/([A-Za-z0-9_]+)\}", f.read_text()))
    files = [PAPER / "tables" / f"{n}.tex" for n in sorted(names)]
    return [f for f in files if f.exists()] or sorted((PAPER / "tables").glob("*.tex"))


def macro_defs():
    defs = {}
    for p in _input_tables():
        for m in re.finditer(r"\\newcommand\{\\([A-Za-z]+)\}\{([^\n]*)\}\s*$", p.read_text(), re.M):
            defs[m.group(1)] = m.group(2)
    return defs


BUILTIN_MACROS = {"FloatBarrier", "Bigl", "Bigr", "Phi", "Delta"}


def main():
    global PAPER
    ap = argparse.ArgumentParser()
    ap.add_argument("-v", "--verbose", action="store_true")
    ap.add_argument("--paper", default=str(PAPER), help="directory with main.tex, supplementary.tex and tables/ (default: paper/)")
    ap.add_argument("--list-literals", action="store_true", help="print every numeric literal with its context and exit")
    ap.add_argument("--check-files", nargs="+", default=None,
                    help="check every macro of these macro files against its registered source, used in the text or not")
    args = ap.parse_args()
    PAPER = Path(args.paper)
    if args.check_files:
        expect, bad, ok, dd = macro_expectations(), [], 0, D()
        for f in args.check_files:
            for m in re.finditer(r"\\newcommand\{\\([A-Za-z]+)\}\{([^\n]*)\}\s*$", Path(f).read_text(), re.M):
                name, lit = m.group(1), m.group(2).replace("\\%", "%").replace("{,}", ",")
                lit = re.sub(r"^\\ensuremath\{(-?[\d.]+)\\times10\^\{(-?\d+)\}\}$", r"\1E\2", lit)   # scientific macros
                if name not in expect:
                    bad.append(f"{f}: \\{name} has no registered source")
                    continue
                val = expect[name](dd)
                if literal_matches(lit, val):
                    ok += 1
                else:
                    bad.append(f"{f}: \\{name} = {lit}, source gives {val!r}")
        print(f"macros checked against their sources: {ok} ok, {len(bad)} problems")
        print("\n".join(" - " + b for b in bad))
        return 1 if bad else 0

    texts, masks = {}, {}
    for f in FILES:
        texts[f] = normalise((PAPER / f).read_text())
        masks[f] = mask(texts[f])
    if args.list_literals:
        for f in FILES:
            for m in NUM.finditer(masks[f]):
                print(f, m.group(), "|", texts[f][max(0, m.start() - 40):m.end() + 25].replace("\n", " "))
        return 0

    MACRO_VALUES.update(macro_defs())
    d = D()
    build_registry()
    build_allow()
    build_registry_restructured()
    build_allow_restructured()
    build_registry_supplement()
    build_registry_recovered()
    build_registry_v09_results()
    build_registry_v09_energy()
    build_registry_v09_short()
    build_allow_supplement()
    build_registry_v10()
    from reproducibility.v10.review_numbers import revise_registry
    revise_registry(REGISTRY, ALLOW, chk, allow)
    errors, verified, allowed = [], [], []
    covered = {f: [] for f in FILES}
    REGISTRY[:] = [r for r in REGISTRY if r[2] != 0]

    for template, exprs, n in REGISTRY:
        rx = template_regex(template)
        hits = [(f, m) for f in FILES for m in rx.finditer(texts[f])]
        if len(hits) < n:
            errors.append(f"STALE registry entry (no match in the text): {template!r}")
            continue
        names = set(rx.groupindex)
        if names != set(exprs):
            errors.append(f"registry entry {template!r} has groups {sorted(names)} but expressions {sorted(exprs)}")
            continue
        for f, m in hits:
            for g, expr in exprs.items():
                raw_lit = m.group(g)
                lit = resolve(raw_lit)
                covered[f].append(m.span(g))
                try:
                    exp = expr.fn(d) if isinstance(expr, OneOf) else expr(d)
                except Exception as e:  # noqa: BLE001
                    errors.append(f"{f}: cannot compute expected value for {lit!r} in {template!r}: {e!r}")
                    continue
                if isinstance(expr, OneOf):
                    ok = any(literal_matches(lit, v) for v in exp)
                    expd = f"one of {sorted(exp)}"
                else:
                    ok = literal_matches(lit, exp)
                    expd = f"{exp!r} rounded to {dec_places(lit)} decimals"
                (verified if ok else errors).append(
                    f"{f}: {raw_lit}  [{template[:70]}...]" if ok else
                    f"MISMATCH {f}: text says {raw_lit} ({lit}), source gives {expd}  [context: {template[:90]}]")

    for template, reason, check, n in ALLOW:
        rx = template_regex(template)
        hits = [(f, m) for f in FILES for m in rx.finditer(texts[f])]
        if n == 0:
            continue
        if len(hits) < n:
            errors.append(f"STALE allow-list entry (no match in the text): {template!r}")
            continue
        if check is not None and not check(d):
            errors.append(f"allow-list cross-check failed for {template!r} ({reason})")
        for f, m in hits:
            for g in rx.groupindex:
                covered[f].append(m.span(g))
                allowed.append(f"{f}: {m.group(g)}  [{reason}]")

    # literals covered by neither list
    for f in FILES:
        for m in NUM.finditer(masks[f]):
            if not any(a <= m.start() and m.end() <= b for a, b in covered[f]):
                errors.append(f"UNREGISTERED literal {m.group()!r} in {f}: ...{texts[f][max(0, m.start() - CTX):m.end() + CTX]!r}".replace("\\n", " "))

    # macros: defined, and value macros tied to sources
    defs = macro_defs()
    preamble_defs = set()
    for f in FILES:
        raw = (PAPER / f).read_text()
        preamble_defs |= set(re.findall(r"\\(?:re)?newcommand\{\\([A-Za-z]+)\}", raw))
    used = set()
    for f in FILES:
        used |= macros_used((PAPER / f).read_text())
    custom = {m for m in used if m[0].isupper() and m not in BUILTIN_MACROS}
    for m in sorted(custom):
        if m not in defs and m not in preamble_defs:
            errors.append(f"UNDEFINED macro \\{m} (not defined in paper/tables/*.tex or the preamble)")
    for f in FILES:
        for inc in re.findall(r"\\input\{([^}]+)\}", (PAPER / f).read_text()):
            if not (PAPER / (inc if inc.endswith(".tex") else inc + ".tex")).exists():
                errors.append(f"{f}: \\input{{{inc}}} does not exist")
    expect = macro_expectations()
    macro_ok = 0
    for m in sorted(custom & set(defs)):
        if m not in expect:
            errors.append(f"macro \\{m} is used in the text but has no independent source computation in MACROS")
            continue
        try:
            val = expect[m](d)
        except Exception as e:  # noqa: BLE001
            errors.append(f"macro \\{m}: cannot compute expected value: {e!r}")
            continue
        lit = defs[m].replace("\\%", "%").replace("{,}", ",")
        lit = re.sub(r"^\\ensuremath\{(-?[\d.]+)\\times10\^\{(-?\d+)\}\}$", r"\1E\2", lit)   # scientific macros
        if literal_matches(lit, val):
            macro_ok += 1
        else:
            errors.append(f"MISMATCH macro \\{m}: tables/*.tex defines {lit}, source gives {val!r}")

    tcount, tbad = table_checks(d)
    errors += [f"MISMATCH generated table {b}" for b in tbad]
    dcount, dbad = derived_checks(d)
    errors += dbad

    if args.verbose:
        print("\n".join("ok " + v for v in verified))
        print("\n".join("allowed " + a for a in allowed))
    print(f"prose/caption literals verified against outputs: {len(verified)}")
    print(f"literals allow-listed (design inputs, definitions, constants): {len(allowed)}")
    print(f"value macros used in the text recomputed from outputs: {macro_ok} of {len(custom & set(defs))}")
    print(f"generated table cells cross-checked: {tcount}")
    print(f"derived claims (directions, counts, orderings) checked: {dcount}")
    if errors:
        print(f"\nFAILED: {len(errors)} problem(s)")
        for e in errors:
            print(" -", e)
        return 1
    print("manuscript numbers verified")
    return 0


if __name__ == "__main__":
    sys.exit(main())
