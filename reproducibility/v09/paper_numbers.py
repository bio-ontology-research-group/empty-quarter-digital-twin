"""Generate LaTeX macros (`paper/tables/v09_numbers.tex`) from `reviews/v09/questions/*.json`.

Macro names are those of v0.8 (values now from the joint analysis over process parameters and scenario settings), plus,
for every direction macro, the same quantity at the v0.8 reference scenario (`...RefScen...`), jointly with the 12 mm
reference event (`...JointTwelve...`), with the second rain product (`...JointNasa...`) and per scenario stratum
(`...HotFast...`, `...MildSlow...`, `...DryStart...`, `...WetStart...`, `...SmallEvent...`, `...LargeEvent...`).
Direction shares are shares of model runs under the sampled assumptions."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
import re
import sys
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_QUESTIONS_DIR = ROOT / "reviews" / "v09" / "questions"
DEFAULT_OUT_FILE = ROOT / "paper" / "tables" / "v09_numbers.tex"


def _fmt_thousands_int(n: int) -> str:
    """Format an integer with LaTeX `{,}` thousands separators."""
    sign = "-" if n < 0 else ""
    s = f"{abs(int(n)):,}".replace(",", "{,}")
    return f"{sign}{s}"


def _fmt_sig_latex(val: float, sig: int) -> str:
    """Format `val` to `sig` significant digits without scientific notation, using `{,}` for >=1000."""
    v = float(val)
    av = abs(v)
    if av < 1e-15:
        return "0"
    sign = "-" if v < 0 else ""
    exp = math.floor(math.log10(av))
    decimals = sig - 1 - exp
    rounded = round(av, decimals)
    if rounded > 0:
        exp = math.floor(math.log10(rounded))
        decimals = sig - 1 - exp
        rounded = round(av, decimals)
    if decimals <= 0:
        iv = int(round(rounded))
        if iv >= 1000:
            return f"{sign}{iv:,}".replace(",", "{,}")
        return f"{sign}{iv:d}"
    s = f"{rounded:.{decimals}f}"
    int_part, frac_part = s.split(".", 1)
    if int(int_part) >= 1000:
        int_part = f"{int(int_part):,}".replace(",", "{,}")
    return f"{sign}{int_part}.{frac_part}"


def fmt_pct_value(val: float) -> str:
    """Format percentage value: 3 s.f. for |val| >= 10, 2 s.f. below (strip trailing .0 on integers >= 10)."""
    v = float(val)
    av = abs(v)
    if av < 1e-12:
        return "0"
    # Check if 2 s.f. rounds up to >= 10
    exp = math.floor(math.log10(av))
    r2 = round(av, 1 - exp)
    sig = 3 if r2 >= 10.0 else 2
    out = _fmt_sig_latex(v, sig)
    if "." in out and abs(float(out.replace("{,}", ""))) >= 10.0:
        out_stripped = out.rstrip("0").rstrip(".")
        if out_stripped not in {"", "-"}:
            return out_stripped
    return out


def fmt_frac_pct(frac: float) -> str:
    """Format direction fraction in [0, 1] as percentage (1 decimal, or 2 decimals if in (0, 0.05) or (99.95, 100))."""
    f = float(frac)
    pct = 100.0 * f
    if f <= 0.0:
        return "0.0"
    if f >= 1.0:
        return "100.0"
    if pct < 0.05 or pct >= 99.95:
        return f"{pct:.2f}"
    return f"{pct:.1f}"


def fmt_st(val: float) -> str:
    """Format Sobol ST index to 2 decimal places."""
    return f"{float(val):.2f}"


def _load_questions(questions_dir: Path) -> tuple[dict[str, Any], dict[str, dict[str, Any]]]:
    idx_path = questions_dir / "index.json"
    idx_doc = json.loads(idx_path.read_text(encoding="utf-8"))
    q_docs: dict[str, dict[str, Any]] = {}
    for entry in idx_doc["questions"]:
        slug = entry["slug"]
        q_docs[slug] = json.loads((questions_dir / f"{slug}.json").read_text(encoding="utf-8"))
    return idx_doc, q_docs


def _get_level_outcome(
    q_doc: dict[str, Any],
    series_id: str,
    level_idx: int,
    out_key: str,
) -> dict[str, Any]:
    s = next(sr for sr in q_doc["series"] if sr["id"] == series_id)
    lvl = s["levels"][level_idx]
    return lvl["outcomes"][out_key]


def _top_two_st(q_doc: dict[str, Any]) -> tuple[tuple[str, float], tuple[str, float]]:
    st_map = q_doc["uncertainty"].get("ST") or {}
    ranked = sorted(((k, float(v[0])) for k, v in st_map.items()), key=lambda kv: (-kv[1], kv[0]))
    if len(ranked) >= 2:
        return ranked[0], ranked[1]
    if len(ranked) == 1:
        return ranked[0], ("none", 0.0)
    return ("none", 0.0), ("none", 0.0)


def _add_pct_level_macros(
    macros: list[tuple[str, str, str]],
    prefix: str,
    out: dict[str, Any],
    desc: str,
) -> None:
    if out.get("median") is None:          # the joint analysis abstains at this level (v0.9)
        ref = (out.get("answers") or {}).get("reference_scenario") or {}
        macros.append((f"{prefix}RefusedPct", fmt_frac_pct(float(out.get("refusal_fraction", 1.0))),
                       f"{desc}: share of runs in which the twin abstains (%)"))
        for k in ("Median", "Low", "High", "Pneg", "Ppos"):
            macros.append((f"{prefix}{k}", "abstains", f"{desc}: the twin abstains in every run"))
        # the central prediction at the reference parameters lies in the domain and is reported
        r = out.get("reference")
        macros.append((f"{prefix}Ref", fmt_pct_value(float(r)) if r is not None else "abstains", f"{desc}: reference (%)"))
        _add_answer_macros(macros, prefix, out, desc)
        return
    med = float(out["median"])
    lo = float(out["q05"])
    hi = float(out["q95"])
    ref = float(out["reference"])
    fn = float(out["frac_neg"])
    fp = float(out["frac_pos"])
    macros.extend(
        [
            (f"{prefix}Median", fmt_pct_value(med), f"{desc}: median (%)"),
            (f"{prefix}Low", fmt_pct_value(lo), f"{desc}: q05 (%)"),
            (f"{prefix}High", fmt_pct_value(hi), f"{desc}: q95 (%)"),
            (f"{prefix}Ref", fmt_pct_value(ref), f"{desc}: reference (%)"),
            (f"{prefix}Pneg", fmt_frac_pct(fn), f"{desc}: frac_neg x 100 (%)"),
            (f"{prefix}Ppos", fmt_frac_pct(fp), f"{desc}: frac_pos x 100 (%)"),
        ]
    )
    _add_answer_macros(macros, prefix, out, desc)


ANSWER_NAMES = {"reference_scenario": "RefScen", "joint_12mm": "JointTwelve", "joint_wc0": "JointWcZero", "joint_nasa": "JointNasa"}
STRATUM_NAMES = {"hot_fast": "HotFast", "mild_slow": "MildSlow", "dry_start": "DryStart", "wet_start": "WetStart",
                 "small_event": "SmallEvent", "large_event": "LargeEvent"}


def _add_answer_macros(macros: list, prefix: str, out: dict, desc: str) -> None:
    ans = out.get("answers") or {}
    blocks = [(ANSWER_NAMES[k], ans[k], f"{desc} [{k}]") for k in ANSWER_NAMES if ans.get(k)]
    blocks += [(STRATUM_NAMES[k], v, f"{desc} [stratum {k}]") for k, v in (ans.get("strata") or {}).items() if k in STRATUM_NAMES]
    for name, b, d in blocks:
        if not b or b.get("median") is None:
            continue
        macros.extend([(f"{prefix}{name}Median", fmt_pct_value(float(b["median"])), f"{d}: median (%)"),
                       (f"{prefix}{name}Pneg", fmt_frac_pct(float(b["frac_neg"])), f"{d}: share of runs decreasing (%)"),
                       (f"{prefix}{name}Ppos", fmt_frac_pct(float(b["frac_pos"])), f"{d}: share of runs increasing (%)")])


def collect_macros(questions_dir: Path = DEFAULT_QUESTIONS_DIR) -> list[tuple[str, str, str]]:
    """Return ordered list of `(macro_name, value_str, description)` from `reviews/v08/questions/*.json`."""
    idx_doc, q_docs = _load_questions(questions_dir)
    macros: list[tuple[str, str, str]] = []

    # 1. Overall counts and modeller_assumption headline count
    counts = idx_doc.get("summary_counts") or {}
    n_questions = int(counts.get("questions", len(q_docs)))
    n_levels = int(
        counts.get(
            "levels",
            sum(len(s["levels"]) for q in q_docs.values() for s in q["series"]),
        )
    )
    n_outputs = int(counts.get("outputs", 1383))
    n_evaluations = int(json.loads((ROOT / "reviews/v09/uq/run_record.json").read_text())["evaluations"])
    n_assum_ge_85 = sum(
        1
        for q in q_docs.values()
        if float((q["uncertainty"].get("group_ST") or {}).get("modeller_assumption", [0.0])[0]) >= 0.85
    )

    macros.extend(
        [
            ("UQQuestions", _fmt_thousands_int(n_questions), "Total questions"),
            ("UQLevels", _fmt_thousands_int(n_levels), "Total scenario levels"),
            ("UQOutputs", _fmt_thousands_int(n_outputs), "Total evaluated outputs"),
            ("UQEvaluations", _fmt_thousands_int(n_evaluations), "Total model evaluations across the four independent-settings designs"),
            ("UQHeadlinesAssumGeEightyFive", str(n_assum_ge_85), "Headline outputs with group ST(modeller_assumption) >= 0.85"),
        ]
    )

    # 2. Baseline absolute H2 uptake (rain-pattern, rain-schedule level 1: Single 12 mm storm)
    rp_doc = q_docs["rain-pattern"]
    base_h2 = _get_level_outcome(rp_doc, "rain-schedule", 1, "h2_uptake_umol_m2")
    base_st = rp_doc["uncertainty"].get("baseline_h2_ST") or {}
    st_kh2 = float(base_st.get("k_h2_s", [0.858845])[0])
    st_b = float(base_st.get("retention_b", [0.130833])[0])
    macros.extend(
        [
            ("QBaseHtwoMedian", _fmt_sig_latex(float(base_h2["median"]), 3), "Baseline 14-d H2 uptake median (umol m^-2)"),
            ("QBaseHtwoLow", _fmt_sig_latex(float(base_h2["q05"]), 3), "Baseline 14-d H2 uptake q05 (umol m^-2)"),
            ("QBaseHtwoHigh", _fmt_sig_latex(float(base_h2["q95"]), 3), "Baseline 14-d H2 uptake q95 (umol m^-2)"),
            ("QBaseHtwoRef", _fmt_sig_latex(float(base_h2["reference"]), 4), "Baseline 14-d H2 uptake reference (umol m^-2)"),
            ("QBaseHtwoSTkHtwo", fmt_st(st_kh2), "Baseline 14-d H2 uptake ST(k_H2)"),
            ("QBaseHtwoSTb", fmt_st(st_b), "Baseline 14-d H2 uptake ST(retention_b)"),
        ]
    )

    # 3. Specific series and headline levels for H2 percentage change
    pct_specs = [
        # rain-pattern (headline: four showers = rain-schedule/2; plus daily drizzle = rain-schedule/3)
        ("QRainFour", "rain-pattern", "rain-schedule", 2, "h2_uptake_change_pct", "rain-pattern: Four 3 mm showers (headline)"),
        ("QRainDrizzle", "rain-pattern", "rain-schedule", 3, "h2_uptake_change_pct", "rain-pattern: Daily drizzle"),
        # drip-or-flood (every day = 0, every 3 days = 1, every 10 days = 2 [headline])
        ("QDripDaily", "drip-or-flood", "irrigation-interval", 0, "h2_uptake_change_pct", "drip-or-flood: Every day"),
        ("QDripThreeDay", "drip-or-flood", "irrigation-interval", 1, "h2_uptake_change_pct", "drip-or-flood: Every 3 days"),
        ("QDripTenDay", "drip-or-flood", "irrigation-interval", 2, "h2_uptake_change_pct", "drip-or-flood: Every 10 days (headline)"),
        # cloud-seeding (+5% = 1, +10% = 2 [headline], +20% = 3)
        ("QCloudFive", "cloud-seeding", "seeding-intensity", 1, "h2_uptake_change_pct", "cloud-seeding: half seeding intensity"),
        ("QCloudTen", "cloud-seeding", "seeding-intensity", 2, "h2_uptake_change_pct", "cloud-seeding: central seeding intensity, +5 % rain at the central efficacy (headline)"),
        ("QCloudTwenty", "cloud-seeding", "seeding-intensity", 3, "h2_uptake_change_pct", "cloud-seeding: +20 % rain"),
        # salty-water daily irrigation (0.5 dS/m = 0, 2 dS/m = 1, 4 dS/m = 2, 8 dS/m = 3 [headline])
        ("QSaltyFreshDaily", "salty-water", "daily-irrigation", 0, "h2_uptake_change_pct", "salty-water: Daily irrigation 0.5 dS/m"),
        ("QSaltyTwo", "salty-water", "daily-irrigation", 1, "h2_uptake_change_pct", "salty-water: Daily irrigation 2 dS/m"),
        ("QSaltyFour", "salty-water", "daily-irrigation", 2, "h2_uptake_change_pct", "salty-water: Daily irrigation 4 dS/m"),
        ("QSaltyEight", "salty-water", "daily-irrigation", 3, "h2_uptake_change_pct", "salty-water: Daily irrigation 8 dS/m (headline)"),
        # hotter (+4 C rain +0% = warmer-climate/3 [headline]; soil-only +4 C = warmer-soil-only/3, +10 C = warmer-soil-only/4)
        ("QHotterFour", "hotter", "warmer-climate", 3, "h2_uptake_change_pct", "hotter: +4 C, rain +0 % (headline)"),
        ("QHotterSoilFour", "hotter", "warmer-soil-only", 3, "h2_uptake_change_pct", "hotter: Soil-only +4 C"),
        ("QHotterSoilTen", "hotter", "warmer-soil-only", 4, "h2_uptake_change_pct", "hotter: Soil-only +10 C"),
        # mulch-shade (full mulch no shade = mulch-only/2 [headline], no mulch full shade = shade-only/2, both = mulch-and-shade/2)
        ("QMulchHalf", "mulch-shade", "mulch-only", 1, "h2_uptake_change_pct", "mulch-shade: Half mulch, no shade"),
        ("QMulchFull", "mulch-shade", "mulch-only", 2, "h2_uptake_change_pct", "mulch-shade: Full mulch, no shade (headline)"),
        ("QShadeHalf", "mulch-shade", "shade-only", 1, "h2_uptake_change_pct", "mulch-shade: No mulch, half shade"),
        ("QShadeFull", "mulch-shade", "shade-only", 2, "h2_uptake_change_pct", "mulch-shade: No mulch, full shade"),
        ("QMulchShadeFull", "mulch-shade", "mulch-and-shade", 2, "h2_uptake_change_pct", "mulch-shade: Full mulch + full shade"),
        # solar-park (half cover = 1, full cover = 2 [headline])
        ("QSolarHalf", "solar-park", "panel-cover", 1, "h2_uptake_change_pct", "solar-park: Half cover"),
        ("QSolarFull", "solar-park", "panel-cover", 2, "h2_uptake_change_pct", "solar-park: Full cover (headline)"),
        # compaction (1 pass = 1, 10 passes = 2, 50 passes = 3 [headline], direct porosity 0.30 = direct-porosity-v06/0)
        ("QCompactionOne", "compaction", "offroad-passes", 1, "h2_uptake_change_pct", "compaction: 1 pass"),
        ("QCompactionTen", "compaction", "offroad-passes", 2, "h2_uptake_change_pct", "compaction: 10 passes"),
        ("QCompactionFifty", "compaction", "offroad-passes", 3, "h2_uptake_change_pct", "compaction: 50 passes (headline)"),
        ("QCompactionDirect", "compaction", "direct-porosity-v06", 0, "h2_uptake_change_pct", "compaction: Direct porosity 0.30"),
        # biochar (1% = 1, 2% = 2, 5% = 3 [headline])
        ("QBiocharOne", "biochar", "biochar-dose", 1, "h2_uptake_change_pct", "biochar: 1 % w/w"),
        ("QBiocharTwo", "biochar", "biochar-dose", 2, "h2_uptake_change_pct", "biochar: 2 % w/w"),
        ("QBiocharFive", "biochar", "biochar-dose", 3, "h2_uptake_change_pct", "biochar: 5 % w/w (headline)"),
        # air-hydrogen (1.5x = 1, 2x = 2 [headline], 10x = 3)
        ("QAirHtwoOneHalf", "air-hydrogen", "h2-multiplier", 1, "h2_uptake_change_pct", "air-hydrogen: 1.5x background"),
        ("QAirHtwoDouble", "air-hydrogen", "h2-multiplier", 2, "h2_uptake_change_pct", "air-hydrogen: 2x background (headline)"),
        ("QAirHtwoTen", "air-hydrogen", "h2-multiplier", 3, "h2_uptake_change_pct", "air-hydrogen: 10x background"),
        # adding-microbes (V53PRr2 proportional +1% CO change pct [headline] and +5%)
        ("QAddingOnePct", "adding-microbes", "V53PRr2-proportional", 1, "co_uptake_change_pct", "adding-microbes: V53PRr2 +1 % CO carrier (headline)"),
        ("QAddingFivePct", "adding-microbes", "V53PRr2-proportional", 2, "co_uptake_change_pct", "adding-microbes: V53PRr2 +5 % CO carrier"),
    ]
    for prefix, slug, s_id, l_idx, out_key, desc in pct_specs:
        out = _get_level_outcome(q_docs[slug], s_id, l_idx, out_key)
        _add_pct_level_macros(macros, prefix, out, desc)

    # Salty-water 8 dS/m refusal percentage and alfalfa yield
    salty_8_h2 = _get_level_outcome(q_docs["salty-water"], "daily-irrigation", 3, "h2_uptake_change_pct")
    salty_8_alf = _get_level_outcome(q_docs["salty-water"], "daily-irrigation", 3, "relative_yield_alfalfa")
    macros.extend(
        [
            ("QSaltyEightRefusalPct", _fmt_sig_latex(100.0 * float(salty_8_h2["refusal_fraction"]), 2), "salty-water 8 dS/m refusal (%)"),
            ("QSaltyEightAlfalfaMedian", _fmt_sig_latex(float(salty_8_alf["median"]), 3), "salty-water 8 dS/m alfalfa relative yield median"),
            ("QSaltyEightAlfalfaLow", _fmt_sig_latex(float(salty_8_alf["q05"]), 3), "salty-water 8 dS/m alfalfa relative yield q05"),
            ("QSaltyEightAlfalfaHigh", _fmt_sig_latex(float(salty_8_alf["q95"]), 3), "salty-water 8 dS/m alfalfa relative yield q95"),
        ]
    )

    # 4. Carbon-fixation F14Dr1 annual bound (2 sig. digits) and % of 10 g C m^-2 yr^-1
    cf_doc = q_docs["carbon-fixation"]
    cf_out = _get_level_outcome(cf_doc, "baseline-12mm", 1, "c_fixed_upper_bound_g_m2_yr")
    cf_med = float(cf_out["median"])
    cf_lo = float(cf_out["q05"])
    cf_hi = float(cf_out["q95"])
    cf_ref = float(cf_out["reference"])
    cf_pct_of_10 = 100.0 * cf_med / 10.0
    cf_ref_pct_of_10 = 100.0 * cf_ref / 10.0
    macros.extend(
        [
            ("QCarbonBoundMedian", _fmt_sig_latex(cf_med, 2), "carbon-fixation F14Dr1 annual bound median (g C m^-2 yr^-1)"),
            ("QCarbonBoundLow", _fmt_sig_latex(cf_lo, 2), "carbon-fixation F14Dr1 annual bound q05 (g C m^-2 yr^-1)"),
            ("QCarbonBoundHigh", _fmt_sig_latex(cf_hi, 2), "carbon-fixation F14Dr1 annual bound q95 (g C m^-2 yr^-1)"),
            ("QCarbonBoundRef", _fmt_sig_latex(cf_ref, 2), "carbon-fixation F14Dr1 annual bound reference (g C m^-2 yr^-1)"),
            ("QCarbonBoundPctTen", _fmt_sig_latex(cf_pct_of_10, 2), "carbon-fixation F14Dr1 median as % of 10 g C m^-2 yr^-1"),
            ("QCarbonBoundRefPctTen", _fmt_sig_latex(cf_ref_pct_of_10, 2), "carbon-fixation F14Dr1 reference as % of 10 g C m^-2 yr^-1"),
            ("QCarbonBoundPneg", fmt_frac_pct(float(cf_out["frac_neg"])), "carbon-fixation F14Dr1 frac_neg x 100 (%)"),
            ("QCarbonBoundPpos", fmt_frac_pct(float(cf_out["frac_pos"])), "carbon-fixation F14Dr1 frac_pos x 100 (%)"),
        ]
    )

    # 5. Missing-CO-genes open-gate CO uptake and number of closed-gate samples
    mcg_doc = q_docs["missing-co-genes"]
    mcg_levels = mcg_doc["series"][0]["levels"]
    mcg_open = _get_level_outcome(mcg_doc, "co-gate-samples", 6, "co_uptake_umol_m2")
    macros.extend(
        [
            ("QMissingCOOpenMedian", _fmt_sig_latex(float(mcg_open["median"]), 3), "missing-co-genes V53PRr2 CO uptake median (umol m^-2)"),
            ("QMissingCOOpenLow", _fmt_sig_latex(float(mcg_open["q05"]), 3), "missing-co-genes V53PRr2 CO uptake q05 (umol m^-2)"),
            ("QMissingCOOpenHigh", _fmt_sig_latex(float(mcg_open["q95"]), 3), "missing-co-genes V53PRr2 CO uptake q95 (umol m^-2)"),
            ("QMissingCOOpenRef", _fmt_sig_latex(float(mcg_open["reference"]), 3), "missing-co-genes V53PRr2 CO uptake reference (umol m^-2)"),
            ("QMissingCOOpenPneg", fmt_frac_pct(float(mcg_open["frac_neg"])), "missing-co-genes V53PRr2 frac_neg x 100 (%)"),
            ("QMissingCOOpenPpos", fmt_frac_pct(float(mcg_open["frac_pos"])), "missing-co-genes V53PRr2 frac_pos x 100 (%)"),
        ]
    )

    # 6. Alfalfa-bacterium inoculated relative yield and group S_T for verified_in_source
    ab_doc = q_docs["alfalfa-bacterium"]
    ab_out = _get_level_outcome(ab_doc, "C_fitted_fresh", 4, "relative_yield_alfalfa_sa187")
    ab_un = _get_level_outcome(ab_doc, "C_fitted_fresh", 4, "relative_yield_alfalfa")
    ab_a = _get_level_outcome(ab_doc, "A_fao_fixed_leaching", 4, "relative_yield_alfalfa_sa187")
    ab_b = _get_level_outcome(ab_doc, "B_twin_physics", 4, "relative_yield_alfalfa_sa187")
    ab_ver_st = float((ab_doc["uncertainty"].get("group_ST") or {}).get("verified_in_source", [0.0])[0])
    macros.extend(
        [
            ("QAlfalfaSaMedian", _fmt_sig_latex(float(ab_out["median"]), 3), "alfalfa-bacterium C_fitted_fresh +SA187 yield median (fraction)"),
            ("QAlfalfaSaLow", _fmt_sig_latex(float(ab_out["q05"]), 3), "alfalfa-bacterium C_fitted_fresh +SA187 yield q05 (fraction)"),
            ("QAlfalfaSaHigh", _fmt_sig_latex(float(ab_out["q95"]), 3), "alfalfa-bacterium C_fitted_fresh +SA187 yield q95 (fraction)"),
            ("QAlfalfaSaRef", _fmt_sig_latex(float(ab_out["reference"]), 3), "alfalfa-bacterium C_fitted_fresh +SA187 yield reference (fraction)"),
            ("QAlfalfaSaPctMedian", fmt_pct_value(100.0 * float(ab_out["median"])), "alfalfa-bacterium C_fitted_fresh +SA187 yield median (%)"),
            ("QAlfalfaSaPctLow", fmt_pct_value(100.0 * float(ab_out["q05"])), "alfalfa-bacterium C_fitted_fresh +SA187 yield q05 (%)"),
            ("QAlfalfaSaPctHigh", fmt_pct_value(100.0 * float(ab_out["q95"])), "alfalfa-bacterium C_fitted_fresh +SA187 yield q95 (%)"),
            ("QAlfalfaSaPctRef", fmt_pct_value(100.0 * float(ab_out["reference"])), "alfalfa-bacterium C_fitted_fresh +SA187 yield reference (%)"),
            ("QAlfalfaSaPneg", fmt_frac_pct(float(ab_out["frac_neg"])), "alfalfa-bacterium C_fitted_fresh +SA187 frac_neg x 100 (%)"),
            ("QAlfalfaSaPpos", fmt_frac_pct(float(ab_out["frac_pos"])), "alfalfa-bacterium C_fitted_fresh +SA187 frac_pos x 100 (%)"),
            ("QAlfalfaUninocPctMedian", fmt_pct_value(100.0 * float(ab_un["median"])), "alfalfa-bacterium C_fitted_fresh uninoculated yield median (%)"),
            ("QAlfalfaModelAPctMedian", fmt_pct_value(100.0 * float(ab_a["median"])), "alfalfa-bacterium Model A +SA187 yield median (%)"),
            ("QAlfalfaModelBPctMedian", fmt_pct_value(100.0 * float(ab_b["median"])), "alfalfa-bacterium Model B +SA187 yield median (%)"),
            ("QAlfalfaVerifiedGroupST", fmt_st(ab_ver_st), "alfalfa-bacterium group ST(verified_in_source)"),
            ("QAlfalfaVerifiedGroupSTPct", fmt_pct_value(100.0 * ab_ver_st), "alfalfa-bacterium group ST(verified_in_source) (%)"),
        ]
    )

    # 7. Top two drivers' S_T (and group_ST for modeller_assumption) for each of the 14 headlines
    headline_prefixes = [
        ("QRainFour", "rain-pattern"),
        ("QDripTenDay", "drip-or-flood"),
        ("QCloudTen", "cloud-seeding"),
        ("QSaltyEight", "salty-water"),
        ("QAlfalfaSa", "alfalfa-bacterium"),
        ("QHotterFour", "hotter"),
        ("QMulchFull", "mulch-shade"),
        ("QSolarFull", "solar-park"),
        ("QCompactionFifty", "compaction"),
        ("QBiocharFive", "biochar"),
        ("QMissingCOOpen", "missing-co-genes"),
        ("QAddingOnePct", "adding-microbes"),
        ("QAirHtwoDouble", "air-hydrogen"),
        ("QCarbonBound", "carbon-fixation"),
    ]
    for prefix, slug in headline_prefixes:
        q_doc = q_docs[slug]
        (n1, s1), (n2, s2) = _top_two_st(q_doc)
        g_assum = float((q_doc["uncertainty"].get("group_ST") or {}).get("modeller_assumption", [0.0])[0])
        macros.extend(
            [
                (f"{prefix}STOne", fmt_st(s1), f"{slug} headline top driver 1 ({n1}) ST"),
                (f"{prefix}STTwo", fmt_st(s2), f"{slug} headline top driver 2 ({n2}) ST"),
                (f"{prefix}GroupSTAssum", fmt_st(g_assum), f"{slug} headline group ST(modeller_assumption)"),
            ]
        )

    # Validate macro names are unique and strictly alphabetic
    seen: set[str] = set()
    for name, _, _ in macros:
        if not re.fullmatch(r"[A-Za-z]+", name):
            raise ValueError(f"Invalid LaTeX macro name {name!r} (must be [A-Za-z]+)")
        if name in seen:
            raise ValueError(f"Duplicate macro name {name!r}")
        seen.add(name)

    return macros


def _int(n) -> str:
    return _fmt_thousands_int(int(n))


def v09_extra_macros() -> list[tuple[str, str, str]]:
    """Gate states, design sizes, convergence and cross-machine checks, candidate gates and hydrogenase groups (v0.9)."""
    import pandas as pd
    J = lambda p: json.loads((ROOT / p).read_text())
    ex, rr = J("reviews/v09/exhibits.json"), J("reviews/v09/uq/run_record.json")
    cg, hg = J("reviews/v09/candidate_gates.json"), J("reviews/v09/hydrogenase_groups.json")
    m: list[tuple[str, str, str]] = []
    sc, bc = ex["gate_states"]["state_counts"], ex["gate_states"]["by_compartment"]
    for cls, tag in (("COCarrierMAG", "CO"), ("H2CarrierMAG", "Htwo"), ("H2AutotrophicCandidateMAG", "Cand")):
        for st, nm in (("open", "Open"), ("closed", "Closed"), ("unresolved", "Unresolved")):
            m.append((f"Gate{tag}{nm}", _int(sc[cls][st]), f"{cls}: samples with state {st}"))
    m.append(("GateCOUnresolvedRootAdjacent", _int(bc["COCarrierMAG"]["PlantRoot"]["unresolved"]), "unresolved CO samples that are root-adjacent"))
    m.append(("GateCandUnresolvedRootAdjacent", _int(bc["H2AutotrophicCandidateMAG"]["PlantRoot"]["unresolved"]), "unresolved candidate samples, root-adjacent"))
    cand = pd.read_csv(ROOT / "data/sources/cbb_candidates/cbb_candidate_evidence.tsv", sep="\t")
    same = cand.loc[cand.in_136.astype(bool), "same_contig_h2ase_rubisco"].astype(str).str.lower().eq("true").sum()
    m.append(("CandSameContig", _int(same), "H2-CBB candidates with hydrogenase and RuBisCO on one contig"))
    mag = pd.read_csv(ROOT / "data/v03/mag_evidence.tsv", sep="\t", usecols=["domain", "phylum"]).dropna()
    m += [("PhylaLegacy", _int(mag.phylum.nunique()), "phyla in the legacy GTDB snapshot"),
          ("PhylaLegacyBacteria", _int(mag[mag.domain == "Bacteria"].phylum.nunique()), "bacterial phyla"),
          ("PhylaLegacyArchaea", _int(mag[mag.domain == "Archaea"].phylum.nunique()), "archaeal phyla")]
    for des, nm in (("process", "Process"), ("joint12", "JointTwelve"), ("joint", "Joint"), ("joint_nasa", "JointNasa")):
        m.append((f"UQN{nm}", _int(rr["designs"][des]["n"]), f"base sample size N, design {des}"))
    m.append(("UQTasks", _int(rr["tasks"]), "sweep tasks"))
    fs = J("reviews/v09/floor_share.json")["floor_share_of_uptake"]
    m += [("FloorShareMedian", f"{round(100 * fs['median']):d}", "share of 14-day H2 uptake from the dry-state floor, median (%)"),
          ("FloorShareLow", f"{round(100 * fs['q05']):d}", "floor share, 5th percentile (%)"),
          ("FloorShareHigh", f"{round(100 * fs['q95']):d}", "floor share, 95th percentile (%)")]
    m += [("CBBGroupOneL", _int(hg["cbb_mag_counts"]["h2_1l"]), "CBB-supported MAGs carrying a group 1l hydrogenase"),
          ("CBBGroupOneH", _int(hg["cbb_mag_counts"]["h2_1h"]), "CBB-supported MAGs carrying a group 1h hydrogenase"),
          ("CBBGroupTwoA", _int(hg["cbb_mag_counts"]["h2_2a"]), "CBB-supported MAGs carrying a group 2a hydrogenase")]
    # carbon-fixation question: candidate share of the evaluated sample and the reference-scenario answer
    cfq = J("reviews/v09/questions/carbon-fixation.json")
    lvl = next(l for s_ in cfq["series"] if s_["id"] == "baseline-12mm" for l in s_["levels"] if l["sample"] == "F14Dr1")
    sys.path.insert(0, str(ROOT / "src"))
    from eq_biodt.v03 import community as _comm
    share = float(_comm._load()["table"]["H2AutotrophicCandidateMAG"]["F14Dr1"])
    m.append(("QCarbonBoundSampleShare", f"{100 * share:.2f}", "H2-autotroph candidate share of sample F14Dr1 (%)"))
    rs = lvl["outcomes"]["c_fixed_upper_bound_g_m2_yr"]["answers"]["reference_scenario"]
    m.append(("QCarbonBoundRefScenMedian", _fmt_sig_latex(float(rs["median"]), 2), "carbon bound F14Dr1, reference scenario design, median (g C m^-2 yr^-1)"))
    # CO question: evaluated samples by capacity state
    unres = set(ex["gate_states"]["unresolved_samples"]["COCarrierMAG"])
    co_s = [l["sample"] for l in J("reviews/v09/questions/missing-co-genes.json")["series"][0]["levels"]]
    m += [("QMissingCOUnresolvedSamples", _int(sum(s_ in unres for s_ in co_s)), "CO-question samples with unresolved CO capacity"),
          ("QMissingCOMappedSamples", _int(sum(s_ not in unres for s_ in co_s)), "CO-question samples with a mapped CO-carrier MAG")]
    if "convergence" in rr:
        cv = rr["convergence"]
        m += [("UQConvLevelsChecked", _int(cv["levels_checked"]), "levels checked at N/2 vs N (joint design)"),
              ("UQConvLevelsFlagged", _int(cv["levels_flagged"]), "levels with a headline output shifting > 5 %"),
              ("UQConvOutputsFlagged", _int(cv["outputs_flagged"]), "headline outputs shifting > 5 %")]
    if "cross_machine" in rr:
        xm = rr["cross_machine"]
        m += [("UQCrossTasks", _int(xm["tasks"]), "tasks recomputed on a second machine"),
              ("UQCrossValues", _int(xm["values"]), "output values compared"),
              ("UQCrossMaxRelDiff", f"{xm['max_relative_difference']:.1e}", "largest relative difference")]
    h = hg["contrasts_mapped_share_pp"]["h2_1l"]["shallow_subsurface_minus_root_adjacent"]
    m += [("HydOneLContrast", f"{h['mean_pp']:.2f}", "group 1l carrier share contrast (pp)"),
          ("HydOneLContrastLow", f"{h['ci95_pp'][0]:.2f}", "lower 95 %"), ("HydOneLContrastHigh", f"{h['ci95_pp'][1]:.2f}", "upper 95 %")]
    g = cg["gates"]
    m += [("CandGuncPassHtwo", _int(g["gunc_pass"]["counts_lower"]["136"]), "H2-CBB candidates passing GUNC"),
          ("CandBonaFideHtwo", _int(g["bona_fide_rubisco"]["counts_lower"]["136"]), "with bona fide RuBisCO (lower)"),
          ("CandBonaFideHtwoUpper", _int(g["bona_fide_rubisco"]["counts_upper"]["136"]), "with bona fide RuBisCO (upper)")]
    for k, nm in (("strict", "CandStrictContrast"), ("gunc_not_fail", "CandNotFailContrast")):
        c = g[k]["downstream_lower"]["contrast_cbb_share_shallow_subsurface_minus_root_adjacent"]
        m.append((nm, f"{c['mean_pp']:.2f}", f"CBB-share contrast under gate {k} (pp)"))
    return m


ENERGY_PREFIXES = {("rain-pattern", "rain-schedule", 2): "QRainFour", ("rain-pattern", "rain-schedule", 3): "QRainDrizzle",
                   ("drip-or-flood", "irrigation-interval", 2): "QDripTenDay", ("cloud-seeding", "seeding-intensity", 2): "QCloudTen",
                   ("salty-water", "daily-irrigation", 3): "QSaltyEight", ("hotter", "warmer-climate", 3): "QHotterFour",
                   ("hotter", "warmer-soil-only", 4): "QHotterSoilTen", ("mulch-shade", "mulch-only", 2): "QMulchFull",
                   ("mulch-shade", "shade-only", 2): "QShadeFull", ("solar-park", "panel-cover", 2): "QSolarFull",
                   ("compaction", "offroad-passes", 3): "QCompactionFifty", ("biochar", "biochar-dose", 3): "QBiocharFive",
                   ("adding-microbes", "V53PRr2-proportional", 1): "QAddingOnePct", ("air-hydrogen", "h2-multiplier", 2): "QAirHtwoDouble"}


def _sci_latex(val: float, sig: int = 2) -> str:
    """Scientific notation in LaTeX math, e.g. 3.3\\times10^{-15}; plain digits for 0.01 <= |val| < 1e4."""
    v = float(val)
    if v == 0:
        return "0"
    if 1e-2 <= abs(v) < 1e4:
        return _fmt_sig_latex(v, sig)
    m, e = f"{v:.{sig - 1}e}".split("e")
    return f"\\ensuremath{{{m}\\times10^{{{int(e)}}}}}"


def v09_thermal_macros(d10: dict) -> list[tuple[str, str, str]]:
    """D10: Sharpe-Schoolfield fit, sampled T_h range, thermal companion counts, warming by soil-temperature band."""
    m: list[tuple[str, str, str]] = []
    fit = d10.get("thermal_fit") or json.loads((ROOT / "reviews/v09/thermal_fit.json").read_text())["summary"]
    for g, tag in (("h2", "Htwo"), ("co", "CO")):
        m.append((f"ThFit{tag}Median", f"{fit[g]['th_c']['median']:.1f}", f"fitted T_h, {g}, median over soils (C)"))
        d = fit[g]["dhd_kj_mol"]
        m += [(f"DHd{tag}Median", _fmt_thousands_int(round(d['median'])), f"fitted dH_d, {g}, median (kJ/mol)"),
              (f"DHd{tag}Low", _fmt_thousands_int(round(d['q25'])), f"fitted dH_d, {g}, lower quartile (kJ/mol)"),
              (f"DHd{tag}High", _fmt_thousands_int(round(d['q75'])), f"fitted dH_d, {g}, upper quartile (kJ/mol)")]
    reg = {e["id"]: e for e in json.loads((ROOT / "data/external/twin_parameter_ranges.json").read_text())["parameters"]}
    th = reg["high_temp_h2_c"]
    m += [("ThLow", f"{th['low']:g}", "sampled T_h lower bound (C)"), ("ThHigh", f"{th['high']:g}", "sampled T_h upper bound (C)")]
    src = th["source"]["page_or_table"]
    col = re.search(r"CultureAllPositiveSixty = (\d+) of CultureAssayed = (\d+)", src)
    if col:
        m += [("ThermalColonies", col.group(1), "Rub' al-Khali cultures forming colonies at 60 C (thermal companion)"),
              ("ThermalCultures", col.group(2), "Rub' al-Khali cultures assayed (thermal companion)")]
    bands = d10.get("plus4_by_temperature") or []
    if bands:
        cool, hot = bands[0], bands[-1]
        m += [("HotterFourBandCoolUptake", fmt_pct_value(cool["h2_uptake_change_pct"]["median"]), f"+4 C air, uptake change at {cool['temp_c']} C (%)"),
              ("HotterFourBandHotUptake", fmt_pct_value(hot["h2_uptake_change_pct"]["median"]), f"+4 C air, uptake change at {hot['temp_c']} C (%)"),
              ("HotterFourBandCoolNstar", fmt_pct_value(cool["nstar_change_pct"]["median"]), f"+4 C air, N* change at {cool['temp_c']} C (%)"),
              ("HotterFourBandHotNstar", fmt_pct_value(hot["nstar_change_pct"]["median"]), f"+4 C air, N* change at {hot['temp_c']} C (%)")]
    nb = d10.get("nstar_by_temperature") or []
    if nb:
        m += [("NstarCultureCool", _sci_latex(nb[0]["nstar_culture_cells_g"]["median"], 2), f"N* culture at {nb[0]['temp_c']} C (cells/g)"),
              ("NstarCultureHot", _sci_latex(nb[-1]["nstar_culture_cells_g"]["median"], 2), f"N* culture at {nb[-1]['temp_c']} C (cells/g)")]
        peak = max(nb, key=lambda b: (b.get("h2_uptake_umol_m2") or {}).get("median") or -1)
        m.append(("UptakePeakBand", f"{peak['temp_c'][0]:g}--{peak['temp_c'][1]:g}", "soil-temperature band with the highest median uptake (C)"))
    w = d10.get("plus10_soil") or {}
    if w.get("refusal_fraction") is not None:
        m.append(("HotterSoilTenAbstainPct", f"{100 * w['refusal_fraction']:.1f}", "+10 C soil: share of runs in which the model abstains (%)"))
    return m


def v09_energy_macros() -> list[tuple[str, str, str]]:
    """Energy budget (v0.9 D9) from reviews/v09/energy.json; empty when the file is absent."""
    f = ROOT / "reviews/v09/energy.json"
    if not f.exists():
        return []
    doc = json.loads(f.read_text())
    th, bud = doc["thermodynamics"], doc["budget"]
    m: list[tuple[str, str, str]] = [
        ("EnergyDGHtwoTen", _fmt_sig_latex(th["h2_dg_10c_in_situ_kj_mol"], 4), "dG H2 oxidation, 10 C, 0.53 ppmv, in situ (kJ/mol)"),
        ("EnergyDGHtwoTenStd", _fmt_sig_latex(th["h2_dg_10c_standard_298_kj_mol"], 4), "same with the 298 K standard term (kJ/mol)"),
        ("EnergyDGCOTen", _fmt_sig_latex(th["co_dg_10c_in_situ_kj_mol_at_100ppbv"], 4), "dG CO oxidation, 10 C, 100 ppbv CO (kJ/mol)"),
        ("EnergyCOppbvJi", _int(round(th["co_ppbv_for_ji_minus_236_2_in_situ"])), "CO mixing ratio giving Ji's -236.2 kJ/mol (ppbv)"),
        ("EnergyPCulture", _sci_latex(th["p_culture_10c_w_cell"], 3), "culture maintenance per cell at 10 C (W)"),
        ("EnergyPBasal", _sci_latex(th["p_basal_10c_w_cell"], 2), "basal power per cell (W)"),
        ("EnergyMaintPlusFourLow", _int(round(100 * (th["maintenance_ratio_plus4c_from_10c"]["ea_69"] - 1))), "+4 C from 10 C, Ea 69 (% rise of p_m)"),
        ("EnergyMaintPlusFourHigh", _int(round(100 * (th["maintenance_ratio_plus4c_from_10c"]["ea_110"] - 1))), "+4 C from 10 C, Ea 110 (% rise of p_m)")]
    for name, key in (("Base", "baseline_single_event"), ("Dry", "dry_floor_no_rain")):
        j = (bud.get(key) or {}).get("joint") or {}
        for out, tag in (("power_h2_w_m2", "PowerHtwo"), ("power_co_w_m2", "PowerCO"), ("nstar_culture_cells_g", "NstarCulture"),
                         ("nstar_basal_cells_g", "NstarBasal"), ("coverage_culture", "CoverageCulture"), ("coverage_basal", "CoverageBasal")):
            v = j.get(out) or {}
            if v.get("median") is None:
                continue
            for q, qn in (("median", "Median"), ("q05", "Low"), ("q95", "High")):
                m.append((f"Energy{name}{tag}{qn}", _sci_latex(v[q], 2), f"{key} {out} {q}"))
    ls = (bud.get("baseline_single_event") or {}).get("basal_low_sensitivity_nstar") or {}
    if ls:
        m.append(("EnergyBaseNstarBasalSensMedian", _sci_latex(ls["median"], 2), "N* at 3e-19 W per cell, median (cells/g)"))
    cf = bud.get("carbon_fixation_F14Dr1") or {}
    for t, tn in (("culture", "Culture"), ("basal", "Basal")):
        if cf.get("infeasible_share", {}).get(t) is not None:
            m.append((f"EnergyCeilingInfeasible{tn}", fmt_frac_pct(cf["infeasible_share"][t]), f"F14Dr1 runs with maintenance above power, {t} (%)"))
            v = cf["net_ceiling_g_c_m2_yr"][t] or {}
            if v.get("median") is not None:
                m.append((f"EnergyCeilingNet{tn}Median", _sci_latex(v["median"], 2), f"F14Dr1 net carbon ceiling, {t}, median (g C m-2 yr-1)"))
    m += v09_thermal_macros(doc.get("d10") or {})
    sr = json.loads((ROOT / "data/external/scenario_ranges.json").read_text())
    smax = next(e for e in sr["settings"] if e["id"] == "soil_temp_c_daily_max")
    m.append(("ScenSoilMaxAboveFiftyPct", f"{round(100 * smax['extra']['fraction_above_50c']):d}",
              "site-days with daily maximum 0-7 cm soil temperature above 50 C (reanalysis, %)"))
    hn = ROOT / "reviews/v09/energy_direction_halfn.json"
    if hn.exists():
        h = json.loads(hn.read_text())
        m += [("EnergyDirHalfMinShare", f"{100 * h['min_half_share']:.1f}", "smallest half-sample share among the determined energy directions (%)"),
              ("EnergyDirMaxShareDiff", f"{h['max_abs_diff_pp']:.1f}", "largest half- vs full-sample share difference (percentage points)")]
    ec = json.loads((ROOT / "reviews/v09/uq/run_record.json").read_text()).get("energy_convergence")
    if ec:
        m += [("EnergyConvLevelsFlagged", _int(ec["levels_flagged"]), "levels with an energy output shifting > 5 % between N/2 and N"),
              ("EnergyConvLevelsChecked", _int(ec["levels_checked"]), "levels checked for the energy outputs")]
    if "nstar_determined_every_stratum" in doc:
        m.append(("NstarPmCount", _int(len(doc["nstar_determined_every_stratum"])),
                  "interventions whose N* change is determined in every stratum"))
    for r in doc["answers"]:
        pre = ENERGY_PREFIXES.get((r["slug"], r["series"], int(r["level"])))
        if not pre:
            continue
        for k, tag in (("power_change_pct", "Power"), ("nstar_change_pct", "Nstar"), ("maintenance_change_pct", "Maint")):
            a = r.get(k)
            if not a or a.get("median") is None:
                continue
            m += [(f"{pre}{tag}Median", fmt_pct_value(a["median"]), f"{pre}: {k} median (%)"),
                  (f"{pre}{tag}Pneg", fmt_frac_pct(a["frac_neg"]), f"{pre}: {k} share decreasing (%)"),
                  (f"{pre}{tag}Ppos", fmt_frac_pct(a["frac_pos"]), f"{pre}: {k} share increasing (%)")]
    return m


# ---------------------------------------------------------------- real-weather designs (reviews/v09/weather.json)
WX_PREFIXES = {**ENERGY_PREFIXES, ("alfalfa-bacterium", "C_fitted_fresh", 4): "QAlfalfaSa",
               ("missing-co-genes", "co-gate-samples", 6): "QMissingCOOpen", ("carbon-fixation", "baseline-12mm", 1): "QCarbonBound"}
WX_STRATA = {"hot": "Hot", "mild": "Mild", "small_event": "SmallEvent", "large_event": "LargeEvent",
             "soil_above_50": "SoilAboveFifty", "soil_below_50": "SoilBelowFifty", "season_djf": "Djf", "season_mam": "Mam",
             "season_jja": "Jja", "season_son": "Son"}
WX_ENERGY = {"power_change_pct": "Power", "nstar_change_pct": "Nstar", "maintenance_change_pct": "Maint"}
WX_BUDGET = {"h2_uptake_umol_m2": "UptakeHtwo", "power_h2_w_m2": "PowerHtwo", "power_co_w_m2": "PowerCO",
             "nstar_culture_cells_g": "NstarCulture", "nstar_basal_cells_g": "NstarBasal", "coverage_culture": "CoverageCulture",
             "coverage_basal": "CoverageBasal"}
ANNUAL_BASE = {"h2_mmol_m2_yr": ("Htwo", 1.), "co_mmol_m2_yr": ("CO", 1.), "power_w_m2": ("Power", 1.),
               "nstar_culture_cells_g": ("NstarCulture", 1.), "nstar_basal_cells_g": ("NstarBasal", 1.),
               "event_share_h2": ("EventShare", 100.), "days_max_above_th_h2": ("HotDays", 1.)}
ANNUAL_LEVELS = {"cloud_seeding_low": "SeedLow", "cloud_seeding_central": "SeedCentral", "cloud_seeding_high": "SeedHigh",
                 "irrigation_10d": "IrrigTen", "mulch_full": "MulchFull", "shade_full": "ShadeFull", "panel_full": "PanelFull",
                 "air_plus_4": "AirPlusFour"}


def wx_value(key: str, v: float) -> str:
    """Format of a weather-design quantile: percentage changes as elsewhere, other outputs with 3 significant digits."""
    return fmt_pct_value(v) if key.endswith("_pct") else _sci_latex(v, 3)


def v09_weather_macros() -> list[tuple[str, str, str]]:
    """Macros of the real-weather designs; empty when reviews/v09/weather.json is absent. Names: Wx<item>... for the
    weather design (item = the question prefix without the leading Q), Annual... for the annual design, Sampled... for
    the priors as sampled, WxConv... / AnnualConv... for the half-sample check."""
    f = ROOT / "reviews/v09/weather.json"
    if not f.exists():
        return []
    doc = json.loads(f.read_text())
    m: list[tuple[str, str, str]] = []
    lib = doc["library"]
    m += [("WxSites", _int(lib["sites"]), "sites of the weather library"),
          ("WxSiteDays", _int(lib["site_days"]), "site-days of the weather library"),
          ("WxEventWindows", _int(lib["event_windows"]), "event windows (site-days with rain >= 2.34 mm and a complete window)"),
          ("WxEventSites", _int(lib["event_windows_sites"]), "sites with at least one event window"),
          ("WxDryWindows", _int(lib["dry_windows"]), "dry windows"),
          ("WxSiteYears", _int(lib["site_years"]), "site-years with complete data"),
          ("WxEventSoilAboveFiftyPct", f"{100 * lib['event_windows_soil_above_50_share']:.1f}",
           "event windows with daily maximum soil temperature above 50 C on at least one day (%)"),
          ("WxSiteDaysSoilAboveFiftyPct", f"{100 * lib['temperature']['site_days_max_above_50_share']:.1f}",
           "site-days with daily maximum soil temperature above 50 C (%)"),
          ("WxSiteDaysBelowZero", _int(lib["temperature"]["site_days_any_hour_below_0"]), "site-days with an hour below 0 C"),
          ("WxSoilMax", f"{lib['temperature']['max_c']:.1f}", "highest hourly soil temperature of the library (C)"),
          ("WxSoilMin", f"{lib['temperature']['min_c']:.1f}", "lowest hourly soil temperature of the library (C)"),
          ("WxDailyRange", f"{lib['temperature']['mean_daily_range_c']:.1f}", "mean daily range of soil temperature (C)")]
    reg = {e["id"]: e for e in json.loads((ROOT / "data/external/twin_parameter_ranges.json").read_text())["parameters"]}
    for g, tag in (("h2", "Htwo"), ("co", "CO")):
        e = reg[f"high_temp_{g}_c"]
        m += [(f"SampledTh{tag}Low", f"{e['low']:.1f}", f"sampled T_h of {g}, lower end (C)"),
              (f"SampledTh{tag}Mode", f"{e['value']:.1f}", f"sampled T_h of {g}, mode (C)"),
              (f"SampledTh{tag}High", f"{e['high']:.1f}", f"sampled T_h of {g}, upper end (C)")]
    rho = json.loads((ROOT / "data/external/energy_parameters.json").read_text())["reference_cell_density_cells_g"]
    bio = json.loads((ROOT / "data/external/biomass/density_range.json").read_text())["density"]
    m += [("SampledDensityLow", _sci_latex(rho["low"], 2), "sampled cell density, lower end (cells/g)"),
          ("SampledDensityMedian", _sci_latex(rho["value"], 2), "sampled cell density, median (cells/g)"),
          ("SampledDensityHigh", _sci_latex(rho["high"], 2), "sampled cell density, upper end (cells/g)"),
          ("SampledDensitySamples", _int(bio["n"]), "samples with extract DNA behind the density prior")]
    cv = doc["convergence"]
    for design, tag in (("weather", "Wx"), ("weather_daily", "WxDaily"), ("weather_dry", "WxDry")):
        c = cv.get(design)
        if not c:
            continue
        m += [(f"{tag}N", _int(min(c["n"])), f"draws N per level of design {design}"),
              (f"{tag}NMax", _int(max(c["n"])), f"largest N of a level of design {design} (levels extended for the half-sample check)"),
              (f"{tag}ConvLevels", _int(c["levels"]), f"{design}: levels checked at N/2 against N"),
              (f"{tag}ConvOutputsChecked", _int(c["outputs_checked"]), f"{design}: headline outputs checked"),
              (f"{tag}ConvMedianFlagged", _int(len(c["median_flagged"])), f"{design}: medians shifting > 5 %"),
              (f"{tag}ConvOuterFlagged", _int(len(c["outer_flagged"])), f"{design}: 5 or 95 % quantiles shifting > 5 %"),
              (f"{tag}ConvLevelsOuterFlagged", _int(c["levels_outer_flagged"]), f"{design}: levels with an outer quantile shifting > 5 %")]
    if cv.get("annual"):
        c = cv["annual"]
        m += [("AnnualN", _int(max(c["n"])), "draws N of the annual design"),
              ("AnnualConvOutputsChecked", _int(c["outputs_checked"]), "annual: outputs checked"),
              ("AnnualConvMedianFlagged", _int(len(c["median_flagged"])), "annual: medians shifting > 5 %"),
              ("AnnualConvOuterFlagged", _int(len(c["outer_flagged"])), "annual: outer quantiles shifting > 5 %"),
              ("AnnualConvLevelsOuterFlagged", _int(len({x.split("|")[0] for x in c["outer_flagged"]})), "annual: levels with flagged outer quantiles")]
    m += [("WxDetermined", _int(doc["determined"]), "items with a determined direction in real weather"),
          ("WxItems", _int(len(doc["answers"])), "items of the answers table"),
          ("WxDeterminedEveryStratum", _int(len(doc["determined_in_every_stratum"])), "items determined in every stratum"),
          ("WxDisagreeSaltelli", _int(len(doc["disagree_with_saltelli"])), "items whose direction differs from the Saltelli design")]
    for r in doc["answers"]:
        pre = WX_PREFIXES.get((r["slug"], r["series"], int(r["level"])))
        a = r.get("weather")
        if not pre or not a:
            continue
        w = "Wx" + pre[1:]
        key = r["output"]
        if a.get("median") is None:          # fewer than 1 % evaluable runs: reported as an abstention with its share
            m += [(f"{w}AbstainPct", f"{100 * r['refusal_fraction']:.1f}", f"{w}: share of runs in which the model abstains (%)")]
            continue
        m += [(f"{w}Median", wx_value(key, a["median"]), f"{w}: {key}, real weather, median"),
              (f"{w}Low", wx_value(key, a["q05"]), f"{w}: {key}, 5th percentile"),
              (f"{w}High", wx_value(key, a["q95"]), f"{w}: {key}, 95th percentile"),
              (f"{w}Pneg", fmt_frac_pct(a["frac_neg"]), f"{w}: share of runs decreasing (%)"),
              (f"{w}Ppos", fmt_frac_pct(a["frac_pos"]), f"{w}: share of runs increasing (%)"),
              (f"{w}AbstainPct", f"{100 * r['refusal_fraction']:.1f}", f"{w}: share of runs in which the model abstains (%)")]
        for st, sn in WX_STRATA.items():
            x = r["strata"].get(st)
            if x and x.get("median") is not None:
                m += [(f"{w}{sn}Median", wx_value(key, x["median"]), f"{w}: median in stratum {st}"),
                      (f"{w}{sn}Pneg", fmt_frac_pct(x["frac_neg"]), f"{w}: share decreasing in stratum {st} (%)"),
                      (f"{w}{sn}Ppos", fmt_frac_pct(x["frac_pos"]), f"{w}: share increasing in stratum {st} (%)")]
        for k, tag in WX_ENERGY.items():
            e = (r.get("energy") or {}).get(k)
            if not e or e.get("median") is None:
                continue
            m += [(f"{w}{tag}Median", fmt_pct_value(e["median"]), f"{w}: {k}, real weather, median (%)"),
                  (f"{w}{tag}Pneg", fmt_frac_pct(e["frac_neg"]), f"{w}: {k} share decreasing (%)"),
                  (f"{w}{tag}Ppos", fmt_frac_pct(e["frac_pos"]), f"{w}: {k} share increasing (%)")]
            if k == "nstar_change_pct":
                for st, sn in WX_STRATA.items():
                    x = r["energy_strata"][k].get(st)
                    if x and x.get("median") is not None:
                        m += [(f"{w}{tag}{sn}Median", fmt_pct_value(x["median"]), f"{w}: {k} median in stratum {st} (%)"),
                              (f"{w}{tag}{sn}Pneg", fmt_frac_pct(x["frac_neg"]), f"{w}: {k} share decreasing in stratum {st} (%)"),
                              (f"{w}{tag}{sn}Ppos", fmt_frac_pct(x["frac_pos"]), f"{w}: {k} share increasing in stratum {st} (%)")]
    bud = doc["budget"]
    for name, key in (("WxBase", "event_windows"), ("WxDry", "dry_windows")):
        b = bud.get(key)
        if not b:
            continue
        m.append((f"{name}AbstainPct", f"{100 * b['refusal_fraction']:.1f}", f"{key}: share of runs in which the model abstains (%)"))
        for out, tag in WX_BUDGET.items():
            v = b["all"].get(out) or {}
            if v.get("median") is None:
                continue
            for q, qn in (("median", "Median"), ("q05", "Low"), ("q95", "High")):
                m.append((f"{name}{tag}{qn}", _sci_latex(v[q], 2), f"{key} {out} {q}"))
            for st, sn in WX_STRATA.items():
                x = (b["strata"].get(st) or {}).get(out) or {}
                if x.get("median") is not None and out in ("nstar_culture_cells_g", "nstar_basal_cells_g", "h2_uptake_umol_m2"):
                    m.append((f"{name}{tag}{sn}Median", _sci_latex(x["median"], 2), f"{key} {out} median in stratum {st}"))
    ls = (bud.get("event_windows") or {}).get("basal_low_sensitivity_nstar") or {}
    if ls:
        m.append(("WxBaseNstarBasalSensMedian", _sci_latex(ls["median"], 2), "N* at 3e-19 W per cell, event windows, median (cells/g)"))
    cf = bud.get("carbon_fixation_F14Dr1") or {}
    for t, tn in (("culture", "Culture"), ("basal", "Basal")):
        if cf.get("infeasible_share", {}).get(t) is not None:
            m.append((f"WxCeilingInfeasible{tn}", fmt_frac_pct(cf["infeasible_share"][t]), f"F14Dr1 runs with maintenance above power, {t}, real weather (%)"))
            v = cf["net_ceiling_g_c_m2_yr"][t] or {}
            if v.get("median") is not None:
                m.append((f"WxCeilingNet{tn}Median", _sci_latex(v["median"], 2), f"F14Dr1 net carbon ceiling, {t}, real weather, median (g C m-2 yr-1)"))
    tp = doc.get("temperature") or {}
    for name, tag in (("hourly", "Hourly"), ("daily_mean", "DailyMean")):
        t = tp.get(name)
        if not t:
            continue
        for k, kn in (("h2_uptake_change_pct", "Uptake"), ("nstar_change_pct", "Nstar")):
            a = t["all"].get(k) or {}
            if a.get("median") is not None:
                m += [(f"WxHotterFour{tag}{kn}Median", fmt_pct_value(a["median"]), f"+4 C air, {k}, {name} temperature, median (%)"),
                      (f"WxHotterFour{tag}{kn}Pneg", fmt_frac_pct(a["frac_neg"]), f"+4 C air, {k}, {name}: share decreasing (%)"),
                      (f"WxHotterFour{tag}{kn}Ppos", fmt_frac_pct(a["frac_pos"]), f"+4 C air, {k}, {name}: share increasing (%)")]
        for k, kn in (("base_h2_umol_m2", "BaseUptake"), ("base_nstar_basal_cells_g", "BaseNstarBasal")):
            a = t["all"].get(k) or {}
            if a.get("median") is not None:
                m.append((f"Wx{tag}{kn}Median", _sci_latex(a["median"], 2), f"baseline {k}, {name} temperature, median"))
        bins = [b for b in t["bins"] if (b.get("h2_uptake_change_pct") or {}).get("median") is not None]
        if bins:
            cool, hot = bins[0], bins[-1]
            m += [(f"WxHotterFour{tag}CoolBand", f"{cool['temp_c'][0]:g}--{cool['temp_c'][1]:g}", "coolest band of window mean soil temperature (C)"),
                  (f"WxHotterFour{tag}HotBand", f"{hot['temp_c'][0]:g}--{hot['temp_c'][1]:g}", "hottest band of window mean soil temperature (C)"),
                  (f"WxHotterFour{tag}CoolUptake", fmt_pct_value(cool["h2_uptake_change_pct"]["median"]), "+4 C air, uptake change in the coolest band (%)"),
                  (f"WxHotterFour{tag}HotUptake", fmt_pct_value(hot["h2_uptake_change_pct"]["median"]), "+4 C air, uptake change in the hottest band (%)"),
                  (f"WxHotterFour{tag}CoolNstar", fmt_pct_value(cool["nstar_change_pct"]["median"]), "+4 C air, N* change in the coolest band (%)"),
                  (f"WxHotterFour{tag}HotNstar", fmt_pct_value(hot["nstar_change_pct"]["median"]), "+4 C air, N* change in the hottest band (%)")]
    ann = doc.get("annual")
    if ann:
        m += [("AnnualSiteYears", _int(ann["site_years"]), "site-years of the annual design"),
              ("AnnualAbstainPct", f"{100 * ann['baseline_refusal_fraction']:.1f}", "annual runs in which the model abstains (%)")]
        for k, (tag, scale) in ANNUAL_BASE.items():
            v = ann["baseline"].get(k) or {}
            if v.get("median") is None:
                continue
            for q, qn in (("median", "Median"), ("q05", "Low"), ("q95", "High")):
                m.append((f"Annual{tag}{qn}", _sci_latex(v[q] * scale, 2), f"annual {k} {q}"))
        for name, tag in ANNUAL_LEVELS.items():
            lv = ann["levels"][name]
            m.append((f"Annual{tag}AbstainPct", f"{100 * lv['refusal_fraction']:.1f}", f"annual, {name}: runs in which the model abstains (%)"))
            for k, kn in (("h2_change_pct", "Uptake"), ("nstar_change_pct", "Nstar")):
                a = lv["outputs"].get(k) or {}
                if a.get("median") is None:
                    continue
                m += [(f"Annual{tag}{kn}Median", fmt_pct_value(a["median"]), f"annual, {name}: {k} median (%)"),
                      (f"Annual{tag}{kn}Low", fmt_pct_value(a["q05"]), f"annual, {name}: {k} 5th percentile (%)"),
                      (f"Annual{tag}{kn}High", fmt_pct_value(a["q95"]), f"annual, {name}: {k} 95th percentile (%)"),
                      (f"Annual{tag}{kn}Pneg", fmt_frac_pct(a["frac_neg"]), f"annual, {name}: {k} share decreasing (%)"),
                      (f"Annual{tag}{kn}Ppos", fmt_frac_pct(a["frac_pos"]), f"annual, {name}: {k} share increasing (%)")]
        sites = [s for s in ann["per_site"] if (s.get("nstar_basal_cells_g") or {}).get("median") is not None]
        if sites:
            nb = [s["nstar_basal_cells_g"]["median"] for s in sites]
            hu = [s["h2_mmol_m2_yr"]["median"] for s in sites]
            m += [("AnnualSites", _int(len(sites)), "sites with annual runs"),
                  ("AnnualSiteNstarBasalMin", _sci_latex(min(nb), 2), "lowest site median of annual N* at basal power (cells/g)"),
                  ("AnnualSiteNstarBasalMax", _sci_latex(max(nb), 2), "highest site median of annual N* at basal power (cells/g)"),
                  ("AnnualSiteHtwoMin", _sci_latex(min(hu), 2), "lowest site median of annual H2 uptake (mmol m-2 yr-1)"),
                  ("AnnualSiteHtwoMax", _sci_latex(max(hu), 2), "highest site median of annual H2 uptake (mmol m-2 yr-1)")]
    return m


def render_numbers_tex(questions_dir: Path = DEFAULT_QUESTIONS_DIR) -> str:
    macros = collect_macros(questions_dir) + v09_extra_macros() + v09_energy_macros() + v09_weather_macros()
    names = [n for n, _, _ in macros]
    dup = sorted({n for n in names if names.count(n) > 1})
    if dup:
        raise ValueError(f"duplicate macro names: {dup}")
    lines = ["% Generated by reproducibility/v09/paper_numbers.py; do not edit by hand."]
    for name, val, _ in macros:
        if val.startswith("-"):
            val = r"\ensuremath{-}" + val[1:]
        lines.append(f"\\newcommand{{\\{name}}}{{{val}}}")
    return "\n".join(lines) + "\n"


def write_numbers_tex(
    questions_dir: Path = DEFAULT_QUESTIONS_DIR,
    out_file: Path = DEFAULT_OUT_FILE,
) -> Path:
    out_file.parent.mkdir(parents=True, exist_ok=True)
    out_file.write_text(render_numbers_tex(questions_dir), encoding="utf-8")
    return out_file


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--questions-dir",
        type=Path,
        default=DEFAULT_QUESTIONS_DIR,
        help="Directory containing reviews/v08/questions/*.json",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=DEFAULT_OUT_FILE,
        help="Output .tex file path (default: paper/tables/v08_numbers.tex)",
    )
    args = parser.parse_args(argv)
    macros = collect_macros(args.questions_dir)
    write_numbers_tex(args.questions_dir, args.out)
    print(f"{'Macro':<34} {'Value':<16} Description")
    print("-" * 92)
    for name, val, desc in macros:
        print(f"\\{name:<33} {val:<16} {desc}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
