#!/usr/bin/env python3
"""LaTeX macros and table bodies for energy feasibility, depth-resolved soil heat,
CMIP6 climate-forcing sensitivity, dynamic active--dormant biomass sensitivity and
whole-soil external holdout comparison.

Reads directly from the stored result tables under reviews/v10/:
  \\Ef  energy feasibility and warming break-even    reviews/v10/energy_feasibility/
  \\Lh  depth-resolved layered heat column           reviews/v10/layered_heat/
  \\Cm  CMIP6 climate and atmospheric H2 sensitivity reviews/v10/climate_sensitivity/
  \\Dy  dynamic active--dormant biomass sensitivity  reviews/v10/dynamic_biomass/
  \\Eh  external whole-soil bottle holdout           reviews/v10/external_holdout/

`expectations()` returns {macro name: printed value} for verify_manuscript.py.
Usage: uv run python reproducibility/v10/scope/scope_numbers.py
"""
from __future__ import annotations

import json
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
R = ROOT / "reviews/v10"
TABLES = ROOT / "paper/tables"

ACTIONS = [
    ("irrigation10", "Irrig", "Irrigation every 10 days"),
    ("mulch", "Mulch", "Organic mulch, full cover"),
    ("shade", "Shade", "Shade net, full cover"),
    ("panel", "Panel", "Solar panels, full cover"),
    ("four", "Four", "Four showers for one event"),
    ("drizzle", "Drizzle", "Daily drizzle for one event"),
    ("seeding", "Seeding", "Cloud seeding, $+5\\%$ rain"),
    ("compaction50", "Compact", "Compaction, 50 passes"),
    ("biochar5", "Biochar", "Biochar, 5\\% w/w"),
    ("air4", "Air", "Air $+4~^\\circ$C"),
    ("soil10", "Soil", "Soil $+10~^\\circ$C"),
]
NON_THERMAL = {"irrigation10", "mulch", "shade", "four", "drizzle", "seeding", "compaction50", "biochar5"}


def f(x: float, d: int = 1) -> str:
    return f"{float(x):,.{d}f}"


def sg(x: float, d: int = 1) -> str:
    s = f"{abs(float(x)):,.{d}f}"
    return ("$-$" if x < 0 and float(s.replace(",", "")) != 0 else "") + s


def n(x: int | float) -> str:
    return f"{int(x):,}"


def pct(x: float, d: int = 1) -> str:
    return f(100.0 * float(x), d)


def sci(x: float, sig: int = 2) -> str:
    """Compact decimal or LaTeX scientific notation matching v09_energy_budget.tex."""
    v = float(x)
    if v == 0:
        return "0"
    av = abs(v)
    if 0.01 <= av < 1000:
        if av >= 100:
            return f"{v:.0f}"
        if av >= 10:
            return f"{v:.1f}"
        if av >= 0.1:
            return f"{v:.2f}"
        return f"{v:.3f}"
    exp = int(np.floor(np.log10(av)))
    mant = v / (10.0 ** exp)
    mstr = f"{mant:.{max(0, sig - 1)}f}"
    if mstr == f"{10.0:.{max(0, sig - 1)}f}":
        exp += 1
        mstr = f"{1.0:.{max(0, sig - 1)}f}"
    sign = "-" if mant < 0 else ""
    return f"\\ensuremath{{{sign}{abs(float(mstr)):.{max(0, sig - 1)}f}\\times10^{{{exp}}}}}"


def q55095(vals) -> tuple[float, float, float]:
    a = np.asarray(vals, dtype=float)
    a = a[np.isfinite(a)]
    q05, q50, q95 = np.quantile(a, [0.05, 0.5, 0.95])
    return float(q05), float(q50), float(q95)


def boot_median_ci(vals, seed: int = 20261205, draws: int = 4000) -> tuple[float, float]:
    a = np.asarray(vals, dtype=float)
    a = a[np.isfinite(a)]
    rng = np.random.default_rng(seed)
    meds = np.median(rng.choice(a, (draws, len(a)), replace=True), axis=1)
    lo, hi = np.quantile(meds, [0.025, 0.975])
    return float(lo), float(hi)


def boot_mean_ci(vals, seed: int = 20261205, draws: int = 4000) -> tuple[float, float]:
    a = np.asarray(vals, dtype=float)
    a = a[np.isfinite(a)]
    rng = np.random.default_rng(seed)
    means = rng.choice(a, (draws, len(a)), replace=True).mean(axis=1)
    lo, hi = np.quantile(means, [0.025, 0.975])
    return float(lo), float(hi)


@lru_cache(maxsize=1)
def compute_all() -> dict:
    M: dict[str, str] = {}

    # ------------------------------------------------------------------ 1. Energy feasibility (C1)
    ef_dir = R / "energy_feasibility"
    roots = pd.read_csv(ef_dir / "warming_break_even.tsv", sep="\t", dtype={"site": str})
    env = pd.read_csv(ef_dir / "physiology_envelopes.tsv.gz", sep="\t", dtype={"site": str})
    spec = pd.read_csv(ef_dir / "specimen_feasibility_reference.tsv.gz", sep="\t", dtype={"site": str})
    dna = pd.read_csv(ROOT / "data/external/biomass/sample_density.tsv", sep="\t", dtype={"site": str})

    ref_be = roots[(roots.k == 0.001) & (roots.dry_floor == 0.0071) & (roots.th == 44.7)].groupby("site").break_even_ea_kj_mol.median().dropna()
    be_ci_lo, be_ci_hi = boot_median_ci(ref_be.to_numpy())
    all_be_q05, all_be_q50, all_be_q95 = q55095(roots.break_even_ea_kj_mol)
    by_site = env.groupby("site").agg(wmin=("warming_min", "min"), wmax=("warming_max", "max"))
    both_sites = int(((by_site.wmin < 1.0) & (by_site.wmax > 1.0)).sum())
    pub_active = env[(env.active_fraction == 1.0) & (env.ea_kj_mol.isin([69, 90, 110]))]

    M["EfProcessRuns"] = n(len(roots))
    M["EfSiteYears"] = n(roots[["site", "year"]].drop_duplicates().shape[0])
    M["EfSites"] = n(len(by_site))
    M["EfBothSignsSites"] = n(both_sites)
    M["EfRefBreakEvenMed"] = f(ref_be.median(), 2)
    M["EfRefBreakEvenLow"] = f(be_ci_lo, 2)
    M["EfRefBreakEvenHigh"] = f(be_ci_hi, 2)
    M["EfRefBreakEvenSiteMin"] = f(ref_be.min(), 2)
    M["EfRefBreakEvenSiteMax"] = f(ref_be.max(), 2)
    M["EfAllBreakEvenMin"] = sg(roots.break_even_ea_kj_mol.min(), 2)
    M["EfAllBreakEvenMax"] = f(roots.break_even_ea_kj_mol.max(), 2)
    M["EfAllBreakEvenLow"] = sg(all_be_q05, 2)
    M["EfAllBreakEvenMed"] = f(all_be_q50, 2)
    M["EfAllBreakEvenHigh"] = f(all_be_q95, 2)
    M["EfActivePublishedWarmMin"] = f(pub_active.warming_min.min(), 2)
    M["EfActivePublishedWarmMax"] = f(pub_active.warming_max.max(), 2)

    uniq_spec = spec[["sample", "site", "compartment"]].drop_duplicates()
    M["EfMatchedSpecimens"] = n(len(uniq_spec))
    M["EfMatchedSites"] = n(uniq_spec.site.nunique())
    M["EfExcludedSpecimens"] = n(len(dna) - len(uniq_spec))
    M["EfDeepN"] = n((uniq_spec.compartment == "Deep").sum())
    M["EfSurfN"] = n((uniq_spec.compartment == "Surface").sum())
    M["EfRootN"] = n((uniq_spec.compartment == "PlantRoot").sum())

    ef_regimes = [
        ("ActiveFull", "All active, $E_a=69$, gross Gibbs ($\\eta=1.0$)", 69, 1.0, 0.01, 1.0),
        ("Active", "All active, $E_a=69$, capture $\\eta=0.25$ (sensitivity)", 69, 1.0, 0.01, 0.25),
        ("DormFull", "10\\% active, 1\\% dormant basal, $E_a=69$, $\\eta=1.0$", 69, 0.1, 0.01, 1.0),
        ("DeepDormFull", "1\\% active, 0.1\\% dormant basal, $E_a=69$, $\\eta=1.0$", 69, 0.01, 0.001, 1.0),
        ("LowEaFull", "All active, $E_a=20$, $\\eta=1.0$", 20, 1.0, 0.01, 1.0),
    ]
    # Preserve legacy capture=0.25 macros (Dorm, DeepDorm, LowEa) for backward verification compatibility
    for rtag, ea, act, dorm, cap in [
        ("Dorm", 69, 0.1, 0.01, 0.25),
        ("DeepDorm", 69, 0.01, 0.001, 0.25),
        ("LowEa", 20, 1.0, 0.01, 0.25),
    ]:
        sub = spec[(spec.ea_kj_mol == ea) & (spec.active_fraction == act) & (spec.dormant_basal_ratio == dorm) & (spec.capture_fraction == cap)]
        M[f"EfAll{rtag}PctGeOne"] = pct((sub.max_living_fraction_upper_envelope >= 1.0).mean())
        for comp, ctag in [("Deep", "Deep"), ("Surface", "Surf"), ("PlantRoot", "Root")]:
            cs = sub[sub.compartment == comp]
            lo_m = float(cs.max_living_fraction_lower_envelope.median())
            hi_m = float(cs.max_living_fraction_upper_envelope.median())
            p_ge1 = float((cs.max_living_fraction_upper_envelope >= 1.0).mean())
            if rtag == "Dorm":
                M[f"Ef{ctag}{rtag}LoMed"] = sci(lo_m, 2)
                M[f"Ef{ctag}{rtag}HiMed"] = f(hi_m, 2) if hi_m < 10 else f(hi_m, 1)
                M[f"Ef{ctag}{rtag}PctGeOne"] = pct(p_ge1)
    ef_table_rows = []
    for rtag, rlabel, ea, act, dorm, cap in ef_regimes:
        sub = spec[(spec.ea_kj_mol == ea) & (spec.active_fraction == act) & (spec.dormant_basal_ratio == dorm) & (spec.capture_fraction == cap)]
        M[f"EfAll{rtag}PctGeOne"] = pct((sub.max_living_fraction_upper_envelope >= 1.0).mean())
        for comp, ctag, clabel in [("Deep", "Deep", "Shallow subsurface"), ("Surface", "Surf", "Surface"), ("PlantRoot", "Root", "Root-adjacent")]:
            cs = sub[sub.compartment == comp]
            lo_m = float(cs.max_living_fraction_lower_envelope.median())
            hi_m = float(cs.max_living_fraction_upper_envelope.median())
            p_ge1 = float((cs.max_living_fraction_upper_envelope >= 1.0).mean())
            if rtag in ("Active", "ActiveFull", "DormFull", "DeepDormFull"):
                M[f"Ef{ctag}{rtag}LoMed"] = sci(lo_m, 2)
                M[f"Ef{ctag}{rtag}HiMed"] = f(hi_m, 2) if hi_m < 10 else f(hi_m, 1)
                M[f"Ef{ctag}{rtag}PctGeOne"] = pct(p_ge1)
        # Compact table row showing shallow subsurface / surface / root-adjacent upper medians and pooled share >= 1
        d_s = sub[sub.compartment == "Deep"]
        s_s = sub[sub.compartment == "Surface"]
        r_s = sub[sub.compartment == "PlantRoot"]
        ef_table_rows.append(
            f"{rlabel} & {sci(d_s.max_living_fraction_lower_envelope.median(), 2)}--{sci(d_s.max_living_fraction_upper_envelope.median(), 2)} ({pct((d_s.max_living_fraction_upper_envelope >= 1).mean())}\\%) & "
            f"{sci(s_s.max_living_fraction_lower_envelope.median(), 2)}--{sci(s_s.max_living_fraction_upper_envelope.median(), 2)} ({pct((s_s.max_living_fraction_upper_envelope >= 1).mean())}\\%) & "
            f"{sci(r_s.max_living_fraction_lower_envelope.median(), 2)}--{sci(r_s.max_living_fraction_upper_envelope.median(), 2)} ({pct((r_s.max_living_fraction_upper_envelope >= 1).mean())}\\%) & "
            f"{pct((sub.max_living_fraction_upper_envelope >= 1).mean())}\\\\"
        )

    # ------------------------------------------------------------------ 2. Depth-resolved layered heat (A1)
    lh_dir = R / "layered_heat"
    h_gate = json.loads((lh_dir / "gate.json").read_text())
    h_val3 = pd.read_csv(lh_dir / "validation.tsv", sep="\t", dtype={"site": str})
    h_val66 = pd.read_csv(lh_dir / "all_site_validation.tsv", sep="\t", dtype={"site": str})
    ad = pd.read_csv(lh_dir / "annual_depth.tsv.gz", sep="\t", dtype={"site": str})
    iv = pd.read_csv(lh_dir / "interventions.tsv.gz", sep="\t", dtype={"site": str})

    h3_ref = h_val3[(h_val3.fine_m == 0.01) & (h_val3.conductivity_scale == 1.0)]
    h66_ref = h_val66[(h_val66.fine_m == 0.01) & (h_val66.scale == 1.0)]

    M["LhAnalyticRmse"] = f(h_gate["numerical"]["analytic_heatwave_rmse_c"], 3)
    M["LhGateSites"] = n(len(h66_ref))
    M["LhGateRuns"] = n(len(h_val66))
    M["LhGateMedRmse"] = f(h66_ref.rmse_c.median(), 3)
    M["LhGateMinRmse"] = f(h66_ref.rmse_c.min(), 3)
    M["LhGateMaxRmse"] = f(h66_ref.rmse_c.max(), 3)
    M["LhGateBiasMed"] = sg(h66_ref.bias_c.median(), 3)
    M["LhGateAllMinRmse"] = f(h_val66.rmse_c.min(), 3)
    M["LhGateAllMedRmse"] = f(h_val66.rmse_c.median(), 3)
    M["LhGateAllMaxRmse"] = f(h_val66.rmse_c.max(), 3)
    M["LhPilotMinRmse"] = f(h3_ref.rmse_c.min(), 3)
    M["LhPilotMaxRmse"] = f(h3_ref.rmse_c.max(), 3)
    M["LhPilotUnifMinRmse"] = f(h3_ref.uniform_rmse_c.min(), 2)
    M["LhPilotUnifMaxRmse"] = f(h3_ref.uniform_rmse_c.max(), 2)

    # Balanced complete 66-site 2022--2023 panel (132 site-years)
    ad_bal = ad[ad.year.isin([2022, 2023])].copy()
    M["LhAnnSiteYears"] = n(ad_bal[["site", "year"]].drop_duplicates().shape[0])
    ad_h = ad_bal[ad_bal.heat == True]
    ad_u = ad_bal[ad_bal.heat == False]
    M["LhAnnPairs"] = n(len(ad_h))
    hq05, hq50, hq95 = q55095(ad_h.refuge_ratio)
    uq05, uq50, uq95 = q55095(ad_u.refuge_ratio)
    M["LhHeatRefugeLow"], M["LhHeatRefugeMed"], M["LhHeatRefugeHigh"] = f(hq05, 2), f(hq50, 2), f(hq95, 2)
    M["LhHeatRefugeGtOnePct"] = pct((ad_h.refuge_ratio > 1.0).mean())
    M["LhUnifRefugeLow"], M["LhUnifRefugeMed"], M["LhUnifRefugeHigh"] = f(uq05, 2), f(uq50, 2), f(uq95, 2)
    M["LhUnifRefugeGtOnePct"] = pct((ad_u.refuge_ratio > 1.0).mean())

    hsq05, hsq50, hsq95 = q55095(100.0 * ad_h.surface_uptake_fraction)
    usq05, usq50, usq95 = q55095(100.0 * ad_u.surface_uptake_fraction)
    M["LhHeatSurfShareLow"], M["LhHeatSurfShareMed"], M["LhHeatSurfShareHigh"] = f(hsq05), f(hsq50), f(hsq95)
    M["LhUnifSurfShareLow"], M["LhUnifSurfShareMed"], M["LhUnifSurfShareHigh"] = f(usq05), f(usq50), f(usq95)

    piv_hu = ad_bal.pivot_table(
        index=["site", "year", "threshold", "warming", "fine_m", "conductivity_scale"],
        columns="heat",
        values=["refuge_ratio", "subsurface_nstar_cells_g", "h2_mol_m2"],
    )
    pair_ref = piv_hu["refuge_ratio"][True] / piv_hu["refuge_ratio"][False]
    pair_sub = piv_hu["subsurface_nstar_cells_g"][True] / piv_hu["subsurface_nstar_cells_g"][False]
    pair_h2 = piv_hu["h2_mol_m2"][True] / piv_hu["h2_mol_m2"][False]
    for prefix, series in [("LhPairRefugeGain", pair_ref), ("LhPairSubNstar", pair_sub), ("LhPairHtwo", pair_h2)]:
        lo, med, hi = q55095(series)
        M[f"{prefix}Low"], M[f"{prefix}Med"], M[f"{prefix}High"] = f(lo, 2), f(med, 2), f(hi, 2)
    M["LhPairRefugeGainPosPct"] = pct((pair_ref > 1.0).mean())

    site_pair_gain = pair_ref.groupby("site").median()
    sg_lo, sg_hi = boot_median_ci(site_pair_gain.to_numpy())
    M["LhSiteBootGainMed"], M["LhSiteBootGainLow"], M["LhSiteBootGainHigh"] = f(site_pair_gain.median(), 2), f(sg_lo, 2), f(sg_hi, 2)
    site_heat_ref = piv_hu["refuge_ratio"][True].groupby("site").median()
    sr_lo, sr_hi = boot_median_ci(site_heat_ref.to_numpy())
    M["LhSiteBootRefugeMed"], M["LhSiteBootRefugeLow"], M["LhSiteBootRefugeHigh"] = f(site_heat_ref.median(), 2), f(sr_lo, 2), f(sr_hi, 2)

    piv_w = ad_bal.pivot_table(
        index=["site", "year", "threshold", "heat", "fine_m", "conductivity_scale"],
        columns="warming",
        values=["h2_mol_m2", "subsurface_nstar_cells_g"],
    ).xs(True, level="heat")
    wh2 = piv_w["h2_mol_m2"][4] / piv_w["h2_mol_m2"][0]
    wsn = piv_w["subsurface_nstar_cells_g"][4] / piv_w["subsurface_nstar_cells_g"][0]
    wlo, wmed, whi = q55095(wh2)
    M["LhHeatWarmHtwoLow"], M["LhHeatWarmHtwoMed"], M["LhHeatWarmHtwoHigh"] = f(wlo, 2), f(wmed, 2), f(whi, 2)
    M["LhHeatWarmHtwoPosPct"] = pct((wh2 > 1.0).mean())
    slo, smed, shi = q55095(wsn)
    M["LhHeatWarmSubNstarLow"], M["LhHeatWarmSubNstarMed"], M["LhHeatWarmSubNstarHigh"] = f(slo, 2), f(smed, 2), f(shi, 2)
    M["LhHeatWarmSubNstarNegPct"] = pct((wsn < 1.0).mean())

    # All-152-site-year check (including 20 western sites in 2024)
    ad_all_h = ad[ad.heat == True]
    piv_all_hu = ad.pivot_table(
        index=["site", "year", "threshold", "warming", "fine_m", "conductivity_scale"],
        columns="heat",
        values=["refuge_ratio"],
    )
    M["LhAllSiteYears"] = n(ad[["site", "year"]].drop_duplicates().shape[0])
    M["LhAllAnnPairs"] = n(len(ad_all_h))
    M["LhAllHeatRefugeMed"] = f(ad_all_h.refuge_ratio.median(), 2)
    M["LhAllHeatRefugeGtOnePct"] = pct((ad_all_h.refuge_ratio > 1.0).mean())
    M["LhAllPairRefugeGainMed"] = f((piv_all_hu["refuge_ratio"][True] / piv_all_hu["refuge_ratio"][False]).median(), 2)

    # Event interventions: balanced 2022--2023 (and total count for 2022--2024 check)
    piv_iv_all = iv.pivot_table(index=["site", "year", "date", "action", "draw"], columns="structure", values="uptake_ratio").dropna(subset=["heat", "uniform"])
    piv_iv = piv_iv_all[piv_iv_all.index.get_level_values("year").isin([2022, 2023])]
    n_events = len(set(zip(piv_iv.index.get_level_values("site"), piv_iv.index.get_level_values("date"))))
    M["LhIntEvents"] = n(n_events)
    M["LhIntTotalPairs"] = n(len(piv_iv))
    M["LhIntPairsPerAction"] = n(len(piv_iv) // len(ACTIONS))
    M["LhAllIntPairsPerAction"] = n(len(piv_iv_all) // len(ACTIONS))

    non_thermal_agrees = []
    lh_table_rows = []
    for key, tag, label in ACTIONS:
        g = piv_iv.xs(key, level="action")
        hu = float((g["heat"] > 1.0).mean())
        uu = float((g["uniform"] > 1.0).mean())
        ag = float(((g["heat"] > 1.0) == (g["uniform"] > 1.0)).mean())
        hm = 100.0 * (float(g["heat"].median()) - 1.0)
        um = 100.0 * (float(g["uniform"].median()) - 1.0)
        M[f"LhInt{tag}HeatUp"] = pct(hu)
        M[f"LhInt{tag}UnifUp"] = pct(uu)
        M[f"LhInt{tag}Agree"] = pct(ag)
        M[f"LhInt{tag}HeatMed"] = sg(hm)
        M[f"LhInt{tag}UnifMed"] = sg(um)
        if key in NON_THERMAL:
            non_thermal_agrees.append(ag)
        lh_table_rows.append(
            f"{label} & {pct(uu)} & {pct(hu)} & {pct(ag)} & {sg(um)} & {sg(hm)}\\\\"
        )
    M["LhIntNonThermalAgreeMin"] = pct(min(non_thermal_agrees))
    M["LhIntNonThermalAgreeMax"] = pct(max(non_thermal_agrees))

    # ------------------------------------------------------------------ 3. CMIP6 climate sensitivity (A2)
    cm_dir = R / "climate_sensitivity"
    proj = pd.read_csv(cm_dir / "site_uptake_projections.tsv.gz", sep="\t", dtype={"site": str})
    anom = pd.read_csv(cm_dir / "cmip6_monthly_anomalies.tsv", sep="\t", dtype={"site": str})
    cm_stores = pd.read_csv(cm_dir / "cmip6_stores.tsv", sep="\t")

    assert int(proj.ratio.isna().sum()) == 0
    M["CmModels"] = n(cm_stores.source_id.nunique())
    M["CmStores"] = n(len(cm_stores))
    M["CmScenarios"] = n(len(proj) // 6)
    M["CmTotalRows"] = n(len(proj))

    tas_585_late = anom[(anom.experiment == "ssp585") & (anom.period == "late") & (anom.variable == "tas")].delta_or_ratio
    tlo, tmed, thi = q55095(tas_585_late)
    M["CmSspFiveLateTasLow"], M["CmSspFiveLateTasMed"], M["CmSspFiveLateTasHigh"] = f(tlo, 2), f(tmed, 2), f(thi, 2)

    p53 = proj[proj.h2_ppm == 0.53]
    piv_cm = p53.pivot_table(
        index=["site", "year", "model", "experiment", "period", "threshold", "k", "dry_floor"],
        columns="monotonic",
        values=["historical_mol_m2", "future_mol_m2", "ratio"],
    )
    habs_lo, habs_med, habs_hi = q55095(piv_cm["historical_mol_m2"][False] / piv_cm["historical_mol_m2"][True])
    M["CmHistAbsRatioLow"], M["CmHistAbsRatioMed"], M["CmHistAbsRatioHigh"] = f(habs_lo, 2), f(habs_med, 2), f(habs_hi, 2)

    piv_h2 = proj[~proj.monotonic].pivot_table(
        index=["site", "year", "model", "experiment", "period", "threshold"],
        columns="h2_ppm",
        values="future_mol_m2",
    )
    M["CmHtwoScaleEight"] = f((piv_h2[0.8] / piv_h2[0.53]).median(), 2)
    M["CmHtwoScaleTwo"] = f((piv_h2[2.0] / piv_h2[0.53]).median(), 2)

    cm_groups = [
        ("ssp245", "mid", "SspTwoMid", "SSP2-4.5, 2041--2070"),
        ("ssp245", "late", "SspTwoLate", "SSP2-4.5, 2071--2100"),
        ("ssp585", "mid", "SspFiveMid", "SSP5-8.5, 2041--2070"),
        ("ssp585", "late", "SspFiveLate", "SSP5-8.5, 2071--2100"),
    ]
    cm_table_rows = []
    for exp, per, tag, label in cm_groups:
        g_in = p53[(p53.experiment == exp) & (p53.period == per) & (~p53.monotonic)]
        g_mo = p53[(p53.experiment == exp) & (p53.period == per) & (p53.monotonic)]
        M["CmGroupN"] = n(len(g_in))
        ilo, imed, ihi = q55095(g_in.ratio)
        mlo, mmed, mhi = q55095(g_mo.ratio)
        ipos = float((g_in.ratio > 1.0).mean())
        mpos = float((g_mo.ratio > 1.0).mean())
        gp = piv_cm.xs((exp, per), level=("experiment", "period"))
        atten = gp["ratio"][False] / gp["ratio"][True]
        absr = gp["future_mol_m2"][False] / gp["future_mol_m2"][True]
        alo, amed, ahi = q55095(atten)
        ablo, abmed, abhi = q55095(absr)
        apct = float((atten < 1.0).mean())

        M[f"Cm{tag}Low"], M[f"Cm{tag}Med"], M[f"Cm{tag}High"] = f(ilo, 2), f(imed, 2), f(ihi, 2)
        M[f"Cm{tag}PosPct"] = pct(ipos)
        M[f"Cm{tag}MonoLow"], M[f"Cm{tag}MonoMed"], M[f"Cm{tag}MonoHigh"] = f(mlo, 2), f(mmed, 2), f(mhi, 2)
        M[f"Cm{tag}MonoPosPct"] = pct(mpos)
        M[f"Cm{tag}AttenRatioLow"], M[f"Cm{tag}AttenRatioMed"], M[f"Cm{tag}AttenRatioHigh"] = f(alo, 2), f(amed, 2), f(ahi, 2)
        M[f"Cm{tag}AttenPct"] = pct(apct)
        M[f"Cm{tag}AbsRatioLow"], M[f"Cm{tag}AbsRatioMed"], M[f"Cm{tag}AbsRatioHigh"] = f(ablo, 2), f(abmed, 2), f(abhi, 2)
        if tag == "SspFiveLate":
            bm = g_in.groupby("model").ratio.median()
            M["CmSspFiveLateModelMin"] = f(bm.min(), 2)
            M["CmSspFiveLateModelMax"] = f(bm.max(), 2)
        cm_table_rows.append(
            f"{label} & {f(imed, 2)} [{f(ilo, 2)}, {f(ihi, 2)}] & {f(mmed, 2)} [{f(mlo, 2)}, {f(mhi, 2)}] & "
            f"{f(amed, 2)} [{f(alo, 2)}, {f(ahi, 2)}] & {f(abmed, 2)} [{f(ablo, 2)}, {f(abhi, 2)}] & {pct(ipos)}\\\\"
        )

    # ------------------------------------------------------------------ 4. Dynamic active--dormant biomass (A4)
    dy_dir = R / "dynamic_biomass"
    dy_c4 = pd.read_csv(dy_dir / "continuous_fouryear_effects.tsv", sep="\t", dtype={"site": str})
    dy_ann = pd.read_csv(dy_dir / "paired_effects.tsv", sep="\t", dtype={"site": str})

    M["DySites"] = n(dy_c4.site.nunique())
    M["DySobolScenarios"] = n(dy_c4.scenario.nunique())
    M["DyContTraj"] = n(len(dy_c4))
    M["DyContHalfTraj"] = n(len(dy_c4) // 2)
    M["DyAnnScenarios"] = n(len(dy_ann))
    M["DyAnnHalfScenarios"] = n(len(dy_ann) // 2)

    for grp_name, df_dy in [("Cont", dy_c4), ("Ann", dy_ann)]:
        for flag, ftag in [(False, "Stat"), (True, "Dyn")]:
            g = df_dy[df_dy.dynamic == flag]
            wlo, wmed, whi = q55095(g.warm_ratio)
            dlo, dmed, dhi = q55095(g.distributed_ratio)
            M[f"Dy{grp_name}{ftag}WarmLow"], M[f"Dy{grp_name}{ftag}WarmMed"], M[f"Dy{grp_name}{ftag}WarmHigh"] = f(wlo, 2), f(wmed, 2), f(whi, 2)
            M[f"Dy{grp_name}{ftag}WarmPosPct"] = pct((g.warm_ratio > 1.0).mean())
            M[f"Dy{grp_name}{ftag}DistLow"], M[f"Dy{grp_name}{ftag}DistMed"], M[f"Dy{grp_name}{ftag}DistHigh"] = f(dlo, 2), f(dmed, 2), f(dhi, 2)
            M[f"Dy{grp_name}{ftag}DistBelowPct"] = pct((g.distributed_ratio < 1.0).mean())

    for site, stag in [("1", "SiteOne"), ("30", "SiteThirty"), ("60", "SiteSixty")]:
        for flag, ftag in [(False, "Stat"), (True, "Dyn")]:
            g = dy_c4[(dy_c4.site == site) & (dy_c4.dynamic == flag)]
            M[f"DyCont{stag}{ftag}DistMed"] = f(g.distributed_ratio.median(), 2)
            M[f"DyCont{stag}{ftag}DistBelowPct"] = pct((g.distributed_ratio < 1.0).mean())

    dy_table_rows = []
    for label, sub in [
        ("Continuous 4-year, all 3 sites", dy_c4),
        ("Continuous 4-year, site 1 (west)", dy_c4[dy_c4.site == "1"]),
        ("Continuous 4-year, site 30 (centre)", dy_c4[dy_c4.site == "30"]),
        ("Continuous 4-year, site 60 (east)", dy_c4[dy_c4.site == "60"]),
        ("Discrete annual, all 3 sites", dy_ann),
    ]:
        gs = sub[sub.dynamic == False]
        gd = sub[sub.dynamic == True]
        sw = q55095(gs.warm_ratio)
        dw = q55095(gd.warm_ratio)
        sd = q55095(gs.distributed_ratio)
        dd = q55095(gd.distributed_ratio)
        dy_table_rows.append(
            f"{label} & {f(sw[1], 2)} [{f(sw[0], 2)}, {f(sw[2], 2)}] & {f(dw[1], 2)} [{f(dw[0], 2)}, {f(dw[2], 2)}] & "
            f"{f(sd[1], 2)} [{f(sd[0], 2)}, {f(sd[2], 2)}] & {f(dd[1], 2)} [{f(dd[0], 2)}, {f(dd[2], 2)}] & {pct((gd.distributed_ratio < 1.0).mean())}\\\\"
        )

    # ------------------------------------------------------------------ 5. External whole-soil holdout (C2)
    eh_dir = R / "external_holdout"
    reji = pd.read_csv(eh_dir / "reji_soil_holdout.tsv", sep="\t")
    rmse = np.sqrt(reji.groupby(["soil", "model"]).mse_ppmv2.mean().unstack())
    diff = rmse["activation_diffusion"] - rmse["empirical_quadratic"]
    diff_c = rmse["activation_diffusion"] - rmse["constant"]
    r_lo, r_hi = boot_mean_ci(diff.to_numpy())

    M["EhRejiSoils"] = n(len(rmse))
    M["EhRejiBottles"] = n(len(reji) // 3)
    M["EhRejiDiff"] = sg(diff.mean(), 4)
    M["EhRejiCiLow"] = sg(r_lo, 4)
    M["EhRejiCiHigh"] = sg(r_hi, 4)
    M["EhRejiDiffConst"] = sg(diff_c.mean(), 4)
    reji_labels = [("Forest", "Forest"), ("Meadow", "Meadow"), ("PB_sand", "Sand")]
    reji_table_rows = []
    for raw_soil, clean_soil in reji_labels:
        n_b = int((reji[reji.model == "activation_diffusion"].soil == raw_soil).sum())
        c_v = float(rmse.loc[raw_soil, "constant"])
        e_v = float(rmse.loc[raw_soil, "empirical_quadratic"])
        a_v = float(rmse.loc[raw_soil, "activation_diffusion"])
        M[f"EhReji{clean_soil}Act"] = f(a_v, 4)
        M[f"EhReji{clean_soil}Emp"] = f(e_v, 4)
        M[f"EhReji{clean_soil}Const"] = f(c_v, 4)
        reji_table_rows.append(f"{clean_soil} & {n_b} & {f(c_v, 4)} & {f(e_v, 4)} & {f(a_v, 4)} & {sg(a_v - e_v, 4)}\\\\")
    reji_table_rows.append(
        f"Mean across soils & {len(reji) // 3} & {f(rmse['constant'].mean(), 4)} & {f(rmse['empirical_quadratic'].mean(), 4)} & "
        f"{f(rmse['activation_diffusion'].mean(), 4)} & {sg(diff.mean(), 4)}\\\\"
    )

    tables = {
        "v10_energy_feasibility.tex": (
            "\\begin{tabular}{@{}lrrrr@{}}\n\\toprule\n"
            "Physiological regime & Shallow subsurface & Surface & Root-adjacent & All $\\ge 1$ (\\%)\\\\\\midrule\n"
            + "\n".join(ef_table_rows)
            + "\n\\bottomrule\n\\end{tabular}\n"
        ),
        "v10_layered_heat.tex": (
            "\\begin{tabular}{@{}lrrrrr@{}}\n\\toprule\n"
            " & \\multicolumn{2}{c}{Runs with increase (\\%)} & Same sign & \\multicolumn{2}{c}{Median change (\\%)}\\\\\n"
            "Action & isothermal & depth-resolved & (\\%) & isothermal & depth-resolved\\\\\\midrule\n"
            + "\n".join(lh_table_rows)
            + "\n\\bottomrule\n\\end{tabular}\n"
        ),
        "v10_cmip6.tex": (
            "\\begin{tabular}{@{}lrrrrr@{}}\n\\toprule\n"
            "Scenario and period & With inactivation & Monotonic $Q_{10}$ & Paired ratio & Absolute ratio & Increase (\\%)\\\\\\midrule\n"
            + "\n".join(cm_table_rows)
            + "\n\\bottomrule\n\\end{tabular}\n"
        ),
        "v10_dynamic_biomass.tex": (
            "\\begin{tabular}{@{}lrrrrr@{}}\n\\toprule\n"
            " & \\multicolumn{2}{c}{Warming ($+4~^\\circ$C) uptake ratio} & \\multicolumn{2}{c}{Distributed-rain uptake ratio} & Dynamic\\\\\n"
            "Design and site & static & dynamic & static & dynamic & $<1$ (\\%)\\\\\\midrule\n"
            + "\n".join(dy_table_rows)
            + "\n\\bottomrule\n\\end{tabular}\n"
        ),
        "v10_reji_holdout.tex": (
            "\\begin{tabular}{@{}lrrrrr@{}}\n\\toprule\n"
            "Held-out soil & Bottles & Constant & Empirical quadratic & Activation--diffusion & Difference\\\\\\midrule\n"
            + "\n".join(reji_table_rows)
            + "\n\\bottomrule\n\\end{tabular}\n"
        ),
    }
    return {"macros": M, "tables": tables}


def values() -> dict[str, str]:
    return dict(compute_all()["macros"])


def expectations() -> dict[str, str]:
    """{macro name: printed value}, recomputed from the stored tables."""
    return values()


def main() -> None:
    res = compute_all()
    M = res["macros"]
    TABLES.mkdir(parents=True, exist_ok=True)
    (TABLES / "v10_scope_numbers.tex").write_text(
        "% Generated by reproducibility/v10/scope/scope_numbers.py from reviews/v10/; do not edit.\n"
        + "".join(f"\\newcommand{{\\{k}}}{{{M[k]}}}\n" for k in sorted(M))
    )
    for fname, content in res["tables"].items():
        (TABLES / fname).write_text(content)
    print(f"{len(M)} macros, {len(res['tables'])} tables")


if __name__ == "__main__":
    main()
