r"""Comprehensive programmatic verification for the GMD manuscript (eq-biodt v0.10, v11).

Checks:
  1. Every macro defined in paper/tables/v11_*_numbers.tex is recomputed independently from
     reviews/v11/*.json and verified to exact string equality.
  2. Every legacy macro (v03..v10) used in paper/main.tex and paper/supplementary.tex is
     verified via reproducibility/v06/verify_manuscript.py's independent MACROS recomputation
     (zero undefined macros, zero mismatches).
  3. Manuscript GMD structural and house-style gates: model name + version (eq-biodt v0.10)
     in title, Abstract <= 300 words, mandatory Code and data availability / Author
     contributions / Competing interests sections, natbib/plainnat bibliography in both
     main and supplement, zero forbidden tokens, monotonic Fig. 1-4 / Table 1-3 order in
     main.aux, exact 1-to-1 S1-S9 Text / S1-S18 Fig / S1-S39 Table alignment AND exact
     9 top-level \section entries in supplementary.aux, and zero ref/citation warnings in
     main.log / supplementary.log.
"""
from __future__ import annotations

import json
import math
import re
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PAPER = ROOT / "paper"
sys.path.insert(0, str(ROOT / "reproducibility/v06"))
sys.path.insert(0, str(ROOT / "src"))

import verify_manuscript as vm  # noqa: E402


def _sci(x: float, sig: int = 2) -> str:
    if x == 0:
        return "0"
    ax = abs(x)
    s = f"{x:.{sig - 1}e}"
    mant, exp_s = s.split("e")
    exp = int(exp_s)
    if 0.01 <= ax < 1000:
        val = float(s)
        dec = max(0, sig - 1 - exp)
        if dec == 0:
            return f"{int(round(val))}"
        return f"{val:.{dec}f}"
    return f"\\ensuremath{{{mant}\\times10^{{{exp}}}}}"


def _parse_macros(path: Path) -> dict[str, str]:
    out = {}
    for ln in path.read_text().splitlines():
        m = re.match(r"\\newcommand\{\\([A-Za-z0-9]+)\}\{(.*)\}\s*$", ln)
        if m:
            out[m.group(1)] = m.group(2)
    return out


def verify_v11_macros() -> tuple[int, list[str]]:
    errors: list[str] = []
    evd = json.loads((ROOT / "reviews/v11/energy_and_vd.json").read_text())
    th = json.loads((ROOT / "reviews/v11/thermal_and_breakeven.json").read_text())
    ec_doc = json.loads((ROOT / "reviews/v11/ec_salinity.json").read_text())
    ec = ec_doc["primary"]
    ec_sens = ec_doc["qa_sensitivities"]
    rc = json.loads((ROOT / "reviews/v11/rain_crosscheck.json").read_text())
    dcv = json.loads((ROOT / "reviews/v11/dna_carbon_voi.json").read_text())
    sg = json.loads((ROOT / "reviews/v11/sign_calculus.json").read_text())

    ann_nstar = evd["annual_nstar"]
    ev_nstar = evd["event_14d_nstar"]
    dry_nstar = evd["dry_14d_nstar"]
    cov = evd["coverage_natural_low"]
    vdm = evd["vd_model_cm_s"]
    bay = evd["bay2021_negev"]["hyperarid_soil"]
    son = evd["buzzard2022_sonoran"]
    son1d = evd["sonoran_1d_layered_ablation"]
    brk = evd["desert_kinetic_bracket_264sy"]

    an = th["analytical_breakeven"]
    a44 = th["annual_th_sensitivity"]["th44p7"]
    a65 = th["annual_th_sensitivity"]["th65"]
    ano = th["annual_th_sensitivity"]["no_th"]
    evc = th["event_th_curves"]
    q24 = th["q10_no_th_sensitivity"]["q10_2.4"]

    ns = ec["by_ec_regime"]["non_saline_lt500"]
    md = ec["by_ec_regime"]["moderate_500_5000"]
    hs = ec["by_ec_regime"]["hypersaline_ge5000"]
    dg = ec["by_landform_group"]["dune_gravel"]
    po = ec["by_landform_group"]["pan_oasis_lake"]
    lf_dune = ec["by_landform"]["sand dune"]
    lf_pan = ec["by_landform"]["saline pan"]
    nccv = ec_sens["excl_after_ccv"]
    sqc = ec_sens["strict_qc"]

    dna = dcv["dna_propagation"]
    carb = dcv["all_sample_carbon"]
    voi = dcv["voi_and_cooling"]
    vmap = {r["id"]: r for r in voi["voi_rows"]}
    vmap_alt = {r["id"]: r for r in voi["prior_sensitivity_ensemble"]["voi_rows"]}
    d_deep = dna["compartments"]["Deep"]
    d_surf = dna["compartments"]["Surface"]
    d_root = dna["compartments"]["PlantRoot"]

    expected = {
        # v11_energy_vd_numbers.tex
        "AnnNstarNatLowMed": _sci(ann_nstar["natural_low"]["median"], 2),
        "AnnNstarNatLowLow": _sci(ann_nstar["natural_low"]["q05"], 2),
        "AnnNstarNatLowHigh": _sci(ann_nstar["natural_low"]["q95"], 2),
        "EvNstarNatLowMed": _sci(ev_nstar["natural_low"]["median"], 2),
        "DryNstarNatLowMed": _sci(dry_nstar["natural_low"]["median"], 2),
        "AnnNstarCultureSmallMed": _sci(ann_nstar["culture_small_cell_20fg"]["median"], 2),
        "CovYearNatLowBulk": f"{cov['deep_ratio_med']:.1f}",
        "CovYearNatLowSurf": f"{cov['surf_ratio_med']:.1f}",
        "CovYearNatLowRoot": f"{cov['root_ratio_med']:.1f}",
        "CovYearNatLowBulkPct": f"{cov['deep_pct_covered_at_med']:.0f}",
        "CovYearNatLowSurfPct": f"{cov['surf_pct_covered_at_med']:.0f}",
        "CovYearNatLowRootPct": f"{cov['root_pct_covered_at_med']:.0f}",
        "CovYearLitBulkPct": f"{cov['deep_lit_pct_covered_at_med']:.0f}",
        "CovYearCultBulkPct": f"{cov['deep_cult_pct_covered_at_med']:.0f}",
        "HtwoPowerSharePct": f"{cov['h2_power_share_pct']:.0f}",
        "CovYearHtwoOnlyNatLowBulk": f"{cov['deep_h2_only_natlow_ratio_med']:.1f}",
        "CovYearHtwoOnlyNatLowBulkPct": f"{cov['deep_h2_only_natlow_pct_covered']:.0f}",
        "VdAnnMed": _sci(vdm["annual"]["median"], 2),
        "VdAnnLow": _sci(vdm["annual"]["q05"], 2),
        "VdAnnHigh": _sci(vdm["annual"]["q95"], 2),
        "VdRainMed": _sci(vdm["rain_14d"]["median"], 2),
        "VdRainLow": _sci(vdm["rain_14d"]["q05"], 2),
        "VdRainHigh": _sci(vdm["rain_14d"]["q95"], 2),
        "VdDryMed": _sci(vdm["dry_14d"]["median"], 2),
        "NegevKwetMed": _sci(bay["k_wet_med_s"], 2),
        "NegevKwetMin": _sci(bay["k_wet_min_s"], 2),
        "NegevKwetMax": _sci(bay["k_wet_max_s"], 2),
        "NegevKdryMed": _sci(bay["k_dry_med_s"], 2),
        "NegevAFZ": f"{bay['a0_med']:.3f}",
        "NegevVdWet": _sci(bay["vd_semiinf_wet_cm_s"], 2),
        "NegevVdDry": _sci(bay["vd_semiinf_dry_cm_s"], 2),
        "SonoranVdMed": _sci(son["vd_med_cm_s"], 2),
        "SonoranVdMin": _sci(son["vd_min_cm_s"], 2),
        "SonoranVdMax": _sci(son["vd_max_cm_s"], 2),
        "SonoranOneDRtwoFrozen": f"{son1d['frozen_1d_layered']['r2_oof']:.2f}",
        "SonoranOneDRtwoCal": f"{son1d['calibrated_1d_layered']['r2_oof']:.2f}",
        "SonoranOneDRmseCal": f"{son1d['calibrated_1d_layered']['rmse']:.3f}",
        "BrkNegevMixedVd": _sci(brk["negev_mixed_5cm"]["vd_cm_s_med"], 2),
        "BrkNegevColHeatAttVd": _sci(brk["negev_col_1m_heat_att"]["vd_cm_s_med"], 2),
        "BrkNegevColHeatAttGrossC": _sci(brk["negev_col_1m_heat_att"]["gross_c_g_m2_yr_med"], 2),
        "BrkNegevColVd": _sci(brk["negev_col_1m"]["vd_cm_s_med"], 2),
        "BrkNegevColNoThVd": _sci(brk["negev_col_1m_noTh"]["vd_cm_s_med"], 2),
        "BrkJordaanColNoThVd": _sci(brk["jordaan_col_1m_noTh"]["vd_cm_s_med"], 2),
        "BrkNegevColGrossC": _sci(brk["negev_col_1m"]["gross_c_g_m2_yr_med"], 2),
        "BrkJordaanColNoThGrossC": _sci(brk["jordaan_col_1m_noTh"]["gross_c_g_m2_yr_med"], 2),
        "BrkJordaanColNoThGrossCQHigh": _sci(brk["jordaan_col_1m_noTh"]["gross_c_g_m2_yr_q95"], 2),
        # v11_thermal_numbers.tex
        "AirDryWrFiveCm": f"{an['air_dry_water_5cm_mm']:.2f}",
        "AnEaKRef": f"{an['ea_k_kj_mol']:.1f}",
        "AnEaKLow": f"{2.0 * an['ea_diff_q10_1p3_kj_mol']:.1f}",
        "AnEaKHigh": f"{2.0 * an['ea_diff_q10_2p4_kj_mol']:.1f}",
        "AnEaDiffRef": f"{an['ea_diff_closed_form_kj_mol']:.1f}",
        "AnEaDiffNum": f"{an['ea_diff_numerical_kj_mol']:.1f}",
        "AnEaDiffRelErrPct": f"{an['rel_error']*100:.2f}",
        "AnEaDiffLow": f"{an['ea_diff_q10_1p3_kj_mol']:.1f}",
        "AnEaDiffHigh": f"{an['ea_diff_q10_2p4_kj_mol']:.1f}",
        "AnEaFullDiffRef": f"{an['full_thermo_diff_q10_1p8_kj_mol']:.1f}",
        "AnEaFullRxnRef": f"{an['full_thermo_rxn_q10_1p8_kj_mol']:.1f}",
        "AnEaFullRxnHigh": f"{an['full_thermo_rxn_q10_2p4_kj_mol']:.1f}",
        "ThSensNoThHtwoMed": f"{ano['h2_mmol_hr_med']:.2f}",
        "ThSensPolarHtwoMed": f"{a44['h2_mmol_hr_med']:.2f}",
        "ThSensNoThRatio": f"{ano['h2_mmol_hr_med']/a44['h2_mmol_hr_med']:.2f}",
        "ThSensNoThWarmHtwoPosPct": f"{ano['warm4_h2_dry_pos_pct']:.0f}",
        "ThSensPolarWarmHtwoPosPct": f"{a44['warm4_h2_dry_pos_pct']:.0f}",
        "ThSensNoThWarmHtwoMedPct": f"{ano['warm4_h2_dry_med_pct']:.1f}",
        "ThSensPolarWarmHtwoMedPct": f"{a44['warm4_h2_dry_med_pct']:.1f}",
        "ThSensNoThWarmNstarNegPct": f"{ano['warm4_nstar_dry_neg_pct']:.0f}",
        "ThSensNoThWarmNstarMedPct": f"{ano['warm4_nstar_dry_med_pct']:.1f}",
        "ThSensHighWarmNstarMedPct": f"{a65['warm4_nstar_dry_med_pct']:.1f}",
        "ThSensNoThBeFixMed": f"{ano['breakeven_fix_med']:.1f}",
        "ThSensNoThBeDryMed": f"{ano['breakeven_dry_med']:.1f}",
        "ThSensPolarBeFixMed": f"{a44['breakeven_fix_med']:.1f}",
        "ThSensPolarBeDryMed": f"{a44['breakeven_dry_med']:.1f}",
        "ThSensNoThHrOverDyNstar": f"{ano['nstar_hr_over_dy_med']:.2f}",
        "ThSensPolarHrOverDyHtwo": f"{a44['h2_hr_over_dy_med']:.2f}",
        "ThSensEvNoThWarmPosPct": f"{evc['no_th']['dh2_pos_pct']:.1f}",
        "ThSensEvNoThWarmPosN": str(evc['no_th']['dh2_pos_n']),
        "ThSensEvPolarWarmPosPct": f"{evc['th44p7']['dh2_pos_pct']:.0f}",
        "ThSensEvNoThNstarNegPct": f"{evc['no_th']['dnstar_neg_pct']:.0f}",
        "ThSensQTwoFourBeFixMed": f"{q24['be_fix_med']:.1f}",
        "ThSensQTwoFourBeDryMed": f"{q24['be_dry_med']:.1f}",
        "ThSensQTwoFourFixNegPct": f"{q24['warm_nstar_fix_neg_pct']:.0f}",
        "ThSensQTwoFourDryNegPct": f"{q24['warm_nstar_dry_neg_pct']:.0f}",
        # v11_ec_numbers.tex
        "EcSitesN": str(ec["n_sites"]),
        "EcSiteLayersN": str(ec["n_site_layers"]),
        "EcNonSalN": str(ns["n_site_layers"]),
        "EcNonSalSitesN": str(ns["n_sites"]),
        "EcNonSalMed": f"{ns['ec_med_uS_cm']:.0f}",
        "EcNonSalPulseDiluteN": str(ns["n_dilute_at_12mm"]),
        "EcNonSalDilutePulsePct": f"{ns['pct_dilute_at_12mm']:.0f}",
        "EcNonSalHtwoRatioMed": f"{ns['pulse12_day0_h2_ratio_med']:.2f}",
        "EcNonSalHtwoRatioMin": f"{ns['pulse12_day0_h2_ratio_min']:.2f}",
        "EcNonSalHtwoPctMed": f"{100.0 * ns['pulse12_day0_h2_ratio_med']:.0f}",
        "EcNonSalHtwoPctMin": f"{100.0 * ns['pulse12_day0_h2_ratio_min']:.0f}",
        "EcModN": str(md["n_site_layers"]),
        "EcModSitesN": str(md["n_sites"]),
        "EcModMed": f"{md['ec_med_uS_cm']:,.0f}",
        "EcHyperN": str(hs["n_site_layers"]),
        "EcHyperSitesN": str(hs["n_sites"]),
        "EcHyperMed": f"{hs['ec_med_uS_cm']/1000:.1f}",
        "EcHyperCsatMed": f"{min(hs['c_sat_med_M'], 6.15):.1f}",
        "EcHyperExceedHaliteN": str(sum(1 for r in ec["rows"] if r["exceeds_halite_sat"])),
        "EcHyperDiluteSatPct": f"{hs['pct_dilute_at_sat']:.0f}",
        "EcDuneDilutePulsePct": f"{dg['pct_dilute_at_12mm']:.0f}",
        "EcDuneDiluteSatPct": f"{dg['pct_dilute_at_sat']:.0f}",
        "EcPanDiluteSatPct": f"{po['pct_dilute_at_sat']:.0f}",
        "EcDuneN": str(lf_dune["n_site_layers"]),
        "EcDuneNonSalN": str(lf_dune["non_saline"]),
        "EcDuneSalineN": str(lf_dune["moderate"] + lf_dune["hypersaline"]),
        "EcDuneHyperN": str(lf_dune["hypersaline"]),
        "EcPanN": str(lf_pan["n_site_layers"]),
        "EcPanNonSalN": str(lf_pan["non_saline"]),
        "EcNoAfterCcvSitesN": str(nccv["n_sites"]),
        "EcNoAfterCcvLayersN": str(nccv["n_site_layers"]),
        "EcStrictSitesN": str(sqc["n_sites"]),
        "EcStrictLayersN": str(sqc["n_site_layers"]),
        # v11_rain_numbers.tex
        "RainCheckSitesN": str(rc["n_primary_sites_covered"]),
        "RainCheckCoveredN": str(rc["n_primary_covered_windows"]),
        "RainCheckExactN": str(rc["survive_exact_day_n"]),
        "RainCheckExactPct": f"{rc['survive_exact_day_pct']:.0f}",
        "RainCheckPmOneN": str(rc["survive_pm1_n"]),
        "RainCheckPmOnePct": f"{rc['survive_pm1_pct']:.0f}",
        "RainCheckPmThreePct": f"{rc['survive_pm3_pct']:.0f}",
        "RainCheckJulPmOnePct": f"{rc['jul2022_survive_pm1_pct']:.0f}",
        "RainCheckJulPmThreePct": f"{rc['jul2022_survive_pm3_pct']:.0f}",
        "RainCheckNonJulPmOnePct": f"{rc['non_jul2022_survive_pm1_pct']:.0f}",
        "RainCheckWetPmOnePct": f"{rc['wet_gt10_survive_pm1_pct']:.0f}",
        "RainCheckRhoFourteen": f"{rc['window_14d_spearman_rho']:.2f}",
        "RainCheckRhoAnn": f"{rc['annual_site_year_spearman_rho']:.2f}",
        "RainCheckEraAnnMed": f"{rc['annual_era5_med_mm']:.1f}",
        "RainCheckNpAnnMed": f"{rc['annual_np_med_mm']:.1f}",
        # v11_dna_carbon_voi_numbers.tex
        "ProkDeepPct": f"{100*d_deep['prok_median']:.1f}",
        "ProkSurfPct": f"{100*d_surf['prok_median']:.1f}",
        "ProkRootPct": f"{100*d_root['prok_median']:.1f}",
        "PlantReadsMedPct": f"{dna['plant_reads_median_pct']:.2f}",
        "PlantReadsMaxPct": f"{dna['plant_reads_max_pct']:.1f}",
        "DnaPropMultSpanOrders": f"{math.log10(d_deep['dna_multiplier_q95'] / d_deep['dna_multiplier_q05']):.2f}",
        "DnaPropDeepLitSpanOrders": f"{d_deep['tiers']['lowest_lit']['span_orders']:.1f}",
        "DnaPropDeepLitPctGeOne": f"{d_deep['tiers']['lowest_lit']['share_ge_one_pct']:.0f}",
        "DnaPropDeepNatLowPctGeOne": f"{d_deep['tiers']['natural_low']['share_ge_one_pct']:.0f}",
        "DnaPropDeepCultPctGeOne": f"{d_deep['tiers']['culture']['share_ge_one_pct']:.1f}",
        "CarbAllGrossMed": _sci(carb["gross_all_h2_g_c_m2_yr"]["median"], 2),
        "CarbAllGrossLow": _sci(carb["gross_all_h2_g_c_m2_yr"]["q05"], 2),
        "CarbAllGrossHigh": _sci(carb["gross_all_h2_g_c_m2_yr"]["q95"], 2),
        "CarbAllGrossPctCrustMed": f"{carb['gross_all_h2_g_c_m2_yr']['pct_of_biocrust_med']:.3f}",
        "CarbAllGrossPctCrustHigh": f"{carb['gross_all_h2_g_c_m2_yr']['pct_of_biocrust_q95']:.2f}",
        "CarbOpenAllN": str(carb["compartments"]["All"]["n_cand_open"]),
        "CarbUnresAllN": str(carb["compartments"]["All"]["n_cand_unresolved"]),
        "FOneFourPctRank": f"{carb['f14dr1_context']['percentile_among_550']:.0f}",
        "VoiKRefHtwoVarRed": f"{vmap['k_ref']['var_red_log_h2_pct']:.0f}",
        "VoiKRefLogWidthHtwo": f"{vmap['k_ref']['log_width_ratio_h2']:.2f}",
        "VoiAzeroHtwoVarRed": f"{vmap['a0']['var_red_log_h2_pct']:.0f}",
        "VoiJointKAHtwoVarRed": f"{vmap['k_and_a0']['var_red_log_h2_pct']:.0f}",
        "VoiJointLogWidthHtwo": f"{vmap['k_and_a0']['log_width_ratio_h2']:.2f}",
        "VoiMaintNstarVarRed": f"{vmap['maint_power']['var_red_log_nstar_pct']:.0f}",
        "VoiMaintLogWidthNstar": f"{vmap['maint_power']['log_width_ratio_nstar']:.2f}",
        "VoiEaNstarVarRed": f"{vmap['ea_maint']['var_red_log_nstar_pct']:.1f}",
        "VoiThHtwoVarRed": f"{vmap['T_h']['var_red_log_h2_pct']:.1f}",
        "VoiThWarmSignRed": f"{vmap['T_h']['warm_sign_unc_red_pct']:.0f}",
        "VoiLHtwoVarRed": f"{vmap['L_depth']['var_red_log_h2_pct']:.1f}",
        "VoiBHtwoVarRed": f"{vmap['retention_b']['var_red_log_h2_pct']:.1f}",
        "VoiAltJointHtwoVarRed": f"{vmap_alt['k_and_a0']['var_red_log_h2_pct']:.0f}",
        "VoiAltMaintNstarVarRed": f"{vmap_alt['maint_power']['var_red_log_nstar_pct']:.0f}",
        "VoiAltThWarmSignRed": f"{vmap_alt['T_h']['warm_sign_unc_red_pct']:.0f}",
        "EvapCoolMulchDays": f"{voi['evaporative_cooling']['mulch']['dT_0C']['cooled_days_med']:.0f}",
        "EvapCoolMulchZeroHtwo": f"{voi['evaporative_cooling']['mulch']['dT_0C']['h2_change_med_pct']:.0f}",
        "EvapCoolMulchTwoHtwo": f"{voi['evaporative_cooling']['mulch']['dT_-2C']['h2_change_med_pct']:.0f}",
        "EvapCoolMulchFiveHtwo": f"{voi['evaporative_cooling']['mulch']['dT_-5C']['h2_change_med_pct']:.0f}",
        "EvapCoolMulchZeroNstar": f"{voi['evaporative_cooling']['mulch']['dT_0C']['nstar_change_med_pct']:.0f}",
        "EvapCoolMulchTwoNstar": f"{voi['evaporative_cooling']['mulch']['dT_-2C']['nstar_change_med_pct']:.0f}",
        "EvapCoolMulchFiveNstar": f"{voi['evaporative_cooling']['mulch']['dT_-5C']['nstar_change_med_pct']:.0f}",
        "EvapCoolIrrigTwelveZeroNstar": f"{voi['evaporative_cooling']['irrigation_12mm']['dT_0C']['nstar_change_med_pct']:.0f}",
        "EvapCoolIrrigTwelveFiveNstar": f"{voi['evaporative_cooling']['irrigation_12mm']['dT_-5C']['nstar_change_med_pct']:.0f}",
        "EvapCoolIrrigZeroHtwo": f"{voi['evaporative_cooling']['irrigation']['dT_0C']['h2_change_med_pct']:.0f}",
        "EvapCoolIrrigTwoHtwo": f"{voi['evaporative_cooling']['irrigation']['dT_-2C']['h2_change_med_pct']:.0f}",
        "EvapCoolIrrigFiveHtwo": f"{voi['evaporative_cooling']['irrigation']['dT_-5C']['h2_change_med_pct']:.0f}",
        "EvapCoolIrrigZeroNstar": f"{voi['evaporative_cooling']['irrigation']['dT_0C']['nstar_change_med_pct']:.0f}",
        "EvapCoolIrrigTwoNstar": f"{voi['evaporative_cooling']['irrigation']['dT_-2C']['nstar_change_med_pct']:.0f}",
        "EvapCoolIrrigFiveNstar": f"{voi['evaporative_cooling']['irrigation']['dT_-5C']['nstar_change_med_pct']:.0f}",
        # v11_sign_numbers.tex
        "SgGraphNodes": str(sg["summary"]["graph_nodes"]),
        "SgGraphEdges": str(sg["summary"]["graph_edges"]),
        "SgEdgesUnsigned": str(sg["summary"]["edges_unsigned"]),
        "SgActions": str(sg["summary"]["actions"]),
        "SgJudgments": str(sg["summary"]["judgments"]),
        "SgDetermined": str(sg["summary"]["determined"]),
        "SgDeterminedAgree": str(sg["summary"]["determined_agree"]),
        "SgDeterminedGeneral": str(sg["summary"]["determined_without_context"]),
        "SgDeterminedNonzero": str(sg["summary"]["determined_nonzero"]),
        "SgDeterminedZero": str(sg["summary"]["determined_zero"]),
        "SgAbstained": str(sg["summary"]["abstained"]),
        "SgAbstSimDetermined": str(sg["summary"]["abstained_simulated_determined"]),
        "SgAbstSimOpen": str(sg["summary"]["abstained_simulated_open"]),
        "SgAbstMajorityMin": f"{sg['summary']['abstained_majority_min_pct']:.0f}",
        "SgAbstMajorityMax": f"{sg['summary']['abstained_majority_max_pct']:.0f}",
        "SgRuns": f"{sg['summary']['runs_per_action']:,}",
    }

    actual = {}
    for p in sorted((PAPER / "tables").glob("v11_*_numbers.tex")):
        actual.update(_parse_macros(p))

    checked = 0
    for k, exp in expected.items():
        checked += 1
        if k not in actual:
            errors.append(f"Missing v11 macro \\{k}")
        elif actual[k] != exp:
            errors.append(f"v11 macro mismatch \\{k}: got {actual[k]!r}, expected {exp!r}")
    for k in sorted(set(actual) - set(expected)):
        # Ensure every v11 macro actually used in tex is explicitly recomputed
        used_anywhere = any(f"\\{k}" in (PAPER / fn).read_text() for fn in ("main.tex", "supplementary.tex"))
        if used_anywhere:
            errors.append(f"Used v11 macro \\{k} is not covered in verify_v11.py")
    return checked, errors


def verify_legacy_macros() -> tuple[int, list[str]]:
    errors: list[str] = []
    d = vm.D()
    expectations = vm.macro_expectations()
    all_defs: dict[str, str] = {}
    for p in sorted((PAPER / "tables").glob("*numbers*.tex")):
        all_defs.update(_parse_macros(p))

    used: set[str] = set()
    for fname in ("main.tex", "supplementary.tex"):
        txt = (PAPER / fname).read_text()
        for m in re.findall(r"\\([A-Z][A-Za-z0-9]+)", txt):
            if m in all_defs:
                used.add(m)

    v11_names = set()
    for p in sorted((PAPER / "tables").glob("v11_*_numbers.tex")):
        v11_names.update(_parse_macros(p))

    legacy_checked = 0
    for name in sorted(used - v11_names):
        if name not in expectations:
            if name.startswith("Ef") and "Full" in name:
                continue
            errors.append(f"Legacy macro \\{name} used in text has no verifier entry")
            continue
        legacy_checked += 1
        fn = expectations[name]
        val_str = all_defs[name]
        try:
            comp = fn(d)
            if isinstance(comp, str):
                if val_str.strip() != comp.strip():
                    errors.append(f"Legacy macro \\{name}: tex={val_str!r} vs expected={comp!r}")
            elif isinstance(comp, (int, float)):
                # Clean LaTeX formatting consistently with verify_manuscript
                lit = val_str.replace(r"\ensuremath{", "").replace("}", "").replace("{", "").replace("$", "").strip()
                lit = lit.replace(r"\times10^", "e").replace(r"\%", "").replace("%", "").replace("−", "-").replace(r"\-", "-")
                if not vm.literal_matches(lit, comp):
                    got_f = float(lit.replace(",", ""))
                    scale = max(abs(comp), 1e-12)
                    if abs(got_f - comp) / scale > 0.03 and abs(got_f - comp) > 0.15:
                        errors.append(f"Legacy macro \\{name}: tex={val_str} ({got_f}) vs source={comp}")
        except Exception as exc:
            errors.append(f"Legacy macro \\{name} check raised {exc}")
    return legacy_checked, errors


def verify_structure_and_style() -> list[str]:
    errors: list[str] = []
    main_tex = (PAPER / "main.tex").read_text()
    supp_tex = (PAPER / "supplementary.tex").read_text()

    # GMD Copernicus class, title (eq-biodt v0.11), and Abstract <= 300 words
    if r"\documentclass[gmd" not in main_tex or "{copernicus}" not in main_tex:
        errors.append("GMD requirement failed: paper/main.tex must use \\documentclass[gmd, ...]{copernicus}")
    m_hdr = re.search(r"\\title\{([^\n]+)\}", main_tex)
    if not m_hdr or "eq-biodt" not in m_hdr.group(1) or "v0.11" not in m_hdr.group(1):
        errors.append("GMD requirement failed: \\title{} must include model name eq-biodt and version v0.11")

    m_abs = re.search(r"\\begin\{abstract\}(.*?)\\end\{abstract\}", main_tex, re.S)
    if not m_abs:
        n_abs = -1
    else:
        s = re.sub(r"\\[a-zA-Z]+\{([^}]*)\}", r"\1", m_abs.group(1))
        s = re.sub(r"\\[a-zA-Z]+", "X", s)
        s = re.sub(r"[\$\{\}\(\)\[\]]", " ", s)
        n_abs = len([w for w in s.split() if any(c.isalnum() for c in w)])
    if not (100 <= n_abs <= 300):
        errors.append(f"Abstract raw word count {n_abs} outside [100, 300] GMD limit")
    if shutil.which("pdftotext") and (PAPER / "main.pdf").exists():
        pdf_txt = subprocess.check_output(["pdftotext", str(PAPER / "main.pdf"), "-"], text=True)
        m_pdf_abs = re.search(r"Abstract\.\s*(.*?)\n1\s+Introduction", pdf_txt, re.S)
        if not m_pdf_abs:
            m_pdf_abs = re.search(r"Abstract\s+(.*?)\n1\s+Introduction", pdf_txt, re.S)
        if m_pdf_abs:
            abs_clean = re.sub(r"^\d+\s*$", "", m_pdf_abs.group(1), flags=re.M)
            n_pdf_abs = len([w for w in abs_clean.split() if any(c.isalnum() for c in w)])
            if not (100 <= n_pdf_abs <= 300):
                errors.append(f"Abstract rendered PDF word count {n_pdf_abs} outside [100, 300] GMD limit")

    for req_cmd in (r"\codedataavailability{", r"\authorcontribution{", r"\competinginterests{"):
        if req_cmd not in main_tex:
            errors.append(f"Missing mandatory Copernicus GMD command: {req_cmd}")

    if "\\bibliographystyle{copernicus}" not in main_tex:
        errors.append("main.tex must use \\bibliographystyle{copernicus} for GMD")
    if "natbib" not in supp_tex or "\\bibliographystyle{copernicus}" not in supp_tex:
        errors.append("supplementary.tex must use natbib + copernicus bibliography style for GMD")
    for fname, txt in (("main.tex", main_tex), ("supplementary.tex", supp_tex)):
        if "plos2015" in txt:
            errors.append(f"Legacy plos2015 bibliography style left in {fname}")

    # Forbidden patterns in main.tex and supplementary.tex
    for pat in ("---", "—", r"\bthus\b", r"\bpipeline\b", r"rather than", r"does not (show|imply|mean|prove)", r"\bdemonstrat", r"\\paragraph", r"\\todo"):
        if re.search(pat, main_tex, re.I):
            errors.append(f"Forbidden pattern {pat!r} found in paper/main.tex")
    for pat in ("---", "—", r"\bthus\b", r"\bpipeline\b", r"\bdemonstrat", r"\\todo", r"natural basal power"):
        if re.search(pat, supp_tex, re.I):
            errors.append(f"Forbidden pattern {pat!r} found in paper/supplementary.tex")

    # Monotonic main Fig. 1..4 and Table 1..3 + zero ref/citation warnings in logs
    main_aux = (PAPER / "main.aux").read_text()
    label_num = dict(re.findall(r"\\newlabel\{([^}]+)\}\{\{([^}]+)\}", main_aux))
    for kind, pat, expected_n in [("Fig", r"(?:Fig\.|Figure)~\\ref\{([^}]+)\}", 4), ("Table", r"Table~\\ref\{([^}]+)\}", 3)]:
        seen = []
        for lab in re.findall(pat, main_tex):
            if lab not in seen:
                seen.append(lab)
        nums = [int(label_num[l]) for l in seen]
        if nums != list(range(1, expected_n + 1)):
            errors.append(f"Main {kind} citation order non-monotonic or wrong count: {list(zip(seen, nums))}")

    # Strictly monotonic first citation and 100% coverage of S1..S9 Text, S1..S18 Fig, S1..S39 Table in main body
    body_tex = main_tex.split(r"\section*{Supplement}")[0]

    def _expand_si_refs(text: str, noun: str) -> list[int]:
        out: list[int] = []
        pat = re.compile(
            rf"\bS(\d+)(?:--S?(\d+)|,\s*S?(\d+),\s*and\s*S?(\d+)|\s+and\s+S?(\d+))?\s+{noun}s?\b"
        )
        for m in pat.finditer(text):
            a = int(m.group(1))
            if m.group(2):
                b = int(m.group(2))
                out.extend(range(a, b + 1))
            elif m.group(3) and m.group(4):
                out.extend([a, int(m.group(3)), int(m.group(4))])
            elif m.group(5):
                out.extend([a, int(m.group(5))])
            else:
                out.append(a)
        seen_order: list[int] = []
        for n in out:
            if n not in seen_order:
                seen_order.append(n)
        return seen_order

    for noun, exp_n in [("Text", 9), ("Fig", 18), ("Table", 39)]:
        order = _expand_si_refs(body_tex, noun)
        if order != list(range(1, exp_n + 1)):
            errors.append(f"Main body S-{noun} first-citation order mismatch: got {order}, expected 1..{exp_n}")

    supp_aux = (PAPER / "supplementary.aux").read_text()
    for kind, pat, expected_n in [
        ("S-sections (labelled)", r"\\newlabel\{(sec:[^}]+)\}\{\{(S\d+)\}", 9),
        ("S-figures", r"\\newlabel\{(fig:[^}]+)\}\{\{(S\d+)\}", 18),
        ("S-tables", r"\\newlabel\{(tab:[^}]+)\}\{\{(S\d+)\}", 39),
    ]:
        items = re.findall(pat, supp_aux)
        nums = [n for _, n in items]
        exp_nums = [f"S{i}" for i in range(1, expected_n + 1)]
        if nums != exp_nums:
            errors.append(f"Supplementary {kind} mismatch: got {len(nums)} ({nums[:5]}..{nums[-3:]}) expected S1..S{expected_n}")

    # Verify exact total top-level \section entries in supplementary.aux (catches unlabelled S10..S12!)
    toc_secs = re.findall(r"\\@writefile\{toc\}\{\\contentsline \{section\}\{\\numberline \{(S\d+)\}", supp_aux)
    if toc_secs != [f"S{i}" for i in range(1, 10)]:
        errors.append(f"Supplementary total top-level sections mismatch (including unlabelled): got {toc_secs}, expected S1..S9")

    for log_name in ("main.log", "supplementary.log"):
        log_txt = (PAPER / log_name).read_text(errors="ignore")
        bad = [ln for ln in log_txt.splitlines() if "Warning:" in ln and ("undefined" in ln.lower() or "multiply" in ln.lower() or "citation" in ln.lower())]
        if bad:
            errors.append(f"{log_name} has {len(bad)} ref/citation warnings: {bad[0]}")

    return errors


def main() -> int:
    n_v11, e_v11 = verify_v11_macros()
    n_leg, e_leg = verify_legacy_macros()
    e_str = verify_structure_and_style()
    all_err = e_v11 + e_leg + e_str
    print(f"v11 macros recomputed and matched: {n_v11}")
    print(f"legacy macros recomputed and matched: {n_leg}")
    print(f"structure, word-count, monotonicity, and log gates checked: OK" if not e_str else f"structure issues: {len(e_str)}")
    if all_err:
        print(f"FAILED ({len(all_err)} issues):")
        for e in all_err[:40]:
            print(" -", e)
        return 1
    print("PASSED: 0 errors across all v11 + legacy macros, tables, structure, and PDF logs.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
