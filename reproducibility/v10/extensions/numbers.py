#!/usr/bin/env python3
"""LaTeX macros and table bodies of the analyses added on 3 December 2026, written from the committed outputs:

  \\Mk  carbon fixation under the marker definition      reviews/v10/markers/cbb_markers.json
  \\Dw  moisture optimum against Drewer et al. 2026      reviews/v10/moisture_optimum/drewer.json
  \\Ly  layered soil column against the one-layer bucket reviews/v10/layered/layered.json
  \\Rd  direction of the moisture response in published soils   reviews/v10/regime_test/regime_test.json
  \\Fb  formal layer against a flat implementation       reviews/v10/flat_benchmark/benchmark.json
  \\Gs  stability of the capacity gates                   reviews/v10/gate_stability/gate_stability.json

`expectations()` returns {macro name: printed value} for the number checker.
Usage: numbers.py   (writes paper/tables/v10_extension_numbers.tex, v10_layered.tex, v10_flat_benchmark.tex)"""
from __future__ import annotations

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
R = ROOT / "reviews/v10"
TABLES = ROOT / "paper/tables"
LEVELS = {"irrigation10": ("Irrig", "Irrigation every 10 days"), "mulch": ("Mulch", "Organic mulch, full cover"),
          "shade": ("Shade", "Shade net, full cover"), "panel": ("Panel", "Solar panels, full cover"),
          "four": ("Four", "Four showers for one event"), "drizzle": ("Drizzle", "Daily drizzle for one event"),
          "seeding": ("Seed", "Cloud seeding, $+5\\%$ rain"), "compaction50": ("Compact", "Compaction, 50 passes"),
          "biochar5": ("Biochar", "Biochar, 5\\% w/w"), "air4": ("Air", "Air $+4~^\\circ$C"), "soil10": ("Soil", "Soil $+10~^\\circ$C")}
QUANTITY = {"wetted_depth_m": "wetted depth", "rain_mm": "rain in the window", "mean_temp_c": "mean soil temperature",
            "dry_activity_floor": "dry-state activity", "event_mm": "event depth"}


def J(rel):
    return json.loads((R / rel).read_text())


def f(x, d=1):
    return f"{x:,.{d}f}"


def sg(x, d=1):
    s = f"{abs(x):,.{d}f}"
    return ("$-$" if x < 0 and float(s.replace(",", "")) != 0 else "") + s


def n(x):
    return f"{int(x):,}"


def pct(x, d=1):
    return f(100 * x, d)


def values() -> dict[str, str]:
    M: dict[str, str] = {}
    # ---- carbon fixation under two definitions
    k = J("markers/cbb_markers.json")
    M["MkMarkerMags"], M["MkModuleMags"] = n(k["mags"]["marker"]), n(k["mags"]["module"])
    M["MkMarkerCand"], M["MkModuleCand"] = n(k["mags"]["marker_candidates"]), n(k["mags"]["module_candidates"])
    M["MkModuleWithoutMarker"] = n(k["mags"]["module_without_marker"])
    M["MkLibraries"] = n(k["libraries"]["mapped"])
    for cls, tag in (("marker", "Marker"), ("module", "Module"), ("marker_candidates", "MarkerCand"), ("module_candidates", "ModuleCand")):
        for comp, ctag in (("shallow_subsurface", "Deep"), ("surface", "Surface"), ("root_adjacent", "Root")):
            M[f"MkShare{tag}{ctag}"] = f(k["median_share_pct"][cls][comp])
        for con, ctag in (("subsurface_minus_root", "Root"), ("subsurface_minus_surface", "Surface")):
            c = k["contrasts"][cls][con]
            M[f"MkDiff{tag}{ctag}"] = f(c["mean_difference_percentage_points"])
            M[f"MkDiff{tag}{ctag}Low"], M[f"MkDiff{tag}{ctag}High"] = f(c["site_bootstrap_95"][0]), f(c["site_bootstrap_95"][1])
            M[f"MkDiff{tag}{ctag}Groups"], M[f"MkDiff{tag}{ctag}Sites"] = n(c["matched_site_campaigns"]), n(c["sites"])
    M["MkGateMarkerReads"] = n(k["gates"]["marker_candidates"]["detected_in_reads_alone"])
    M["MkGateModuleReads"] = n(k["gates"]["module_candidates"]["detected_in_reads_alone"])
    M["MkGateMarkerOpen"] = n(k["gates"]["marker_candidates"]["open"])
    M["MkSpearman"] = f(k["spearman_module_marker"], 2)
    # ---- moisture optimum
    d = J("moisture_optimum/drewer.json")
    o = d["model_optimum_wfps_pct"]
    M["DwDraws"] = n(d["n_draws"])
    M["DwModelMed"], M["DwModelLow"], M["DwModelHigh"] = f(o["median"]), f(o["q05"]), f(o["q95"])
    M["DwObsMin"], M["DwObsMax"], M["DwObsMed"] = (f(d["observed_optimum_wfps_pct"][x]) for x in ("mineral_min", "mineral_max", "mineral_median"))
    M["DwObsPeat"] = f(d["observed_optimum_wfps_pct"]["peat"])
    M["DwMineral"], M["DwSoils"] = n(d["n_mineral"]), n(d["n_soils"])
    M["DwMineralWithin"] = n(d["mineral_within_model_range"])
    M["DwModelInRange"] = pct(d["model_share_optimum_10_to_40"], 0)
    M["DwRhoB"] = f(d["model_spearman_retention_b_optimum"]["rho"], 2)
    M["DwRhoClay"] = sg(d["observed_spearman_clay_optimum"]["rho"], 2)
    M["DwPeakModelMed"] = f(d["model_peak_uptake_nmol_kg_s"]["median"], 3)
    M["DwPeakModelHigh"] = f(d["model_peak_uptake_nmol_kg_s"]["q95"], 3)
    M["DwPeakObsMed"] = f(d["observed_peak_uptake_nmol_kg_s"]["mineral_median"], 2)
    M["DwPeakObsMin"], M["DwPeakObsMax"] = f(d["observed_peak_uptake_nmol_kg_s"]["mineral_min"], 3), f(d["observed_peak_uptake_nmol_kg_s"]["mineral_max"], 2)
    M["DwPeakWithin"] = n(d["mineral_peak_within_model_range"])
    M["DwPeakFold"] = f(d["observed_peak_uptake_nmol_kg_s"]["mineral_median"] / d["model_peak_uptake_nmol_kg_s"]["median"], 0)
    # ---- layered column
    L = J("layered/layered.json")
    M["LyRuns"], M["LyWindows"] = n(L["draws"]), n(L["windows"])
    for name, (tag, _) in LEVELS.items():
        v = L["levels"][name]
        M[f"Ly{tag}BucketUp"], M[f"Ly{tag}LayeredUp"] = pct(v["bucket_increase"]), pct(v["layered_increase"])
        M[f"Ly{tag}BucketDown"], M[f"Ly{tag}LayeredDown"] = pct(v["bucket_decrease"]), pct(v["layered_decrease"])
        M[f"Ly{tag}Same"] = pct(v["same_sign"])
        M[f"Ly{tag}BucketMed"], M[f"Ly{tag}LayeredMed"] = sg(v["bucket_median_change_pct"]), sg(v["layered_median_change_pct"])
        r = L["variant_range"][name]
        M[f"Ly{tag}VarMin"], M[f"Ly{tag}VarMax"] = pct(r["min"]), pct(r["max"])
        M[f"Ly{tag}VarDownMin"], M[f"Ly{tag}VarDownMax"] = pct(1 - r["max"]), pct(1 - r["min"])
    for name, tag in (("four", "Four"), ("drizzle", "Drizzle"), ("irrigation10", "Irrig"), ("compaction50", "Compact")):
        r = L["levels"][name]["layered_rule"]
        d_ = 2 if r["quantity"] == "wetted_depth_m" else 1
        M[f"Ly{tag}RuleThr"] = f(100 * r["threshold"], 0) if r["quantity"] == "wetted_depth_m" else f(r["threshold"], d_)
        M[f"Ly{tag}RuleAbove"], M[f"Ly{tag}RuleBelow"] = pct(r["increase_share_above"]), pct(r["increase_share_at_or_below"])
        M[f"Ly{tag}RuleAcc"], M[f"Ly{tag}RuleMajority"] = pct(r["held_out_accuracy"]), pct(r["held_out_frequent_sign"])
        thresholds = [x["reported_quantity_threshold"] for x in L["levels"][name]["episode_cv"]]
        scale = 100 if r["quantity"] == "wetted_depth_m" else 1
        decimals = 0 if scale == 100 else 1
        M[f"Ly{tag}CvMin"] = f(scale * min(thresholds), decimals)
        M[f"Ly{tag}CvMax"] = f(scale * max(thresholds), decimals)

    b = L["baseline"]
    M["LyBaseBucketMed"], M["LyBaseLayeredMed"] = f(b["bucket_uptake_umol_m2"]["median"], 0), f(b["layered_uptake_umol_m2"]["median"], 0)
    M["LyRatioMed"], M["LyRatioLow"], M["LyRatioHigh"] = (f(b["ratio_layered_to_bucket"][x]) for x in ("median", "q05", "q95"))
    M["LyWetMedCm"], M["LyWetLowCm"], M["LyWetHighCm"] = (f(100 * b["wetted_depth_event_day_m"][x], 0) for x in ("median", "q05", "q95"))
    M["LyWetBeyond"] = pct(b["share_wetted_deeper_than_bucket_layer"], 0)
    M["LyOutflow"], M["LyBucketOverflow"] = pct(b["share_with_outflow_from_column"]), pct(b["share_bucket_overflow"], 0)
    M["LyOneLayerError"] = "$10^{-14}$"
    assert max(v["one_layer_check_max_relative_error"] for v in L["levels"].values()) < 1e-14
    M["LyVariantRuns"] = n(next(iter(L["variants"].values()))["draws"])
    M["LyVariants"] = n(len(L["variants"]))
    # ---- direction of the moisture response
    t = J("regime_test/regime_test.json")
    P = t["predictors"]
    M["RdPairs"], M["RdSoils"] = n(t["pairs"]), n(t["soils"])
    M["RdIncrease"], M["RdDecrease"] = n(t["observed_increase"]), n(t["observed_decrease"])
    for key, tag in (("model_reference", "Model"), ("model_majority", "Majority"), ("wetter_higher", "Wetter"), ("wetter_lower", "Diffusion"),
                     ("held_study_threshold", "Held")):
        M[f"Rd{tag}Correct"], M[f"Rd{tag}Pct"] = n(P[key]["correct"]), pct(P[key]["accuracy"], 0)
        M[f"Rd{tag}Decreases"] = n(P[key]["decreases_correct"])
        M[f"Rd{tag}Low"], M[f"Rd{tag}High"] = (pct(x, 0) for x in P[key]["soil_bootstrap_95"])
        M[f"Rd{tag}Balanced"] = pct(P[key]["study_balanced_accuracy"], 1)
    for st, tag in (("temperate", "Temperate"), ("sonoran", "Sonoran"), ("namib", "Namib")):
        M[f"Rd{tag}Pairs"] = n(t["by_study"][st]["pairs"])
        M[f"Rd{tag}Increase"] = n(t["by_study"][st]["observed_increase"])
        M[f"Rd{tag}Model"] = n(round(P["model_reference"]["by_study"][st] * t["by_study"][st]["pairs"]))
        M[f"Rd{tag}Wetter"] = n(round(P["wetter_higher"]["by_study"][st] * t["by_study"][st]["pairs"]))
    M["RdSonoranWfpsLow"], M["RdSonoranWfpsHigh"] = (f(x, 0) for x in t["by_study"]["sonoran"]["wfps_range_pct"])
    M["RdDrawLow"], M["RdDrawMed"], M["RdDrawHigh"] = (pct(t["draw_accuracy"][x], 0) for x in ("q05", "median", "q95"))
    M["RdDraws"] = n(t["n_draws"])
    for bd, tag in (("1.2", "Light"), ("1.8", "Dense")):
        M[f"RdMajority{tag}"] = n(t["by_bulk_density"][bd]["model_majority"]["correct"])
        M[f"RdModel{tag}"] = n(t["by_bulk_density"][bd]["model_reference"]["correct"])
    # ---- flat benchmark
    B = J("flat_benchmark/benchmark.json")
    s = B["summary"]
    M["FbRequests"], M["FbSemantic"], M["FbNumeric"] = n(s["erroneous_requests"]), n(s["semantic"]), n(s["numeric"])
    M["FbFormalStopped"] = n(s["formal_stopped"])
    M["FbFormalRejected"], M["FbFormalRefused"], M["FbFormalQualified"] = n(s["formal_rejected"]), n(s["formal_refused"]), n(s["formal_qualified"])
    M["FbFlatComputed"], M["FbFlatError"] = n(s["semantic_flat_computed"]), n(s["semantic_flat_error"])
    M["FbNumericBoth"] = n(min(s["numeric_formal_stopped"], s["numeric_flat_error"]))
    M["FbKnownCorrect"], M["FbKnownWrong"] = n(s["flat_computed_with_known_correct_value"]), n(s["flat_computed_differs_from_correct"])
    M["FbEqualRuns"] = n(B["equality"]["runs"])
    assert B["equality"]["max_relative_difference"] < 1e-12
    M["FbEqualTol"] = "$10^{-12}$"
    M["FbValid"], M["FbValidAgree"] = n(len(B["valid_requests"])), n(B["valid_agree"])
    # ---- gate stability
    g = J("gate_stability/gate_stability.json")
    dt, sc, ct = g["depth_total"], g["score"], g["catalogue_total"]
    M["GsOpenShallow"], M["GsOpenBoth"] = n(dt["open_shallow"]), n(dt["open_shallow_and_full"])
    M["GsReadsShallow"], M["GsReadsOpened"], M["GsReadsStay"] = n(dt["reads_alone_shallow"]), n(dt["reads_alone_shallow_open_full"]), n(dt["reads_alone_both"])
    M["GsBaseRate"] = pct(sc["base_rate"], 0)
    M["GsAuc"], M["GsAucLow"], M["GsAucHigh"] = f(sc["auc"], 2), f(sc["auc_site_bootstrap_95"][0], 2), f(sc["auc_site_bootstrap_95"][1], 2)
    M["GsBrier"], M["GsBrierBase"] = f(sc["brier"], 3), f(sc["brier_base_rate"], 3)
    M["GsSkill"], M["GsSkillLow"], M["GsSkillHigh"] = sg(sc["brier_skill"], 2), sg(sc["brier_skill_site_bootstrap_95"][0], 2), sg(sc["brier_skill_site_bootstrap_95"][1], 2)
    M["GsSlope"] = f(sc["calibration_slope"], 2)
    M["GsSites"] = n(sc["sites"])
    for i, tag in enumerate(("One", "Two", "Three")):
        M[f"GsBin{tag}Pred"], M[f"GsBin{tag}Obs"] = pct(sc["calibration_bins"][i]["mean_predicted"], 0), pct(sc["calibration_bins"][i]["observed_share"], 0)
    M["GsAucCandidate"], M["GsAucCo"] = f(sc["by_gate"]["candidate"]["auc"], 2), f(sc["by_gate"]["co"]["auc"], 2)
    M["GsOpenedShare"] = f(sc["median_full_share_pct_of_opened"], 2)
    M["GsCatGates"], M["GsCatUnchanged"] = n(ct["gates"]), n(ct["unchanged"])
    M["GsCatReadsBefore"], M["GsCatReadsOpened"], M["GsCatLost"] = n(ct["reads_alone_before"]), n(ct["reads_alone_opened"]), n(ct["lost"])
    return M


def layered_rows() -> str:
    L = J("layered/layered.json")
    rows = []
    for name, (tag, label) in LEVELS.items():
        v, r = L["levels"][name], L["variant_range"][name]
        rows.append(f"{label} & {pct(v['bucket_increase'])} & {pct(v['layered_increase'])} & {pct(r['min'])}--{pct(r['max'])} & "
                    f"{pct(v['same_sign'])} & {sg(v['bucket_median_change_pct'])} & {sg(v['layered_median_change_pct'])}\\\\")
    head = ("\\begin{tabular}{@{}lrrrrrr@{}}\n\\toprule\n"
            " & \\multicolumn{3}{c}{Runs with increase (\\%)} & Same sign & \\multicolumn{2}{c}{Median change (\\%)}\\\\\n"
            "Action & mixed layer & column & column variants & (\\%) & mixed layer & column\\\\\\midrule\n")
    return head + "\n".join(rows) + "\n\\bottomrule\n\\end{tabular}\n"


def benchmark_rows() -> str:
    B = J("flat_benchmark/benchmark.json")
    word = {"rejected": "rejected", "refused": "refused with reason", "qualified": "deduced value", "computed": "number"}
    flat = {"computed": "number", "error": "error"}
    out, last = [], None
    for c in B["cases"]:
        grp = c["group"].capitalize() if c["group"] != last else ""
        last = c["group"]
        mistake = c["mistake"][0].upper() + c["mistake"][1:]
        out.append(f"{grp} & {mistake} & {word[c['formal']['outcome']]} & {flat[c['flat']['outcome']]}\\\\")
    head = ("\\begin{tabular}{@{}lp{0.52\\textwidth}ll@{}}\n\\toprule\n"
            "Group & Request & Model & Flat implementation\\\\\\midrule\n")
    return head + "\n".join(out) + "\n\\bottomrule\n\\end{tabular}\n"


def expectations() -> dict[str, str]:
    """{macro name: printed value}, recomputed from the committed outputs."""
    return values()


def main():
    M = values()
    TABLES.mkdir(parents=True, exist_ok=True)
    (TABLES / "v10_extension_numbers.tex").write_text(
        "% Generated by reproducibility/v10/extensions/numbers.py from reviews/v10/; do not edit.\n"
        + "".join(f"\\newcommand{{\\{k}}}{{{M[k]}}}\n" for k in sorted(M)))
    (TABLES / "v10_layered.tex").write_text(layered_rows())
    (TABLES / "v10_flat_benchmark.tex").write_text(benchmark_rows())
    print(f"{len(M)} macros")


if __name__ == "__main__":
    main()
