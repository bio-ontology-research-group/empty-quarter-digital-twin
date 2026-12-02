#!/usr/bin/env python3
"""Manuscript macros (prefix \\St) and table bodies of the biological-state module, from reviews/v10/state/*.json.

Writes paper/tables/v10_state_numbers.tex (macros), v10_holdout.tex (RMSE of the predictors),
v10_holdout_intervals.tex (intervals of RMSE differences) and v10_holdout_variance.tex (variance partition: per factor
the R^2 of the factor alone, in parentheses adjusted for its degrees of freedom; last column residual of the full model).
`expectations()` returns {macro name: printed value} recomputed from the committed JSON outputs, for the package's
number checker.
"""
from __future__ import annotations

import json

from common import ENDPOINT_LABEL, ENDPOINTS, OUT, ROOT

TABLES = ROOT / "paper/tables"
E_TAG = {"h2": "Htwo", "cbb": "Cbb", "h2cbb": "HtwoCbb", "co": "Co", "mapped": "Mapped"}
C_TAG = {4: "Four", 5: "Five"}
COMP_WORD = {"Surface": "surface", "Deep": "shallow subsurface", "PlantRoot": "root-adjacent"}


def J(name: str) -> dict:
    return json.loads((OUT / name).read_text())


def f(x, d=1) -> str:
    s = f"{abs(x):,.{d}f}"
    return ("$-$" if x < 0 and float(s.replace(",", "")) != 0 else "") + s


def sg(x, d=1) -> str:
    """signed: explicit plus for positive values"""
    s = f"{abs(x):,.{d}f}"
    if float(s.replace(",", "")) == 0:
        return s
    return ("$-$" if x < 0 else "$+$") + s


def n(x) -> str:
    return f"{int(x):,}"


def pct(x, d=0) -> str:
    return f(100 * x, d)


def macros() -> dict[str, str]:
    M: dict[str, str] = {}
    # ---- 1. replay against compartment means
    ho = J("holdout.json")
    for r in ho["rows"]:
        e, c = E_TAG[r["endpoint"]], C_TAG[r["campaign"]]
        s = r["scores"]
        p = f"StHo{e}{c}"
        M[p + "Visits"] = n(r["visits"])
        M[p + "Sd"] = f(r["observed_sd"])
        M[p + "SiteState"] = f(s["site_state"]["rmse"])
        M[p + "CompMean"] = f(s["compartment_mean_1_3"]["rmse"])
        M[p + "Latest"] = f(s["latest_campaign_mean"]["rmse"])
        M[p + "Floor"] = f(s["target_campaign_mean"]["rmse"])
        M[p + "SiteStateBias"] = f(s["site_state"]["bias"])
        M[p + "FloorExplained"] = pct(s["target_campaign_mean"]["variance_explained"])
        d = r["site_state_minus_compartment_mean"]
        M[p + "SiteDiff"] = f(d["estimate"])
        M[p + "SiteDiffLow"], M[p + "SiteDiffHigh"] = f(d["site"][0]), f(d["site"][1])
        M[p + "SiteDiffBlockLow"], M[p + "SiteDiffBlockHigh"] = f(d["block"][0]), f(d["block"][1])
        if r["campaign"] == 5:
            M[p + "Update"] = f(s["update"]["rmse"])
            M[p + "UpdateBias"] = f(s["update"]["bias"])
            M[p + "UpdateExplained"] = pct(s["update"]["variance_explained"])
            M[p + "CompMeanLate"] = f(s["compartment_mean_1_4"]["rmse"])
            for key, tag in (("update_minus_compartment_mean", "UpdDiff"), ("update_minus_compartment_mean_1_3", "UpdDiffEarly"),
                             ("update_minus_latest_campaign_mean", "UpdDiffLatest")):
                d = r[key]
                M[p + tag] = f(d["estimate"])
                M[p + tag + "Low"], M[p + tag + "High"] = f(d["site"][0]), f(d["site"][1])
                M[p + tag + "BlockLow"], M[p + tag + "BlockHigh"] = f(d["block"][0]), f(d["block"][1])
    best = {}
    for r in ho["rows"]:
        for k, v in r["scores"].items():
            if k != "target_campaign_mean":
                best[(r["endpoint"], r["campaign"], k)] = v["variance_explained"]
    M["StHoMaxExplained"] = pct(max(best.values()))
    o = ho["ordering"]
    M["StOrderHeldEndpoints"] = n(sum(o[e]["held_in_both"] for e in ENDPOINTS))
    M["StOrderEndpoints"] = n(len(ENDPOINTS))
    for e in ENDPOINTS:
        M[f"StOrder{E_TAG[e]}"] = " $>$ ".join(COMP_WORD[c] for c in o[e]["campaigns_1_3"])
        M[f"StOrder{E_TAG[e]}Held"] = "yes" if o[e]["held_in_both"] else "no"
    # ---- 2. read-level check
    rd = J("reads.json")["markers"]
    for key, tag in (("h2_markers_per_genome", "Htwo"), ("group_1l_per_genome", "OneL"), ("coxL_form1_per_genome", "CoxL")):
        x = rd[key]
        M[f"StRead{tag}Early"], M[f"StRead{tag}Late"] = f(x["median_early"], 2 if tag != "CoxL" else 3), f(x["median_late"], 2 if tag != "CoxL" else 3)
        M[f"StRead{tag}Ratio"] = f(x["median_ratio"], 2)
        M[f"StRead{tag}RatioLow"], M[f"StRead{tag}RatioHigh"] = f(x["ratio_site"][0], 2), f(x["ratio_site"][1], 2)
        M[f"StRead{tag}RatioBlockLow"], M[f"StRead{tag}RatioBlockHigh"] = f(x["ratio_block"][0], 2), f(x["ratio_block"][1], 2)
        M[f"StRead{tag}Higher"] = n(x["pairs_higher_late"])
    x = rd["mapped_percent"]
    M["StReadMappedEarly"], M["StReadMappedLate"] = f(x["median_early"]), f(x["median_late"])
    M["StReadMappedDiff"] = f(x["median_difference"])
    M["StReadMappedDiffLow"], M["StReadMappedDiffHigh"] = f(x["difference_site"][0]), f(x["difference_site"][1])
    M["StReadMappedDiffBlockLow"], M["StReadMappedDiffBlockHigh"] = f(x["difference_block"][0]), f(x["difference_block"][1])
    x = rd["h2_carrier_share_primary"]
    M["StReadShareEarly"], M["StReadShareLate"] = f(x["median_early"]), f(x["median_late"])
    M["StReadShareRatio"] = f(x["median_ratio"], 2)
    M["StReadShareRatioLow"], M["StReadShareRatioHigh"] = f(x["ratio_site"][0], 2), f(x["ratio_site"][1], 2)
    M["StReadPairs"], M["StReadSites"] = n(rd["h2_markers_per_genome"]["pairs"]), n(rd["h2_markers_per_genome"]["sites"])
    # ---- 3. gates under two mappings
    g = J("gates.json")["gates"]
    for gate, tag in (("co", "Co"), ("h2", "Htwo"), ("candidate", "Cand")):
        for m, mt in (("primary", "Primary"), ("holdout", "Holdout")):
            x = g[gate][m]
            p = f"StGate{tag}{mt}"
            M[p + "Libraries"] = n(x["libraries"])
            M[p + "Open"], M[p + "Unresolved"], M[p + "Closed"] = n(x["open"]), n(x["unresolved"]), n(x["closed"])
            M[p + "NoCarrier"] = n(x["without_carrier_genome"])
            M[p + "WithReads"] = n(x["without_carrier_with_marker_reads"])
            if gate == "co":
                M[p + "ReadMedian"] = f(x["marker_median_without_carrier"], 3) if x["marker_median_without_carrier"] is not None else "--"
                M[p + "ReadMedianAll"] = f(x["marker_median_all_libraries"], 3)
                if x["marker_range_without_carrier"]:
                    M[p + "ReadMin"], M[p + "ReadMax"] = f(x["marker_range_without_carrier"][0], 3), f(x["marker_range_without_carrier"][1], 3)
        M[f"StGate{tag}Overlap"] = n(g[gate]["overlap"]["both_without_carrier"])
        for c in (4, 5):
            u = g[gate]["campaign_updates"][f"campaign_{c}"]
            M[f"StGate{tag}Opened{C_TAG[c]}"] = n(len(u["opened"]))
            M[f"StGate{tag}Closed{C_TAG[c]}"] = n(len(u["closed"]))
    # ---- 5. compositionality
    cp = J("composition.json")["mappings"]
    for m, mt in (("holdout", "Holdout"), ("primary", "Primary")):
        lo, hi = cp[m]["h2"]["range"]
        M[f"StCompoRho{mt}Low"], M[f"StCompoRho{mt}High"] = f(lo, 2), f(hi, 2)
    # ---- 6. compartment contrast
    ct = J("contrast.json")["contrasts"]
    for col, tag in (("cbb", "Cbb"), ("h2", "Htwo"), ("h2cbb", "HtwoCbb")):
        x = ct[col]
        p = f"StContrast{tag}"
        M[p] = f(x["visit_weighted"], 2)
        M[p + "Low"], M[p + "High"] = f(x["visit_weighted_site"][0], 2), f(x["visit_weighted_site"][1], 2)
        M[p + "BlockLow"], M[p + "BlockHigh"] = f(x["visit_weighted_block"][0], 2), f(x["visit_weighted_block"][1], 2)
        M[p + "EqualSite"] = f(x["equal_site"], 2)
        M[p + "EqualSiteLow"], M[p + "EqualSiteHigh"] = f(x["equal_site_site"][0], 2), f(x["equal_site_site"][1], 2)
        M[p + "EqualSiteBlockLow"], M[p + "EqualSiteBlockHigh"] = f(x["equal_site_block"][0], 2), f(x["equal_site_block"][1], 2)
        M[p + "Visits"], M[p + "Sites"], M[p + "SitesPositive"] = n(x["visits"]), n(x["sites"]), n(x["sites_positive"])
    # ---- 7. variance partition
    va = J("variance.json")["responses"]
    for col, tag in (("h2", "Htwo"), ("cbb", "Cbb"), ("co", "Co"), ("total_h2_marker_ge", "ReadHtwo"), ("coxL_formI", "ReadCoxL")):
        x = va[col]["raw"]
        for fac, ft in (("compartment", "Compartment"), ("site", "Site"), ("campaign", "Campaign")):
            M[f"StVar{tag}{ft}"] = pct(x[fac]["alone"], 1)
            M[f"StVar{tag}{ft}Unique"] = pct(x[fac]["unique"], 1)
            M[f"StVar{tag}{ft}Adjusted"] = pct(x[fac]["alone_adjusted"], 1)
        M[f"StVar{tag}Residual"] = pct(x["residual"], 1)
    M["StVarLibraries"] = n(va["h2"]["libraries"])
    # ---- 4. ablation and quality cohort
    qs = J("quality_summary.json")
    M["StAblationLibraries"] = n(qs["ablation_samples"])
    M["StAblationSignChanges"] = n(sum(qs["ablation_sign_changes"].values()))
    M["StLibrariesWithComposition"] = n(qs["libraries_with_composition"])
    return M


def holdout_rows() -> str:
    ho = J("holdout.json")
    rows = []
    for e in ENDPOINTS:
        for r in (x for x in ho["rows"] if x["endpoint"] == e):
            s = r["scores"]
            up = f(s["update"]["rmse"]) if "update" in s else "--"
            late = f(s["compartment_mean_1_4"]["rmse"]) if "compartment_mean_1_4" in s else "--"
            head = ENDPOINT_LABEL[e] if r["campaign"] == 4 else ""
            rows.append(f"{head} & {r['campaign']} & {r['visits']} & {f(r['observed_sd'])} & {f(s['site_state']['rmse'])} & {up} & "
                        f"{f(s['compartment_mean_1_3']['rmse'])} & {late} & {f(s['latest_campaign_mean']['rmse'])} & "
                        f"{f(s['target_campaign_mean']['rmse'])} \\\\")
    return "\n".join(rows) + "\n"


def interval_rows() -> str:
    ho = J("holdout.json")
    rows = []

    def iv(d, k):
        return f"{f(d[k][0])} to {f(d[k][1])}"
    for e in ENDPOINTS:
        for r in (x for x in ho["rows"] if x["endpoint"] == e):
            a = r["site_state_minus_compartment_mean"]
            b = r.get("update_minus_compartment_mean")
            head = ENDPOINT_LABEL[e] if r["campaign"] == 4 else ""
            rows.append(f"{head} & {r['campaign']} & {sg(a['estimate'])} & {iv(a, 'site')} & {iv(a, 'block')} & "
                        + (f"{sg(b['estimate'])} & {iv(b, 'site')} & {iv(b, 'block')}" if b else "-- & -- & --") + " \\\\")
    return "\n".join(rows) + "\n"


def variance_rows() -> str:
    va = J("variance.json")["responses"]
    rows = []
    for col in ("h2", "cbb", "h2cbb", "co", "total_h2_marker_ge", "hydB_1l", "coxL_formI"):
        x = va[col]["raw"]
        label = va[col]["label"]
        label = label[0].upper() + label[1:]
        cells = " & ".join(f"{pct(x[k]['alone'], 1)} ({pct(x[k]['alone_adjusted'], 1)})" for k in ("compartment", "site", "campaign"))
        rows.append(f"{label} & {cells} & {pct(x['residual'], 1)} \\\\")
    return "\n".join(rows) + "\n"


def expectations() -> dict[str, str]:
    """{macro name: printed value}, recomputed from the committed JSON outputs."""
    return macros()


def main():
    M = macros()
    TABLES.mkdir(parents=True, exist_ok=True)
    (TABLES / "v10_state_numbers.tex").write_text(
        "% Generated by reproducibility/v10/state/state_numbers.py from reviews/v10/state/*.json; do not edit.\n"
        + "".join(f"\\newcommand{{\\{k}}}{{{v}}}\n" for k, v in sorted(M.items())))
    (TABLES / "v10_holdout.tex").write_text(holdout_rows())
    (TABLES / "v10_holdout_intervals.tex").write_text(interval_rows())
    (TABLES / "v10_holdout_variance.tex").write_text(variance_rows())
    print(len(M), "macros")


if __name__ == "__main__":
    main()
