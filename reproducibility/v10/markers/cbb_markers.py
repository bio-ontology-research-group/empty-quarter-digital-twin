#!/usr/bin/env python3
"""Carbon-fixation carriers under the marker-gene definition of the ecology study (rbcL and prk, K01601 and K00855)
beside the module-based class of the model (every requirement of KEGG M00165), on the same genomes and libraries.

Reads the bundled source snapshot and data/v03 evidence tables; writes reviews/v10/markers/cbb_markers.json.
Usage: cbb_markers.py"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
OUT = ROOT / "reviews/v10/markers/cbb_markers.json"
SRC = ROOT / "data/sources"
COMP = {"Deep": "shallow_subsurface", "Surface": "surface", "PlantRoot": "root_adjacent"}
ECOLOGY_EXCLUDED = ("F45PRr3",)          # no read-depth metadata; the ecology cohort is the 545 other core libraries
AUXILIARY_SITES = (62, 64)


def cluster_ci(frame, rng, draws=4000):
    sums = frame.groupby("site")["difference"].sum().to_numpy()
    counts = frame.groupby("site").size().to_numpy()
    idx = rng.integers(0, len(sums), (draws, len(sums)))
    means = sums[idx].sum(axis=1) / counts[idx].sum(axis=1)
    return [float(x) for x in np.quantile(means, [.025, .975])]


def contrast(panel, endpoint, a, b):
    g = panel.groupby(["site", "trip_num", "compartment"])[endpoint].mean().unstack()
    p = g[[a, b]].dropna().reset_index()
    p["difference"] = 100 * (p[a] - p[b])
    lo, hi = cluster_ci(p, np.random.default_rng(42))
    return {"matched_site_campaigns": int(len(p)), "sites": int(p.site.nunique()),
            "mean_difference_percentage_points": float(p.difference.mean()), "site_bootstrap_95": [lo, hi]}


def main():
    mag = pd.read_csv(ROOT / "data/v03/mag_evidence.tsv", sep="\t")
    panel = pd.read_csv(ROOT / "data/v03/sample_evidence.tsv", sep="\t")
    raw = pd.read_csv(SRC / "rep_ko_v2.tsv.gz", sep="\t", names=["rep", "kos"], keep_default_na=False)
    kos = raw.set_index("rep").kos.map(lambda s: set(s.split(",")))
    marker = kos.map(lambda s: "K01601" in s and "K00855" in s).reindex(mag.rep).fillna(False).to_numpy()
    mag["cbb_marker"] = marker
    mag["h2_cbb_marker"] = mag.cbb_marker & mag.h2_carrier_union
    module = mag.cbb_all_steps_detected.to_numpy()
    cover = pd.read_csv(SRC / "coverm_rep_abundance_long.tsv.gz", sep="\t", names=["sample", "rep", "pct"])
    cover = cover[cover.rep.ne("unmapped") & cover.pct.notna()].merge(
        mag[["rep", "cbb_marker", "h2_cbb_marker", "domain"]], on="rep", how="left", validate="many_to_one")
    total = cover.groupby("sample").pct.sum()
    bact = cover.pct.where(cover.domain.eq("Bacteria"), 0).groupby(cover["sample"]).sum()
    for col in ("cbb_marker", "h2_cbb_marker"):
        v = cover.pct.where(cover[col], 0).groupby(cover["sample"]).sum()
        panel[col + "_share_mapped"] = panel["sample"].map(v / total.replace(0, np.nan))
    vb = cover.pct.where(cover.cbb_marker & cover.domain.eq("Bacteria"), 0).groupby(cover["sample"]).sum()
    panel["cbb_marker_share_bacteria"] = panel["sample"].map(vb / bact.replace(0, np.nan))
    mapped = panel[panel.mapped_read_pct.notna() & (panel.mapped_read_pct > 0)].copy()
    eco = mapped[~mapped.site.astype(float).isin(AUXILIARY_SITES) & ~mapped["sample"].isin(ECOLOGY_EXCLUDED)]
    ends = {"module": "cbb_all_steps_detected_share_mapped", "marker": "cbb_marker_share_mapped",
            "module_candidates": "h2_cbb_all_steps_share_mapped", "marker_candidates": "h2_cbb_marker_share_mapped",
            "marker_bacteria": "cbb_marker_share_bacteria"}
    res = {
        "definition": {"marker": "K01601 and K00855 (rbcL and prk), ecology study", "module": "all requirements of KEGG M00165"},
        "mags": {"marker": int(marker.sum()), "module": int(module.sum()), "module_and_marker": int((marker & module).sum()),
                 "module_without_marker": int((module & ~marker).sum()),
                 "rbcl_with_either_prk_ko": int(mag.rbcl_prk_detected.sum()),
                 "marker_candidates": int(mag.h2_cbb_marker.sum()), "module_candidates": int(mag.h2_cbb_all_steps.sum()),
                 "module_candidates_in_marker_candidates": int((mag.h2_cbb_all_steps & mag.h2_cbb_marker).sum())},
        "libraries": {"mapped": int(len(mapped)), "ecology_cohort": int(len(eco))},
        "median_share_pct": {k: {COMP[c]: float(100 * mapped.loc[mapped.compartment.eq(c), e].median()) for c in COMP}
                             for k, e in ends.items()},
        "spearman_module_marker": float(mapped[[ends["module"], ends["marker"]]].corr(method="spearman").iloc[0, 1]),
        "contrasts": {}, "contrasts_ecology_cohort": {}, "gates": {}}
    for k, e in ends.items():
        res["contrasts"][k] = {"subsurface_minus_root": contrast(mapped, e, "Deep", "PlantRoot"),
                               "subsurface_minus_surface": contrast(mapped, e, "Deep", "Surface")}
        res["contrasts_ecology_cohort"][k] = {"subsurface_minus_root": contrast(eco, e, "Deep", "PlantRoot"),
                                              "subsurface_minus_surface": contrast(eco, e, "Deep", "Surface")}
    for k in ("module_candidates", "marker_candidates"):
        share, ge = mapped[ends[k]], mapped.total_h2_marker_ge
        res["gates"][k] = {"open": int((share > 0).sum()), "detected_in_reads_alone": int(((share == 0) & (ge > 0)).sum()),
                           "closed": int(((share == 0) & ~(ge > 0)).sum()),
                           "detected_in_reads_alone_by_compartment": {
                               COMP[c]: int(((share == 0) & (ge > 0) & mapped.compartment.eq(c)).sum()) for c in COMP}}
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(res, indent=1, sort_keys=True) + "\n")
    print(json.dumps(res, indent=1, sort_keys=True))


if __name__ == "__main__":
    main()
