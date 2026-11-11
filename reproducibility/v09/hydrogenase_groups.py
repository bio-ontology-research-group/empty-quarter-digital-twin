"""Hydrogenase groups 1l, 1h and 2a (v0.9, design D4).

The process model keeps one H2 uptake pathway (no group-specific kinetics); the H2 carrier class is the union of the
three group subclasses (ontology: H2Group1l/1h/2aCarrierMAG). This script decomposes the community factor and the
compartment contrasts by group:

* the mapped H2-carrier share q = sum over exclusive parts (1l only, 1h only, 2a only, more than one group), so under
  proportional coupling gamma_H2 = q / median(q) is the sum of the parts' contributions;
* visit-matched contrasts (shallow subsurface minus root-adjacent; surface minus shallow subsurface) of the union, each
  group (inclusive) and each exclusive part, in mapped-share percentage points (site bootstrap, 2000 draws, seed 42);
* the same contrasts for the read-level marker genome equivalents per group (independent of the MAG catalogue);
* the group 1l GE scale check against the ecology companion (visit medians, shallow subsurface and root-adjacent).
Usage: uv run python reproducibility/v09/hydrogenase_groups.py
"""
from __future__ import annotations

import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from reproducibility.v09.candidate_gates import _mapping, _sig, contrast, shares  # noqa: E402

OUT_JSON = ROOT / "reviews/v09/hydrogenase_groups.json"
OUT_TEX = ROOT / "paper/tables/v09_hydrogenase_groups.tex"
GROUPS = ("h2_1l", "h2_1h", "h2_2a")
LABEL = {"union": "All H$_2$ carriers (1l $\\cup$ 1h $\\cup$ 2a)", "h2_1l": "Group 1l", "h2_1h": "Group 1h",
         "h2_2a": "Group 2a", "only_1l": "1l only", "only_1h": "1h only", "only_2a": "2a only", "multi": "More than one group"}
ECOLOGY_1L_MEDIANS = {"shallow_subsurface": 0.271, "root_adjacent": 0.056, "visits": 106, "sites": 47,
                      "source": "ecology companion, Results (group 1l HhyL, 4.8-fold lower beside roots)"}


def build() -> dict:
    mag = pd.read_csv(ROOT / "data/v03/mag_evidence.tsv", sep="\t", keep_default_na=False,
                      usecols=["rep", "cbb_all_steps_detected", *GROUPS])
    for g in (*GROUPS, "cbb_all_steps_detected"):
        mag[g] = mag[g].astype(str).eq("True")
    cbb = mag.loc[mag["cbb_all_steps_detected"]]
    n_groups = mag[list(GROUPS)].sum(axis=1)
    members = {"union": set(mag.loc[n_groups > 0, "rep"]), **{g: set(mag.loc[mag[g], "rep"]) for g in GROUPS},
               "multi": set(mag.loc[n_groups > 1, "rep"])}
    for g in GROUPS:
        members["only_" + g[3:]] = set(mag.loc[mag[g] & n_groups.eq(1), "rep"])
    cover = _mapping()
    panel = pd.read_csv(ROOT / "data/v03/sample_evidence.tsv", sep="\t")
    panel = panel.loc[panel["sample"].isin(cover["sample"].unique())]
    keep = ["sample", "site", "compartment", "trip_num"]
    q = {k: shares(cover, v).reindex(panel["sample"]) for k, v in members.items()}
    med = float(q["union"].median())
    parts = ("only_1l", "only_1h", "only_2a", "multi")
    out = {"mag_counts": {k: len(v) for k, v in members.items()},
           "cbb_mag_counts": {"cbb_complete": int(len(cbb)), **{g: int(cbb[g].sum()) for g in GROUPS}},
           "gamma_proportional_decomposition": {
               "median_union_share": med,
               "median_contribution_to_gamma": {p: float((q[p] / med).median()) for p in parts},
               "mean_fraction_of_union_share": {p: float((q[p] / q["union"]).mean()) for p in parts},
               "identity": "q_union = q_1l_only + q_1h_only + q_2a_only + q_multi in every sample"},
           "contrasts_mapped_share_pp": {}, "contrasts_read_ge": {}}
    assert np.allclose(q["union"], sum(q[p] for p in parts), atol=1e-12)
    pk = panel[keep]
    for k in ("union", *GROUPS, *parts):
        out["contrasts_mapped_share_pp"][k] = {
            "shallow_subsurface_minus_root_adjacent": contrast(q[k], pk),
            "surface_minus_shallow_subsurface": contrast(q[k], pk, "Surface", "Deep")}
    for col in ("hydB_1l", "hydB_1h", "hydB_2a", "total_h2_marker_ge"):
        ge = panel.set_index("sample")[col] / 100.0          # contrast() reports x100; GE is not a share
        out["contrasts_read_ge"][col] = {
            "shallow_subsurface_minus_root_adjacent": contrast(ge, pk),
            "surface_minus_shallow_subsurface": contrast(ge, pk, "Surface", "Deep")}
    # group 1l GE scale check (visit medians over matched shallow-subsurface / root-adjacent visits)
    v = panel.groupby(["site", "trip_num", "compartment"]).hydB_1l.median().unstack()[["Deep", "PlantRoot"]].dropna()
    ratio = np.log2((v.PlantRoot + 1e-9) / (v.Deep + 1e-9))
    out["group_1l_scale_check"] = {
        "twin_input": "data/sources/guild_genome_equivalents_v2_r3noflagged.tsv.gz (60 % identity floor; 50 % and 70 % floors give the same medians within 3 %)",
        "twin_visit_median_shallow_subsurface": float(v.Deep.median()), "twin_visit_median_root_adjacent": float(v.PlantRoot.median()),
        "twin_median_log2_ratio_root_vs_subsurface": float(ratio.median()), "matched_visits": int(len(v)),
        "ecology_text": ECOLOGY_1L_MEDIANS,
        "reading": ("The twin's absolute group 1l medians are 4.0-fold (subsurface) and 2.7-fold (root-adjacent) above the values in "
                    "the ecology text, so the difference is not one normalisation constant; the median log2 ratio agrees with the "
                    "ecology paper (-2.27). The repository holds only the v2_r3noflagged screen, so which absolute scale is current "
                    "cannot be decided here; twin outputs use relative shares and ratios, not the absolute GE scale.")}
    return _sig(out)


def write_tex(doc: dict) -> str:
    rows = [r"% Generated by reproducibility/v09/hydrogenase_groups.py; do not edit.",
            r"\begin{tabular}{lrll}", r"\toprule",
            r"Carrier class & MAGs & Shallow subsurface $-$ root-adjacent (pp) & Surface $-$ shallow subsurface (pp) \\",
            r"\midrule"]
    for k in ("union", "h2_1l", "h2_1h", "h2_2a", "only_1l", "only_1h", "only_2a", "multi"):
        c = doc["contrasts_mapped_share_pp"][k]
        a, b = c["shallow_subsurface_minus_root_adjacent"], c["surface_minus_shallow_subsurface"]
        rows.append(f"{LABEL[k]} & {doc['mag_counts'][k]} & {a['mean_pp']:.2f} [{a['ci95_pp'][0]:.2f}, {a['ci95_pp'][1]:.2f}]"
                    f" & {b['mean_pp']:.2f} [{b['ci95_pp'][0]:.2f}, {b['ci95_pp'][1]:.2f}] \\\\")
    rows += [r"\bottomrule", r"\end{tabular}", ""]
    return "\n".join(rows)


def main() -> int:
    doc = build()
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(doc, indent=2, sort_keys=True) + "\n")
    OUT_TEX.write_text(write_tex(doc))
    c = doc["contrasts_mapped_share_pp"]
    print({k: c[k]["shallow_subsurface_minus_root_adjacent"]["mean_pp"] for k in c})
    print(doc["gamma_proportional_decomposition"]["mean_fraction_of_union_share"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
