"""Candidate quality gates (v0.9, design D5): sensitivity of the carbon-fixation candidate counts and downstream numbers.

The default candidate classes stay the KEGG M00165 definitions entailed by the reasoner (232 CBB-complete MAGs, 136 with
an H2 marker, 100 of those with completeness >= 90 % and contamination < 5 %, 34 dual H2/CO). Optional gates, from
data/sources/cbb_candidates/cbb_candidate_evidence.tsv:

* gunc_pass: GUNC status 'pass' (unscored representatives excluded);
* gunc_not_fail: GUNC 'pass' or unscored;
* bona_fide_rubisco: form I or II RuBisCO with the complete catalytic residue set plus PRK (lower bound); the upper
  bound also admits representatives with at least one RuBisCO protein left unresolved (mostly truncated gene models);
* strict: gunc_pass and bona_fide_rubisco (lower) / gunc_pass and (bona fide or unresolved) (upper).

Downstream numbers per gate: samples whose gated candidate class has no mapped member (their candidate gate becomes
'unresolved' because every sample has H2 marker reads, so the carbon bound becomes [0, bound]), and the visit-matched
shallow-subsurface minus root-adjacent contrast of the mapped candidate share (site bootstrap, as reported for v0.8).
Usage: uv run python reproducibility/v09/candidate_gates.py
"""
from __future__ import annotations

import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from eq_biodt.v03.evidence import source_directory  # noqa: E402

TABLE = ROOT / "data/sources/cbb_candidates/cbb_candidate_evidence.tsv"
OUT_JSON = ROOT / "reviews/v09/candidate_gates.json"
OUT_TEX = ROOT / "paper/tables/v09_candidate_gates.tex"
SETS = {"232": "in_232", "136": "in_136", "100": "in_100", "34": "in_34"}
SET_LABELS = {"232": "CBB complete", "136": "H$_2$ carrier + CBB", "100": "H$_2$ + CBB, $\\geq$90/$<$5",
              "34": "H$_2$ + CO + CBB"}
GATE_LABELS = {"none": "No gate (KEGG module, default)", "gunc_not_fail": "GUNC pass or unscored",
               "gunc_pass": "GUNC pass", "bona_fide_rubisco": "Bona fide RuBisCO (I/II) + PRK",
               "strict": "GUNC pass + bona fide RuBisCO + PRK"}


def _sig(x):
    if isinstance(x, float):
        return float(f"{x:.6g}")
    if isinstance(x, dict):
        return {k: _sig(v) for k, v in x.items()}
    if isinstance(x, list):
        return [_sig(v) for v in x]
    return x


def gates(t: pd.DataFrame) -> dict[str, tuple[pd.Series, pd.Series]]:
    """gate -> (lower-bound membership, upper-bound membership) over the candidate rows."""
    unresolved = t.n_unresolved_proteins.gt(0)
    bona = t.has_bona_fide_rubisco.astype(bool) & t.has_prk.astype(bool)
    bona_up = (t.has_bona_fide_rubisco.astype(bool) | unresolved) & t.has_prk.astype(bool)
    gp = t.gunc_status.eq("pass")
    nf = ~t.gunc_status.eq("fail")
    allt = pd.Series(True, index=t.index)
    return {"none": (allt, allt), "gunc_not_fail": (nf, nf), "gunc_pass": (gp, gp),
            "bona_fide_rubisco": (bona, bona_up), "strict": (gp & bona, gp & bona_up)}


def _mapping() -> pd.DataFrame:
    src = source_directory()
    entry = json.loads((src / "manifest.json").read_text())["sources"]["read_mapping"]
    cover = pd.read_csv(src / entry["file"], sep="\t", names=["sample", "rep", "pct"])
    bad = cover.loc[cover.pct.isna(), "sample"].unique()
    return cover.loc[~cover["sample"].isin(bad) & cover.rep.ne("unmapped")]


def shares(cover: pd.DataFrame, members: set[str]) -> pd.Series:
    total = cover.groupby("sample").pct.sum()
    return cover.pct.where(cover.rep.isin(members), 0.).groupby(cover["sample"]).sum() / total.replace(0, np.nan)


def contrast(share: pd.Series, panel: pd.DataFrame, a="Deep", b="PlantRoot", boot=2000, seed=42) -> dict:
    df = panel.set_index("sample").join(share.rename("q"), how="inner").dropna(subset=["q"])
    g = df.groupby(["site", "trip_num", "compartment"]).q.mean().unstack("compartment")
    d = (g[a] - g[b]).dropna() * 100
    sites = d.index.get_level_values(0)
    us = np.unique(sites)
    rng = np.random.default_rng(seed)
    bs = [np.concatenate([d[sites == u].values for u in rng.choice(us, len(us))]).mean() for _ in range(boot)]
    lo, hi = np.percentile(bs, [2.5, 97.5])
    return {"mean_pp": float(d.mean()), "ci95_pp": [float(lo), float(hi)], "visits": int(len(d)), "sites": int(len(us))}


def build() -> dict:
    t = pd.read_csv(TABLE, sep="\t")
    for c in SETS.values():
        t[c] = t[c].astype(bool)
    cover = _mapping()
    panel = pd.read_csv(ROOT / "data/v03/sample_evidence.tsv", sep="\t", usecols=["sample", "site", "compartment", "trip_num"])
    panel = panel.loc[panel["sample"].isin(cover["sample"].unique())]
    out = {"default_definition": "KEGG M00165 (11 steps) entailed by the reasoner; unchanged", "gates": {}}
    for gname, (lo_m, hi_m) in gates(t).items():
        rec = {"label": GATE_LABELS[gname], "counts_lower": {}, "counts_upper": {}}
        for k, col in SETS.items():
            rec["counts_lower"][k] = int((t[col] & lo_m).sum())
            rec["counts_upper"][k] = int((t[col] & hi_m).sum())
        for bound, m in (("lower", lo_m), ("upper", hi_m)):
            cbb = set(t.loc[t.in_232 & m, "mag_id"])
            cand = set(t.loc[t.in_136 & m, "mag_id"])
            q_cbb, q_cand = shares(cover, cbb), shares(cover, cand)
            q_cand = q_cand.loc[q_cand.index.isin(panel["sample"])]
            rec[f"downstream_{bound}"] = {
                "samples_with_mapped_candidate": int((q_cand > 0).sum()),
                "samples_candidate_gate_unresolved": int((q_cand <= 0).sum()),
                "median_candidate_share_pct": float(100 * q_cand.median()),
                "contrast_cbb_share_shallow_subsurface_minus_root_adjacent": contrast(q_cbb, panel),
                "contrast_candidate_share_shallow_subsurface_minus_root_adjacent": contrast(q_cand, panel),
            }
            if gname in ("none", "gunc_not_fail", "gunc_pass"):
                break                                     # no bound for these gates
        out["gates"][gname] = rec
    out["carbon_bound_note"] = ("Under gate coupling the knallgas carbon bound of a sample depends on its H2 uptake, not on the "
                                "candidate share; a gate changes the bound of a sample only by moving its candidate class from "
                                "open to unresolved, which turns the bound into the interval [0, bound].")
    return _sig(out)


def write_tex(doc: dict) -> str:
    lines = [r"% Generated by reproducibility/v09/candidate_gates.py; do not edit.",
             r"\begin{tabular}{lrrrrrr}", r"\toprule",
             r"Gate & " + " & ".join(SET_LABELS[k] for k in SETS) + r" & Unresolved samples & Contrast (pp) \\", r"\midrule"]
    for g, rec in doc["gates"].items():
        lo, hi = rec["counts_lower"], rec["counts_upper"]
        cells = [f"{lo[k]}" if lo[k] == hi[k] else f"{lo[k]}--{hi[k]}" for k in SETS]
        d = rec["downstream_lower"]
        c = d["contrast_cbb_share_shallow_subsurface_minus_root_adjacent"]
        lines.append(f"{rec['label']} & " + " & ".join(cells) +
                     f" & {d['samples_candidate_gate_unresolved']} & {c['mean_pp']:.2f} [{c['ci95_pp'][0]:.2f}, {c['ci95_pp'][1]:.2f}] \\\\")
    lines += [r"\bottomrule", r"\end{tabular}", ""]
    return "\n".join(lines)


def main() -> int:
    doc = build()
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(doc, indent=2, sort_keys=True) + "\n")
    OUT_TEX.write_text(write_tex(doc))
    print(json.dumps({g: (r["counts_lower"], r["counts_upper"]) for g, r in doc["gates"].items()}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
