#!/usr/bin/env python3
"""Capacity gates under two mapping products (worklist item 11).

Three-valued gate of the v0.9 model (src/eq_biodt/v03/community.py, state_of): open when a carrier genome is mapped
(share > 0); closed when no carrier genome is mapped AND the read-level marker is measured and zero; unresolved when no
carrier genome is mapped but marker reads are present. Read markers: form-I coxL for the CO gate, the total
hydrogenase marker (groups 1l, 1h, 2a) for the hydrogenase gate and for the gate of the carbon-fixation candidates
(hydrogenase carrier with a complete CBB cycle).
Mappings: (1) the primary mapping product (all reads, full catalogue); (2) the hold-out mapping (first 10 million read
pairs, full catalogue C5, 10 % covered-fraction rule). Per campaign update: libraries of campaign 4 mapped to the
catalogue of campaigns 1-3 and then 1-4; libraries of campaign 5 mapped to 1-4 and then 1-5.
Output: reviews/v10/state/gates.json
"""
from __future__ import annotations

import json

import numpy as np
import pandas as pd

from common import ROOT, holdout_endpoints, panel, primary_shares, write_json

GATES = {"co": ("co", "coxL_formI"), "h2": ("h2", "total_h2_marker_ge"), "candidate": ("h2cbb", "total_h2_marker_ge")}


def states(share: pd.Series, reads: pd.Series) -> pd.Series:
    r = reads.reindex(share.index)
    st = pd.Series("unresolved", index=share.index)
    st[(share <= 0) & r.notna() & (r == 0)] = "closed"
    st[share > 0] = "open"
    return st


def summary(st: pd.Series, reads: pd.Series, all_reads: pd.Series) -> dict:
    nocar = st.index[st != "open"]
    r = reads.reindex(nocar)
    return {"libraries": int(len(st)), "open": int((st == "open").sum()), "unresolved": int((st == "unresolved").sum()),
            "closed": int((st == "closed").sum()), "without_carrier_genome": int(len(nocar)),
            "without_carrier_with_marker_reads": int((r > 0).sum()),
            "marker_median_without_carrier": float(r.median()) if len(r) else None,
            "marker_range_without_carrier": [float(r.min()), float(r.max())] if len(r) else None,
            "marker_median_all_libraries": float(all_reads.median()),
            "libraries_without_carrier": sorted(nocar.tolist())}


def main():
    S = panel()
    prim, excluded = primary_shares()
    H = {k: holdout_endpoints(k) for k in (3, 4, 5)}
    res = {"definition": __doc__.split("Output:")[0].strip(), "primary_excluded": excluded,
           "holdout_absent": sorted(set(S.index) - set(H[5].index)), "gates": {}}
    v09 = json.loads((ROOT / "reviews/v09/exhibits.json").read_text())["gate_states"]
    V09 = {"co": "COCarrierMAG", "h2": "H2CarrierMAG", "candidate": "H2AutotrophicCandidateMAG"}
    for g, (col, marker) in GATES.items():
        reads = S[marker]
        sp, sh = states(prim[col], reads), states(H[5][col], reads)
        allr_p, allr_h = reads.reindex(sp.index), reads.reindex(sh.index)
        rec = {"read_marker": marker, "primary": summary(sp, reads, allr_p), "holdout": summary(sh, reads, allr_h)}
        a, b = set(rec["primary"]["libraries_without_carrier"]), set(rec["holdout"]["libraries_without_carrier"])
        both = sorted(set(sp.index) & set(sh.index))
        rec["overlap"] = {"both_without_carrier": len(a & b), "primary_only": sorted(a - b), "holdout_only_count": len(b - a),
                          "primary_only_absent_from_holdout": sorted((a - b) - set(sh.index)),
                          "libraries_in_both_mappings": len(both)}
        rec["by_compartment"] = {m: {c: {s: int(((st == s) & (S.compartment.reindex(st.index) == c)).sum()) for s in ("open", "unresolved", "closed")}
                                     for c in ("Surface", "Deep", "PlantRoot")} for m, st in (("primary", sp), ("holdout", sh))}
        rec["v09_package_agrees"] = {"counts": {k: rec["primary"][k] == v09["state_counts"][V09[g]][k] for k in ("open", "unresolved", "closed")},
                                     "unresolved_list": sorted(v09["unresolved_samples"][V09[g]]) == sorted(sp.index[sp == "unresolved"].tolist())}
        # campaign updates of the hold-out mapping
        upd = {}
        for new, old in ((4, 3), (5, 4)):
            a_, b_ = H[old][H[old].trip == new], H[new][H[new].trip == new]
            j = a_.index.intersection(b_.index)
            before, after = states(a_.loc[j, col], reads), states(b_.loc[j, col], reads)
            opened = sorted(j[(before != "open") & (after == "open")].tolist())
            closed = sorted(j[(before == "open") & (after != "open")].tolist())
            upd[f"campaign_{new}"] = {"libraries": int(len(j)), "without_carrier_before": int((before != "open").sum()),
                                      "without_carrier_after": int((after != "open").sum()), "opened": opened, "closed": closed,
                                      "closed_state_before": int((before == "closed").sum()), "closed_state_after": int((after == "closed").sum())}
        rec["campaign_updates"] = upd
        res["gates"][g] = rec
    p = write_json("gates.json", res)
    print(p)


if __name__ == "__main__":
    main()
