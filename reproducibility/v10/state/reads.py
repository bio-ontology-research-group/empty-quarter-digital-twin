#!/usr/bin/env python3
"""Read-level check of the campaign shift (worklist item 10).

Catalogue-independent read markers of data/v03/sample_evidence.tsv (genome equivalents per genome from the 60 %
identity read screen: total hydrogenase markers of groups 1l, 1h and 2a, group 1l alone, form-I coxL) and the mapped
read share of the primary mapping product, compared between campaigns 1-3 and campaigns 4-5 within the same
site x compartment pairs (each pair: mean of its libraries in each period). Carrier shares of the primary mapping
(one fixed catalogue) are added: a shift that is present there is not produced by a catalogue update.
Reported: medians over pairs in each period, the median of the paired ratios (late / early) and of the paired
differences, with site-bootstrap and spatial block-bootstrap 95 % intervals.
Output: reviews/v10/state/reads.json
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from common import B_BLOCK, B_SITE, SEEDS, blocks, interval, panel, primary_shares, resampler, write_json

MARKERS = {"h2_markers_per_genome": "total_h2_marker_ge", "group_1l_per_genome": "hydB_1l",
           "coxL_form1_per_genome": "coxL_formI", "mapped_percent": "mapped_read_pct"}


def main():
    S = panel()
    q, excluded = primary_shares()
    D = S[list(MARKERS.values())].rename(columns={v: k for k, v in MARKERS.items()})
    D = D.join(q[["h2", "co", "cbb"]].rename(columns=lambda c: f"{c}_carrier_share_primary"))
    D = D.join(S[["site", "compartment", "trip"]])
    D = D.drop(index=[s for s in excluded if s in D.index])
    D["period"] = np.where(D.trip <= 3, "early", "late")
    cols = [c for c in D.columns if c not in ("site", "compartment", "trip", "period")]
    P = D.groupby(["site", "compartment", "period"])[cols].mean().unstack("period")
    blk = blocks()
    res = {"definition": __doc__.split("Output:")[0].strip(), "seed": SEEDS["reads"], "excluded_libraries": excluded,
           "bootstrap": {"site": B_SITE, "block": B_BLOCK}, "markers": {}}
    for c in cols:
        x = P[c].dropna()
        e, l = x["early"].to_numpy(), x["late"].to_numpy()
        ok = e > 0
        ratio, diff = l[ok] / e[ok], l - e
        sites = x.index.get_level_values("site").to_numpy()
        r = {"pairs": int(len(x)), "sites": int(len(np.unique(sites))), "median_early": float(np.median(e)),
             "median_late": float(np.median(l)), "pairs_with_zero_early": int((~ok).sum()),
             "median_ratio": float(np.median(ratio)), "median_difference": float(np.median(diff)),
             "pairs_higher_late": int((diff > 0).sum())}
        for name, groups, B in (("site", sites, B_SITE), ("block", np.array([blk[s] for s in sites]), B_BLOCK)):
            draw = resampler(groups, np.random.default_rng(SEEDS["reads"] + cols.index(c)))
            okg = groups[ok]
            draw_r = resampler(okg, np.random.default_rng(SEEDS["reads"] + 100 + cols.index(c)))
            r[f"ratio_{name}"] = interval([np.median(ratio[draw_r()]) for _ in range(B)])
            r[f"difference_{name}"] = interval([np.median(diff[draw()]) for _ in range(B)])
        res["markers"][c] = r
    p = write_json("reads.json", res)
    print(p)


if __name__ == "__main__":
    main()
