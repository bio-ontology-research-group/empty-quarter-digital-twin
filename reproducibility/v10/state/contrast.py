#!/usr/bin/env python3
"""Compartment contrast with equal-site weighting and spatial blocks (worklist item 14).

Shallow subsurface minus root-adjacent share of mapped reads (percentage points) within site visits that have both
compartments (primary mapping product; each compartment of a visit is the mean of its libraries), for CBB carriers,
hydrogenase carriers, hydrogenase-plus-CBB carriers and CO carriers.
Estimands: visit-weighted mean of the paired differences (the published estimand) and equal-site mean (mean over
sites of each site's mean difference). Intervals: site bootstrap and spatial block bootstrap (six blocks of
neighbouring sites), 95 % percentile. The published interval is recomputed with its own resampling (5,000 draws,
seed 3) as a check.
Output: reviews/v10/state/contrast.json
"""
from __future__ import annotations

import numpy as np

from common import B_BLOCK, B_SITE, SEEDS, blocks, interval, primary_shares, resampler, write_json

COLS = ("cbb", "h2", "h2cbb", "co")


def main():
    q, excluded = primary_shares()
    blk = blocks()
    res = {"definition": __doc__.split("Output:")[0].strip(), "seed": SEEDS["contrast"], "excluded_libraries": excluded,
           "bootstrap": {"site": B_SITE, "block": B_BLOCK}, "contrasts": {}}
    for col in COLS:
        v = q.groupby(["site", "trip", "compartment"])[col].mean().unstack("compartment")
        d = (v["Deep"] - v["PlantRoot"]).dropna()
        sites = d.index.get_level_values("site").to_numpy()
        x = d.to_numpy()
        us = np.unique(sites)
        site_mean = d.groupby(level="site").mean()
        r ={"visits": int(len(d)), "sites": int(len(us)), "visit_weighted": float(x.mean()), "equal_site": float(site_mean.mean()),
             "sites_positive": int((site_mean > 0).sum()), "blocks": int(len({blk[s] for s in us}))}
        for name, groups, B in (("site", sites, B_SITE), ("block", np.array([blk[s] for s in sites]), B_BLOCK)):
            rng = np.random.default_rng(SEEDS["contrast"] + COLS.index(col) + (0 if name == "site" else 50))
            ug = np.unique(groups)
            members = {g: np.where(groups == g)[0] for g in ug}
            # per-site means for equal-site weighting; block members as site lists
            site_of_group = {g: np.unique(sites[members[g]]) for g in ug}
            vw, es = [], []
            for _ in range(B):
                draw = rng.choice(ug, len(ug))
                i = np.concatenate([members[g] for g in draw])
                vw.append(x[i].mean())
                es.append(np.mean(np.concatenate([site_mean.loc[site_of_group[g]].to_numpy() for g in draw])))
            r[f"visit_weighted_{name}"] = interval(vw)
            r[f"equal_site_{name}"] = interval(es)
        # published resampling (quality_sensitivity.py: seed 3, 5,000 site draws)
        rng = np.random.default_rng(3)
        bs = [np.mean(np.concatenate([d.xs(s, level=0).values for s in rng.choice(us, len(us))])) for _ in range(5000)]
        r["published_resampling"] = interval(bs)
        res["contrasts"][col] = r
    p = write_json("contrast.json", res)
    print(p)


if __name__ == "__main__":
    main()
