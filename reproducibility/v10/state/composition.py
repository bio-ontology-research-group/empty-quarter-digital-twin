#!/usr/bin/env python3
"""Compositionality check (worklist item 13): Spearman correlation between carrier share and mapped read share,
per campaign and pooled, under the hold-out mapping (catalogue C5) and the primary mapping product, with a
site-bootstrap 95 % interval per campaign.
Output: reviews/v10/state/composition.json
"""
from __future__ import annotations

import numpy as np
from scipy.stats import spearmanr

from common import B_SITE, SEEDS, holdout_endpoints, interval, primary_shares, resampler, write_json

COLS = ("h2", "cbb", "h2cbb", "co")


def main():
    data = {"holdout": holdout_endpoints(5), "primary": primary_shares()[0]}
    res = {"definition": __doc__.split("Output:")[0].strip(), "seed": SEEDS["composition"], "bootstrap": {"site": B_SITE // 5}, "mappings": {}}
    for name, E in data.items():
        out = {}
        for col in COLS:
            r = {"pooled": float(E[col].corr(E.mapped, method="spearman"))}
            for t in (1, 2, 3, 4, 5):
                d = E[E.trip == t]
                draw = resampler(d.site.to_numpy(), np.random.default_rng(SEEDS["composition"] + t))
                x, y = d[col].to_numpy(), d.mapped.to_numpy()
                bs = []
                for _ in range(B_SITE // 5):
                    i = draw()
                    bs.append(float(spearmanr(x[i], y[i]).statistic))
                r[f"campaign_{t}"] = {"rho": float(d[col].corr(d.mapped, method="spearman")), "libraries": int(len(d)), "site_interval": interval(bs)}
            r["range"] = [min(r[f"campaign_{t}"]["rho"] for t in range(1, 6)), max(r[f"campaign_{t}"]["rho"] for t in range(1, 6))]
            out[col] = r
        res["mappings"][name] = out
    p = write_json("composition.json", res)
    print(p)


if __name__ == "__main__":
    main()
