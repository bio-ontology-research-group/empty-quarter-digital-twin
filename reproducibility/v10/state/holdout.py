#!/usr/bin/env python3
"""Retrospective replay against plain compartment means (worklist items 09 and 14).

For each endpoint (carrier shares of the hydrogenase, CBB, hydrogenase-plus-CBB and CO classes; mapped read share)
and each held-out campaign, visits (site x compartment) of the held-out campaign are predicted by
  (a) the frozen site state of campaigns 1-3 (catalogue of campaigns 1-3),
  (b) the update: state of campaigns 1-4 (catalogue of campaigns 1-4) with the campaign-4 shift carried forward
      (campaign 5 only; for campaign 4 there is no earlier update),
  (c) the compartment mean of the training campaigns: campaigns 1-3 (the data of a), and for campaign 5 also
      campaigns 1-4 (the data of b),
  (d) the compartment mean of the latest campaign before the target (campaign 3 for 4, campaign 4 for 5),
  (e) the compartment mean of the target campaign itself: not a forecast, the floor of any compartment-level predictor.
Observations are scored under the catalogue that includes the target campaign (campaign 4 under C4, campaign 5 under
C5). Intervals of RMSE differences: site bootstrap and spatial block bootstrap (six blocks of neighbouring sites).
Output: reviews/v10/state/holdout.json
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from common import (B_BLOCK, B_SITE, COMPARTMENTS, ENDPOINTS, SEEDS, blocks, holdout_endpoints, interval, resampler,
                    visits, write_json)
from forecast import check_against_replay, frozen, rmse, shift_update


def comp_mean(train: pd.DataFrame, target: pd.DataFrame, col: str) -> np.ndarray:
    return target.compartment.map(train.groupby("compartment")[col].mean()).to_numpy()


def score(obs, pred) -> dict:
    obs, pred = np.asarray(obs, float), np.asarray(pred, float)
    e = pred - obs
    sst = float(((obs - obs.mean()) ** 2).sum())
    return {"rmse": float(np.sqrt((e ** 2).mean())), "bias": float(e.mean()), "mae": float(np.abs(e).mean()),
            "variance_explained": float(1 - (e ** 2).sum() / sst)}


def diff_intervals(target, obs, pa, pb, seed) -> dict:
    """RMSE(pa) - RMSE(pb): point value, site-bootstrap and block-bootstrap 95 % intervals."""
    blk = blocks()
    out = {"estimate": rmse(obs, pa) - rmse(obs, pb)}
    for name, groups, B in (("site", target.site.to_numpy(), B_SITE),
                            ("block", target.site.map(blk).to_numpy(), B_BLOCK)):
        draw = resampler(groups, np.random.default_rng(seed))
        d = []
        for _ in range(B):
            i = draw()
            d.append(rmse(obs[i], pa[i]) - rmse(obs[i], pb[i]))
        out[name] = interval(d)
    return out


def ordering(means: pd.Series) -> list[str]:
    return [c for c in means.sort_values(ascending=False).index]


def main():
    E = {k: holdout_endpoints(k) for k in (3, 4, 5)}
    V = {k: visits(E[k]) for k in (3, 4, 5)}
    res = {"definition": __doc__.split("Output:")[0].strip(), "seed": SEEDS["holdout"], "bootstrap": {"site": B_SITE, "block": B_BLOCK},
           "replay_check": check_against_replay(V), "rows": [], "ordering": {}, "reviewer_checks": {}}
    for t in (4, 5):
        tg = V[t][V[t].trip == t].reset_index(drop=True)
        tr3 = V[3][V[3].trip.isin((1, 2, 3))]
        tr4 = V[4][V[4].trip.isin((1, 2, 3, 4))]
        latest = V[t - 1][V[t - 1].trip == t - 1]
        for col in ENDPOINTS:
            obs = tg[col].to_numpy()
            P = {"site_state": frozen(V, 3, (1, 2, 3), tg, col), "compartment_mean_1_3": comp_mean(tr3, tg, col),
                 "latest_campaign_mean": comp_mean(latest, tg, col), "target_campaign_mean": comp_mean(tg, tg, col)}
            shift = None
            if t == 5:
                P["update"], shift = shift_update(V, tg, col)
                P["compartment_mean_1_4"] = comp_mean(tr4, tg, col)
            seed = SEEDS["holdout"] + 10 * t + ENDPOINTS.index(col)
            row = {"endpoint": col, "campaign": t, "visits": int(len(tg)), "sites": int(tg.site.nunique()),
                   "observed_mean": float(obs.mean()), "observed_sd": float(obs.std(ddof=1)),
                   "scores": {k: score(obs, p) for k, p in P.items()},
                   "site_state_minus_compartment_mean": diff_intervals(tg, obs, P["site_state"], P["compartment_mean_1_3"], seed)}
            if t == 5:
                row["update_minus_compartment_mean"] = diff_intervals(tg, obs, P["update"], P["compartment_mean_1_4"], seed + 1)
                row["update_minus_compartment_mean_1_3"] = diff_intervals(tg, obs, P["update"], P["compartment_mean_1_3"], seed + 2)
                row["update_minus_latest_campaign_mean"] = diff_intervals(tg, obs, P["update"], P["latest_campaign_mean"], seed + 3)
                row["campaign_shift_logit"] = shift
            res["rows"].append(row)
    # ordering of compartments: training state (campaigns 1-3) against each held-out campaign
    for col in ENDPOINTS:
        tr3 = V[3][V[3].trip.isin((1, 2, 3))]
        ref = ordering(tr3.groupby("compartment")[col].mean())
        o = {"campaigns_1_3": ref}
        for t in (4, 5):
            tg = V[t][V[t].trip == t]
            m = tg.groupby("compartment")[col].mean()
            o[f"campaign_{t}"] = ordering(m)
            o[f"campaign_{t}_means"] = {c: float(m[c]) for c in COMPARTMENTS}
            o[f"campaign_{t}_held"] = ordering(m) == ref
        o["campaigns_1_3_means"] = {c: float(tr3.groupby("compartment")[col].mean()[c]) for c in COMPARTMENTS}
        o["held_in_both"] = bool(o["campaign_4_held"] and o["campaign_5_held"])
        res["ordering"][col] = o
    # reviewer's predictors as stated (compartment mean of campaigns 1-3 taken under the full catalogue C5; the
    # replay's own site bootstrap: 2000 draws, seed 1)
    tg = V[5][V[5].trip == 5].reset_index(drop=True)
    for col in ("h2", "co"):
        obs = tg[col].to_numpy()
        up = shift_update(V, tg, col)[0]
        c5 = comp_mean(V[5][V[5].trip.isin((1, 2, 3))], tg, col)
        rng = np.random.default_rng(1)
        sites = tg.site.unique()
        idx = {s: np.where(tg.site.values == s)[0] for s in sites}
        d = []
        for _ in range(2000):
            i = np.concatenate([idx[s] for s in rng.choice(sites, len(sites))])
            d.append(rmse(obs[i], up[i]) - rmse(obs[i], c5[i]))
        res["reviewer_checks"][col] = {"rmse_compartment_mean_1_3_full_catalogue": rmse(obs, c5),
                                       "rmse_compartment_mean_1_4": rmse(obs, comp_mean(V[4][V[4].trip.isin((1, 2, 3, 4))], tg, col)),
                                       "update_minus_that_mean_site_interval_2000_seed1": interval(d),
                                       "observed_sd_ddof0": float(obs.std()), "visits": int(len(obs))}
    p = write_json("holdout.json", res)
    print(p)


if __name__ == "__main__":
    main()
