"""Site-state model and campaign-shift update of the retrospective replay, as functions.

The code is the model of reproducibility/revision_20261124/holdout_twin.py (one-way random effects per compartment
on the logit scale, shrunken site means, between-campaign variance; update = campaign-level shift of campaign 4
against the state of campaigns 1-3, removed before refitting and added back for campaign 5), copied unchanged so that
it can be imported; `check_against_replay()` confirms that it reproduces the committed replay scores.
"""
from __future__ import annotations

import json

import numpy as np
import pandas as pd

from common import HOLDOUT

EPS = 0.05


def tr(x):
    x = np.clip(np.asarray(x, float), EPS, 100 - EPS)
    return np.log(x / (100 - x))


def inv(z):
    return 100 / (1 + np.exp(-np.asarray(z, float)))


def fit_state(train: pd.DataFrame, col: str) -> dict:
    st = {}
    for c, d in train.groupby("compartment"):
        z = pd.Series(tr(d[col]), index=d.index)
        mu = z.mean()
        g = z.groupby(d.site)
        n = g.size()
        m = g.mean()
        within = ((z - d.site.map(m)) ** 2).sum() / max(1, len(z) - len(m)) if len(z) > len(m) else z.var()
        n0 = (len(z) - (n ** 2).sum() / len(z)) / max(1, len(m) - 1)
        between = max(0., (((m - mu) ** 2) * n).sum() / max(1, len(m) - 1) - within) / max(n0, 1e-9)
        camp = z.groupby(d.trip).mean()
        omega = max(0., camp.var() - within / max(1., z.groupby(d.trip).size().mean())) if len(camp) > 1 else 0.
        st[c] = dict(mu=float(mu), within=float(within), between=float(between), omega=float(omega),
                     site_mean=m.to_dict(), site_n=n.to_dict())
    return st


def predict_state(st: dict, target: pd.DataFrame):
    mu, sd = [], []
    for _, r in target.iterrows():
        s = st.get(r.compartment)
        if s is None:
            mu.append(np.nan)
            sd.append(np.nan)
            continue
        n = s["site_n"].get(r.site, 0)
        if n and s["between"] > 0:
            sh = s["between"] / (s["between"] + s["within"] / n)
            m = s["mu"] + sh * (s["site_mean"][r.site] - s["mu"])
            pv = s["between"] * (1 - sh)
        else:
            m = s["mu"]
            pv = s["between"]
        mu.append(m)
        sd.append(np.sqrt(pv + s["within"] + s["omega"]))
    return np.array(mu), np.array(sd)


def frozen(V: dict, train_k: int, trips, target: pd.DataFrame, col: str) -> np.ndarray:
    """Site state built from campaigns `trips` under catalogue C_train_k."""
    tv = V[train_k][V[train_k].trip.isin(trips)]
    mu, _ = predict_state(fit_state(tv, col), target)
    return inv(mu)


def shift_update(V: dict, target: pd.DataFrame, col: str) -> tuple[np.ndarray, dict]:
    """State of campaigns 1-4 (catalogue C4) with the campaign-4 shift removed and carried forward to campaign 5."""
    tv3 = V[4][V[4].trip.isin((1, 2, 3))]
    t4 = V[4][V[4].trip == 4].reset_index(drop=True)
    mu4, _ = predict_state(fit_state(tv3, col), t4)
    shift = pd.Series(tr(t4[col]) - mu4).groupby(t4.compartment.values).mean()
    adj = V[4][V[4].trip.isin((1, 2, 3, 4))].copy()
    adj[col] = inv(tr(adj[col]) - np.where(adj.trip == 4, adj.compartment.map(shift), 0.))
    mu, _ = predict_state(fit_state(adj, col), target)
    return inv(mu + target.compartment.map(shift).to_numpy()), {c: float(v) for c, v in shift.items()}


def rmse(obs, pred) -> float:
    e = np.asarray(pred, float) - np.asarray(obs, float)
    return float(np.sqrt(np.mean(e ** 2)))


def check_against_replay(V: dict) -> dict:
    """Largest absolute difference between these functions and the committed replay scores (should be ~0)."""
    ref = json.loads((HOLDOUT / "holdout_summary.json").read_text())
    F = {(r["label"], r["endpoint"]): r for r in ref["forecast"]}
    U = {r["endpoint"]: r for r in ref["update_value"]}
    diffs = []
    for col in ("h2", "cbb", "h2cbb", "co", "mapped"):
        tg4 = V[3][V[3].trip == 4].reset_index(drop=True)
        diffs.append(abs(rmse(tg4[col], frozen(V, 3, (1, 2, 3), tg4, col)) - F[("twin3_predicts_4_own_terms", col)]["twin"]["rmse"]))
        tg5 = V[5][V[5].trip == 5].reset_index(drop=True)
        diffs.append(abs(rmse(tg5[col], frozen(V, 3, (1, 2, 3), tg5, col)) - U[col]["rmse_frozen"]))
        diffs.append(abs(rmse(tg5[col], shift_update(V, tg5, col)[0]) - U[col]["rmse_updated_protocol_term"]))
    return {"max_abs_rmse_difference": float(max(diffs)), "comparisons": len(diffs)}
