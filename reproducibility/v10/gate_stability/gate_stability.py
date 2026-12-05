#!/usr/bin/env python3
"""Calibrated score for the stability of a capacity gate across mapping depth, and its stability across catalogues.

A gate is `open` when a carrier genome is mapped and `detected in reads alone` when no carrier genome is mapped and
the read-level marker is present (reproducibility/v10/state/gates.py). Two mappings of the same libraries exist: the
shallow mapping (first 10 million read pairs) and the full mapping (all reads), both against the full catalogue.

Depth. For every library and gate (hydrogenase, CO, carbon-fixation candidate):
  (a) gates open in the shallow mapping: how many are open in the full mapping;
  (b) gates detected in reads alone in the shallow mapping: the outcome is whether the gate opens in the full mapping.
      A logistic score predicts this outcome from quantities of the shallow mapping and of the reads alone:
      log10 of the read-level marker (copies per genome), the mapped share of reads, the share of mapped reads in
      carriers of each component class (for the candidate gate: hydrogenase carriers and carbon-fixation carriers; for
      the CO gate: none), the gate and the compartment. Every library is scored by a model fitted without the
      libraries of its site (leave-one-site-out), so all reported scores are for held-out libraries.
      Reported: Brier score against the base rate, area under the ROC curve with a site-bootstrap interval,
      calibration in three bins of the predicted probability, calibration intercept and slope.
Catalogue. For the libraries of campaigns 4 and 5, mapped (shallow) to the catalogue before and after their own
campaign was added: how many gates keep their value.

Writes reviews/v10/gate_stability/gate_stability.json. Usage: gate_stability.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "state"))
from common import ROOT, holdout_endpoints, panel, primary_shares  # noqa: E402

OUT = ROOT / "reviews/v10/gate_stability/gate_stability.json"
GATES = {"co": ("co", "coxL_formI", ()), "h2": ("h2", "total_h2_marker_ge", ()),
         "candidate": ("h2cbb", "total_h2_marker_ge", ("h2", "cbb"))}
SEED, BOOT = 20261203, 4000


def state(share, reads):
    r = reads.reindex(share.index)
    st = pd.Series("reads_alone", index=share.index)
    st[(share <= 0) & r.notna() & (r == 0)] = "closed"
    st[share > 0] = "open"
    return st


def main():
    S = panel()
    prim, _ = primary_shares()
    H = {k: holdout_endpoints(k) for k in (3, 4, 5)}
    both = prim.index.intersection(H[5].index)
    rows, depth = [], {}
    for g, (col, marker, comps) in GATES.items():
        sh, sp = state(H[5].loc[both, col], S[marker]), state(prim.loc[both, col], S[marker])
        depth[g] = {"libraries": int(len(both)), "open_shallow": int((sh == "open").sum()),
                    "open_shallow_and_full": int(((sh == "open") & (sp == "open")).sum()),
                    "reads_alone_shallow": int((sh == "reads_alone").sum()),
                    "reads_alone_shallow_open_full": int(((sh == "reads_alone") & (sp == "open")).sum()),
                    "reads_alone_both": int(((sh == "reads_alone") & (sp == "reads_alone")).sum())}
        for lib in both[(sh == "reads_alone").to_numpy()]:
            rows.append({"library": lib, "gate": g, "site": S.loc[lib, "site"], "compartment": S.loc[lib, "compartment"],
                         "opens": int(sp[lib] == "open"), "log_marker": float(np.log10(max(S.loc[lib, marker], 1e-4))),
                         "mapped": float(H[5].loc[lib, "mapped"]),
                         "component": float(np.log10(max(min(H[5].loc[lib, c] for c in comps), 1e-3))) if comps else 0.,
                         "full_share_pct": float(prim.loc[lib, col])})
    D = pd.DataFrame(rows)
    X = np.column_stack([D.log_marker, D.mapped / 100., D.component, (D.gate == "candidate").astype(float),
                         (D.compartment == "PlantRoot").astype(float), (D.compartment == "Surface").astype(float)])
    y = D.opens.to_numpy()
    mu, sd = X.mean(axis=0), X.std(axis=0)
    sd[sd == 0] = 1.
    Z = (X - mu) / sd
    pred, base = np.zeros(len(D)), np.zeros(len(D))
    for site in D.site.unique():
        te = (D.site == site).to_numpy()
        tr = ~te
        base[te] = y[tr].mean()
        if len(set(y[tr])) < 2:
            pred[te] = y[tr].mean()
            continue
        fold_mu, fold_sd = X[tr].mean(axis=0), X[tr].std(axis=0)
        fold_sd[fold_sd == 0] = 1.
        fold_z = (X - fold_mu) / fold_sd
        m = LogisticRegression(C=1.0, max_iter=2000).fit(fold_z[tr], y[tr])
        pred[te] = m.predict_proba(fold_z[te])[:, 1]
    full = LogisticRegression(C=1.0, max_iter=2000).fit(Z, y)
    brier, brier0 = float(np.mean((pred - y) ** 2)), float(np.mean((base - y) ** 2))
    rng = np.random.default_rng(SEED)
    sites = D.site.unique()
    idx = {s: np.flatnonzero((D.site == s).to_numpy()) for s in sites}
    aucs, skills = [], []
    for _ in range(BOOT):
        i = np.concatenate([idx[s] for s in rng.choice(sites, len(sites))])
        if len(set(y[i])) == 2:
            aucs.append(roc_auc_score(y[i], pred[i]))
            skills.append(1 - np.mean((pred[i] - y[i]) ** 2) / np.mean((base[i] - y[i]) ** 2))
    order = np.argsort(pred)
    bins = []
    for part in np.array_split(order, 3):
        bins.append({"libraries": int(len(part)), "mean_predicted": float(pred[part].mean()), "observed_share": float(y[part].mean()),
                     "predicted_range": [float(pred[part].min()), float(pred[part].max())]})
    eps = 1e-6
    logit = np.log(np.clip(pred, eps, 1 - eps) / (1 - np.clip(pred, eps, 1 - eps)))
    cal = LogisticRegression(C=1e6, max_iter=2000).fit(logit.reshape(-1, 1), y)
    hi, lo = pred >= .5, pred < .5
    by_gate = {g: {"libraries": int((D.gate == g).sum()), "opens": int(y[(D.gate == g).to_numpy()].sum()),
                   "auc": (float(roc_auc_score(y[(D.gate == g).to_numpy()], pred[(D.gate == g).to_numpy()]))
                           if len(set(y[(D.gate == g).to_numpy()])) == 2 else None)} for g in D.gate.unique()}
    # catalogue updates (shallow mapping): libraries of campaign k under the catalogue of campaigns 1..k-1 and 1..k
    cat = {}
    tot = {"gates": 0, "unchanged": 0, "opened": 0, "lost": 0, "reads_alone_before": 0, "reads_alone_opened": 0}
    for g, (col, marker, _) in GATES.items():
        for new, old in ((4, 3), (5, 4)):
            a, b = H[old][H[old].trip == new], H[new][H[new].trip == new]
            j = a.index.intersection(b.index)
            before, after = state(a.loc[j, col], S[marker]), state(b.loc[j, col], S[marker])
            rec = {"libraries": int(len(j)), "unchanged": int((before == after).sum()),
                   "opened": int(((before != "open") & (after == "open")).sum()),
                   "lost": int(((before == "open") & (after != "open")).sum()),
                   "reads_alone_before": int((before == "reads_alone").sum()),
                   "reads_alone_opened": int(((before == "reads_alone") & (after == "open")).sum())}
            cat[f"{g}_campaign_{new}"] = rec
            tot["gates"] += rec["libraries"]
            for k in ("unchanged", "opened", "lost", "reads_alone_before", "reads_alone_opened"):
                tot[k] += rec[k]
    res = {
        "depth": depth,
        "depth_total": {k: int(sum(v[k] for v in depth.values())) for k in next(iter(depth.values()))},
        "score": {
            "library_gates": int(len(D)), "sites": int(len(sites)), "opens": int(y.sum()), "stays": int((1 - y).sum()),
            "base_rate": float(y.mean()), "brier": brier, "brier_base_rate": brier0, "brier_skill": 1 - brier / brier0,
            "brier_skill_site_bootstrap_95": [float(np.quantile(skills, .025)), float(np.quantile(skills, .975))],
            "auc": float(roc_auc_score(y, pred)), "auc_site_bootstrap_95": [float(np.quantile(aucs, .025)), float(np.quantile(aucs, .975))],
            "calibration_bins": bins, "calibration_intercept": float(cal.intercept_[0]), "calibration_slope": float(cal.coef_[0, 0]),
            "predicted_at_least_half": {"library_gates": int(hi.sum()), "opens": int(y[hi].sum())},
            "predicted_below_half": {"library_gates": int(lo.sum()), "opens": int(y[lo].sum())},
            "by_gate": by_gate,
            "features": ["log10 read-level marker", "mapped share", "log10 smallest component carrier share", "candidate gate",
                         "root-adjacent", "surface"],
            "standardised_coefficients_full_fit": [float(v) for v in full.coef_[0]], "intercept_full_fit": float(full.intercept_[0]),
            "feature_means": [float(v) for v in mu], "feature_sds": [float(v) for v in sd],
            "median_full_share_pct_of_opened": float(D.full_share_pct[D.opens == 1].median()),
        },
        "catalogue": cat, "catalogue_total": tot,
        "table": D.assign(predicted=pred).to_dict("records"),
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(res, indent=1, sort_keys=True) + "\n")
    print(json.dumps({k: v for k, v in res.items() if k != "table"}, indent=1))


if __name__ == "__main__":
    main()
