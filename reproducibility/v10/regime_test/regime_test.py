#!/usr/bin/env python3
"""Does the regime of transport and activation predict the sign of a moisture response in published soils?

Unit: a pair of two moisture levels of the same soil at which hydrogen uptake was measured. The observed sign is the
sign of (uptake at the wetter level - uptake at the drier level). Three studies supply pairs (stored tables of the
external evaluation, reviews/v03 and reviews/v05):
  temperate   Reji et al. 2025: bottle rate constants of three soils at several water contents (porosity measured);
              levels are the sample means, pairs are neighbouring levels in order of water content
  sonoran     Buzzard et al. 2022, laboratory: four soil treatments x four batches at 0.02, 0.10 and 0.20 g g-1;
              pairs are neighbouring levels within a batch
  namib       Tribbia et al. 2026: two sites with a quantified dry and wetted rate
Gravimetric water contents are converted with an assumed bulk density (1.5 g cm-3; 1.2 and 1.8 as sensitivity) and a
particle density of 2.65 g cm-3.

Predictors of the sign, none of them fitted to the study that is scored:
  model_reference   the model at its reference parameters, with the porosity of the soil: sign of the change in uptake
  model_majority    the more frequent predicted sign over N parameter draws of the site-weather design
  wetter_higher     activation alone: more water, more uptake
  wetter_lower      diffusion alone (mechanism `diffusion_only` of the model): more water, less uptake
  held_study_threshold   empirical rule fitted on the other two studies: wetting raises uptake when the mean
                    water-filled pore space of the pair is at most s*, lowers it above s*; s* maximises the number of
                    correctly predicted training pairs (ties: the smallest s*)

Writes reviews/v10/regime_test/regime_test.json. Usage: regime_test.py [--n 4096]
"""
from __future__ import annotations

import argparse
import json
import sys
from dataclasses import fields, replace
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "src"))

from eq_biodt.v03 import uq_weather as UW  # noqa: E402
from eq_biodt.v03.process import Parameters, gas_exchange  # noqa: E402

OUT = ROOT / "reviews/v10/regime_test/regime_test.json"
PARTICLE = 2.65
TEMP_C = 25.0
REF = Parameters(k_h2_s=.001, k_co_s=0.)
SEED = 20261203
BOOT = 4000


def pairs(bulk_density: float) -> pd.DataFrame:
    rows = []
    reji = pd.read_csv(ROOT / "reviews/v03/external_bottle_rates.tsv", sep="\t")
    for soil, g in reji.groupby("soil"):
        lev = g.groupby("sample_id").agg(theta=("theta", "mean"), rate=("bottle_k_min", "mean"), porosity=("porosity", "first")).sort_values("theta")
        for a, b in zip(lev.itertuples(), lev.iloc[1:].itertuples()):
            rows.append(("temperate", f"temperate:{soil}", a.theta, b.theta, a.porosity, a.rate, b.rate))
    phi = 1 - bulk_density / PARTICLE
    lab = pd.read_csv(ROOT / "reviews/v05/sonoran_lab_observations.tsv", sep="\t")
    for (tr, batch), g in lab.groupby(["Treatment", "Batch"]):
        g = g.sort_values("gwc")
        for a, b in zip(g.itertuples(), g.iloc[1:].itertuples()):
            rows.append(("sonoran", f"sonoran:{tr}", a.gwc * bulk_density, b.gwc * bulk_density, phi, a.uptake_nmol_m2_s, b.uptake_nmol_m2_s))
    nam = pd.read_csv(ROOT / "reviews/v05/namib_hydration_contrasts.tsv", sep="\t").dropna(subset=["dry_mean", "wet_mean"])
    gwc = pd.read_csv(ROOT / "reviews/v05/namib_conditional_predictions.tsv", sep="\t").drop_duplicates("site").set_index("site")
    for r in nam.itertuples():
        rows.append(("namib", f"namib:{r.site}", gwc.loc[r.site, "dry_gwc"] * bulk_density, gwc.loc[r.site, "wet_gwc"] * bulk_density, phi, r.dry_mean, r.wet_mean))
    D = pd.DataFrame(rows, columns=["study", "soil", "theta_dry", "theta_wet", "porosity", "rate_dry", "rate_wet"])
    D["theta_dry"] = np.minimum(D.theta_dry, D.porosity)
    D["theta_wet"] = np.minimum(D.theta_wet, D.porosity)
    D["wfps"] = 100 * (D.theta_dry + D.theta_wet) / 2 / D.porosity
    D["observed"] = np.sign(D.rate_wet - D.rate_dry).astype(int)
    return D[D.observed != 0].reset_index(drop=True)


def model_sign(D: pd.DataFrame, p: Parameters) -> np.ndarray:
    out = []
    for r in D.itertuples():
        q = replace(p, porosity=float(r.porosity))
        lo = gas_exchange(float(r.theta_dry), TEMP_C, q)["h2_mol_m2_s"]
        hi = gas_exchange(float(r.theta_wet), TEMP_C, q)["h2_mol_m2_s"]
        out.append(int(np.sign(hi - lo)))
    return np.array(out)


def threshold_rule(train: pd.DataFrame) -> float:
    cand = np.concatenate([[-np.inf], np.sort(train.wfps.unique()), [np.inf]])
    best, best_s = -1, None
    for s in cand:
        pred = np.where(train.wfps <= s, 1, -1)
        n = int((pred == train.observed).sum())
        if n > best:
            best, best_s = n, float(s)
    return best_s


def evaluate(D: pd.DataFrame, draws: list[Parameters]) -> dict:
    obs = D.observed.to_numpy()
    P = {"model_reference": model_sign(D, REF),
         "wetter_higher": np.ones(len(D), int),
         "wetter_lower": model_sign(D, replace(REF, mechanism="diffusion_only"))}
    S = np.array([model_sign(D, p) for p in draws])                 # draws x pairs
    P["model_majority"] = np.where((S > 0).mean(axis=0) >= .5, 1, -1)
    share_correct = (S == obs).mean(axis=0)
    held = np.zeros(len(D), int)
    thresholds = {}
    for st in D.study.unique():
        s = threshold_rule(D[D.study != st])
        thresholds[st] = s
        held[(D.study == st).to_numpy()] = np.where(D.wfps[D.study == st] <= s, 1, -1)
    P["held_study_threshold"] = held
    res = {"pairs": int(len(D)), "soils": int(D.soil.nunique()), "observed_increase": int((obs > 0).sum()),
           "observed_decrease": int((obs < 0).sum()),
           "held_study_thresholds_wfps_pct": {k: (None if not np.isfinite(v) else v) for k, v in thresholds.items()},
           "held_study_threshold_is_constant": {k: bool(not np.isfinite(v)) for k, v in thresholds.items()},
           "draws_correct_median_share": float(np.median(share_correct)),
           "draws_all_pairs_correct_share": float((S == obs).all(axis=1).mean()),
           "draw_accuracy": {"q05": float(np.quantile((S == obs).mean(axis=1), .05)), "median": float(np.median((S == obs).mean(axis=1))),
                             "q95": float(np.quantile((S == obs).mean(axis=1), .95))},
           "predictors": {}, "by_study": {}}
    if len(draws) >= 1000:
        from scipy.stats import spearmanr
        acc = (S == obs).mean(axis=1)
        res["draw_accuracy_spearman"] = {k: float(spearmanr([getattr(p, k) for p in draws], acc).statistic) for k in
                                         ("retention_b", "psi_entry_mpa", "wet_activation_mpa", "dry_threshold_mpa", "dry_activity_floor", "k_h2_s", "depth_m")}
        b_ = np.array([p.retention_b for p in draws])
        res["draw_accuracy_by_retention_b_tercile"] = [float(acc[(b_ >= lo) & (b_ <= hi)].mean()) for lo, hi in
                                                       zip(np.quantile(b_, [0, 1 / 3, 2 / 3]), np.quantile(b_, [1 / 3, 2 / 3, 1]))]
        res["retention_b_terciles"] = [float(v) for v in np.quantile(b_, [0, 1 / 3, 2 / 3, 1])]
    rng = np.random.default_rng(SEED)
    soils = D.soil.unique()
    idx = {s: np.flatnonzero((D.soil == s).to_numpy()) for s in soils}
    boot = [np.concatenate([idx[s] for s in rng.choice(soils, len(soils))]) for _ in range(BOOT)]
    for k, pred in P.items():
        ok = pred == obs
        by = {st: float(ok[(D.study == st).to_numpy()].mean()) for st in D.study.unique()}
        b = np.array([ok[i].mean() for i in boot])
        res["predictors"][k] = {"correct": int(ok.sum()), "accuracy": float(ok.mean()), "study_balanced_accuracy": float(np.mean(list(by.values()))),
                                "soil_bootstrap_95": [float(np.quantile(b, .025)), float(np.quantile(b, .975))], "by_study": by,
                                "decreases_correct": int((ok & (obs < 0)).sum()), "increases_correct": int((ok & (obs > 0)).sum())}
    ref_ok = P["model_reference"] == obs
    for other in ("wetter_higher", "wetter_lower", "held_study_threshold"):
        o_ok = P[other] == obs
        b = np.array([ref_ok[i].mean() - o_ok[i].mean() for i in boot])
        res["predictors"]["model_reference"][f"minus_{other}"] = {"difference": float(ref_ok.mean() - o_ok.mean()),
                                                                 "soil_bootstrap_95": [float(np.quantile(b, .025)), float(np.quantile(b, .975))]}
    for st, g in D.groupby("study"):
        res["by_study"][st] = {"pairs": int(len(g)), "soils": int(g.soil.nunique()), "observed_increase": int((g.observed > 0).sum()),
                               "wfps_range_pct": [float(g.wfps.min()), float(g.wfps.max())]}
    res["pairs_table"] = [{**{c: (float(getattr(r, c)) if c not in ("study", "soil") else getattr(r, c)) for c in
                              ("study", "soil", "theta_dry", "theta_wet", "porosity", "wfps")},
                           "observed": int(r.observed), "model_reference": int(P["model_reference"][i]),
                           "share_of_draws_correct": float(share_correct[i])} for i, r in enumerate(D.itertuples())]
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=4096)
    a = ap.parse_args()
    names = {f.name for f in fields(Parameters)}
    draws = []
    for d in UW.draws("weather", 0, a.n, [], 0):
        kw = {k: v for k, v in d["params"].items() if k in names}
        kw["k_co_s"] = 0.
        draws.append(Parameters(**kw))
    res = {"n_draws": a.n, "temperature_c": TEMP_C, "particle_density_g_cm3": PARTICLE, "bootstrap": BOOT,
           "primary_bulk_density_g_cm3": 1.5, "by_bulk_density": {}}
    for bd in (1.5, 1.2, 1.8):
        r = evaluate(pairs(bd), draws if bd == 1.5 else draws[:512])
        if bd == 1.5:
            res.update(r)
        res["by_bulk_density"][str(bd)] = {k: {"correct": v["correct"], "accuracy": v["accuracy"]} for k, v in r["predictors"].items()} | {"pairs": r["pairs"]}
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(res, indent=1, sort_keys=True) + "\n")
    print(json.dumps({k: v for k, v in res.items() if k != "pairs_table"}, indent=1))
    for r in res["pairs_table"]:
        print(r)


if __name__ == "__main__":
    main()
