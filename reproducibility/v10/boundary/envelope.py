#!/usr/bin/env python3
"""Envelope of the boundary b* under the priors of all other inputs.

For each contrast: 4,096 scrambled-Sobol' points over the other sampled inputs of its chain (literature constants of its
upstream models and the twin parameters of the registry data/external/twin_parameter_ranges.json other than the
retention exponent, with the v0.9 entries at their registry priors), plus layer depth (log-uniform 0.02 to 0.20 m) and a
reference evaporation demand (uniform 4 to 11 mm/day), soil temperature (uniform 20 to 45 C), and
an evaporation-demand factor (triangular 0.6, 1.0, 1.3). For every draw the sign changes of the
percentage change of 14-day H2 uptake in b on [2, 6] are located (17-point grid, Brent to 1e-3). Event depth is 12 mm.
Initial water is the reference volumetric content, whatever the depth (see common.py).

Outputs (reviews/v10/boundary/): envelope_<contrast>.tsv.gz (draws and results), envelope_summary.json.
Usage: envelope.py [--n 4096] [--jobs N]"""
from __future__ import annotations

import sys
from pathlib import Path
# numbers.py of this folder would shadow the standard library module of the same name: keep this folder off sys.path
sys.path[:] = [p for p in sys.path if Path(p or ".").resolve() != Path(__file__).resolve().parent]
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import argparse
import csv
import gzip
import hashlib
import json
from dataclasses import fields
from multiprocessing import Pool

import numpy as np
from scipy.stats import qmc

from boundary.common import CONTRASTS, REVIEWS, b_star, change_pct, negative_prior_mass, spec_of, tri_cdf
from eq_biodt.v03.external_models import MODELS
from eq_biodt.v03.process import Parameters
from eq_biodt.v03.uq import _icdf
from eq_biodt.v03.uq_inputs import Input, inputs_for, parameter_ranges_sha256

EXTRA = [Input("et0_mm", "scenario", "uniform", 4.0, 7.93, 11.0, "site_weather"),
         Input("temp_c", "scenario", "uniform", 20.0, 32.5, 45.0, "site_weather"),
         Input("depth_m", "parameter", "loguniform", 0.02, 0.10, 0.20, "modeller_assumption"),
         Input("evaporation_factor", "scenario", "triangular", 0.6, 1.0, 1.3, "modeller_assumption")]
PARAM_FIELDS = {f.name for f in fields(Parameters)}


def seed_of(key: str) -> int:
    return int.from_bytes(hashlib.sha256(f"v10-boundary-envelope|{key}".encode()).digest()[:8], "big") % (2 ** 63)


def inputs_of(key: str) -> list[Input]:
    """Other sampled inputs of the contrast: chain constants and registry parameters (no b, no depth: added below)."""
    spec = spec_of(key, "0.9")
    cids = [c for mid in (*spec.upstream, *spec.downstream) for c in MODELS[mid].constants]
    items = [i for i in inputs_for(cids, spec.intervened_params | {"retention_b", "depth_m"})
             if i.kind == "constant" or i.name in PARAM_FIELDS]
    return sorted(items + EXTRA, key=lambda i: i.name)


def draws(key: str, n: int) -> tuple[list[Input], np.ndarray]:
    inps = inputs_of(key)
    u = qmc.Sobol(d=len(inps), scramble=True, seed=seed_of(key)).random(n)
    return inps, np.column_stack([_icdf(u[:, j], i) for j, i in enumerate(inps)])


def one(args):
    key, names, kinds, row = args
    consts = {n: float(v) for n, k, v in zip(names, kinds, row) if k == "constant"}
    params = {n: float(v) for n, k, v in zip(names, kinds, row) if k == "parameter"}
    evap = float(row[names.index("evaporation_factor")]) * float(row[names.index("et0_mm")])
    temp = float(row[names.index("temp_c")])
    r = b_star(lambda b: change_pct(key, "0.9", {**params, "retention_b": b}, consts, evap_mm=evap, temp_c=temp))
    r["p_negative"] = negative_prior_mass(r["roots"], r["sign_at_2"]) if r["status"] != "undefined" else None
    return r


def summarise(n: int) -> None:
    """Summary of the draws stored in envelope_<contrast>.tsv.gz (all contrasts present) -> envelope_summary.json."""
    summary = {"n": n, "parameter_ranges_sha256": parameter_ranges_sha256(), "contrasts": {}}
    for key in CONTRASTS:
        with gzip.open(REVIEWS / f"envelope_{key}.tsv.gz", "rt") as fh:
            d = list(csv.DictReader(fh, delimiter="\t"))
        names = [c for c in d[0] if c not in ("b_star", "n_roots", "status", "sign_at_2", "sign_at_6", "change_at_4", "p_negative")]
        valid = [r for r in d if r["status"] != "undefined"]
        bs = np.array([float(r["b_star"]) for r in valid if r["b_star"]])
        nc = [r for r in valid if int(r["n_roots"]) == 0]
        c4 = [float(r["change_at_4"]) < 0 for r in valid if r["change_at_4"]]
        summary["contrasts"][key] = {
            "inputs": names, "n_draws": len(d), "n_valid": len(valid), "n_undefined": len(d) - len(valid),
            "n_one_root": sum(int(r["n_roots"]) == 1 for r in valid), "n_multi_root": sum(int(r["n_roots"]) > 1 for r in valid),
            "n_no_root": len(nc), "n_no_root_negative": sum(int(r["sign_at_2"]) < 0 for r in nc),
            "n_no_root_positive": sum(int(r["sign_at_2"]) > 0 for r in nc),
            "b_star_quantiles_over_draws_with_root": {k: float(np.quantile(bs, q)) for k, q in
                                                      (("q05", .05), ("q25", .25), ("median", .5), ("q75", .75), ("q95", .95))} if bs.size else None,
            "n_with_root": int(bs.size),
            "prior_mass_below_median_b_star": float(tri_cdf(np.median(bs))) if bs.size else None,
            "mean_prior_mass_negative": float(np.mean([float(r["p_negative"]) for r in valid])),
            "share_negative_at_b4": float(np.mean(c4))}
    (REVIEWS / "envelope_summary.json").write_text(json.dumps(summary, indent=1, sort_keys=True) + "\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=4096)
    ap.add_argument("--jobs", type=int, default=1)
    ap.add_argument("--only", default=None, help="comma-separated contrasts (default: all); an existing result is kept with --skip-done")
    ap.add_argument("--skip-done", action="store_true")
    ap.add_argument("--summarise", action="store_true", help="only rebuild envelope_summary.json from the stored draws")
    a = ap.parse_args()
    keys = [] if a.summarise else (a.only.split(",") if a.only else list(CONTRASTS))
    REVIEWS.mkdir(parents=True, exist_ok=True)
    with Pool(a.jobs) as pool:
        for key in keys:
            if a.skip_done and (REVIEWS / f"envelope_{key}.tsv.gz").exists():
                continue
            inps, X = draws(key, a.n)
            names, kinds = [i.name for i in inps], [i.kind if i.name != "evaporation_factor" else "scenario" for i in inps]
            res = []
            for i, r in enumerate(pool.imap(one, [(key, names, kinds, r) for r in X], chunksize=8)):
                res.append(r)
                if i % 1024 == 0:
                    print(key, i, flush=True)
            with gzip.open(REVIEWS / f"envelope_{key}.tsv.gz", "wt") as fh:
                fh.write("\t".join([*names, "b_star", "n_roots", "status", "sign_at_2", "sign_at_6", "change_at_4", "p_negative"]) + "\n")
                for row, r in zip(X, res):
                    fh.write("\t".join([*(f"{v:.8g}" for v in row), "" if r["b_star"] is None else f"{r['b_star']:.4f}", str(r["n_roots"]),
                                        r["status"], str(r["sign_at_2"]), str(r["sign_at_6"]),
                                        "" if r["change_at_4"] is None else f"{r['change_at_4']:.4f}",
                                        "" if r["p_negative"] is None else f"{r['p_negative']:.6f}"]) + "\n")
    summarise(a.n)


if __name__ == "__main__":
    main()
