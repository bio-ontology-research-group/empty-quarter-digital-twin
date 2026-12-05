#!/usr/bin/env python3
"""Boundary b* of the four contrasts at the reference values of the current model (v0.9) and as a function of one
input at a time: reaction coefficient k, layer depth L, evaporation demand, event depth; plus the map of the change over
b and L for four showers and panel cover. Everything is run at a0 = 0 and at the reference a0 (0.0071).

Outputs (reviews/v10/boundary/): boundary_reference.tsv, boundary_sweeps.tsv, boundary_map.tsv.
Usage: sweeps.py [--jobs N]"""
from __future__ import annotations

import sys
from pathlib import Path
# numbers.py of this folder would shadow the standard library module of the same name: keep this folder off sys.path
sys.path[:] = [p for p in sys.path if Path(p or ".").resolve() != Path(__file__).resolve().parent]
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import argparse
import csv
from multiprocessing import Pool

import numpy as np

from boundary.common import CONTRASTS, REVIEWS, b_star, change_pct, reference_params

A0_REF = reference_params("0.9")["dry_activity_floor"]
A0 = {"zero": 0.0, "reference": A0_REF}
K_VALUES = [float(x) for x in np.logspace(-4, -2, 9)]
L_VALUES = [0.02, 0.03, 0.05, 0.07, 0.10, 0.15, 0.20]
EVAP_VALUES = [4.0, 6.0, 7.93, 9.0, 11.0]
EVENT_VALUES = [3.0, 6.0, 12.0, 24.0]
MAP_L = [float(x) for x in np.geomspace(0.02, 0.20, 19)]
MAP_B = [round(float(x), 2) for x in np.arange(2.0, 6.0001, 0.1)]


def setting(varied, value):
    """(params, evap_mm, event_mm) of one sweep point."""
    p, ev, en = {}, 7.93, 12.0
    if varied == "k_h2_s":
        p["k_h2_s"] = float(value)
    elif varied == "depth_m":
        p["depth_m"] = float(value)
    elif varied == "evaporation_mm":
        ev = float(value)
    elif varied == "event_mm":
        en = float(value)
    return p, ev, en


def task(t):
    kind = t[0]
    if kind == "boundary":
        _, key, a0n, varied, value, init = t
        p, ev, en = setting(varied, value)
        p["dry_activity_floor"] = A0[a0n]
        r = b_star(lambda b: change_pct(key, "0.9", {**p, "retention_b": b}, evap_mm=ev, event_mm=en, init=init))
        return {"contrast": key, "a0": a0n, "varied": varied, "value": value, "init": init, **r}
    _, key, a0n, L, b = t
    return {"contrast": key, "a0": a0n, "depth_m": L, "retention_b": b,
            "change_pct": change_pct(key, "0.9", {"retention_b": b, "depth_m": L, "dry_activity_floor": A0[a0n]})}


def write(path, rows, cols):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(cols)
        for r in rows:
            w.writerow(["" if r.get(c) is None else (f"{r[c]:.6g}" if isinstance(r[c], float) else r[c]) for c in cols])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=1)
    a = ap.parse_args()
    tasks = []
    for key in CONTRASTS:
        for a0n in A0:
            tasks.append(("boundary", key, a0n, "reference", 0.0, "theta"))
            for varied, vals in (("k_h2_s", K_VALUES), ("depth_m", L_VALUES), ("evaporation_mm", EVAP_VALUES),
                                 ("event_mm", EVENT_VALUES)):
                for v in vals:
                    tasks.append(("boundary", key, a0n, varied, v, "theta"))
            for v in L_VALUES:                       # layer depth with the initial water kept at 1.8 mm
                tasks.append(("boundary", key, a0n, "depth_m", v, "mm"))
    maps = [("map", key, a0n, L, b) for key in ("four", "panel") for a0n in A0 for L in MAP_L for b in MAP_B]
    with Pool(a.jobs) as pool:
        res = pool.map(task, tasks, chunksize=4)
        mres = pool.map(task, maps, chunksize=32)
    cols = ["contrast", "a0", "varied", "value", "init", "b_star", "n_roots", "status", "sign_at_2", "sign_at_6",
            "change_at_2", "change_at_4", "change_at_6"]
    REVIEWS.mkdir(parents=True, exist_ok=True)
    write(REVIEWS / "boundary_reference.tsv", [r for r in res if r["varied"] == "reference"], cols)
    write(REVIEWS / "boundary_sweeps.tsv", [r for r in res if r["varied"] != "reference"], cols)
    write(REVIEWS / "boundary_map.tsv", mres, ["contrast", "a0", "depth_m", "retention_b", "change_pct"])
    for r in res:
        if r["varied"] == "reference":
            print(r["contrast"], r["a0"], r["status"], r["b_star"], r["roots"])


if __name__ == "__main__":
    main()
