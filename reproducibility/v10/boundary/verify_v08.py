#!/usr/bin/env python3
"""Check the numbers of the two reviewers of the 2 Dec 2026 round against the model they ran (release 0.8 settings:
dry-activity floor 0, full-demand evaporation, four showers on days 1, 4, 7, 10; the v0.8 question set).

* boundary in b at floor 0 (Fable A2: about 2.15 for four showers, about 2.65 for panel cover) and the prior mass below it;
* depth-by-evaporation table (Fable A1), recomputed with his own sketch (mulch = evaporation halved) and, for the mulch
  column, with the released mulch chain;
* floor thresholds (Astra item 4) at b = 3 and 4 for k = 1e-4, 1e-3, 1e-2 per second (four showers, mulch);
* b = 2 at reference kinetics and floor 0: four showers and panel cover.
Writes reviews/v10/boundary/verify_v08.json. Usage: verify_v08.py [--jobs N]"""
from __future__ import annotations

import sys
from pathlib import Path
# numbers.py of this folder would shadow the standard library module of the same name: keep this folder off sys.path
sys.path[:] = [p for p in sys.path if Path(p or ".").resolve() != Path(__file__).resolve().parent]
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import argparse
import json
from multiprocessing import Pool

import numpy as np
from scipy.optimize import brentq

from boundary.common import REVIEWS, change_pct, scan_roots, tri_cdf
from eq_biodt.v03.process import Parameters, State, simulate

# Fable A1 table: (depth m, evaporation mm/day, four showers b=3, four showers b=4, full mulch b=4), per cent as reported
FABLE = [(0.02, 1.0, 131, 111, 84), (0.05, 1.0, -2, -37, 56), (0.10, 1.0, -24, -63, 50), (0.20, 1.0, -21, -77, 59),
         (0.10, 3.0, -57, -88, 100)]
# Astra item 4: floor thresholds at which the sign changes
ASTRA = [("four", 3.0, {1e-4: 0.9566, 1e-3: 0.6740, 1e-2: 0.0689}), ("four", 4.0, {1e-4: 0.9714, 1e-3: 0.7916, 1e-2: 0.4274}),
         ("mulch", 3.0, {1e-4: 0.9591, 1e-3: 0.7004, 1e-2: 0.2209})]


def sketch_pct(depth, evap, b, mulch=False):
    """Fable's bgrid/forcing_sens sketch: direct simulate(), constant water content 0.018, mulch = evaporation x 0.5."""
    p = Parameters(k_h2_s=1e-3, k_co_s=1e-3, depth_m=depth, retention_b=b)

    def up(water, scale=1.0):
        f = [{"water_mm": w, "nacl_mol_l": 0., "evaporation_mm": evap * scale, "temp_c": 25.} for w in water]
        return simulate(State(0.018 * 1000 * depth, 0.), f, p)["summary"]["h2_uptake_mol_m2"] * 1e6
    single = [12.] + [0.] * 13
    four = [3. if d in (0, 3, 6, 9) else 0. for d in range(14)]
    s = up(single)
    other = up(single, 0.5) if mulch else up(four)
    return 100 * (other - s) / s


def task(t):
    kind = t[0]
    if kind == "table":
        _, depth, evap, b = t
        return {"depth": depth, "evap": evap, "b": b, "four_sketch": sketch_pct(depth, evap, b),
                "mulch_sketch": sketch_pct(depth, evap, b, True),
                "four_chain": change_pct("four", "0.8", {"retention_b": b, "depth_m": depth}, evap_mm=evap),
                "mulch_chain": change_pct("mulch", "0.8", {"retention_b": b, "depth_m": depth}, evap_mm=evap)}
    if kind == "floor":
        _, key, b, k = t
        f = lambda a0: change_pct(key, "0.8", {"retention_b": b, "k_h2_s": k, "dry_activity_floor": a0})
        lo, hi = f(0.0), f(1.0)
        return {"key": key, "b": b, "k": k, "change_floor0": lo, "change_floor1": hi,
                "root": float(brentq(f, 0.0, 1.0, xtol=1e-7)) if lo * hi < 0 else None}
    if kind == "b":
        _, key, b = t
        return {"key": key, "b": b, "change": change_pct(key, "0.8", {"retention_b": b})}
    if kind == "root":
        _, key = t
        f = lambda b: change_pct(key, "0.8", {"retention_b": b})
        r = scan_roots(f, xtol=1e-5)["roots"]
        return {"key": key, "root": r[0] if r else None}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=1)
    a = ap.parse_args()
    tasks = [("root", k) for k in ("four", "panel", "mulch", "shade")]
    tasks += [("b", k, b) for k in ("four", "panel") for b in (2.0, 2.5, 3.0)]
    tasks += [("table", d, e, b) for d, e, _, _, _ in FABLE for b in (3.0, 4.0)]
    tasks += [("floor", key, b, k) for key, b, ks in ASTRA for k in ks]
    with Pool(a.jobs) as pool:
        res = pool.map(task, tasks)
    out = {"model": "release 0.8 settings (QUESTIONS_V08, floor 0, W_c 0)", "checks": []}
    R = {tuple(t): r for t, r in zip(tasks, res)}

    def add(claim, reported, computed, tol, note=""):
        out["checks"].append({"claim": claim, "reported": reported, "computed": computed, "tolerance": tol,
                              "confirmed": bool(computed is not None and abs(computed - reported) <= tol), "note": note})
    # A2 boundaries
    add("Fable A2: four showers change sign at b about 2.15 (floor 0)", 2.15, R[("root", "four")]["root"], 0.05)
    add("Fable A2: panel cover changes sign at b about 2.65 (floor 0)", 2.65, R[("root", "panel")]["root"], 0.05)
    add("Fable A2: prior mass of b below 2.65 is 5.3 %", 5.3, float(100 * tri_cdf(R[("root", "panel")]["root"])), 0.35,
        "triangular(2, 4, 6) at the computed boundary 2.67; the reviewer evaluates it at the rounded 2.65")
    out["extra_boundaries_floor0_b"] = {k: R[("root", k)]["root"] for k in ("four", "panel", "mulch", "shade")}
    # Astra b = 2
    add("Astra: b = 2, reference kinetics, floor 0: four showers +3.58 %", 3.58, R[("b", "four", 2.0)]["change"], 0.01)
    add("Astra: b = 2, reference kinetics, floor 0: panel cover -9.48 %", -9.48, R[("b", "panel", 2.0)]["change"], 0.01)
    # Fable A1 table
    for depth, evap, f3, f4, m4 in FABLE:
        lab = f"L = {depth * 100:g} cm, {evap:g} mm/day"
        add(f"Fable A1 ({lab}): four showers, b = 3: {f3:+d} %", f3, R[("table", depth, evap, 3.0)]["four_sketch"], 0.6,
            f"released v0.8 four-shower chain gives {R[('table', depth, evap, 3.0)]['four_chain']:.2f} %")
        add(f"Fable A1 ({lab}): four showers, b = 4: {f4:+d} %", f4, R[("table", depth, evap, 4.0)]["four_sketch"], 0.6,
            f"released v0.8 four-shower chain gives {R[('table', depth, evap, 4.0)]['four_chain']:.2f} %")
        add(f"Fable A1 ({lab}): full mulch, b = 4: {m4:+d} % (his sketch: evaporation halved)", m4,
            R[("table", depth, evap, 4.0)]["mulch_sketch"], 0.6,
            f"released v0.8 mulch chain gives {R[('table', depth, evap, 4.0)]['mulch_chain']:.2f} %")
    # Astra floors
    for key, b, ks in ASTRA:
        for k, rep in ks.items():
            r = R[("floor", key, b, k)]
            add(f"Astra: {key}, b = {b:g}, k = {k:g} /s: floor threshold {rep}", rep, r["root"], 5e-4)
    out["n_confirmed"] = sum(c["confirmed"] for c in out["checks"])
    out["n_checks"] = len(out["checks"])
    REVIEWS.mkdir(parents=True, exist_ok=True)
    (REVIEWS / "verify_v08.json").write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
    for c in out["checks"]:
        print("OK " if c["confirmed"] else "NO ", c["claim"], "->", None if c["computed"] is None else round(c["computed"], 4))


if __name__ == "__main__":
    main()
