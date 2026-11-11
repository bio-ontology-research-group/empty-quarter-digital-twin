"""Share of 14-day H2 uptake that comes from the dry-activity floor rather than the wet pulse (v0.9, D2/D8).

For the base rows (A and B) of the joint design of the single-event baseline level (rain-pattern, one event), uptake is
evaluated with the sampled a0 and with a0 = 0; the floor share is 1 - U(a0 = 0) / U(a0). Activation is
A = a0 + (1 - a0) ramp, so U(a0 = 0) is the uptake of the moisture ramp alone and the rest is attributed to the floor.
Writes reviews/v09/floor_share.json.  Usage: python reproducibility/v09/floor_share.py [--n N] [--jobs J]
"""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
for p in (ROOT / "src", ROOT):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

from eq_biodt.v03.questions import evaluate  # noqa: E402
from eq_biodt.v03.uq import design, inputs_for_spec, level_of, task_seed  # noqa: E402
from reproducibility.v09.uq import level_key  # noqa: E402
from reproducibility.v09.candidate_gates import _sig  # noqa: E402

OUT = ROOT / "reviews/v09/floor_share.json"
SPEC = ("rain-pattern", "rain-schedule", 1)


def _row(args):
    names, kinds, row = args
    spec = level_of("rain-pattern", x="single")
    consts = {n: float(v) for n, k, v in zip(names, kinds, row) if k == "constant"}
    params = {n: float(v) for n, k, v in zip(names, kinds, row) if k == "parameter"}
    scen = {n: float(v) for n, k, v in zip(names, kinds, row) if k == "scenario"} or None
    full = evaluate(spec, constants=consts, params=params, scenario=scen)["h2_uptake_umol_m2"]
    ramp = evaluate(spec, constants=consts, params={**params, "dry_activity_floor": 0.0}, scenario=scen)["h2_uptake_umol_m2"]
    return full, ramp


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=1024)
    ap.add_argument("--jobs", type=int, default=1)
    ap.add_argument("--design", default="joint")
    ap.add_argument("--out", type=Path, default=OUT)
    a = ap.parse_args(argv)
    spec = level_of("rain-pattern", x="single")
    inps = inputs_for_spec(spec, design=a.design)
    rows = design(inps, a.n, task_seed(level_key(a.design, *SPEC)))[: 2 * a.n]
    items = [([i.name for i in inps], [i.kind for i in inps], r) for r in rows]
    if a.jobs > 1:
        with ProcessPoolExecutor(a.jobs) as pool:
            res = list(pool.map(_row, items, chunksize=8))
    else:
        res = [_row(x) for x in items]
    full = np.array([r[0] for r in res if r[0] is not None and r[1] is not None], float)
    ramp = np.array([r[1] for r in res if r[0] is not None and r[1] is not None], float)
    ok = full > 0
    share = 1.0 - ramp[ok] / full[ok]
    q = lambda v: {k: float(x) for k, x in zip(("q05", "median", "q95"), np.quantile(v, [.05, .5, .95]))}
    doc = {"level": "rain-pattern, one event (baseline of the joint design)", "design": a.design, "n_rows": int(full.size),
           "floor_share_of_uptake": q(share), "uptake_umol_m2": q(full), "uptake_from_floor_umol_m2": q(full - ramp),
           "definition": "floor share = 1 - U(a0 = 0) / U(a0) on the A and B rows of the design"}
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(_sig(doc), indent=1, sort_keys=True) + "\n")
    print(json.dumps(doc["floor_share_of_uptake"]))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
