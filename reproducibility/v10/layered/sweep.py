#!/usr/bin/env python3
"""Layered soil column against the one-layer bucket, draw by draw, in the event windows of the site-weather design.

Every draw of the `weather` design (same windows, parameters and constants as the stored sweep) is evaluated for the
levels below with the bucket, and both arms are then run again with the layered column of src/eq_biodt/v03/layered.py
under the same forcing and parameters, after a layered spin-up over the 14 days before the event.

Usage: sweep.py --start A --stop B --out DIR [--workers N] [--variant NAME]
Variants (structural choices of the column): default; column05, column2 (column of 0.5 and 2 m); fine5mm (5 mm layers
to 0.3 m); evap10cm, evap15cm (evaporation depth fixed at 0.10 and 0.15 m in place of the sampled depth).
"""
from __future__ import annotations

import argparse
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
for q in (ROOT / "src", ROOT):
    if str(q) not in sys.path:
        sys.path.insert(0, str(q))

from eq_biodt.v03 import layered as LY  # noqa: E402
from eq_biodt.v03 import uq_weather as UW  # noqa: E402
from eq_biodt.v03 import weather as WX  # noqa: E402
from eq_biodt.v03.process import Parameters  # noqa: E402
from eq_biodt.v03.questions import QUESTIONS  # noqa: E402
from eq_biodt.v03.scenario import EVAPORATION_FACTOR, scale_evaporation  # noqa: E402
from eq_biodt.v03.uq import task_seed  # noqa: E402

LEVELS = {
    "four": ("rain-pattern", "rain-schedule", 2),
    "drizzle": ("rain-pattern", "rain-schedule", 3),
    "irrigation10": ("drip-or-flood", "irrigation-interval", 2),
    "mulch": ("mulch-shade", "mulch-only", 2),
    "shade": ("mulch-shade", "shade-only", 2),
    "panel": ("solar-park", "panel-cover", 2),
    "seeding": ("cloud-seeding", "seeding-intensity", 2),
    "compaction50": ("compaction", "offroad-passes", 3),
    "biochar5": ("biochar", "biochar-dose", 3),
    "air4": ("hotter", "warmer-climate", 3),
    "soil10": ("hotter", "warmer-soil-only", 4),
}
VARIANTS = {
    "default": {},
    "column05": {"column_m": 0.5},
    "column2": {"column_m": 2.0},
    "fine5mm": {"fine_m": 0.005},
    "evap10cm": {"evap": 0.10},
    "evap15cm": {"evap": 0.15},
}


def spec_of(name):
    slug, sid, li = LEVELS[name]
    return next(s for s in QUESTIONS[slug].series if s.id == sid).levels[li]


def seed_of(name):
    slug, sid, li = LEVELS[name]
    return task_seed(f"v09|weather|{slug}|{sid}|{int(li)}")


def umol(sim):
    return 1e6 * sim["summary"]["h2_uptake_mol_m2"]


def chunk(args):
    a, b, variant, names = args
    v = VARIANTS[variant]
    dz = LY.grid(**{k: x for k, x in v.items() if k != "evap"})
    out = []
    per_level = {n: UW.draws("weather", a, b, UW.constant_inputs(spec_of(n)), seed_of(n)) for n in names}
    for i in range(b - a):
        d0 = per_level[names[0]][i]
        win = WX.window("event", d0["window_index"])
        row = {"draw": d0["draw"], "window_index": d0["window_index"], "levels": {}}
        cache = {}
        for n in names:
            d = per_level[n][i]
            o = UW.evaluate_draw(spec_of(n), d, win, keep_twin_result=True)
            res = o.get("__result__")
            if o["refused"] is not None and "stale" in str(o["refused"]).lower():
                raise RuntimeError(f"Evidence changed during layered sweep: {o['refused']}")
            if o["refused"] is not None or res is None:
                row["levels"][n] = {"refused": o["refused"] or "no result"}
                continue
            base, iv = res["baseline"], res["intervened"]
            pb, pi = Parameters(**base["parameters"]), Parameters(**iv["parameters"])
            key = json.dumps([base["parameters"], base["forcing"]], sort_keys=True)
            try:
                if key not in cache:
                    theta0 = pb.air_dry_water_mm / (1000.0 * pb.depth_m)
                    spin = scale_evaporation([dict(f) for f in win["spinup"]], float(d["params"].get(EVAPORATION_FACTOR, 1.0)))
                    ev = v.get("evap")
                    s = LY.simulate(theta0, spin, pb, dz=dz, evaporation_depth_m=ev)
                    lb = LY.simulate(s["final_theta"], base["forcing"], pb, dz=s["dz_m"], evaporation_depth_m=ev)
                    one = LY.simulate(theta0, spin, pb, dz=[pb.depth_m])
                    one = LY.simulate(one["final_theta"], base["forcing"], pb, dz=[pb.depth_m])
                    cache[key] = (s["final_theta"], s["dz_m"], lb, umol(one))
                    if "inputs" not in row:
                        f = base["forcing"]
                        temps = [t for x in f for t in x.get("temp_profile_c", [x["temp_c"]])]
                        row["inputs"] = {"event_mm": f[0].get("water_mm", 0.0), "rain_mm": sum(x.get("water_mm", 0.0) for x in f),
                                         "evaporation_mm": sum(x["evaporation_mm"] for x in f),
                                         "mean_temp_c": sum(temps) / len(temps), "max_temp_c": max(temps),
                                         **{k: base["parameters"][k] for k in (
                                             "depth_m", "retention_b", "k_h2_s", "porosity", "dry_activity_floor",
                                             "evaporable_water_stage2_mm", "field_capacity_fraction", "drainage_fraction_day",
                                             "psi_entry_mpa", "wet_activation_mpa", "dry_threshold_mpa", "high_temp_h2_c",
                                             "q10", "air_dry_water_mm")}}
                theta_s, spin_grid, lb, one_b = cache[key]
                li = LY.simulate(theta_s, iv["forcing"], pi, dz=spin_grid, evaporation_depth_m=v.get("evap"))
                row["levels"][n] = {
                    "refused": None,
                    "bucket_base": umol(base), "bucket_iv": umol(iv), "bucket_check": one_b,
                    "bucket_overflow_base_mm": o.get("baseline_overflow_mm"), "bucket_overflow_iv_mm": o.get("overflow_mm"),
                    "layered_base": umol(lb), "layered_iv": umol(li),
                    "wet_base_m": lb["summary"]["max_wetted_depth_m"], "wet_iv_m": li["summary"]["max_wetted_depth_m"],
                    "wet_event_base_m": lb["trajectory"][0]["wetted_depth_m"], "wet_event_iv_m": li["trajectory"][0]["wetted_depth_m"],
                    "outflow_base_mm": lb["summary"]["outflow_mm"], "outflow_iv_mm": li["summary"]["outflow_mm"]}
            except ValueError as exc:
                row["levels"][n] = {"refused": f"layered: {exc}"}
        out.append(row)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--start", type=int, default=0)
    ap.add_argument("--stop", type=int, required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--chunk", type=int, default=32)
    ap.add_argument("--variant", default="default", choices=sorted(VARIANTS))
    ap.add_argument("--levels", default=",".join(LEVELS))
    a = ap.parse_args()
    names = a.levels.split(",")
    jobs = [(s, min(s + a.chunk, a.stop), a.variant, names) for s in range(a.start, a.stop, a.chunk)]
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    dest = out / f"{a.variant}_{a.start}_{a.stop}.jsonl"
    with ProcessPoolExecutor(a.workers) as ex, open(dest.with_suffix(".tmp"), "w") as fh:
        for rows in ex.map(chunk, jobs):
            for r in rows:
                fh.write(json.dumps(r, sort_keys=True) + "\n")
    dest.with_suffix(".tmp").replace(dest)
    print("wrote", dest)


if __name__ == "__main__":
    main()
