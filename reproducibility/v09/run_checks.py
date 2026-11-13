"""Convergence and cross-machine checks of the v0.9 sweep; results are written into reviews/v09/uq/run_record.json.

convergence: for every level of the joint design, the headline outputs whose 5-95 % interval endpoints move by more
than 5 % of the interval width between N/2 and N (uq.analyse, non-discrete outputs) are flagged.
cross-machine: tasks recomputed on a second machine (python reproducibility/v09/uq.py run ... --out OTHER) are compared
with the sweep's raw files value by value (largest relative difference).
weather: the half-sample check of the real-weather designs (weather_sweep.convergence) and, with --raw-weather and
--other-weather, the same cross-machine comparison for their tasks.
Usage: python reproducibility/v09/run_checks.py [--raw RAW --other OTHER] [--raw-weather RAW --other-weather OTHER]
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RECORD = ROOT / "reviews/v09/uq/run_record.json"


def convergence(uq_dir: Path = ROOT / "reviews/v09/uq/joint") -> dict:
    levels = flagged_levels = flagged = 0
    for f in sorted(uq_dir.glob("*.json")):
        doc = json.loads(f.read_text())
        for s in doc["series"]:
            for lvl in s["levels"]:
                levels += 1
                hit = [k for k in doc["headline"] if lvl["outputs"].get(k, {}).get("convergence", {}).get("flagged")]
                flagged += len(hit)
                flagged_levels += bool(hit)
    return {"design": "joint", "levels_checked": levels, "levels_flagged": flagged_levels, "outputs_flagged": flagged,
            "rule": "5-95 % endpoints move > 5 % of the interval width between N/2 and N (headline outputs)"}


ENERGY_HEADLINE = ("power_change_pct", "nstar_change_pct", "nstar_culture_cells_g", "nstar_basal_cells_g", "coverage_basal")


def energy_convergence(uq_dir: Path = ROOT / "reviews/v09/uq/joint") -> dict:
    """The same N/2 vs N rule for the energy outputs (v0.9 D9) of every level of the joint design."""
    levels = flagged_levels = flagged = 0
    hits = []
    for f in sorted(uq_dir.glob("*.json")):
        doc = json.loads(f.read_text())
        for s in doc["series"]:
            for lvl in s["levels"]:
                en = lvl.get("energy")
                if not en:
                    continue
                levels += 1
                hit = [k for k in ENERGY_HEADLINE if (en["outputs"].get(k) or {}).get("convergence", {}).get("flagged")]
                flagged += len(hit)
                flagged_levels += bool(hit)
                hits += [f"{doc['slug']}|{s['id']}|{lvl['level']}|{k}" for k in hit]
    return {"design": "joint", "levels_checked": levels, "levels_flagged": flagged_levels, "outputs_flagged": flagged,
            "outputs": list(ENERGY_HEADLINE), "flagged": hits,
            "rule": "5-95 % endpoints move > 5 % of the interval width between N/2 and N (energy outputs)"}


def _values(x, out):
    if isinstance(x, dict):
        for k in sorted(x):
            if not k.startswith("__"):
                _values(x[k], out)
    elif isinstance(x, list):
        for v in x:
            _values(v, out)
    elif isinstance(x, (int, float)) and not isinstance(x, bool):
        out.append(float(x))


def cross_machine(raw: Path, other: Path) -> dict:
    n = 0
    worst = 0.0
    files = sorted(other.glob("*.json"))
    for f in files:
        a, b = [], []
        _values(json.loads((raw / f.name).read_text())["outputs"], a)
        _values(json.loads(f.read_text())["outputs"], b)
        if len(a) != len(b):
            raise ValueError(f"{f.name}: different output structure")
        for x, y in zip(a, b):
            n += 1
            if x != y:
                worst = max(worst, abs(x - y) / max(abs(x), abs(y)))
    return {"tasks": len(files), "values": n, "max_relative_difference": worst}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw", type=Path)
    ap.add_argument("--other", type=Path)
    ap.add_argument("--other-machine", default="")
    ap.add_argument("--raw-weather", type=Path)
    ap.add_argument("--other-weather", type=Path)
    a = ap.parse_args(argv)
    rec = json.loads(RECORD.read_text())
    rec["convergence"] = convergence()
    en = energy_convergence()
    if en["levels_checked"]:
        rec["energy_convergence"] = en
    if a.raw and a.other:
        rec["cross_machine"] = {**cross_machine(a.raw, a.other), "machines": a.other_machine}
    if (ROOT / "reviews/v09/uq/weather").exists():
        import sys
        for p in (ROOT / "src", ROOT):
            if str(p) not in sys.path:
                sys.path.insert(0, str(p))
        from reproducibility.v09.weather_sweep import convergence as weather_convergence
        rec["weather_convergence"] = weather_convergence(ROOT / "reviews/v09/uq")
    if a.raw_weather and a.other_weather:
        rec["weather_cross_machine"] = {**cross_machine(a.raw_weather, a.other_weather), "machines": a.other_machine}
    RECORD.write_text(json.dumps(rec, indent=1) + "\n")
    print(json.dumps({k: rec[k] for k in ("convergence",) + (("cross_machine",) if "cross_machine" in rec else ())}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
