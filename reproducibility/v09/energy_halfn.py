"""Half-sample stability of the determined energy directions (v0.9 D9/D10).

For the energy outputs whose direction the paper reports as determined (N* change and maintenance-power change for the
interventions below, joint design), the share of runs with each sign in the first half of the base sample (first N/2
rows of A and of B, the half used by uq.analyse's convergence check) and in the full sample (A and B). Reads the raw
sweep files (sweeps/<run>/raw on unimatrix) and writes reviews/v09/energy_direction_halfn.json.
Usage: python reproducibility/v09/energy_halfn.py --raw RAW
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "reviews/v09/energy_direction_halfn.json"
LEVELS = {"Drip 10 d": ("drip-or-flood", "irrigation-interval", 2), "Mulch full": ("mulch-shade", "mulch-only", 2),
          "Cloud central": ("cloud-seeding", "seeding-intensity", 2), "Hotter +4 air": ("hotter", "warmer-climate", 3),
          "Hotter +10 soil": ("hotter", "warmer-soil-only", 4), "Shade full": ("mulch-shade", "shade-only", 2),
          "Solar full": ("solar-park", "panel-cover", 2)}
KEYS = ("nstar_change_pct", "maintenance_change_pct")


def shares(v: list) -> dict:
    x = [float(a) for a in v if a is not None]
    n = len(x)
    return {"n": n, "frac_neg": sum(a < 0 for a in x) / n if n else None, "frac_pos": sum(a > 0 for a in x) / n if n else None}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw", type=Path, required=True)
    a = ap.parse_args(argv)
    out = {"design": "joint", "half": "first N/2 rows of A and of B", "levels": {}}
    for name, (slug, sid, li) in LEVELS.items():
        chunks = sorted((json.loads(f.read_text()) for f in a.raw.glob(f"joint__{slug}__{sid}__{li}__*.json")),
                        key=lambda c: c["rows"][0])
        n = int(chunks[0]["n"])
        rows = [r for c in chunks for r in c["outputs"]]
        base_a, base_b = rows[:n], rows[n:2 * n]
        rec = {}
        for k in KEYS:
            val = lambda rr: [(r.get("__energy__") or [{}])[0].get(k) for r in rr]
            full, half = shares(val(base_a + base_b)), shares(val(base_a[: n // 2] + base_b[: n // 2]))
            sign = "frac_neg" if full["frac_neg"] >= full["frac_pos"] else "frac_pos"
            rec[k] = {"full": full, "half": half, "direction": sign, "full_share": full[sign], "half_share": half[sign],
                      "abs_diff_pp": 100 * abs(full[sign] - half[sign])}
        out["levels"][name] = rec
    det = [v for r in out["levels"].values() for v in r.values() if v["full_share"] >= .95]
    out["determined"] = len(det)
    out["min_half_share"] = min(v["half_share"] for v in det)
    out["max_abs_diff_pp"] = max(v["abs_diff_pp"] for v in det)
    out["below_95_in_half"] = [f"{n} {k}" for n, r in out["levels"].items() for k, v in r.items()
                               if v["full_share"] >= .95 and v["half_share"] < .95]
    OUT.write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
    print(json.dumps({k: out[k] for k in ("determined", "min_half_share", "max_abs_diff_pp", "below_95_in_half")}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
