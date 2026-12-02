#!/usr/bin/env python3
"""LaTeX macros (prefix \\Bd) of the retention-exponent boundary analysis, written from the committed outputs in
reviews/v10/boundary/. `expectations()` returns {macro name: printed value} for the number checker.
Usage: numbers.py   (writes paper/tables/v10_boundary_numbers.tex)"""
from __future__ import annotations

import csv
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
R = ROOT / "reviews/v10/boundary"
OUT = ROOT / "paper/tables/v10_boundary_numbers.tex"
NAME = {"four": "Four", "mulch": "Mulch", "panel": "Panel", "shade": "Shade"}
SWEEPS = {"k_h2_s": "K", "depth_m": "L", "evaporation_mm": "Evap", "event_mm": "Event"}


def f(x, d=1):
    return f"{x:.{d}f}"


def sg(x, d=1):
    return ("$-$" if round(x, d) < 0 else "") + f"{abs(x):.{d}f}"


def tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def bstar(s):
    return "none" if s in ("", None) else f(float(s))


def values() -> dict[str, str]:
    M: dict[str, str] = {}
    v = json.loads((R / "verify_v08.json").read_text())
    eb = v["extra_boundaries_floor0_b"]
    M["BdVerFourStar"], M["BdVerPanelStar"] = f(eb["four"]), f(eb["panel"])
    tri = lambda x: (x - 2) ** 2 / 8 if x <= 4 else 1 - (6 - x) ** 2 / 8
    M["BdVerPanelPriorBelow"] = f(100 * tri(eb["panel"]))
    M["BdVerConfirmed"], M["BdVerChecks"] = str(v["n_confirmed"]), str(v["n_checks"])
    ref = {(r["contrast"], r["a0"]): r for r in tsv(R / "boundary_reference.tsv")}
    for k, n in NAME.items():
        for a0, w in (("zero", "Zero"), ("reference", "Ref")):
            M[f"Bd{n}Star{w}"] = bstar(ref[(k, a0)]["b_star"])
    sw = tsv(R / "boundary_sweeps.tsv")
    for k, n in NAME.items():
        for var, w in SWEEPS.items():
            pts = [r for r in sw if r["contrast"] == k and r["a0"] == "reference" and r["varied"] == var and r["init"] == "theta"]
            b = [float(r["b_star"]) for r in pts if r["b_star"] != ""]
            M[f"Bd{n}{w}Low"], M[f"Bd{n}{w}High"] = (f(min(b)), f(max(b))) if b else ("none", "none")
            M[f"Bd{n}{w}NoRoot"] = str(len(pts) - len(b))
    env = json.loads((R / "envelope_summary.json").read_text())
    M["BdEnvDraws"] = f"{env['n']:,}"
    for k, n in NAME.items():
        c = env["contrasts"][k]
        q = c["b_star_quantiles_over_draws_with_root"]
        nv = c["n_valid"]
        M[f"Bd{n}EnvMed"], M[f"Bd{n}EnvLow"], M[f"Bd{n}EnvHigh"] = (f(q["median"]), f(q["q05"]), f(q["q95"])) if q else ("none",) * 3
        M[f"Bd{n}EnvNoRoot"] = f(100 * c["n_no_root"] / nv)
        M[f"Bd{n}EnvNoRootNeg"] = f(100 * c["n_no_root_negative"] / nv)
        M[f"Bd{n}EnvNoRootPos"] = f(100 * c["n_no_root_positive"] / nv)
        M[f"Bd{n}EnvMulti"] = str(c["n_multi_root"])
        M[f"Bd{n}EnvPriorBelow"] = f(100 * c["prior_mass_below_median_b_star"]) if q else "none"
        M[f"Bd{n}EnvNegShare"] = f(100 * c["mean_prior_mass_negative"])
    pub = {(r["source"], r["soil"]): r for r in tsv(R / "published_exponents.tsv")}
    for key, name in ((("Clapp and Hornberger 1978", "sand"), "BdClappSand"), (("Cosby et al. 1984", "sand"), "BdCosbySand")):
        b = pub.get(key, {}).get("b", "")
        M[name] = f(float(b), 2) if b else "n/a"
    return M


def expectations() -> dict[str, str]:
    """{macro name: printed value}, recomputed from the committed outputs."""
    return values()


def main():
    M = values()
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text("".join(f"\\newcommand{{\\{k}}}{{{M[k]}}}\n" for k in sorted(M)))
    print(f"{len(M)} macros -> {OUT}")


if __name__ == "__main__":
    main()
