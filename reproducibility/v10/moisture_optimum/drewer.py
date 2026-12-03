#!/usr/bin/env python3
"""Moisture optimum of hydrogen uptake: the model against the 11 soils of Drewer et al. 2026.

The article prints, for each soil, the water-filled pore space (WFPS) at which uptake peaks during drying of a repacked
core 10 cm high at 20 C. The model's uptake at a given WFPS S is C sqrt(D k) tanh(L sqrt(k / D)) with the diffusivity
at air-filled porosity porosity (1 - S) and the activation at the water potential psi_e S^(-b). For every draw of the
process parameters (the draws of the site-weather design) the script locates the WFPS of maximum uptake.

Writes reviews/v10/moisture_optimum/drewer.json. Usage: drewer.py [--n 4096]"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from dataclasses import fields
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "src"))

from eq_biodt.v03 import uq_weather as UW  # noqa: E402
from eq_biodt.v03.process import Parameters, gas_exchange  # noqa: E402

OUT = ROOT / "reviews/v10/moisture_optimum/drewer.json"
SRC = ROOT / "data/external/drewer2026/optima.tsv"
CORE_M, TEMP_C = 0.10, 20.0
GRID = np.arange(0.5, 100.0, 0.5)        # WFPS, percent
MINERAL_DENSITY = 2.65                   # g cm-3, particle density used for the bulk density of the model soil


def optimum(p: Parameters) -> tuple[float, float]:
    flux = [gas_exchange(p.porosity * s / 100.0, TEMP_C, p)["h2_mol_m2_s"] for s in GRID]
    i = int(np.argmax(flux))
    return float(GRID[i]), float(flux[i])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=4096)
    a = ap.parse_args()
    names = {f.name for f in fields(Parameters)}
    opt, peak, b, mass = [], [], [], []
    for d in UW.draws("weather", 0, a.n, [], 0):
        kw = {k: v for k, v in d["params"].items() if k in names}
        kw["depth_m"] = CORE_M
        p = Parameters(**kw)
        o, f = optimum(p)
        opt.append(o)
        peak.append(f)
        b.append(p.retention_b)
        mass.append(1e9 * f / (CORE_M * (1 - p.porosity) * MINERAL_DENSITY * 1000.0))   # nmol kg-1 s-1
    opt, peak, b, mass = map(np.array, (opt, peak, b, mass))
    soils = list(csv.DictReader(open(SRC), delimiter="\t"))
    mineral = [s for s in soils if s["land_use"] != "peatland"]
    obs = np.array([float(s["optimum_wfps_pct"]) for s in mineral])
    obs_all = np.array([float(s["optimum_wfps_pct"]) for s in soils])
    q = lambda x, v: float(np.quantile(x, v))
    lo, hi = q(opt, .05), q(opt, .95)
    rho_b = spearmanr(b, opt)
    clay = np.array([float(s["clay_pct"]) for s in mineral])
    rho_clay = spearmanr(clay, obs)
    umax = np.array([float(s["max_uptake_nmol_kg_s"]) for s in mineral])
    res = {
        "n_draws": int(a.n), "core_m": CORE_M, "temp_c": TEMP_C, "grid_step_pct": 0.5,
        "model_optimum_wfps_pct": {"q05": lo, "median": q(opt, .5), "q95": hi, "min": float(opt.min()), "max": float(opt.max())},
        "model_share_interior_optimum": float(np.mean((opt > GRID[0]) & (opt < GRID[-1]))),
        "model_share_optimum_10_to_40": float(np.mean((opt >= 10) & (opt <= 40))),
        "observed_optimum_wfps_pct": {"mineral_min": float(obs.min()), "mineral_max": float(obs.max()),
                                      "mineral_median": float(np.median(obs)), "peat": float(obs_all[[s["land_use"] == "peatland" for s in soils]][0])},
        "n_mineral": int(len(mineral)), "n_soils": int(len(soils)),
        "mineral_within_model_range": int(np.sum((obs >= lo) & (obs <= hi))),
        "all_within_model_range": int(np.sum((obs_all >= lo) & (obs_all <= hi))),
        "mineral_within_model_envelope": int(np.sum((obs >= opt.min()) & (obs <= opt.max()))),
        "model_spearman_retention_b_optimum": {"rho": float(rho_b.statistic), "p": float(rho_b.pvalue)},
        "observed_spearman_clay_optimum": {"rho": float(rho_clay.statistic), "p": float(rho_clay.pvalue), "n": int(len(mineral))},
        "model_peak_uptake_nmol_kg_s": {"q05": q(mass, .05), "median": q(mass, .5), "q95": q(mass, .95)},
        "observed_peak_uptake_nmol_kg_s": {"mineral_min": float(umax.min()), "mineral_max": float(umax.max()), "mineral_median": float(np.median(umax))},
        "mineral_peak_within_model_range": int(np.sum((umax >= q(mass, .05)) & (umax <= q(mass, .95)))),
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(res, indent=1, sort_keys=True) + "\n")
    print(json.dumps(res, indent=1, sort_keys=True))


if __name__ == "__main__":
    main()
