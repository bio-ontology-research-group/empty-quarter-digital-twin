"""v0.9 D10: Sharpe-Schoolfield fit of the measured H2 and CO uptake temperature curves of Hutchinson et al. 2026.

f(T) = A Q10^((T - 25 C)/10) / (1 + exp((dH_d/R) (1/T_h - 1/T))), T in kelvin, fitted per soil and gas to the bulk
oxidation rates of the 9 Antarctic soils (data/external/trace_gas_external/hutchinson2026_tidy.tsv, supplement sheet 6)
at 4 to 80 C (the model has no freezing response; sub-zero points are excluded). Least squares on the rate scaled by the
soil's maximum, multi-start over T_h and dH_d. Writes reviews/v09/thermal_fit.json with the per-soil fits and the median
and interquartile range of dH_d, T_h and Q10 per gas; the sampled dH_d range of the model is the fitted IQR.
Usage: uv run python reproducibility/v09/thermal_fit.py
"""
from __future__ import annotations

import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.optimize import least_squares

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "data/external/trace_gas_external/hutchinson2026_tidy.tsv"
OUT = ROOT / "reviews/v09/thermal_fit.json"
R = 8.314462618
T_REF = 25.0 + 273.15
VAR = {"h2": "H2 oxidation rate (bulk)", "co": "CO oxidation rate (bulk)"}


def model(t_c, a, q10, th_c, dhd_kj):
    t = np.asarray(t_c, float) + 273.15
    th = th_c + 273.15
    return a * q10 ** ((t - T_REF) / 10.) / (1. + np.exp(np.clip(dhd_kj * 1e3 / R * (1. / th - 1. / t), -700, 700)))


def fit_curve(t_c: np.ndarray, rate: np.ndarray) -> dict:
    y = rate / rate.max()
    best = None
    for th0 in (20., 30., 40., 50.):
        for dh0 in (150., 300., 600.):
            x0 = [1., 1.8, th0, dh0]
            r = least_squares(lambda p: model(t_c, *p) - y, x0, bounds=([1e-6, 1.0, 0., 50.], [1e3, 5.0, 80., 3000.]))
            if best is None or r.cost < best.cost:
                best = r
    a, q10, th, dhd = best.x
    pred = model(t_c, *best.x)
    ss_res = float(np.sum((pred - y) ** 2))
    ss_tot = float(np.sum((y - y.mean()) ** 2))
    grid = np.linspace(0, 80, 801)
    return {"q10": float(q10), "th_c": float(th), "dhd_kj_mol": float(dhd), "scale": float(a),
            "r2": 1 - ss_res / ss_tot if ss_tot > 0 else None, "n": int(len(t_c)),
            "t_opt_fit_c": float(grid[np.argmax(model(grid, *best.x))]),
            "at_bound": [k for k, v, lo, hi in (("q10", q10, 1.0, 5.0), ("th_c", th, 0., 80.), ("dhd_kj_mol", dhd, 50., 3000.))
                         if np.isclose(v, lo, rtol=1e-3) or np.isclose(v, hi, rtol=1e-3)]}


def main() -> int:
    if not SRC.exists():
        print(f"thermal_fit: {SRC.relative_to(ROOT)} absent; keeping {OUT.relative_to(ROOT)}")
        return 0
    d = pd.read_csv(SRC, sep="\t")
    d = d[d.measured_variable.isin(VAR.values()) & d.temperature.notna()].copy()
    d["T"] = d.temperature.str.replace(" C", "", regex=False).astype(float)
    out = {"source": str(SRC.relative_to(ROOT)), "reference": "Hutchinson et al. 2026, ISME J 20 wrag020, doi 10.1093/ismejo/wrag020; supplement sheet 6",
           "model": "f(T) = A Q10^((T - 25 C)/10) / (1 + exp((dH_d/R)(1/T_h - 1/T))), T in K; fit on rate / soil maximum, 4-80 C",
           "per_soil": {}, "summary": {}}
    for g, var in VAR.items():
        rows = {}
        for soil, s in d[d.measured_variable == var].groupby("sample_id"):
            s = s[(s["T"] >= 4) & s.value.notna()].sort_values("T")
            if s.value.max() <= 0 or len(s) < 5:
                continue
            rows[soil] = fit_curve(s["T"].to_numpy(), s.value.to_numpy(float))
        out["per_soil"][g] = rows
        summ = {}
        for k in ("dhd_kj_mol", "th_c", "q10", "t_opt_fit_c", "r2"):
            v = np.array([r[k] for r in rows.values() if r[k] is not None], float)
            summ[k] = {"median": float(np.median(v)), "q25": float(np.quantile(v, .25)), "q75": float(np.quantile(v, .75)),
                       "min": float(v.min()), "max": float(v.max()), "n": int(v.size)}
        summ["soils_at_a_bound"] = {s: r["at_bound"] for s, r in rows.items() if r["at_bound"]}
        out["summary"][g] = summ
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
    for g in VAR:
        s = out["summary"][g]
        print(g, {k: (round(s[k]["median"], 2), round(s[k]["q25"], 2), round(s[k]["q75"], 2)) for k in ("dhd_kj_mol", "th_c", "q10", "t_opt_fit_c", "r2")},
              s["soils_at_a_bound"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
