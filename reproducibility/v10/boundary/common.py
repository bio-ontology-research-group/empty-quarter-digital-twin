"""Shared helpers of the retention-exponent boundary analysis.

A contrast is a paired comparison at the reference scenario (one 12 mm rain event, 14 days): four showers against one
event, full organic mulch, full solar-panel cover, full shade net. Its output is the percentage change of 14-day H2
uptake, 100 * delta / (u - delta) with u the uptake of the intervened run and delta its paired difference. The boundary
b* is the root in the Campbell retention exponent b (searched on [2, 6]) at which this change is zero.

Model settings: release "0.8" is the model the reviewers ran (v0.8 four-shower days 1, 4, 7, 10; dry-activity floor 0;
evaporation at the full demand until the bucket is empty). Release "0.9" is the current model; its reference values are
the central values of the registry entries added in v0.9 (floor a0, critical evaporable water W_c, inactivation
temperatures and deactivation enthalpies). Initial water is held at one volumetric content (0.018, i.e. 1.8 mm in the
10 cm reference layer) whatever the layer depth, as in the reviewers' depth table; init="mm" keeps 1.8 mm instead.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "src"))

from eq_biodt.v03 import scenario as _scen  # noqa: E402
from eq_biodt.v03.questions import QUESTIONS, QUESTIONS_V08, evaluate  # noqa: E402
from eq_biodt.v03.uq_inputs import load_parameter_ranges  # noqa: E402

REVIEWS = ROOT / "reviews/v10/boundary"
CONTRASTS = {
    "four": ("rain-pattern", "rain-schedule", "four"),
    "mulch": ("mulch-shade", "mulch-only", 1.0),
    "panel": ("solar-park", "panel-cover", 1.0),
    "shade": ("mulch-shade", "shade-only", 1.0),
}
LABELS = {"four": "four showers", "mulch": "full mulch", "panel": "full panel cover", "shade": "full shade net"}
V09_PARAMS = ("dry_activity_floor", "evaporable_water_stage2_mm", "high_temp_h2_c", "high_temp_co_c",
              "deactivation_h2_kj_mol", "deactivation_co_kj_mol")
B_LO, B_HI = 2.0, 6.0
B_GRID = np.linspace(B_LO, B_HI, 17)
REF_DEPTH_M = 0.1
REF_INITIAL_MM = 1.8


def spec_of(key: str, release: str = "0.9"):
    slug, series, x = CONTRASTS[key]
    q = (QUESTIONS_V08 if release == "0.8" else QUESTIONS)[slug]
    return next(l for s in q.series if s.id == series for l in s.levels if l.x == x)


def reference_params(release: str = "0.9") -> dict:
    """Parameter values of the reference model. Release 0.8: process defaults (nothing set)."""
    if release == "0.8":
        return {}
    reg = load_parameter_ranges()
    return {k: float(reg[k]["value"]) for k in V09_PARAMS}


def initial_water_mm(depth_m: float, init: str = "theta") -> float:
    if init == "mm" or depth_m == REF_DEPTH_M:
        return REF_INITIAL_MM
    return round(REF_INITIAL_MM * depth_m / REF_DEPTH_M, 12)


def change_pct(key: str, release: str = "0.9", params: dict | None = None, constants: dict | None = None,
               evap_mm: float = 1.0, event_mm: float = 12.0, init: str = "theta") -> float | None:
    """Percentage change of 14-day H2 uptake of contrast `key`. `params` overrides the reference parameters.
    None when the run is refused or the baseline uptake is zero."""
    p = {**reference_params(release), **(params or {})}
    scen = None if (evap_mm == 1.0 and event_mm == 12.0) else {"evaporation_mm": float(evap_mm), "event_mm": float(event_mm)}
    saved = _scen.REFERENCE_INITIAL_WATER_MM
    _scen.REFERENCE_INITIAL_WATER_MM = initial_water_mm(float(p.get("depth_m", REF_DEPTH_M)), init)
    try:
        d = evaluate(spec_of(key, release), constants=constants, params=p, scenario=scen)
    finally:
        _scen.REFERENCE_INITIAL_WATER_MM = saved
    u, delta = d["h2_uptake_umol_m2"], d["h2_uptake_contrast_umol_m2"]
    if d.get("__refused__") or u is None or delta is None or not (u - delta):
        return None
    return 100.0 * delta / (u - delta)


def scan_roots(f, grid=B_GRID, xtol: float = 1e-3) -> dict:
    """Sign changes of f(b) on the grid (linear bracketing, then Brent). Returns the values on the grid, all roots in
    ascending order, and the sign of f at both ends."""
    vals = [f(float(b)) for b in grid]
    roots = []
    for (b1, v1), (b2, v2) in zip(zip(grid, vals), list(zip(grid, vals))[1:]):
        if v1 is None or v2 is None:
            continue
        if v1 * v2 < 0:
            try:
                roots.append(float(brentq(lambda b: f(float(b)), float(b1), float(b2), xtol=xtol)))
            except (TypeError, ValueError):
                pass
        elif v1 == 0:
            roots.append(float(b1))
    ok = vals[0] is not None and vals[-1] is not None
    return {"values": vals, "roots": roots, "sign_lo": int(np.sign(vals[0])) if vals[0] is not None else 0,
            "sign_hi": int(np.sign(vals[-1])) if vals[-1] is not None else 0, "valid": ok}


def tri_cdf(x, lo: float = 2.0, mode: float = 4.0, hi: float = 6.0):
    """CDF of the triangular prior of the retention exponent (registry: 2, 4, 6)."""
    x = np.clip(np.asarray(x, float), lo, hi)
    return np.where(x <= mode, (x - lo) ** 2 / ((hi - lo) * (mode - lo)), 1 - (hi - x) ** 2 / ((hi - lo) * (hi - mode)))


def negative_prior_mass(roots: list, sign_lo: int) -> float:
    """Prior mass of b in [2, 6] where the change is negative, from the roots and the sign at b = 2."""
    edges = [B_LO, *roots, B_HI]
    mass, sign = 0.0, sign_lo
    for a, b in zip(edges, edges[1:]):
        if sign < 0:
            mass += float(tri_cdf(b) - tri_cdf(a))
        sign = -sign
    return mass


def b_star(f_pct_of_b) -> dict:
    """Boundary summary of one contrast under fixed other inputs. status: crossing / always_negative / always_positive."""
    s = scan_roots(f_pct_of_b)
    status = ("crossing" if s["roots"] else "always_negative" if s["sign_lo"] < 0 else "always_positive")
    if not s["valid"]:
        status = "undefined"
    return {"b_star": s["roots"][0] if s["roots"] else None, "n_roots": len(s["roots"]), "status": status,
            "sign_at_2": s["sign_lo"], "sign_at_6": s["sign_hi"], "change_at_2": s["values"][0],
            "change_at_4": s["values"][8], "change_at_6": s["values"][-1], "roots": s["roots"]}


def fmt(x, nd: int = 3):
    return "" if x is None else f"{x:.{nd}f}"
