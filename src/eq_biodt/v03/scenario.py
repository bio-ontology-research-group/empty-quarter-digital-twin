"""Scenario settings of the 14-day question baseline as sampled inputs (v0.9, design D1).

The v0.8 questions fixed one reference scenario: soil at 25 C, evaporative demand 1 mm/day, 1.8 mm initial water, sea-level
gas concentrations (996.2 hPa at 25 C) and one 12 mm rain event on day 1. In v0.9 each setting can be drawn from site
measurements or reanalysis at the sampled sites (data/external/twin_scenario_ranges.json, built by
reproducibility/v09/scenario_registry.py):

* temp_c: soil temperature of the window (constant);
* evaporation_mm: evaporative demand, removed only while water is available (reference evapotranspiration is its analogue);
* psi_air_dry_mpa: the soil starts in vapour equilibrium with air of the measured humidity (Kelvin water potential),
  converted to water through the SAME Campbell retention curve as the run, so initial water co-varies with psi_e, b, porosity;
* surface_pressure_hpa: atmospheric H2 and CO scale as P/T at constant mole fraction;
* event_mm: depth of the day-1 rain event.

A setting absent from the scenario dict keeps its v0.8 value, so `build(None, p)` is exactly the v0.8 baseline.
"""
from __future__ import annotations

from dataclasses import replace
import hashlib
import json
from math import isfinite
from pathlib import Path

from .process import Parameters, State

REGISTRY_PATH = Path(__file__).resolve().parents[3] / "data" / "external" / "twin_scenario_ranges.json"
SCENARIO_STATUSES = {"measured_at_site_visits", "reanalysis_at_sites", "derived_from_measurement",
                     "modeller_assumption", "not_available"}
REFERENCE = {"temp_c": 25.0, "evaporation_mm": 1.0, "psi_air_dry_mpa": None, "surface_pressure_hpa": None,
             "event_mm": 12.0, "event_mm_nasapower": 12.0}
DAYS = 14
REFERENCE_INITIAL_WATER_MM = 1.8
_DEFAULT_INITIAL_WATER_MM = 1.8
REFERENCE_DEPTH_M = 0.1           # depth of the mixed layer in v0.8 and v0.9 (process.Parameters default)
# v0.10 sampled input that is not a process parameter: a factor on the evaporative demand of the forcing
EVAPORATION_FACTOR = "evaporation_demand_factor"
R_GAS = 8.314462618
T_REF_K = 298.15
# The v0.8 constant 2.13e-5 mol m-3 H2 at 0.53 ppm implies 40.19 mol m-3 of air, i.e. 996.2 hPa at 25 C.
N_AIR_REF = 2.13e-5 / 0.53e-6
P_REF_HPA = N_AIR_REF * R_GAS * T_REF_K / 100.0
KNOTS = ("p05", "p25", "p50", "p75", "p95")
KNOT_U = (0.05, 0.25, 0.50, 0.75, 0.95)

_CACHE: dict = {}


def load_scenario_ranges(path: Path | None = None) -> dict[str, dict]:
    path = Path(path or REGISTRY_PATH)
    if str(path) not in _CACHE:
        doc = json.loads(path.read_text())
        out = {}
        for e in doc["inputs"]:
            if e["status"] not in SCENARIO_STATUSES:
                raise ValueError(f"scenario input {e['id']!r}: unknown status {e['status']!r}")
            q = [e["quantiles"][k] for k in KNOTS]
            if any(b < a for a, b in zip(q, q[1:])):
                raise ValueError(f"scenario input {e['id']!r}: quantiles must be non-decreasing")
            out[e["id"]] = e
        _CACHE[str(path)] = out
    return _CACHE[str(path)]


def scenario_ranges_sha256(path: Path | None = None) -> str:
    return hashlib.sha256(Path(path or REGISTRY_PATH).read_bytes()).hexdigest()


def scenario_inputs(names=None) -> dict:
    """uq_inputs.Input objects (kind 'scenario', dist 'empirical' over p05..p95) for sampled settings."""
    from .uq_inputs import Input
    reg = load_scenario_ranges()
    out = {}
    for n, e in reg.items():
        if names is not None and n not in names:
            continue
        if e["low"] == e["high"]:
            continue                                  # not sampled (placeholder or degenerate)
        out[n] = Input(name=n, kind="scenario", dist="empirical", low=float(e["low"]), value=float(e["value"]),
                       high=float(e["high"]), status=e["status"],
                       knots=tuple(float(e["quantiles"][k]) for k in KNOTS))
    return out


def equilibrium_water_mm(psi_mpa: float, p: Parameters) -> float:
    """Water storage (mm) of the layer at total potential psi through the Campbell curve of `p` (no salt)."""
    if not isfinite(psi_mpa) or psi_mpa >= 0:
        raise ValueError("Equilibrium potential must be negative and finite")
    if psi_mpa >= p.psi_entry_mpa:
        theta = p.porosity
    else:
        theta = p.porosity * (psi_mpa / p.psi_entry_mpa) ** (-1.0 / p.retention_b)
    return 1000.0 * p.depth_m * theta


def gas_scale(pressure_hpa: float | None, temp_c: float) -> float:
    """Concentration multiplier at constant mole fraction relative to the v0.8 air density (996.2 hPa, 25 C)."""
    if pressure_hpa is None:
        return 1.0
    return (pressure_hpa / P_REF_HPA) * (T_REF_K / (temp_c + 273.15))


def event_of(scenario: dict | None) -> float:
    s = scenario or {}
    return float(s.get("event_mm", s.get("event_mm_nasapower", REFERENCE["event_mm"])) or REFERENCE["event_mm"])


def reference_initial_water_mm(p: Parameters) -> float:
    """Initial water of the reference scenario: 1.8 mm in the 10 cm reference layer, held as volumetric water content when
    the layer depth is sampled (v0.10), so a thinner layer starts as dry as the reference layer. Exactly 1.8 at 0.10 m."""
    if p.depth_m == REFERENCE_DEPTH_M or REFERENCE_INITIAL_WATER_MM != _DEFAULT_INITIAL_WATER_MM:
        # a caller that sets REFERENCE_INITIAL_WATER_MM itself (e.g. a boundary scan) gets that value in mm
        return REFERENCE_INITIAL_WATER_MM
    return _DEFAULT_INITIAL_WATER_MM * p.depth_m / REFERENCE_DEPTH_M


def scale_evaporation(forcing: list[dict], factor: float) -> list[dict]:
    """The forcing with the evaporative demand of every day multiplied by `factor` (v0.10 input
    evaporation_demand_factor). Applied to the baseline forcing before any intervention reads or scales it, so both arms
    of a paired comparison carry it. factor 1 returns the forcing unchanged (the v0.9 values exactly)."""
    if factor == 1.0:
        return forcing
    if not isfinite(factor) or factor <= 0:
        raise ValueError("Evaporation demand factor must be positive and finite")
    return [{**f, "evaporation_mm": float(f["evaporation_mm"]) * factor} if "evaporation_mm" in f else dict(f)
            for f in forcing]


def build(scenario: dict | None, p: Parameters, evaporation_factor: float = 1.0) -> dict:
    """Forcing, initial state and parameters of the baseline for one scenario draw (evaporative demand times
    `evaporation_factor`)."""
    s = dict(scenario or {})
    temp = float(s.get("temp_c", REFERENCE["temp_c"]))
    evap = float(s.get("evaporation_mm", REFERENCE["evaporation_mm"]))
    event = event_of(s)
    forcing = [{"water_mm": event if d == 0 else 0.0, "nacl_mol_l": 0.0, "evaporation_mm": evap, "temp_c": temp}
               for d in range(DAYS)]
    forcing = scale_evaporation(forcing, evaporation_factor)
    psi = s.get("psi_air_dry_mpa")
    water = reference_initial_water_mm(p) if psi is None else equilibrium_water_mm(float(psi), p)
    k = gas_scale(s.get("surface_pressure_hpa"), temp) if s.get("surface_pressure_hpa") is not None else 1.0
    params = p if k == 1.0 else replace(p, h2_mol_m3=p.h2_mol_m3 * k, co_mol_m3=p.co_mol_m3 * k)
    if psi is not None:          # the air-dry water of the run is held against evaporation (falling-rate model, D8)
        params = replace(params, air_dry_water_mm=water)
    return {"forcing": forcing, "initial": State(water, 0.0), "params": params, "temp_c": temp, "event_mm": event,
            "gas_scale": k}
