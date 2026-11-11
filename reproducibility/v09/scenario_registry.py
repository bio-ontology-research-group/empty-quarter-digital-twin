"""Build the twin scenario-input registry data/external/twin_scenario_ranges.json from the site measurements and
reanalysis summaries in data/external/scenario_ranges.json (v0.9, design D1).

Sampling ranges are the p05-p95 quantiles of each source (empirical, piecewise linear between p05, p25, p50, p75, p95).
Usage: uv run python reproducibility/v09/scenario_registry.py
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "data/external/scenario_ranges.json"
OUT = ROOT / "data/external/twin_scenario_ranges.json"
KNOTS = ("p05", "p25", "p50", "p75", "p95")
REFERENCE = {"temp_c": 25.0, "evaporation_mm": 1.0, "psi_air_dry_mpa": None, "surface_pressure_hpa": None,
             "event_mm": 12.0, "event_mm_nasapower": 12.0}
TEMP_PREFERENCE = ("soil_temp_c", "temp_c_era5land_soil_0_7cm", "temp_c_era5_soil_level1", "temp_c_soil_0_7cm",
                   "temp_c_reanalysis_daily_mean_2m")


def _available(e: dict | None) -> bool:
    return bool(e) and e.get("status") != "not_available" and all(e.get("quantiles", {}).get(k) is not None for k in KNOTS)


def _entry(id_, src: dict, *, unit, meaning, knots=None, note="", extra=None, reference=None) -> dict:
    q = knots or {k: src["quantiles"][k] for k in KNOTS}
    return {"id": id_, "dist": "empirical", "unit": unit, "low": q["p05"], "value": q["p50"], "high": q["p95"],
            "quantiles": q, "status": src["status"], "reference_value": reference, "meaning": meaning,
            "source": {"registry": "data/external/scenario_ranges.json", "id": src["id"], "detail": src.get("source", "")},
            "note": note + " " + src.get("note", ""), **(extra or {})}


def build() -> dict:
    doc = json.loads(SRC.read_text())
    by = {e["id"]: e for e in doc["settings"]}
    out = []
    temp_id = next(i for i in TEMP_PREFERENCE if _available(by.get(i)))
    out.append(_entry("temp_c", by[temp_id], unit="degC", reference=25.0,
                      meaning="Soil temperature of the 14-day scenario (constant over the window)",
                      note=f"Sampled from {temp_id} (year-round daily means of reanalysis soil temperature 0-7 cm; visit air temperatures are daytime and are a check only; the Q10 domain 0-50 C still refuses warmer regimes)."))
    ev = by.get("evaporation_mm_day")
    if _available(ev):
        out.append(_entry("evaporation_mm", ev, unit="mm/day", reference=1.0,
                          meaning="Prescribed evaporative demand; the bucket removes it only while water is available, so "
                                  "reference evapotranspiration (ET0) is the analogue of this demand",
                          note="Reference evapotranspiration from reanalysis at the sites, used as the evaporative demand."))
    else:
        out.append({"id": "evaporation_mm", "dist": "empirical", "unit": "mm/day", "low": 1.0, "value": 1.0, "high": 1.0,
                    "quantiles": {k: 1.0 for k in KNOTS}, "status": "not_available", "reference_value": 1.0,
                    "meaning": "Prescribed evaporative demand (placeholder until a reanalysis ET0 entry exists)",
                    "source": {"registry": "data/external/scenario_ranges.json", "id": "evaporation_mm_day", "detail": ""},
                    "note": "PLACEHOLDER: no evaporation entry is available yet; held at the v0.8 value and not sampled."})
    out.append(_entry("psi_air_dry_mpa", by["psi_air_dry_mpa"], unit="MPa", reference=None,
                      meaning="Water potential of air at the measured relative humidity and temperature (Kelvin); the soil "
                              "starts in vapour equilibrium with it, converted to water through the run's own retention curve",
                      note="reference_value null: the v0.8 reference starts from a fixed 1.8 mm instead."))
    out.append(_entry("surface_pressure_hpa", by["surface_pressure_hpa"], unit="hPa", reference=None,
                      meaning="Station air pressure; atmospheric H2 and CO concentrations scale as P/T at constant mole fraction",
                      note="reference_value null: the v0.8 concentrations correspond to 996.2 hPa at 25 C."))
    for id_, src_id in (("event_mm", "rain_daily_mm_openmeteo"), ("event_mm_nasapower", "rain_daily_mm_nasapower")):
        r = by[src_id]
        q = r["extra"]["wet_day_amount_mm_quantiles_ge2p34"]
        exc = r["extra"]["exceedance_fraction_of_site_days"]
        out.append(_entry(id_, r, unit="mm", reference=12.0, knots={k: q[k] for k in KNOTS},
                          meaning="Depth of the single rain event on day 1, from observed wet days at or above 2.34 mm "
                                  "(the depth that lifts the reference layer above the activation threshold)",
                          note=f"Wet-day amounts >= 2.34 mm, {r['extra']['product']}.",
                          extra={"occurrence": {"fraction_of_site_days_ge_12mm": exc[">=12mm"],
                                                "fraction_of_site_days_ge_2p34mm": exc[">=2.34mm"],
                                                "site_days_ge_12mm": r["extra"]["n_site_days_ge"]["12"],
                                                "site_days": r["extra"]["n_site_days"],
                                                "product": r["extra"]["product"]},
                                 "role": "primary" if id_ == "event_mm" else "sensitivity (second rain product)"}))
    return {"schema": "eq-biodt twin scenario ranges v1",
            "note": "Scenario settings of the 14-day question baseline as sampled inputs (v0.9). Ranges are p05-p95 of "
                    "site-visit measurements or reanalysis at the sampled sites; reference_value is the v0.8 setting.",
            "source_sha256": hashlib.sha256(SRC.read_bytes()).hexdigest(), "inputs": out}


def main() -> int:
    OUT.write_text(json.dumps(build(), indent=1, ensure_ascii=False) + "\n")
    print(f"wrote {OUT.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
