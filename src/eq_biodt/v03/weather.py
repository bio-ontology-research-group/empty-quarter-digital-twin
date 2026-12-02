"""Real site weather as forcing of the question baseline and of an annual budget (v0.9, real-weather design).

The weather library (data/external/weather_library/weather_library.npz, built by reproducibility/v09/weather_library.py
from the Open-Meteo archive files of the 66 sites, 2022 to 2025) holds per site and local day the rain, the reference
evapotranspiration ET0 and the 24 hourly soil temperatures (0 to 7 cm). Three kinds of forcing are cut from it:

* event windows: every site-day with rain at or above EVENT_THRESHOLD_MM is day 0 of a 14-day window with the actual
  daily rain, ET0 (the evaporative demand) and hourly soil temperature;
* dry windows: 14-day windows in which no day has rain at or above DRY_THRESHOLD_MM, chosen to cover sites and seasons
  evenly (DRY_PER_SITE_SEASON per site and season);
* site-years: every site and calendar year with complete data.

A window run starts from the air-dry equilibrium of the sampled air-dry water potential (as scenario.build) and is spun
up over the SPINUP_DAYS days before the window with the actual forcing and the parameters of the run; a site-year starts
from the air-dry equilibrium on 1 January. Atmospheric H2 and CO scale with the sampled pressure and the mean soil
temperature of the run (scenario.gas_scale), one factor per run as in the scenario design.
"""
from __future__ import annotations

from dataclasses import replace
import hashlib
from pathlib import Path

import numpy as np

from .process import Parameters, State, simulate
from .scenario import equilibrium_water_mm, gas_scale, reference_initial_water_mm, scale_evaporation

LIBRARY_PATH = Path(__file__).resolve().parents[3] / "data" / "external" / "weather_library" / "weather_library.npz"
EVENT_THRESHOLD_MM = 2.34        # depth that lifts the reference layer above the activation threshold (scenario registry)
DRY_THRESHOLD_MM = 0.1
DAYS = 14
SPINUP_DAYS = 14
DRY_PER_SITE_SEASON = 8
HOT_SOIL_C = 50.0
SEASONS = ("DJF", "MAM", "JJA", "SON")
KINDS = ("event", "dry", "year")

_LIB: dict = {}


def season_of(month: int) -> str:
    return SEASONS[(int(month) % 12) // 3]


def event_window_starts(rain: np.ndarray, threshold: float = EVENT_THRESHOLD_MM, days: int = DAYS,
                        spinup: int = SPINUP_DAYS) -> np.ndarray:
    """Day indices d of one site with rain[d] >= threshold and a complete spin-up and window (spinup <= d <= n - days)."""
    d = np.flatnonzero(np.asarray(rain) >= threshold)
    return d[(d >= spinup) & (d + days <= len(rain))]


def dry_window_candidates(rain: np.ndarray, threshold: float = DRY_THRESHOLD_MM, days: int = DAYS,
                          spinup: int = SPINUP_DAYS) -> np.ndarray:
    """Start days d of one site whose `days`-day window has no day with rain >= threshold (spin-up complete)."""
    wet = (np.asarray(rain) >= threshold).astype(int)
    c = np.concatenate([[0], np.cumsum(wet)])
    n = len(wet)
    d = np.arange(spinup, n - days + 1)
    return d[(c[d + days] - c[d]) == 0]


def pick_evenly(candidates: np.ndarray, k: int) -> np.ndarray:
    """k candidates at evenly spaced ranks (all of them when there are at most k)."""
    c = np.asarray(candidates)
    if len(c) <= k:
        return c
    return c[np.unique(np.floor((np.arange(k) + .5) * len(c) / k).astype(int))]


def load_library(path: Path | None = None) -> dict:
    """The library arrays (cached): sites, lon, lat, dates, rain [site, day], et0 [site, day], soil [site, day, hour]
    (C; nan = missing) and the window tables event/dry (site index, day index) and years (site index, year)."""
    path = Path(path or LIBRARY_PATH)
    key = str(path)
    if key not in _LIB:
        z = np.load(path, allow_pickle=False)
        soil = z["soil_temperature_dc"].astype(float) / 10.0
        soil[z["soil_temperature_dc"] == np.iinfo(np.int16).min] = np.nan
        dates = z["dates"].astype("datetime64[D]")
        months = dates.astype("datetime64[M]").astype(int) % 12 + 1
        years = dates.astype("datetime64[Y]").astype(int) + 1970
        _LIB[key] = {"sites": [str(s) for s in z["sites"]], "lon": z["site_longitude"].astype(float),
                     "lat": z["site_latitude"].astype(float), "dates": dates, "month": months, "year": years,
                     "rain": z["rain_cmm"].astype(float) / 100.0, "et0": z["et0_cmm"].astype(float) / 100.0, "soil": soil,
                     "event": z["event_windows"], "dry": z["dry_windows"], "years": z["site_years"],
                     "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}
    return _LIB[key]


def library_sha256(path: Path | None = None) -> str:
    return load_library(path)["sha256"]


def count(kind: str, lib: dict | None = None) -> int:
    lib = lib or load_library()
    return int(len(lib[{"event": "event", "dry": "dry", "year": "years"}[kind]]))


def _days(lib: dict, s: int, lo: int, hi: int) -> list[dict]:
    out = []
    for d in range(lo, hi):
        prof = [float(v) for v in lib["soil"][s, d]]
        out.append({"water_mm": float(lib["rain"][s, d]), "nacl_mol_l": 0.0, "evaporation_mm": float(lib["et0"][s, d]),
                    "temp_c": sum(prof) / len(prof), "temp_profile_c": prof})
    return out


def _span(lib: dict, kind: str, index: int) -> tuple[int, int, int]:
    if kind not in KINDS:
        raise ValueError(f"unknown window kind {kind!r}")
    if kind == "year":
        s, year = (int(v) for v in lib["years"][int(index)])
        days = np.flatnonzero(lib["year"] == year)
        return s, int(days[0]), int(days[-1]) + 1
    s, lo = (int(v) for v in lib[kind][int(index)])
    return s, lo, lo + DAYS


def attributes(kind: str, index: int, lib: dict | None = None) -> dict:
    """Attributes of one window (site, date, soil temperature, rain and ET0 summaries)."""
    lib = lib or load_library()
    s, lo, hi = _span(lib, kind, index)
    soil = lib["soil"][s, lo:hi]
    rain = lib["rain"][s, lo:hi]
    return {"kind": kind, "index": int(index), "site": lib["sites"][s], "site_index": s,
            "longitude": float(lib["lon"][s]), "latitude": float(lib["lat"][s]),
            "start_date": str(lib["dates"][lo]), "year": int(lib["year"][lo]), "month": int(lib["month"][lo]),
            "season": season_of(lib["month"][lo]) if kind != "year" else "year",
            "mean_soil_temp_c": float(soil.mean()), "max_soil_temp_c": float(soil.max()), "min_soil_temp_c": float(soil.min()),
            "days_soil_above_50": int((soil.max(axis=1) > HOT_SOIL_C).sum()),
            "event_mm": float(rain[0]), "rain_total_mm": float(rain.sum()),
            "rain_days": int((rain >= DRY_THRESHOLD_MM).sum()), "event_days": int((rain >= EVENT_THRESHOLD_MM).sum()),
            "et0_mean_mm": float(lib["et0"][s, lo:hi].mean()),
            "spinup_rain_mm": float(lib["rain"][s, lo - SPINUP_DAYS:lo].sum()) if kind != "year" else 0.0}


def window(kind: str, index: int, lib: dict | None = None) -> dict:
    """Forcing, spin-up forcing and attributes of window `index` of `kind` ('event', 'dry' or 'year')."""
    lib = lib or load_library()
    s, lo, hi = _span(lib, kind, index)
    spin = [] if kind == "year" else _days(lib, s, lo - SPINUP_DAYS, lo)
    return {"kind": kind, "id": f"{kind}:{lib['sites'][s]}:{lib['dates'][lo]}", "forcing": _days(lib, s, lo, hi),
            "spinup": spin, "attributes": attributes(kind, index, lib)}


ATTRIBUTE_KEYS = ("site_index", "longitude", "latitude", "year", "month", "mean_soil_temp_c", "max_soil_temp_c",
                  "min_soil_temp_c", "days_soil_above_50", "event_mm", "rain_total_mm", "rain_days", "event_days",
                  "et0_mean_mm", "spinup_rain_mm")


def attribute_table(kind: str, lib: dict | None = None) -> dict[str, np.ndarray]:
    """Attributes of every window of `kind` as arrays (same values as window(...)['attributes'], without the forcing)."""
    lib = lib or load_library()
    tab = lib[{"event": "event", "dry": "dry", "year": "years"}[kind]]
    out = {k: [] for k in ATTRIBUTE_KEYS}
    for i in range(len(tab)):
        a = attributes(kind, i, lib)
        for k in ATTRIBUTE_KEYS:
            out[k].append(a[k])
    return {k: np.array(v) for k, v in out.items()}


def strata(kind: str = "event", lib: dict | None = None) -> dict[str, np.ndarray]:
    """Boolean masks over the windows of `kind`: hot / mild (window mean soil temperature above / at or below the median
    of the windows), small_event / large_event (day-0 depth below / at or above the median), the four seasons of day 0
    and soil_above_50 / soil_below_50 (daily maximum soil temperature above 50 C on any day of the window or on none)."""
    a = attribute_table(kind, lib)
    hot = a["mean_soil_temp_c"] > np.median(a["mean_soil_temp_c"])
    out = {"hot": hot, "mild": ~hot}
    if kind == "event":
        small = a["event_mm"] < np.median(a["event_mm"])
        out.update({"small_event": small, "large_event": ~small})
    for j, s in enumerate(SEASONS):
        out[f"season_{s.lower()}"] = np.array([(int(m) % 12) // 3 == j for m in a["month"]])
    above = a["days_soil_above_50"] > 0
    out.update({"soil_above_50": above, "soil_below_50": ~above})
    return out


def build(win: dict, scenario: dict | None, p: Parameters, evaporation_factor: float = 1.0) -> dict:
    """Forcing, initial state and parameters of the baseline in a real window (the counterpart of scenario.build).

    scenario may hold psi_air_dry_mpa and surface_pressure_hpa (sampled as in the scenario design). `evaporation_factor`
    (v0.10) multiplies the ET0 of every day of the spin-up and of the window. Raises ValueError when the spin-up leaves
    the temperature domain of the parameters (the run is then refused)."""
    s = dict(scenario or {})
    forcing = scale_evaporation([dict(f) for f in win["forcing"]], evaporation_factor)
    temp = sum(f["temp_c"] for f in forcing) / len(forcing)
    psi = s.get("psi_air_dry_mpa")
    water = reference_initial_water_mm(p) if psi is None else equilibrium_water_mm(float(psi), p)
    k = gas_scale(s.get("surface_pressure_hpa"), temp) if s.get("surface_pressure_hpa") is not None else 1.0
    params = p if k == 1.0 else replace(p, h2_mol_m3=p.h2_mol_m3 * k, co_mol_m3=p.co_mol_m3 * k)
    if psi is not None:
        params = replace(params, air_dry_water_mm=water)
    initial = State(water, 0.0)
    if win.get("spinup"):
        end = simulate(initial, scale_evaporation(win["spinup"], evaporation_factor), params)["summary"]
        initial = State(end["final_water_mm"], end["final_salt_mol_m2"])
    return {"forcing": forcing, "initial": initial, "params": params, "temp_c": temp,
            "event_mm": float(forcing[0].get("water_mm", 0.0)), "gas_scale": k, "window": win["id"],
            "air_dry_water_mm": water}
