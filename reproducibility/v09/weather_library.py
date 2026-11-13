"""Build the weather library data/external/weather_library/ from the Open-Meteo archive files of the 66 sites
(data/external/openmeteo_sites/site_*.json.gz, 2022 to 2025; untrusted downloads, parsed as data only).

weather_library.npz (compressed):
  sites [S] site ids; site_longitude, site_latitude [S] (site coordinates of the request); grid_longitude,
  grid_latitude, grid_elevation_m [S] (grid cell of the response); dates [D] local days;
  rain_cmm [S, D] daily precipitation in 0.01 mm; et0_cmm [S, D] daily FAO reference evapotranspiration in 0.01 mm;
  soil_temperature_dc [S, D, 24] hourly soil temperature 0 to 7 cm of each local day in 0.1 C (int16; minimum = missing);
  event_windows [n, 2] (site index, day index of day 0), dry_windows [n, 2], site_years [n, 2] (site index, year).
weather_library.provenance.json: source digests, units, window rules, missing data and summary counts.

Window rules are those of src/eq_biodt/v03/weather.py. Numbered sites come first, by number, then the named sites.
Usage: python -I reproducibility/v09/weather_library.py
"""
from __future__ import annotations

import gzip
import hashlib
import json
from pathlib import Path
import re
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from eq_biodt.v03 import weather as W  # noqa: E402

SRC = ROOT / "data/external/openmeteo_sites"
OUT = ROOT / "data/external/weather_library"
MISSING = np.iinfo(np.int16).min


def _fixed(values: list, scale: int, name: str, site: str) -> tuple[np.ndarray, int]:
    """Values times `scale` as integers; None -> -1 (rain, ET0). The source values are decimal with that resolution."""
    x = np.array([np.nan if v is None else float(v) for v in values])
    miss = int(np.isnan(x).sum())
    y = np.rint(np.nan_to_num(x, nan=-1.0 / scale) * scale)
    if np.nanmax(np.abs(x * scale - np.rint(x * scale))) > 1e-6:
        raise ValueError(f"site {site}: {name} is not on a 1/{scale} grid")
    return y.astype(np.int32), miss


def read_site(path: Path) -> dict:
    doc = json.loads(gzip.open(path).read())
    r = doc["response"]
    h, d = r["hourly"], r["daily"]
    if doc["http_status"] != 200 or len(h["time"]) != 24 * len(d["time"]):
        raise ValueError(f"{path.name}: incomplete response")
    if any(t[:10] != d["time"][i // 24] or int(t[11:13]) != i % 24 for i, t in enumerate(h["time"])):
        raise ValueError(f"{path.name}: hourly times are not 24 local hours per daily date")
    m = re.search(r"latitude=(-?[\d.]+)&longitude=(-?[\d.]+)", doc["request_url"])
    site = str(doc["site"])
    soil = np.array([np.nan if v is None else float(v) for v in h["soil_temperature_0_to_7cm"]])
    soil_miss = int(np.isnan(soil).sum())
    if np.nanmax(np.abs(soil * 10 - np.rint(soil * 10))) > 1e-6:
        raise ValueError(f"site {site}: soil temperature is not on a 0.1 C grid")
    soil_dc = np.where(np.isnan(soil), MISSING, np.rint(np.nan_to_num(soil) * 10)).astype(np.int16).reshape(-1, 24)
    rain, rain_miss = _fixed(d["precipitation_sum"], 100, "rain", site)
    et0, et0_miss = _fixed(d["et0_fao_evapotranspiration"], 100, "et0", site)
    return {"site": site, "lat": float(m.group(1)), "lon": float(m.group(2)), "grid_lat": float(r["latitude"]),
            "grid_lon": float(r["longitude"]), "elevation": float(r["elevation"]), "dates": list(d["time"]),
            "timezone": r["timezone"], "utc_offset_seconds": int(r["utc_offset_seconds"]), "accessed_utc": doc["accessed_utc"],
            "units": {"soil": r["hourly_units"]["soil_temperature_0_to_7cm"], "rain": r["daily_units"]["precipitation_sum"],
                      "et0": r["daily_units"]["et0_fao_evapotranspiration"]},
            "soil_dc": soil_dc, "rain": rain, "et0": et0,
            "missing": {"soil_temperature_hours": soil_miss, "rain_days": rain_miss, "et0_days": et0_miss},
            "sha256": hashlib.sha256(path.read_bytes()).hexdigest(), "file": path.name}


def save_npz(path: Path, **arrays) -> None:
    """np.savez_compressed with fixed member timestamps, so that the same data give the same file."""
    import io
    import zipfile
    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as z:
        for name, a in arrays.items():
            buf = io.BytesIO()
            np.lib.format.write_array(buf, np.asanyarray(a), allow_pickle=False)
            info = zipfile.ZipInfo(name + ".npy", date_time=(1980, 1, 1, 0, 0, 0))
            info.compress_type = zipfile.ZIP_DEFLATED
            info.external_attr = 0o644 << 16
            z.writestr(info, buf.getvalue())


def build() -> dict:
    def order(p: Path):                          # numbered sites by number, then named sites by name
        name = p.name[len("site_"):-len(".json.gz")]
        return (0, int(name), "") if name.isdigit() else (1, 0, name)
    files = sorted(SRC.glob("site_*.json.gz"), key=order)
    sites = [read_site(f) for f in files]
    dates = sites[0]["dates"]
    if any(s["dates"] != dates for s in sites):
        raise ValueError("sites differ in their dates")
    rain = np.stack([s["rain"] for s in sites])
    et0 = np.stack([s["et0"] for s in sites])
    soil = np.stack([s["soil_dc"] for s in sites])
    complete_day = (rain >= 0) & (et0 >= 0) & (soil != MISSING).all(axis=2)
    d64 = np.array(dates, dtype="datetime64[D]")
    year = d64.astype("datetime64[Y]").astype(int) + 1970
    month = d64.astype("datetime64[M]").astype(int) % 12 + 1
    season = (month % 12) // 3
    rain_mm = rain / 100.0
    events, dry, years = [], [], []
    dropped_events = edge_events = 0
    for i in range(len(sites)):
        all_ev = np.flatnonzero(rain_mm[i] >= W.EVENT_THRESHOLD_MM)
        ev = W.event_window_starts(rain_mm[i])
        edge_events += len(all_ev) - len(ev)
        for d in ev:
            if complete_day[i, d - W.SPINUP_DAYS:d + W.DAYS].all():
                events.append((i, int(d)))
            else:
                dropped_events += 1
        cand = np.array([d for d in W.dry_window_candidates(rain_mm[i])
                         if complete_day[i, d - W.SPINUP_DAYS:d + W.DAYS].all()], dtype=int)
        for q in range(4):                                # season of the first day of the window
            for d in W.pick_evenly(cand[season[cand] == q], W.DRY_PER_SITE_SEASON):
                dry.append((i, int(d)))
        for y in sorted(set(year.tolist())):
            m = year == y
            if complete_day[i, m].all() and m.sum() >= 365:
                years.append((i, int(y)))
    OUT.mkdir(parents=True, exist_ok=True)
    save_npz(
        OUT / "weather_library.npz",
        sites=np.array([s["site"] for s in sites]), site_longitude=np.array([s["lon"] for s in sites]),
        site_latitude=np.array([s["lat"] for s in sites]), grid_longitude=np.array([s["grid_lon"] for s in sites]),
        grid_latitude=np.array([s["grid_lat"] for s in sites]), grid_elevation_m=np.array([s["elevation"] for s in sites]),
        dates=np.array(dates), rain_cmm=rain.astype(np.int32), et0_cmm=et0.astype(np.int16), soil_temperature_dc=soil,
        event_windows=np.array(events, dtype=np.int32).reshape(-1, 2), dry_windows=np.array(dry, dtype=np.int32).reshape(-1, 2),
        site_years=np.array(years, dtype=np.int32).reshape(-1, 2))
    soil_c = soil.astype(float) / 10.0
    dmax, dmin = soil_c.max(axis=2), soil_c.min(axis=2)
    n_days = int(soil_c.shape[0] * soil_c.shape[1])
    ev = np.array(events).reshape(-1, 2)
    ev_hot = sum(bool((dmax[i, d:d + W.DAYS] > W.HOT_SOIL_C).any()) for i, d in ev)
    ev_sites = len({int(i) for i, _ in ev})
    dry_arr = np.array(dry).reshape(-1, 2)
    prov = {
        "schema": "eq-biodt weather library v1",
        "built_by": "reproducibility/v09/weather_library.py",
        "source": {"provider": "Open-Meteo historical weather API (archive), CC BY 4.0; see data/external/openmeteo_sites/README.md",
                   "variables": {"soil_temperature_dc": "hourly soil_temperature_0_to_7cm", "rain_cmm": "daily precipitation_sum",
                                 "et0_cmm": "daily et0_fao_evapotranspiration"},
                   "units": sites[0]["units"], "timezone": sorted({s["timezone"] for s in sites}),
                   "utc_offset_seconds": sorted({s["utc_offset_seconds"] for s in sites}),
                   "local_day": "the 24 hourly values of each local date (requested with timezone=auto)",
                   "files": {s["file"]: {"sha256": s["sha256"], "site": s["site"], "accessed_utc": s["accessed_utc"]} for s in sites}},
        "period": [dates[0], dates[-1]], "sites": len(sites), "days": len(dates), "site_days": n_days,
        "missing": {"per_site": {s["site"]: s["missing"] for s in sites if any(s["missing"].values())},
                    "soil_temperature_hours": int(sum(s["missing"]["soil_temperature_hours"] for s in sites)),
                    "rain_days": int(sum(s["missing"]["rain_days"] for s in sites)),
                    "et0_days": int(sum(s["missing"]["et0_days"] for s in sites)),
                    "site_days_incomplete": int((~complete_day).sum())},
        "rules": {"event_threshold_mm": W.EVENT_THRESHOLD_MM, "dry_threshold_mm": W.DRY_THRESHOLD_MM, "window_days": W.DAYS,
                  "spinup_days": W.SPINUP_DAYS, "dry_windows_per_site_and_season": W.DRY_PER_SITE_SEASON,
                  "event_window": "every site-day with rain >= event threshold that has a complete spin-up and window in the period",
                  "dry_window": "start days whose 14 days have no rain >= dry threshold; per site and season of the start day the "
                                "candidates at evenly spaced ranks",
                  "site_year": "site and calendar year with complete rain, ET0 and hourly soil temperature"},
        "counts": {"event_windows": len(events), "event_windows_sites": ev_sites,
                   "event_days_without_complete_window": int(edge_events), "event_windows_dropped_for_missing_data": int(dropped_events),
                   "event_windows_per_season": {W.SEASONS[q]: int((season[ev[:, 1]] == q).sum()) for q in range(4)},
                   "event_windows_soil_above_50": int(ev_hot), "event_windows_soil_above_50_share": ev_hot / len(events),
                   "dry_windows": len(dry), "dry_windows_sites": len({int(i) for i, _ in dry_arr}),
                   "dry_windows_per_season": {W.SEASONS[q]: int((season[dry_arr[:, 1]] == q).sum()) for q in range(4)},
                   "site_years": len(years), "site_years_sites": len({i for i, _ in years})},
        "temperature": {"site_days_any_hour_below_0": int((dmin < 0).sum()), "site_days_mean_below_0": int((soil_c.mean(axis=2) < 0).sum()),
                        "hours_below_0": int((soil_c < 0).sum()), "min_c": float(soil_c.min()), "max_c": float(soil_c.max()),
                        "site_days_max_above_50": int((dmax > 50).sum()), "site_days_max_above_50_share": float((dmax > 50).mean()),
                        "site_days_max_above_60": int((dmax > 60).sum()), "site_days_max_above_66": int((dmax > 66).sum()),
                        "site_days_max_above_70": int((dmax > 70).sum()),
                        "site_days_mean_above_50": int((soil_c.mean(axis=2) > 50).sum()),
                        "mean_daily_range_c": float((dmax - dmin).mean())},
        "npz_sha256": hashlib.sha256((OUT / "weather_library.npz").read_bytes()).hexdigest()}
    (OUT / "weather_library.provenance.json").write_text(json.dumps(prov, indent=1) + "\n")
    return prov


def main() -> int:
    p = build()
    print(json.dumps({k: p[k] for k in ("counts", "temperature", "missing") if k != "missing"} | {"missing": {k: v for k, v in p["missing"].items() if k != "per_site"}}, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
