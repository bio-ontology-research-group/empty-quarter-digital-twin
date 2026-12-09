"""v11 Task 3.8: Independent precipitation cross-check of the 754 ERA5 rain-event windows
against NASA POWER daily bias-corrected satellite-gauge precipitation (PRECTOTCORR, 2022-2025)
across all 60 primary transect sites.

Evaluates:
  1. Exact-day, +/-1-day, and +/-3-day agreement on the >=2.34 mm activation-threshold event windows
     among the primary-site ERA5 windows covered by NASA POWER (sites 1-60).
  2. Correlation of daily and 14-day window precipitation totals between ERA5 and NASA POWER.
  3. Independent confirmation of the July 2022 monsoon episode (214/754 windows in ERA5; how many
     survive >=2.34 mm in NASA POWER and what share of wettest >10 mm windows agree).
  4. Annual precipitation ratio between ERA5 and NASA POWER across the 60 primary sites.

Writes:
  reviews/v11/rain_crosscheck.json
  paper/tables/v11_rain_numbers.tex
"""
from __future__ import annotations

import json
import sys
from datetime import datetime, timedelta
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from eq_biodt.v03 import weather

EVENT_THRESHOLD_MM = 2.34


def main() -> None:
    np_df = pd.read_csv(ROOT / "data/external/weather_library/nasa_power_daily_precipitation.tsv.gz", sep="\t")
    np_df["site_str"] = np_df["Site"].astype(str)
    np_df["date_str"] = np_df["Date"].astype(str)
    precip_lookup = dict(zip(zip(np_df["site_str"], np_df["date_str"]), np_df["Precip_mm"].astype(float)))
    np_sites = set(np_df["site_str"].unique())

    n_ev = weather.count("event")
    matched = []
    unmatched_sites = set()

    for i in range(n_ev):
        w = weather.window("event", i)
        attr = w["attributes"]
        s_id = str(attr["site"])
        d0_str = str(attr["start_date"])
        if s_id not in np_sites:
            unmatched_sites.add(s_id)
            continue
        d0 = datetime.strptime(d0_str, "%Y-%m-%d")
        era5_d0 = float(attr["event_mm"])
        era5_14d = float(attr["rain_total_mm"])

        np_d0 = precip_lookup.get((s_id, d0_str), float("nan"))
        np_pm1 = max(
            (precip_lookup.get((s_id, (d0 + timedelta(days=k)).strftime("%Y-%m-%d")), 0.0) for k in (-1, 0, 1))
        )
        np_pm3 = max(
            (precip_lookup.get((s_id, (d0 + timedelta(days=k)).strftime("%Y-%m-%d")), 0.0) for k in range(-3, 4))
        )
        np_14d = sum(
            precip_lookup.get((s_id, (d0 + timedelta(days=k)).strftime("%Y-%m-%d")), 0.0) for k in range(14)
        )
        is_jul22 = (d0.year == 2022 and d0.month == 7)
        matched.append({
            "index": i, "site": s_id, "start_date": d0_str, "is_jul2022": is_jul22,
            "era5_d0_mm": era5_d0, "era5_14d_mm": era5_14d,
            "np_d0_mm": np_d0, "np_pm1_max_mm": np_pm1, "np_pm3_max_mm": np_pm3, "np_14d_mm": np_14d,
            "survive_d0": bool(np_d0 >= EVENT_THRESHOLD_MM),
            "survive_pm1": bool(np_pm1 >= EVENT_THRESHOLD_MM),
            "survive_pm3": bool(np_pm3 >= EVENT_THRESHOLD_MM),
            "any_rain_pm1": bool(np_pm1 >= 0.5),
        })

    mdf = pd.DataFrame(matched)
    # Also count total NASA POWER >=2.34 mm days across the 60 sites in 2022-2025
    np_ev_days = int((np_df["Precip_mm"] >= EVENT_THRESHOLD_MM).sum())
    # Compare annual site-year rainfall totals across sites 1-60
    era5_ann = []
    for i in range(weather.count("year")):
        w = weather.window("year", i)
        s_id = str(w["attributes"]["site"])
        yr = int(w["attributes"]["year"])
        if s_id not in np_sites:
            continue
        era5_tot = sum(float(d.get("water_mm", 0.0)) for d in w["forcing"])
        sub_np = np_df[(np_df["site_str"] == s_id) & (np_df["date_str"].str.startswith(str(yr)))]
        np_tot = float(sub_np["Precip_mm"].sum())
        era5_ann.append({"site": s_id, "year": yr, "era5_mm": era5_tot, "np_mm": np_tot})
    adf = pd.DataFrame(era5_ann)

    jul = mdf[mdf["is_jul2022"]]
    non_jul = mdf[~mdf["is_jul2022"]]
    wet_gt10 = mdf[mdf["era5_14d_mm"] > 10.0]

    rho_14d, p_14d = spearmanr(mdf["era5_14d_mm"], mdf["np_14d_mm"])
    rho_ann, p_ann = spearmanr(adf["era5_mm"], adf["np_mm"])

    doc = {
        "n_era5_total_windows": n_ev,
        "n_primary_covered_windows": int(len(mdf)),
        "n_primary_sites_covered": int(mdf["site"].nunique()),
        "unmatched_nonprimary_sites": sorted(unmatched_sites),
        "threshold_mm": EVENT_THRESHOLD_MM,
        "survive_exact_day_n": int(mdf["survive_d0"].sum()),
        "survive_exact_day_pct": float(100.0 * mdf["survive_d0"].mean()),
        "survive_pm1_n": int(mdf["survive_pm1"].sum()),
        "survive_pm1_pct": float(100.0 * mdf["survive_pm1"].mean()),
        "survive_pm3_n": int(mdf["survive_pm3"].sum()),
        "survive_pm3_pct": float(100.0 * mdf["survive_pm3"].mean()),
        "any_rain_pm1_pct": float(100.0 * mdf["any_rain_pm1"].mean()),
        "jul2022_n": int(len(jul)),
        "jul2022_survive_pm1_n": int(jul["survive_pm1"].sum()),
        "jul2022_survive_pm1_pct": float(100.0 * jul["survive_pm1"].mean()) if len(jul) else 0.0,
        "jul2022_survive_pm3_pct": float(100.0 * jul["survive_pm3"].mean()) if len(jul) else 0.0,
        "non_jul2022_survive_pm1_pct": float(100.0 * non_jul["survive_pm1"].mean()) if len(non_jul) else 0.0,
        "wet_gt10_n": int(len(wet_gt10)),
        "wet_gt10_survive_pm1_pct": float(100.0 * wet_gt10["survive_pm1"].mean()) if len(wet_gt10) else 0.0,
        "window_14d_spearman_rho": float(rho_14d),
        "window_14d_spearman_p": float(p_14d),
        "annual_site_year_spearman_rho": float(rho_ann),
        "annual_era5_med_mm": float(adf["era5_mm"].median()),
        "annual_np_med_mm": float(adf["np_mm"].median()),
        "annual_ratio_np_over_era5_med": float((adf["np_mm"] / adf["era5_mm"].replace(0, np.nan)).median()),
        "np_total_days_ge_2p34mm": np_ev_days,
    }
    out_dir = ROOT / "reviews/v11"
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "rain_crosscheck.json").write_text(json.dumps(doc, indent=2) + "\n")

    M = {
        "RainCheckCoveredN": str(doc["n_primary_covered_windows"]),
        "RainCheckSitesN": str(doc["n_primary_sites_covered"]),
        "RainCheckExactN": str(doc["survive_exact_day_n"]),
        "RainCheckExactPct": f"{doc['survive_exact_day_pct']:.0f}",
        "RainCheckPmOneN": str(doc["survive_pm1_n"]),
        "RainCheckPmOnePct": f"{doc['survive_pm1_pct']:.0f}",
        "RainCheckPmThreePct": f"{doc['survive_pm3_pct']:.0f}",
        "RainCheckJulPmOnePct": f"{doc['jul2022_survive_pm1_pct']:.0f}",
        "RainCheckJulPmThreePct": f"{doc['jul2022_survive_pm3_pct']:.0f}",
        "RainCheckNonJulPmOnePct": f"{doc['non_jul2022_survive_pm1_pct']:.0f}",
        "RainCheckWetPmOnePct": f"{doc['wet_gt10_survive_pm1_pct']:.0f}",
        "RainCheckRhoFourteen": f"{doc['window_14d_spearman_rho']:.2f}",
        "RainCheckRhoAnn": f"{doc['annual_site_year_spearman_rho']:.2f}",
        "RainCheckEraAnnMed": f"{doc['annual_era5_med_mm']:.1f}",
        "RainCheckNpAnnMed": f"{doc['annual_np_med_mm']:.1f}",
    }
    lines = ["% Generated by reproducibility/v11/rain_crosscheck.py; do not edit.\n"]
    for k in sorted(M):
        lines.append(f"\\newcommand{{\\{k}}}{{{M[k]}}}\n")
    (ROOT / "paper/tables/v11_rain_numbers.tex").write_text("".join(lines))

    print("DONE rain_crosscheck.py")
    print(json.dumps(doc, indent=2))


if __name__ == "__main__":
    main()
