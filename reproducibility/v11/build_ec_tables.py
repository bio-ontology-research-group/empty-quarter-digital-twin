"""Build normalized 59-site soil EC_1:5 tables and QA subsets from Marwa's laboratory workbook.

Source workbook (10 Dec 2026): soil_ec_marwa_20261210_1413.xlsx
Procedure document: Soil_EC_Procedure_as_performed.pdf (Oakton PC 700, 1:5 w/v 4 g / 20 mL Milli-Q,
30 min end-over-end rotation, 3000 x g centrifuge, automatic temperature compensation to 25 C).

Generates tracked, clean-clone-reproducible TSV tables and SHA-256 provenance under
data/external/salinity/:
  - site_landforms.tsv               60 core sites (field, landform, lat, lon, transect_km)
  - ec_observations_tidy.tsv         all 138 sample/duplicate measurements with algorithmic QC flags
  - ec_by_site_primary.tsv           PRIMARY: routine r1 as-is readings (plus 48D dried as sole reading;
                                     excluding Batch B11 drying experiment rows; routine r1 duplicates averaged)
  - ec_by_site_all_rows.tsv          sensitivity: mean of all S/DUP rows per (site, layer) incl. B11 drying
  - ec_by_site_prefer_dried.tsv      sensitivity: prefer 40 C dried homogenized replicates where available
  - ec_by_site_excl_after_ccv.tsv    sensitivity: primary rows excluding readings measured after batch last CCV
  - ec_by_site_strict_qc.tsv         sensitivity: primary excluding B01 (6 Dec), after-CCV, and temp < 20 C flags
  - provenance.json                  source SHA-256 digests, meter-range status, and output checksums
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import re
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_XLSX = Path("/home/leechuck/Documents/papers/empty-quarter/ecology-update-20261208/ec4/sheet/soil_ec_marwa_20261210_1413.xlsx")
DEFAULT_PDF = Path("/home/leechuck/Documents/papers/empty-quarter/ecology-update-20261208/ec4/procedure/Soil_EC_Procedure_as_performed.pdf")
DEFAULT_ZONES = Path("/home/leechuck/Public/software/eq-data-ec/metadata/cohorts/source/site_dune_zones.tsv")
OUT_DIR = ROOT / "data/external/salinity"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def parse_coord(c: str) -> tuple[float, float]:
    m = re.findall(r"([0-9.]+)\s*([NSEW])", str(c))
    lat = float(m[0][0]) * (-1.0 if m[0][1] == "S" else 1.0)
    lon = float(m[1][0]) * (-1.0 if m[1][1] == "W" else 1.0)
    return lat, lon


def haversine_km(lat1: float, lon1: float, lat2: float, lon2: float) -> float:
    r = 6371.0088
    p1, p2 = math.radians(lat1), math.radians(lat2)
    dp = math.radians(lat2 - lat1)
    dl = math.radians(lon2 - lon1)
    a = math.sin(dp / 2) ** 2 + math.cos(p1) * math.cos(p2) * math.sin(dl / 2) ** 2
    return 2.0 * r * math.asin(math.sqrt(a))


def build_site_landforms(zones_path: Path) -> pd.DataFrame:
    t1 = pd.read_csv(ROOT / "data/sources/trip1-field-ledger.tsv", sep="\t")
    t1["site_num"] = pd.to_numeric(t1["site"], errors="coerce")
    t1 = t1[t1["site_num"].isin(range(1, 61))].copy()
    t1["site"] = t1["site_num"].astype(int)
    t1 = t1.sort_values("site").reset_index(drop=True)
    coords = t1["coordinates"].apply(parse_coord)
    t1["lat"] = [c[0] for c in coords]
    t1["lon"] = [c[1] for c in coords]
    dists = [0.0]
    for i in range(1, len(t1)):
        dists.append(dists[-1] + haversine_km(t1.loc[i - 1, "lat"], t1.loc[i - 1, "lon"],
                                              t1.loc[i, "lat"], t1.loc[i, "lon"]))
    t1["transect_km"] = np.round(dists, 3)

    zones = pd.read_csv(zones_path, sep="\t")
    zones["site"] = pd.to_numeric(zones["site"], errors="coerce")
    zones = zones[zones["site"].isin(range(1, 61))].copy()
    zones["site"] = zones["site"].astype(int)

    meta = t1[["site", "feature", "lat", "lon", "transect_km"]].rename(columns={"feature": "landform"}).merge(
        zones[["site", "edgell_dune_type"]].rename(columns={"edgell_dune_type": "field"}),
        on="site",
        how="left",
    )
    assert meta["field"].notna().all(), "Missing dune field for core sites"
    return meta[["site", "field", "landform", "lat", "lon", "transect_km"]]


def parse_samples(xlsx_path: Path) -> pd.DataFrame:
    wb = openpyxl.load_workbook(xlsx_path, data_only=True)
    ws = wb["Samples"]
    rows = list(ws.iter_rows(values_only=True))
    k = [i for i, r in enumerate(rows) if r[0] == "Batch ID"][0]
    hdr = [str(c).strip() if c is not None else "" for c in rows[k]]
    last = max(i for i, c in enumerate(hdr) if c)
    hdr = hdr[: last + 1]
    ix = {n: i for i, n in enumerate(hdr)}

    # Group rows by batch in sheet order to flag any S/DUP row measured after the batch's last CCV
    batch_rows: dict[str, list[tuple[int, tuple]]] = {}
    for idx, r in enumerate(rows[k + 1 :], start=k + 2):
        b = r[ix["Batch ID"]]
        if not b:
            continue
        batch_rows.setdefault(str(b).strip(), []).append((idx, r))

    after_ccv_rows: set[int] = set()
    for b, br in batch_rows.items():
        ccv_pos = [i for i, (_, r) in enumerate(br) if r[ix["Type"]] == "CCV"]
        last_ccv = max(ccv_pos) if ccv_pos else -1
        for i, (row_idx, r) in enumerate(br):
            if i > last_ccv and r[ix["Type"]] in ("S", "DUP"):
                after_ccv_rows.add(row_idx)

    recs = []
    for idx, r in enumerate(rows[k + 1 :], start=k + 2):
        t = r[ix["Type"]]
        if t not in ("S", "DUP") or r[ix["EC reading"]] is None:
            continue
        batch = str(r[ix["Batch ID"]]).strip()
        dt = str(r[ix["Date"]])[:10]
        sid = str(r[ix["Sample / QC ID"]]).strip()
        site = int(re.search(r"\d+", str(r[ix["Site"]])).group())
        depth = str(r[ix["Depth (cm)"]]).strip()
        if depth not in ("0-5", "5-10"):
            raise ValueError(f"Unexpected depth label {depth!r} on row {idx}")
        layer = "surface_0_5cm" if depth == "0-5" else "deep"
        unit = str(r[ix["Unit"]]).strip()
        reading = float(r[ix["EC reading"]])
        ec_us = float(r[ix["EC (µS/cm, 25 °C)"]]) if r[ix["EC (µS/cm, 25 °C)"]] is not None else (
            reading * 1000.0 if unit.startswith("mS") else reading
        )
        prep = str(r[ix["Soil prep"]] or "").strip()
        rng = str(r[ix["Meter range"]] or "").strip()
        temp_c = float(r[ix["Temp (°C)"]]) if r[ix["Temp (°C)"]] is not None else np.nan
        qc_res = str(r[ix["QC result"]] or "").strip()
        flags = str(r[ix["Flags"]] or "").strip()
        note = str(r[ix["Notes"]] or "").strip()
        recs.append({
            "workbook_row": idx,
            "batch": batch,
            "date": dt,
            "sample_id": sid,
            "type": t,
            "site": site,
            "depth_cm": depth,
            "layer": layer,
            "prep": prep,
            "temp_c": temp_c,
            "ec_uS_cm": round(ec_us, 4),
            "ec_dS_m": round(ec_us / 1000.0, 6),
            "meter_range": rng,
            "qc_result": qc_res,
            "temp_flag": int("temp out of range" in flags.lower()),
            "after_ccv": int(idx in after_ccv_rows),
            "is_b11_drying": int(batch == "B11"),
            "note": note,
        })
    return pd.DataFrame(recs)


def aggregate_site_table(sub: pd.DataFrame, meta: pd.DataFrame) -> pd.DataFrame:
    g = sub.groupby(["site", "layer"], as_index=False)["ec_uS_cm"].mean()
    g["log10_ec"] = np.log10(g["ec_uS_cm"])
    sm = g.groupby("site", as_index=False)["log10_ec"].mean()
    sm["ec_uS_cm"] = 10.0 ** sm["log10_ec"]
    piv = g.pivot(index="site", columns="layer", values="ec_uS_cm").reset_index()
    for col in ("deep", "surface_0_5cm"):
        if col not in piv.columns:
            piv[col] = np.nan
    out = meta.merge(sm, on="site", how="inner").merge(piv[["site", "deep", "surface_0_5cm"]], on="site", how="left")
    out["x_km"] = np.round(out["transect_km"] - out["transect_km"].mean(), 3)
    return out[["site", "field", "landform", "x_km", "log10_ec", "ec_uS_cm", "deep", "surface_0_5cm"]].sort_values("site")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--xlsx", type=Path, default=DEFAULT_XLSX)
    ap.add_argument("--procedure-pdf", type=Path, default=DEFAULT_PDF)
    ap.add_argument("--zones-tsv", type=Path, default=DEFAULT_ZONES)
    ap.add_argument("--out-dir", type=Path, default=OUT_DIR)
    args = ap.parse_args()

    out_dir = args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)

    meta = build_site_landforms(args.zones_tsv)
    meta.to_csv(out_dir / "site_landforms.tsv", sep="\t", index=False)

    tidy = parse_samples(args.xlsx)
    tidy.to_csv(out_dir / "ec_observations_tidy.tsv", sep="\t", index=False)

    # Primary: routine r1 as-is (excl. Batch B11 drying experiment; 48D dried is its sole reading in B12)
    primary_rows = tidy[tidy["is_b11_drying"] == 0]
    b11_keys = set(zip(tidy.loc[tidy["is_b11_drying"] == 1, "site"], tidy.loc[tidy["is_b11_drying"] == 1, "layer"]))
    prefer_dried_rows = pd.concat([
        tidy[tidy["is_b11_drying"] == 1],
        tidy[(tidy["is_b11_drying"] == 0) & (~tidy.apply(lambda r: (r["site"], r["layer"]) in b11_keys, axis=1))],
    ])
    excl_after_ccv_rows = primary_rows[primary_rows["after_ccv"] == 0]
    strict_qc_rows = primary_rows[
        (primary_rows["batch"] != "B01")
        & (primary_rows["after_ccv"] == 0)
        & (primary_rows["temp_flag"] == 0)
    ]

    tables = {
        "ec_by_site_primary.tsv": primary_rows,
        "ec_by_site_all_rows.tsv": tidy,
        "ec_by_site_prefer_dried.tsv": prefer_dried_rows,
        "ec_by_site_excl_after_ccv.tsv": excl_after_ccv_rows,
        "ec_by_site_strict_qc.tsv": strict_qc_rows,
    }
    table_stats = {}
    for fname, sub in tables.items():
        tbl = aggregate_site_table(sub, meta)
        p = out_dir / fname
        tbl.to_csv(p, sep="\t", index=False)
        n_layers = int(tbl["surface_0_5cm"].notna().sum() + tbl["deep"].notna().sum())
        table_stats[fname] = {
            "n_observations": int(len(sub)),
            "n_sites": int(len(tbl)),
            "n_site_layers": n_layers,
            "sha256": sha256_file(p),
        }

    prov = {
        "source_workbook": args.xlsx.name,
        "source_workbook_sha256": sha256_file(args.xlsx),
        "procedure_document": args.procedure_pdf.name if args.procedure_pdf.exists() else None,
        "procedure_document_sha256": sha256_file(args.procedure_pdf) if args.procedure_pdf.exists() else None,
        "measured_dates": "2026-12-06 to 2026-12-10",
        "instrument": "Oakton PC 700 (cell constant k = 1.0, ATC to 25 C, daily 1413 uS/cm calibration)",
        "extraction_protocol": "1:5 w/v (4.00 g soil + 20.0 mL Milli-Q, 30 min end-over-end, 10 min @ 3000 x g)",
        "depths_confirmed_cm": {"surface_0_5cm": "0-5", "deep": "5-10"},
        "core_sites_total": 60,
        "core_sites_measured": int(tidy["site"].nunique()),
        "core_sites_missing": sorted(set(range(1, 61)) - set(tidy["site"].unique())),
        "total_sample_dup_rows": int(len(tidy)),
        "primary_rule": (
            "Routine primary r1 as-is readings (using r2 for EQ-012-D and r3 for site 52 where no r1 tube existed, "
            "and 40 C dried EQ-048-D in B12 as its sole reading), excluding Batch B11 drying-experiment rows; "
            "routine r1 duplicates averaged per (site, layer)."
        ),
        "meter_range_verification": {
            "r2_20_200_uS_cm": "daily reference soil 82.2-85.4 uS/cm (RSD 2.0%) passed; 0.001 M KCl (147 uS/cm) volumetric check +11% pending gravimetric remake",
            "r3_0p2_2_mS_cm": "verified (0.01 M KCl / commercial 1413 uS/cm: 99.6-101.6%)",
            "r4_2_20_mS_cm": "verified 9 Dec 2026 (fresh 0.1 M KCl 12.89 mS/cm: 101.7-101.9%)",
            "r5_gt20_mS_cm": "verified (commercial 50 mS/cm: 100.6-101.0%)",
        },
        "site_landforms_sha256": sha256_file(out_dir / "site_landforms.tsv"),
        "ec_observations_tidy_sha256": sha256_file(out_dir / "ec_observations_tidy.tsv"),
        "tables": table_stats,
    }
    (out_dir / "provenance.json").write_text(json.dumps(prov, indent=2) + "\n")
    print(json.dumps(prov, indent=2))


if __name__ == "__main__":
    main()
