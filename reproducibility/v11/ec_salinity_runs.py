"""v11 soil salinity (EC_1:5) initialization workflow (59/60 core Rub' al-Khali sites, 118 site-layers).

Ingests any standardized site-by-depth EC_1:5 TSV with columns:
  site, field, landform, ec_uS_cm, deep, surface_0_5cm (optional: x_km)

Default input (data/external/salinity/ec_by_site_primary.tsv, generated from Marwa's 10 Dec 2026
laboratory workbook via reproducibility/v11/build_ec_tables.py): 59 of 60 core sites (sites 1-60
except unmeasured site 17; 118 confirmed 0-5 cm surface and 5-10 cm deeper site-layers), routine
r1 as-is readings (plus 40 C dried 48D as its sole reading; Batch B11 drying experiment held in QA
sensitivities).

Single-command drop-in regeneration:
  uv run python reproducibility/v11/ec_salinity_runs.py [--ec-tsv PATH]

Conversion from EC_1:5 (uS/cm -> dS/m) to NaCl-equivalent salt inventory N_0 (mol m-2) is imported
directly from eq_biodt.v03.salinity (Richards 1954, USDA Handbook 60 Figs. 2 & 4).

Writes:
  reviews/v11/ec_salinity.json
  paper/tables/v11_ec_numbers.tex
  paper/tables/v11_ec_table.tex
  paper/tables/v11_ec_qa_table.tex
"""
from __future__ import annotations

import argparse
import json
import sys
from dataclasses import replace
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from eq_biodt.v03 import energy, scenario, weather
from eq_biodt.v03.process import Parameters, State, simulate
from eq_biodt.v03.salinity import (
    EXTRACT_L_PER_KG,
    HALITE_SAT_M,
    K_EC_MOL_L_PER_DS_M,
    ec_to_salt_mol_m2,
)

PSI_AIR_DRY_REF = float(scenario.load_scenario_ranges()["psi_air_dry_mpa"]["value"])  # -227.29 MPa median Kelvin equilibrium


def _ref_params(depth_m: float = 0.05) -> Parameters:
    base = Parameters(
        k_h2_s=1e-3, k_co_s=1e-3, porosity=0.40, depth_m=depth_m,
        psi_entry_mpa=-0.001, retention_b=4.05, dry_threshold_mpa=-85.0,
        wet_activation_mpa=-0.1, activation_shape=1.0, dry_activity_floor=0.0071,
        evaporable_water_stage2_mm=min(8.0, 0.5 * 1000.0 * depth_m * 0.40),
        air_dry_water_mm=0.0,
        q10=1.8, reference_temp_c=25.0,
        high_temp_h2_c=44.7, high_temp_co_c=45.1,
        deactivation_h2_kj_mol=450.0, deactivation_co_kj_mol=890.0,
        integration_steps_per_day=24,
    )
    return replace(base, air_dry_water_mm=scenario.equilibrium_water_mm(PSI_AIR_DRY_REF, base))


def evaluate_ec_frame(df: pd.DataFrame, source_label: str, *, r2_scale: float = 1.0) -> dict:
    df = df.copy()
    df["site_str"] = df["site"].astype(str)

    # Index archived event windows by site
    ev_by_site: dict[str, list[dict]] = {}
    for i in range(weather.count("event")):
        w = weather.window("event", i)
        ev_by_site.setdefault(str(w["attributes"]["site"]), []).append(w)

    p = _ref_params(depth_m=0.05)
    w_max_mm = 1000.0 * p.depth_m * p.porosity  # 20.0 mm at 5 cm, phi=0.40
    pulse_12mm = [
        {"water_mm": 12.0 if d == 0 else 0.0, "evaporation_mm": 5.0,
         "temp_c": 30.0, "temp_profile_c": [22.0 + 16.0 * np.sin(np.pi * h / 24.0) for h in range(24)]}
        for d in range(14)
    ]
    base_pulse = simulate(State(p.air_dry_water_mm, 0.0), pulse_12mm, p)
    base_pulse_day0_h2 = base_pulse["trajectory"][0]["gas"]["h2_mol_m2_s"]

    site_rows = []
    for _, row in df.iterrows():
        s_id = row["site_str"]
        landform = str(row.get("landform", "unknown"))
        field = str(row.get("field", "unknown"))
        for depth_col, depth_label in [("surface_0_5cm", "surface"), ("deep", "deep")]:
            if depth_col not in df.columns or pd.isna(row[depth_col]):
                continue
            ec_val = float(row[depth_col])
            if r2_scale != 1.0 and ec_val < 200.0:
                ec_val = ec_val * r2_scale
            n0 = ec_to_salt_mol_m2(ec_val, porosity=p.porosity, depth_m=p.depth_m)
            c_sat_M = n0 / w_max_mm
            c_pulse12_M = n0 / (12.0 + p.air_dry_water_mm)
            c_dry_M = n0 / p.air_dry_water_mm

            sim_p = simulate(State(p.air_dry_water_mm, n0), pulse_12mm, p)
            valid_days = [r for r in sim_p["trajectory"] if r["gas"] is not None]
            day0_valid = sim_p["trajectory"][0]["gas"] is not None
            day0_ratio = (sim_p["trajectory"][0]["gas"]["h2_mol_m2_s"] / base_pulse_day0_h2) if day0_valid else None
            day0_psi_o = (
                -2.0 * p.osmotic_coefficient * c_pulse12_M * 1000.0 * energy.R * (30.0 + 273.15) / 1e6
                if c_pulse12_M <= p.osmotic_domain_mol_l else None
            )

            ws = ev_by_site.get(s_id, [])
            ev_day0_valid = 0
            ev_full_valid = 0
            ev_day0_ratios = []
            for w in ws:
                f_ev = w["forcing"]
                s_zero = simulate(State(p.air_dry_water_mm, 0.0), f_ev, p)
                s_salt = simulate(State(p.air_dry_water_mm, n0), f_ev, p)
                if s_salt["trajectory"][0]["gas"] is not None:
                    ev_day0_valid += 1
                    u0 = s_zero["trajectory"][0]["gas"]["h2_mol_m2_s"]
                    u1 = s_salt["trajectory"][0]["gas"]["h2_mol_m2_s"]
                    if u0 > 0:
                        ev_day0_ratios.append(u1 / u0)
                if s_salt["summary"]["h2_uptake_mol_m2"] is not None:
                    ev_full_valid += 1

            site_rows.append({
                "site": s_id, "field": field, "landform": landform, "layer": depth_label,
                "ec_uS_cm": ec_val, "salt_mol_m2": n0,
                "c_sat_M": c_sat_M, "c_sat_capped_M": min(c_sat_M, HALITE_SAT_M),
                "exceeds_halite_sat": bool(c_sat_M > HALITE_SAT_M),
                "c_pulse12_M": c_pulse12_M, "c_dry_M": c_dry_M,
                "dilute_at_sat": bool(c_sat_M <= p.osmotic_domain_mol_l),
                "dilute_at_12mm": bool(c_pulse12_M <= p.osmotic_domain_mol_l),
                "pulse12_day0_valid": day0_valid,
                "pulse12_valid_days": len(valid_days),
                "pulse12_day0_h2_ratio": day0_ratio,
                "pulse12_day0_psi_o_mpa": day0_psi_o,
                "n_event_windows": len(ws),
                "ev_day0_valid_pct": (100.0 * ev_day0_valid / len(ws)) if ws else None,
                "ev_full_valid_pct": (100.0 * ev_full_valid / len(ws)) if ws else None,
                "ev_day0_h2_ratio_med": float(np.median(ev_day0_ratios)) if ev_day0_ratios else None,
            })

    rdf = pd.DataFrame(site_rows)
    rdf["group"] = np.where(
        rdf["landform"].str.contains("pan|oasis|lake", case=False, na=False),
        "pan_oasis_lake",
        "dune_gravel",
    )

    summary = {
        "source_tsv": source_label,
        "n_sites": int(rdf["site"].nunique()),
        "n_site_layers": int(len(rdf)),
        "by_ec_regime": {},
        "by_landform_group": {},
        "by_landform": {},
    }
    for name, mask in [
        ("non_saline_lt500", rdf["ec_uS_cm"] < 500.0),
        ("moderate_500_5000", (rdf["ec_uS_cm"] >= 500.0) & (rdf["ec_uS_cm"] < 5000.0)),
        ("hypersaline_ge5000", rdf["ec_uS_cm"] >= 5000.0),
    ]:
        sub = rdf[mask]
        if len(sub) == 0:
            continue
        ratios = sub["pulse12_day0_h2_ratio"].dropna()
        summary["by_ec_regime"][name] = {
            "n_site_layers": int(len(sub)),
            "n_sites": int(sub["site"].nunique()),
            "ec_med_uS_cm": float(sub["ec_uS_cm"].median()),
            "ec_min_uS_cm": float(sub["ec_uS_cm"].min()),
            "ec_max_uS_cm": float(sub["ec_uS_cm"].max()),
            "c_sat_med_M": float(sub["c_sat_M"].median()),
            "c_pulse12_med_M": float(sub["c_pulse12_M"].median()),
            "n_dilute_at_12mm": int(sub["dilute_at_12mm"].sum()),
            "pct_dilute_at_12mm": float(100.0 * sub["dilute_at_12mm"].mean()),
            "pct_dilute_at_sat": float(100.0 * sub["dilute_at_sat"].mean()),
            "pulse12_day0_h2_ratio_med": float(ratios.median()) if len(ratios) else None,
            "pulse12_day0_h2_ratio_min": float(ratios.min()) if len(ratios) else None,
        }
    for grp in ("dune_gravel", "pan_oasis_lake"):
        sub = rdf[rdf["group"] == grp]
        if len(sub) == 0:
            continue
        ratios = sub["pulse12_day0_h2_ratio"].dropna()
        summary["by_landform_group"][grp] = {
            "n_site_layers": int(len(sub)),
            "n_sites": int(sub["site"].nunique()),
            "ec_med_uS_cm": float(sub["ec_uS_cm"].median()),
            "pct_dilute_at_12mm": float(100.0 * sub["dilute_at_12mm"].mean()),
            "pct_dilute_at_sat": float(100.0 * sub["dilute_at_sat"].mean()),
            "pulse12_day0_h2_ratio_med": float(ratios.median()) if len(ratios) else None,
        }
    for lf, sub in rdf.groupby("landform"):
        summary["by_landform"][str(lf)] = {
            "n_site_layers": int(len(sub)),
            "n_sites": int(sub["site"].nunique()),
            "non_saline": int((sub["ec_uS_cm"] < 500.0).sum()),
            "moderate": int(((sub["ec_uS_cm"] >= 500.0) & (sub["ec_uS_cm"] < 5000.0)).sum()),
            "hypersaline": int((sub["ec_uS_cm"] >= 5000.0).sum()),
        }
    summary["rows"] = site_rows
    return summary


def evaluate_ec_table(tsv_path: Path, *, r2_scale: float = 1.0) -> dict:
    resolved_tsv = tsv_path.resolve()
    resolved_root = ROOT.resolve()
    label = str(resolved_tsv.relative_to(resolved_root)) if resolved_tsv.is_relative_to(resolved_root) else str(tsv_path)
    return evaluate_ec_frame(pd.read_csv(tsv_path, sep="\t"), label, r2_scale=r2_scale)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--ec-tsv", type=Path, default=ROOT / "data/external/salinity/ec_by_site_primary.tsv")
    args = ap.parse_args()

    primary = evaluate_ec_table(args.ec_tsv)
    sens = {}
    for label, fname in [
        ("all_rows_incl_b11", "ec_by_site_all_rows.tsv"),
        ("prefer_dried_r2", "ec_by_site_prefer_dried.tsv"),
        ("excl_after_ccv", "ec_by_site_excl_after_ccv.tsv"),
        ("strict_qc", "ec_by_site_strict_qc.tsv"),
    ]:
        p = ROOT / "data/external/salinity" / fname
        if p.exists():
            sens[label] = {k: v for k, v in evaluate_ec_table(p).items() if k != "rows"}
    # Low-range r2 (<200 uS/cm) +-15% calibration-bias stress tests (pending 0.001 M KCl gravimetric remake)
    sens["r2_low_range_plus15pct"] = {k: v for k, v in evaluate_ec_table(args.ec_tsv, r2_scale=1.15).items() if k != "rows"}
    sens["r2_low_range_minus15pct"] = {k: v for k, v in evaluate_ec_table(args.ec_tsv, r2_scale=0.85).items() if k != "rows"}

    doc = {"primary": primary, "qa_sensitivities": sens}
    out_dir = ROOT / "reviews/v11"
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "ec_salinity.json").write_text(json.dumps(doc, indent=2) + "\n")

    ns = primary["by_ec_regime"].get("non_saline_lt500", {})
    md = primary["by_ec_regime"].get("moderate_500_5000", {})
    hs = primary["by_ec_regime"].get("hypersaline_ge5000", {})
    dg = primary["by_landform_group"].get("dune_gravel", {})
    po = primary["by_landform_group"].get("pan_oasis_lake", {})
    lf_dune = primary["by_landform"].get("sand dune", {})
    lf_pan = primary["by_landform"].get("saline pan", {})
    sqc = sens.get("strict_qc", {})
    nccv = sens.get("excl_after_ccv", {})

    M = {
        "EcSitesN": str(primary["n_sites"]),
        "EcSiteLayersN": str(primary["n_site_layers"]),
        "EcNonSalN": str(ns.get("n_site_layers", 0)),
        "EcNonSalSitesN": str(ns.get("n_sites", 0)),
        "EcNonSalMed": f"{ns.get('ec_med_uS_cm', 0):.0f}",
        "EcNonSalPulseDiluteN": str(ns.get("n_dilute_at_12mm", 0)),
        "EcNonSalDilutePulsePct": f"{ns.get('pct_dilute_at_12mm', 0):.0f}",
        "EcNonSalHtwoRatioMed": f"{ns.get('pulse12_day0_h2_ratio_med', 1.0):.2f}",
        "EcNonSalHtwoRatioMin": f"{ns.get('pulse12_day0_h2_ratio_min', 1.0):.2f}",
        "EcNonSalHtwoPctMed": f"{100.0 * ns.get('pulse12_day0_h2_ratio_med', 1.0):.0f}",
        "EcNonSalHtwoPctMin": f"{100.0 * ns.get('pulse12_day0_h2_ratio_min', 1.0):.0f}",
        "EcModN": str(md.get("n_site_layers", 0)),
        "EcModSitesN": str(md.get("n_sites", 0)),
        "EcModMed": f"{md.get('ec_med_uS_cm', 0):,.0f}",
        "EcHyperN": str(hs.get("n_site_layers", 0)),
        "EcHyperSitesN": str(hs.get("n_sites", 0)),
        "EcHyperMed": f"{hs.get('ec_med_uS_cm', 0)/1000:.1f}",
        "EcHyperCsatMed": f"{min(hs.get('c_sat_med_M', 0), HALITE_SAT_M):.1f}",
        "EcHyperExceedHaliteN": str(sum(1 for r in primary["rows"] if r["exceeds_halite_sat"])),
        "EcHyperDiluteSatPct": f"{hs.get('pct_dilute_at_sat', 0):.0f}",
        "EcDuneDilutePulsePct": f"{dg.get('pct_dilute_at_12mm', 0):.0f}",
        "EcDuneDiluteSatPct": f"{dg.get('pct_dilute_at_sat', 0):.0f}",
        "EcPanDiluteSatPct": f"{po.get('pct_dilute_at_sat', 0):.0f}",
        "EcDuneN": str(lf_dune.get("n_site_layers", 0)),
        "EcDuneNonSalN": str(lf_dune.get("non_saline", 0)),
        "EcDuneSalineN": str(lf_dune.get("moderate", 0) + lf_dune.get("hypersaline", 0)),
        "EcDuneHyperN": str(lf_dune.get("hypersaline", 0)),
        "EcPanN": str(lf_pan.get("n_site_layers", 0)),
        "EcPanNonSalN": str(lf_pan.get("non_saline", 0)),
        "EcNoAfterCcvSitesN": str(nccv.get("n_sites", 0)),
        "EcNoAfterCcvLayersN": str(nccv.get("n_site_layers", 0)),
        "EcStrictSitesN": str(sqc.get("n_sites", 0)),
        "EcStrictLayersN": str(sqc.get("n_site_layers", 0)),
    }
    lines = ["% Generated by reproducibility/v11/ec_salinity_runs.py; do not edit.\n"]
    for k in sorted(M):
        lines.append(f"\\newcommand{{\\{k}}}{{{M[k]}}}\n")
    (ROOT / "paper/tables/v11_ec_numbers.tex").write_text("".join(lines))

    # Compact primary salinity table
    tlines = [
        "% Generated by reproducibility/v11/ec_salinity_runs.py; do not edit.",
        r"\begin{tabular}{lrrrrr}",
        r"\toprule",
        r"$EC_{1:5}$ regime & Site-layers ($n$) & Median $EC_{1:5}$ ($\mu$S cm$^{-1}$) & Apparent $c_{\mathrm{sat}}$ (M)$^\dagger$ & Dilute at 12 mm pulse (\%) & Day-0 H$_2$ ratio vs zero-salt \\",
        r"\midrule",
    ]
    labels = [
        ("non_saline_lt500", "Non-saline ($<500\\,\\mu$S cm$^{-1}$)"),
        ("moderate_500_5000", "Moderately saline (500--5,000 $\\mu$S cm$^{-1}$)"),
        ("hypersaline_ge5000", "Hypersaline ($\\ge 5{,}000\\,\\mu$S cm$^{-1}$)"),
    ]
    for key, lab in labels:
        r = primary["by_ec_regime"].get(key)
        if not r:
            continue
        rat = f"{r['pulse12_day0_h2_ratio_med']:.2f}" if r["pulse12_day0_h2_ratio_med"] is not None else "abstains"
        cm = r["c_sat_med_M"]
        csat = f"{cm:.3f}" if cm < 0.1 else (f"$>{HALITE_SAT_M:.2f}$ (halite-sat.)" if cm > HALITE_SAT_M else f"{cm:.2f}")
        tlines.append(
            f"{lab} & {r['n_site_layers']} & {r['ec_med_uS_cm']:,.0f} & {csat} & {r['pct_dilute_at_12mm']:.0f} & {rat} \\\\"
        )
    tlines += [r"\bottomrule", r"\end{tabular}", ""]
    (ROOT / "paper/tables/v11_ec_table.tex").write_text("\n".join(tlines))

    # Dedicated QA sensitivity table for Supplement S1 Text
    qalines = [
        "% Generated by reproducibility/v11/ec_salinity_runs.py; do not edit.",
        r"\begin{tabular}{lrrrrrr}",
        r"\toprule",
        r"QA subset & Sites / layers & Hypersaline layers (\%) & Pan/oasis/lake med.\ $EC_{1:5}$ ($\mu$S cm$^{-1}$) & Dune/gravel dilute at sat.\ (\%) & Pan/oasis/lake dilute at sat.\ (\%) & Non-saline day-0 H$_2$ ratio \\",
        r"\midrule",
    ]
    qa_entries = [
        ("Primary ($r_1$ as-is + dried 48D)", primary),
        ("All rows (incl.\\ B11 drying)", sens.get("all_rows_incl_b11")),
        ("Prefer 40\\,$^\\circ$C dried $r_2$", sens.get("prefer_dried_r2")),
        ("Excl.\\ after-CCV rows", sens.get("excl_after_ccv")),
        ("Strict QC (excl.\\ B01, after-CCV, $T<20\\,^\\circ$C)", sens.get("strict_qc")),
        ("Low-range $r_2$ $+15\\%$ bias stress", sens.get("r2_low_range_plus15pct")),
    ]
    for qlabel, qobj in qa_entries:
        if not qobj:
            continue
        n_lay = qobj["n_site_layers"]
        n_hyp = qobj["by_ec_regime"].get("hypersaline_ge5000", {}).get("n_site_layers", 0)
        pct_hyp = 100.0 * n_hyp / n_lay if n_lay else 0.0
        po_q = qobj["by_landform_group"].get("pan_oasis_lake", {})
        dg_q = qobj["by_landform_group"].get("dune_gravel", {})
        ns_q = qobj["by_ec_regime"].get("non_saline_lt500", {})
        qalines.append(
            f"{qlabel} & {qobj['n_sites']} / {n_lay} & {n_hyp} ({pct_hyp:.1f}\\%) & "
            f"{po_q.get('ec_med_uS_cm', 0):,.0f} & {dg_q.get('pct_dilute_at_sat', 0):.1f} & "
            f"{po_q.get('pct_dilute_at_sat', 0):.1f} & {ns_q.get('pulse12_day0_h2_ratio_med', 1.0):.2f} \\\\"
        )
    qalines += [r"\bottomrule", r"\end{tabular}", ""]
    (ROOT / "paper/tables/v11_ec_qa_table.tex").write_text("\n".join(qalines))

    print("DONE ec_salinity_runs.py")
    print(json.dumps({k: v for k, v in primary.items() if k != "rows"}, indent=2))


if __name__ == "__main__":
    main()
