"""v11 Task 3.9: Trip-5-ready soil salinity (EC_1:5) initialization workflow.

Ingests any standardized site-by-depth EC_1:5 TSV with columns:
  site, field, landform, ec_uS_cm, deep, surface_0_5cm (optional: x_km)
Validates immediately on the 21-site dataset (all 3 QA subsets staged in
data/external/salinity/ from ecology-update-20261208/ec/) and regenerates all
salinity results, macros and tables in a single command when the complete
Trip 5 surface + deep EC_1:5 table arrives:

  uv run python reproducibility/v11/ec_salinity_runs.py [--ec-tsv PATH]

Conversion from EC_1:5 (uS/cm -> dS/m) to NaCl-equivalent salt inventory N_0 (mol m-2):
  Richards (1954) USDA Handbook 60 Figs. 2 & 4: c_ext = k_ec * EC_1:5 (dS/m),
  with k_ec = 0.010 mol L-1 (dS m-1)-1 [0.0085, 0.011] at 25 C.
  In a 1:5 soil:water extract (5 L water per kg dry soil), soluble salt per kg dry soil is
  5 * c_ext (mol kg-1). Multiplying by dry soil mass of the active layer
  m_layer = (1 - porosity) * rho_s * depth_m (kg m-2) gives N_0 (mol m-2).

Writes:
  reviews/v11/ec_salinity.json
  paper/tables/v11_ec_numbers.tex
  paper/tables/v11_ec_table.tex
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from dataclasses import replace

from eq_biodt.v03 import energy, scenario, weather
from eq_biodt.v03.process import Parameters, State, simulate

K_EC_MOL_L_PER_DS_M = 0.010  # Richards (1954) Handbook 60 Figs. 2 & 4
EXTRACT_L_PER_KG = 5.0        # 1:5 soil:water extract
HALITE_SAT_M = 6.15           # NaCl saturation limit in pure water at 25 C (mol L-1)
PSI_AIR_DRY_REF = float(scenario.load_scenario_ranges()["psi_air_dry_mpa"]["value"])  # -227.29 MPa median Kelvin equilibrium


def ec_to_salt_mol_m2(ec_uS_cm: float, *, porosity: float = 0.40, depth_m: float = 0.05,
                      rho_s_kg_m3: float = 2650.0, k_ec: float = K_EC_MOL_L_PER_DS_M) -> float:
    ec_dS_m = ec_uS_cm / 1000.0
    mol_per_kg = EXTRACT_L_PER_KG * k_ec * ec_dS_m
    layer_mass_kg_m2 = (1.0 - porosity) * rho_s_kg_m3 * depth_m
    return mol_per_kg * layer_mass_kg_m2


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


def evaluate_ec_table(tsv_path: Path) -> dict:
    df = pd.read_csv(tsv_path, sep="\t")
    df["site_str"] = df["site"].astype(str)

    # Index archived event windows and site-years by site
    ev_by_site: dict[str, list[dict]] = {}
    for i in range(weather.count("event")):
        w = weather.window("event", i)
        ev_by_site.setdefault(str(w["attributes"]["site"]), []).append(w)

    p = _ref_params(depth_m=0.05)
    w_max_mm = 1000.0 * p.depth_m * p.porosity  # 20.0 mm at 5 cm, phi=0.40
    # Standard 12 mm rain pulse test (same reference pulse as v0.6/Suppl. S2.3, 14-day window at 30 C, 5 mm/d evap)
    pulse_12mm = [
        {"water_mm": 12.0 if d == 0 else 0.0, "evaporation_mm": 5.0,
         "temp_c": 30.0, "temp_profile_c": [22.0 + 16.0 * np.sin(np.pi * h / 24.0) for h in range(24)]}
        for d in range(14)
    ]
    base_pulse = simulate(State(p.air_dry_water_mm, 0.0), pulse_12mm, p)
    base_pulse_h2 = base_pulse["summary"]["h2_uptake_mol_m2"]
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
            n0 = ec_to_salt_mol_m2(ec_val, porosity=p.porosity, depth_m=p.depth_m)
            c_sat_M = n0 / w_max_mm          # molarity at full pore saturation (20 mm)
            c_pulse12_M = n0 / (12.0 + p.air_dry_water_mm)  # molarity immediately after 12 mm pulse
            c_dry_M = n0 / p.air_dry_water_mm

            # Run 12 mm pulse with initial salt inventory n0
            sim_p = simulate(State(p.air_dry_water_mm, n0), pulse_12mm, p)
            valid_days = [r for r in sim_p["trajectory"] if r["gas"] is not None]
            day0_valid = sim_p["trajectory"][0]["gas"] is not None
            day0_ratio = (sim_p["trajectory"][0]["gas"]["h2_mol_m2_s"] / base_pulse_day0_h2) if day0_valid else None
            # Peak osmotic potential on day 0 (if valid)
            day0_psi_o = (
                -2.0 * p.osmotic_coefficient * c_pulse12_M * 1000.0 * energy.R * (30.0 + 273.15) / 1e6
                if c_pulse12_M <= p.osmotic_domain_mol_l else None
            )

            # Evaluate actual archived site event windows (if site is in weather archive)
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
        rdf["landform"].str.contains("pan|oasis", case=False, na=False),
        "pan_oasis",
        "dune_gravel",
    )
    # Note: site 6 is mapped as saline pan in field ledger but measured 44-57 uS/cm (non-saline);
    # summarize both by landform class and by EC threshold (<500 uS/cm vs >=500 uS/cm)
    resolved_tsv = tsv_path.resolve()
    resolved_root = ROOT.resolve()
    summary = {
        "source_tsv": str(resolved_tsv.relative_to(resolved_root)) if resolved_tsv.is_relative_to(resolved_root) else str(tsv_path),
        "n_sites": int(rdf["site"].nunique()),
        "n_site_layers": int(len(rdf)),
        "by_ec_regime": {},
        "by_landform_group": {},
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
            "pct_dilute_at_12mm": float(100.0 * sub["dilute_at_12mm"].mean()),
            "pct_dilute_at_sat": float(100.0 * sub["dilute_at_sat"].mean()),
            "pulse12_day0_h2_ratio_med": float(ratios.median()) if len(ratios) else None,
            "pulse12_day0_h2_ratio_min": float(ratios.min()) if len(ratios) else None,
        }
    for grp in ("dune_gravel", "pan_oasis"):
        sub = rdf[rdf["group"] == grp]
        ratios = sub["pulse12_day0_h2_ratio"].dropna()
        summary["by_landform_group"][grp] = {
            "n_site_layers": int(len(sub)),
            "n_sites": int(sub["site"].nunique()),
            "ec_med_uS_cm": float(sub["ec_uS_cm"].median()),
            "pct_dilute_at_12mm": float(100.0 * sub["dilute_at_12mm"].mean()),
            "pct_dilute_at_sat": float(100.0 * sub["dilute_at_sat"].mean()),
            "pulse12_day0_h2_ratio_med": float(ratios.median()) if len(ratios) else None,
        }
    summary["rows"] = site_rows
    return summary


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--ec-tsv", type=Path, default=ROOT / "data/external/salinity/ec_by_site_all_rows.tsv")
    args = ap.parse_args()

    primary = evaluate_ec_table(args.ec_tsv)
    sens = {}
    for label, fname in [
        ("without_6dec", "ec_by_site_without_6dec_rows.tsv"),
        ("without_unverified_range", "ec_by_site_without_unverified_range.tsv"),
    ]:
        p = ROOT / "data/external/salinity" / fname
        if p.exists():
            sens[label] = {k: v for k, v in evaluate_ec_table(p).items() if k != "rows"}

    doc = {"primary": primary, "qa_sensitivities": sens}
    out_dir = ROOT / "reviews/v11"
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "ec_salinity.json").write_text(json.dumps(doc, indent=2) + "\n")

    ns = primary["by_ec_regime"].get("non_saline_lt500", {})
    hs = primary["by_ec_regime"].get("hypersaline_ge5000", {})
    dg = primary["by_landform_group"].get("dune_gravel", {})
    po = primary["by_landform_group"].get("pan_oasis", {})

    M = {
        "EcSitesN": str(primary["n_sites"]),
        "EcSiteLayersN": str(primary["n_site_layers"]),
        "EcNonSalN": str(ns.get("n_site_layers", 0)),
        "EcNonSalMed": f"{ns.get('ec_med_uS_cm', 0):.0f}",
        "EcNonSalDilutePulsePct": f"{ns.get('pct_dilute_at_12mm', 0):.0f}",
        "EcNonSalHtwoRatioMed": f"{ns.get('pulse12_day0_h2_ratio_med', 1.0):.2f}",
        "EcNonSalHtwoRatioMin": f"{ns.get('pulse12_day0_h2_ratio_min', 1.0):.2f}",
        "EcNonSalHtwoPctMed": f"{100.0 * ns.get('pulse12_day0_h2_ratio_med', 1.0):.0f}",
        "EcNonSalHtwoPctMin": f"{100.0 * ns.get('pulse12_day0_h2_ratio_min', 1.0):.0f}",
        "EcHyperN": str(hs.get("n_site_layers", 0)),
        "EcHyperMed": f"{hs.get('ec_med_uS_cm', 0)/1000:.1f}",
        "EcHyperCsatMed": f"{min(hs.get('c_sat_med_M', 0), HALITE_SAT_M):.1f}",
        "EcHyperExceedHaliteN": str(sum(1 for r in primary["rows"] if r["exceeds_halite_sat"])),
        "EcHyperDiluteSatPct": f"{hs.get('pct_dilute_at_sat', 0):.0f}",
        "EcDuneDilutePulsePct": f"{dg.get('pct_dilute_at_12mm', 0):.0f}",
        "EcPanDiluteSatPct": f"{po.get('pct_dilute_at_sat', 0):.0f}",
    }
    lines = ["% Generated by reproducibility/v11/ec_salinity_runs.py; do not edit.\n"]
    for k in sorted(M):
        lines.append(f"\\newcommand{{\\{k}}}{{{M[k]}}}\n")
    (ROOT / "paper/tables/v11_ec_numbers.tex").write_text("".join(lines))

    # Compact salinity table (using apparent dilute-equivalent c_sat capped at halite solubility 6.15 M)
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

    # Dedicated QA sensitivity table for Supplement S1 Text (all rows vs excl. 6 Dec batch vs excl. >20 mS/cm)
    qalines = [
        "% Generated by reproducibility/v11/ec_salinity_runs.py; do not edit.",
        r"\begin{tabular}{lrrrrrr}",
        r"\toprule",
        r"QA subset & Sites / layers & Hypersaline layers (\%) & Pan/oasis median $EC_{1:5}$ ($\mu$S cm$^{-1}$) & Dune/gravel dilute at sat.\ (\%) & Pan/oasis dilute at sat.\ (\%) & Non-saline day-0 H$_2$ ratio \\",
        r"\midrule",
    ]
    qa_entries = [
        ("All measured rows", primary),
        ("Excl.\\ 6 Dec batch", sens.get("without_6dec")),
        ("Excl.\\ $>20$ mS cm$^{-1}$", sens.get("without_unverified_range")),
    ]
    for qlabel, qobj in qa_entries:
        if not qobj:
            continue
        n_lay = qobj["n_site_layers"]
        n_hyp = qobj["by_ec_regime"].get("hypersaline_ge5000", {}).get("n_site_layers", 0)
        pct_hyp = 100.0 * n_hyp / n_lay if n_lay else 0.0
        po_q = qobj["by_landform_group"].get("pan_oasis", {})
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
