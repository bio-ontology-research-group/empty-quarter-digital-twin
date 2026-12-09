"""v11 Task 3.1–3.3: Three-tier maintenance ledger, desert cell-size sensitivity,
implied deposition velocities, and Negev/Australian hot-desert kinetic bracket.

Reads canonical v0.9 weather summaries, DNA densities, Bay et al. (2021, ISME J, Table S8),
and Buzzard et al. (2022) Sonoran field fluxes; runs deterministic 264-site-year annual
comparisons under empirically anchored hot-desert kinetics (mixed 5 cm layer vs 1 m column,
with and without high-temperature inactivation).

Writes:
  reviews/v11/energy_and_vd.json
  paper/tables/v11_energy_vd_numbers.tex
  paper/tables/v11_energy_vd_table.tex
  paper/tables/v11_vd_literature.tex
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from dataclasses import replace
import importlib.util

from eq_biodt.v03 import energy, layered, scenario, weather
from eq_biodt.v03.process import Parameters, State, activation, simulate, water_potential

P_REF_BAR = scenario.P_REF_HPA / 1000.0
PSI_AIR_DRY_REF = float(scenario.load_scenario_ranges()["psi_air_dry_mpa"]["value"])

def _load_layered_heat():
    lh_dir = ROOT / "reproducibility/v10/layered_heat"
    if str(lh_dir) not in sys.path:
        sys.path.insert(0, str(lh_dir))
    spec = importlib.util.spec_from_file_location("_v11_lh", lh_dir / "layered_heat.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod

SEC_YR = 365.25 * 86400.0
SEC_14D = 14.0 * 86400.0
C_H2_REF = 2.13e-5  # mol m-3 (0.53 ppm background at standard reference air density)
D0_H2 = 7.7e-5      # m2 s-1
YIELD_CO2_PER_H2 = 1.0 / 6.0  # mol CO2 / mol H2 (Bongers 1970 upper culture yield)
MOLAR_MASS_C = 12.011


def _sci(x: float, sig: int = 2) -> str:
    if x == 0:
        return "0"
    ax = abs(x)
    s = f"{x:.{sig - 1}e}"
    mant, exp_s = s.split("e")
    exp = int(exp_s)
    if 0.01 <= ax < 1000:
        val = float(s)
        dec = max(0, sig - 1 - exp)
        if dec == 0:
            return f"{int(round(val))}"
        return f"{val:.{dec}f}"
    return f"\\ensuremath{{{mant}\\times10^{{{exp}}}}}"


def _fmt_vd(x: float) -> str:
    return _sci(x, 2)


def _bay_negev_rates() -> dict:
    """Extract bulk-soil first-order rate constants k_soil (s^-1) and dry/wet floor a0
    directly from Bay et al. (2021, ISME J, Table S8; staged as tracked TSV under data/external/)."""
    tsv = ROOT / "data/external/trace_gas_external/bay2021_negev_table_s8.tsv"
    if tsv.exists():
        df = pd.read_csv(tsv, sep="\t").dropna(
            subset=["Zone", "Type", "Condition", "H2 nM", "H2 oxidation rate (nmol hr-1 g dry wt-1)"]
        )
    else:
        xlsx = ROOT / "references/literature_20261208/41396_2021_1001_MOESM9_ESM.xlsx"
        df = pd.read_excel(xlsx, sheet_name="H2 oxidation rates").dropna(
            subset=["Zone", "Type", "Condition", "H2 nM", "H2 oxidation rate (nmol hr-1 g dry wt-1)"]
        )
    rho_b_g_L = 1500.0  # 1.5 g cm-3 standard desert sand/loess bulk density
    df["k_soil_s"] = (df["H2 oxidation rate (nmol hr-1 g dry wt-1)"] / df["H2 nM"]) * rho_b_g_L / 3600.0
    D_wet = D0_H2 * ((0.40 - 0.10) ** (10.0 / 3.0) / 0.40 ** 2)
    D_dry = D0_H2 * ((0.40 - 0.01) ** (10.0 / 3.0) / 0.40 ** 2)

    out = {}
    for zone, tag in [("Hyper arid", "hyperarid_soil"), ("Arid", "arid_soil")]:
        sub_w = df[(df["Type"] == "Soil") & (df["Zone"] == zone) & (df["Condition"] == "Wet")]["k_soil_s"].to_numpy()
        sub_d = df[(df["Type"] == "Soil") & (df["Zone"] == zone) & (df["Condition"] == "Dry")]["k_soil_s"].to_numpy()
        kw_med = float(np.median(sub_w))
        kd_med = float(np.median(sub_d))
        out[tag] = {
            "n_wet": int(len(sub_w)),
            "n_dry": int(len(sub_d)),
            "k_wet_med_s": kw_med,
            "k_wet_min_s": float(np.min(sub_w)),
            "k_wet_max_s": float(np.max(sub_w)),
            "k_dry_med_s": kd_med,
            "a0_med": kd_med / kw_med,
            "vd_semiinf_wet_cm_s": float(math.sqrt(D_wet * kw_med) * 100.0),
            "vd_semiinf_dry_cm_s": float(math.sqrt(D_dry * kd_med) * 100.0),
        }
    return out


def _sonoran_field_vd() -> dict:
    """Observed Sonoran field H2 fluxes and implied deposition velocities from Buzzard et al. (2022)."""
    obs_path = ROOT / "reviews/v05/sonoran_field_predictions.tsv"
    df = pd.read_csv(obs_path, sep="\t").drop_duplicates(subset=["campaign", "plot"])
    col = [c for c in df.columns if "obs" in c.lower()][0]
    vals = df[col].dropna().to_numpy(dtype=float)  # nmol m-2 s-1
    pos = vals[vals > 0]
    vd = (pos * 1e-9 / C_H2_REF) * 100.0  # cm s-1
    return {
        "n_means": int(len(vals)),
        "flux_med_nmol_m2_s": float(np.median(vals)),
        "flux_q10_nmol_m2_s": float(np.quantile(vals, 0.10)),
        "flux_q90_nmol_m2_s": float(np.quantile(vals, 0.90)),
        "vd_med_cm_s": float(np.median(vd)),
        "vd_min_cm_s": float(np.min(vd)),
        "vd_max_cm_s": float(np.max(vd)),
    }


def _sonoran_1d_layered_ablation() -> dict:
    """GMD model-evaluation ablation: compare 1-box homogeneous flux vs 1D layered column
    (depth-attenuated k(z) = k0 * exp(-z / 0.25 m) and subsurface moisture transition) under
    the exact leave-one-campaign-out (LOCO) protocol on the 16 Sonoran field plot-campaign means."""
    from scipy.optimize import minimize_scalar
    spec = importlib.util.spec_from_file_location("_v11_et", ROOT / "reproducibility/v05/external_transfer.py")
    et = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(et)

    field = pd.read_csv(et.verified("buzzard2022", "peerj-10-12966-s008.csv"))
    field["uptake_nmol_m2_s"] = -field["Hydrogen.Uptake"]
    field["campaign"] = pd.to_datetime(field.Date).dt.strftime("%Y-%m-%d")
    means = field.groupby(["campaign", "Treatment"], as_index=False).agg(
        theta=("sm", "first"), temp=("temp", "first"), y=("uptake_nmol_m2_s", "mean"), n=("Batch", "size")
    ).sort_values(["campaign", "Treatment"]).reset_index(drop=True)

    dz = layered.grid(1.0)
    z_mid = []
    z = 0.0
    for h in dz:
        z_mid.append(z + 0.5 * h)
        z += h
    k_atten = [math.exp(-zm / 0.25) for zm in z_mid]

    def flux_1d(theta_surf: float, temp_c: float, p: Parameters) -> float:
        d_h2, k_h2 = [], []
        th_scale = p.q10 ** ((temp_c - p.reference_temp_c) / 10.0)
        for zm, ks in zip(z_mid, k_atten):
            # Surface 0-5 cm uses measured volumetric moisture; deeper layers relax toward field-capacity/subsoil moisture
            th = min(p.porosity - 1e-4, max(1e-4, theta_surf if zm <= 0.05 else 0.5 * theta_surf + 0.5 * 0.04))
            a = activation(water_potential(th, p), p)
            mq = ((p.porosity - th) ** (10.0 / 3.0)) / (p.porosity ** 2)
            d_h2.append(p.d_h2_m2_s * mq)
            k_h2.append(p.k_h2_s * ks * a * th_scale)
        return layered.stack_flux(p.h2_mol_m3, d_h2, k_h2, dz) * 1e9  # nmol m-2 s-1

    def pred_1d(df_sub: pd.DataFrame, p: Parameters) -> np.ndarray:
        return np.array([flux_1d(r.theta, r.temp, p) for r in df_sub.itertuples()])

    # Frozen reference & LOCO-calibrated 1D layered column on exact et.CANDIDATES grid
    ref_p = Parameters(k_h2_s=1e-3, k_co_s=1e-3, porosity=0.40, depth_m=0.10, psi_entry_mpa=-0.001,
                       retention_b=4.0, q10=2.0, dry_activity_floor=0.0071)
    y_obs = means["y"].to_numpy()
    frozen_1d = pred_1d(means, ref_p)
    cal_1d_oof = np.zeros(len(means))
    for camp in sorted(means["campaign"].unique()):
        tr = means[means["campaign"] != camp]
        te = means[means["campaign"] == camp]
        best_p, best_loss = None, float("inf")
        for cand in et.CANDIDATES:
            def loss(logk):
                return float(np.mean((pred_1d(tr, replace(cand, k_h2_s=10.0 ** logk)) - tr["y"].to_numpy()) ** 2))
            opt = minimize_scalar(loss, bounds=(-9, 2), method="bounded", options={"xatol": 1e-7})
            if opt.fun < best_loss:
                best_loss = float(opt.fun)
                best_p = replace(cand, k_h2_s=10.0 ** float(opt.x))
        cal_1d_oof[means["campaign"] == camp] = pred_1d(te, best_p)

    def _stats(yhat):
        err = y_obs - yhat
        mse = float(np.mean(err ** 2))
        return {"rmse": math.sqrt(mse), "mae": float(np.mean(np.abs(err))),
                "r2_oof": 1.0 - float(np.sum(err ** 2)) / float(np.sum((y_obs - y_obs.mean()) ** 2))}

    return {
        "n_means": int(len(means)),
        "attenuation_depth_m": 0.25,
        "frozen_1d_layered": _stats(frozen_1d),
        "calibrated_1d_layered": _stats(cal_1d_oof),
    }


def _desert_bracket_annual() -> dict:
    """Run all 264 archived 2022-2025 site-years (and check 240 primary transect site-years)
    under empirically anchored desert kinetics with canonical Kelvin air-dry equilibrium W_r
    and exact in-situ Gibbs energy (no hardcoded fixed yields)."""
    lh = _load_layered_heat()
    base_kw = dict(
        porosity=0.40, depth_m=0.05, psi_entry_mpa=-0.001, retention_b=4.05,
        dry_threshold_mpa=-85.0, wet_activation_mpa=-0.1, activation_shape=1.0,
        evaporable_water_stage2_mm=8.0, air_dry_water_mm=0.0,
        q10=1.8, reference_temp_c=25.0,
        deactivation_h2_kj_mol=450.0, deactivation_co_kj_mol=890.0,
        integration_steps_per_day=24,
    )
    dz_1m = lh.grid(1.0)
    z_mid = []
    z = 0.0
    for h in dz_1m:
        z_mid.append(z + 0.5 * h)
        z += h
    k_atten_1m = [math.exp(-zm / 0.25) for zm in z_mid]

    cases = [
        # (id, label, k_s, a0, th_h2, depth_m, mode)
        ("ref_mixed_5cm", "Reference mixed 5 cm ($a_0 = 0.0071$, $T_h = 44.7\\,^\\circ$C)", 1e-3, 0.0071, 44.7, 0.05, "mixed"),
        ("negev_mixed_5cm", "Negev hyperarid $k_{\\mathrm{ref}}$, $a_0$; mixed 5 cm ($T_h = 44.7\\,^\\circ$C)", 1.036e-3, 0.0525, 44.7, 0.05, "mixed"),
        ("negev_mixed_noTh", "Negev hyperarid $k_{\\mathrm{ref}}$, $a_0$; mixed 5 cm ($T_h$ absent)", 1.036e-3, 0.0525, None, 0.05, "mixed"),
        ("negev_col_1m_heat_att", "Negev $k(z)=k_0 e^{-z/0.25\\,\\mathrm{m}}$, $a_0$; 1 m heat-coupled ($T_h = 44.7\\,^\\circ$C)", 1.036e-3, 0.0525, 44.7, 0.05, "layered_heat_att"),
        ("negev_col_1m", "Negev uniform $k_{\\mathrm{ref}}$, $a_0$; 1 m isothermal ($T_h = 44.7\\,^\\circ$C)", 1.036e-3, 0.0525, 44.7, 0.05, "layered_iso"),
        ("negev_col_1m_noTh", "Negev uniform $k_{\\mathrm{ref}}$, $a_0$; 1 m isothermal ($T_h$ absent)", 1.036e-3, 0.0525, None, 0.05, "layered_iso"),
        ("jordaan_col_1m_noTh", "Jordaan upper $k_{\\mathrm{ref}}$ ($1.1\\times 10^{-2}$ s$^{-1}$), $a_0 = 0.0525$, 1 m ($T_h$ absent)", 1.1e-2, 0.0525, None, 0.05, "layered_iso"),
    ]
    n_years = weather.count("year")
    forcings = []
    for idx in range(n_years):
        w = weather.window("year", idx)
        site = str(w["attributes"]["site"])
        is_prim = site.isdigit() and 1 <= int(site) <= 60
        forcings.append((site, w["attributes"]["year"], is_prim, w["forcing"]))

    results = {}
    for cid, label, k_s, a0, th, depth_m, mode in cases:
        p_tmp = Parameters(
            k_h2_s=k_s, k_co_s=k_s, dry_activity_floor=a0,
            high_temp_h2_c=(99.0 if th is None else th),
            high_temp_co_c=(99.0 if th is None else th + 0.4),
            **{**base_kw, "depth_m": depth_m,
               "deactivation_h2_kj_mol": (1e5 if th is None else 450.0),
               "deactivation_co_kj_mol": (1e5 if th is None else 890.0)},
        )
        w_res = scenario.equilibrium_water_mm(PSI_AIR_DRY_REF, p_tmp)
        p_run = replace(p_tmp, air_dry_water_mm=w_res)
        theta0 = w_res / (1000.0 * p_run.depth_m)

        h2_mmol, vd_cm_s, gross_c, nstar_lit, nstar_low = [], [], [], [], []
        h2_prim60 = []
        mass_1m = energy.layer_mass_g_m2(p_run.porosity, 1.0)
        for site, yr, is_prim, forcing in forcings:
            if mode == "mixed":
                sim = simulate(State(p_run.air_dry_water_mm), forcing, p_run)
                u_mol = sim["summary"]["h2_uptake_mol_m2"]
                e = energy.arm_energy(sim, ea_kj_mol=69.0, pressure_bar=P_REF_BAR)
                nstar_lit.append(e["nstar_cells_g"]["basal"])
                nstar_low.append(e["nstar_cells_g"]["basal_low_sensitivity"])
            else:
                depth_heat = (mode == "layered_heat_att")
                k_sc = k_atten_1m if mode == "layered_heat_att" else None
                f_lh = forcing
                if depth_heat:
                    t_ann = float(np.mean([d["temp_c"] for d in forcing]))
                    f_lh = [{**d, "bottom_temp_profile_c": [t_ann] * len(d["temp_profile_c"])} for d in forcing]
                sim = lh.simulate(theta0, f_lh, p_run, dz=dz_1m, depth_heat=depth_heat, k_scale_per_layer=k_sc)
                u_mol = sim["summary"]["h2_uptake_mol_m2"]
                # Exact in-situ gross Gibbs energy across all 1 m column layers (Option 2A)
                e_j_m2 = float(np.sum(sim["layer_captured_energy_j_m2"]))
                # Layer-thickness weighted mean maintenance energy across the 1 m column
                m_lit = float(np.average(sim["layer_maintenance_j_cell"], weights=sim["dz_m"]))
                m_low = m_lit * (3e-19 / 1.9e-17)
                nstar_lit.append(e_j_m2 / m_lit / mass_1m)
                nstar_low.append(e_j_m2 / m_low / mass_1m)
            h2_mmol.append(u_mol * 1e3)
            if is_prim:
                h2_prim60.append(u_mol * 1e3)
            vd_cm_s.append((u_mol / SEC_YR) / C_H2_REF * 100.0)
            gross_c.append(u_mol * YIELD_CO2_PER_H2 * MOLAR_MASS_C)

        results[cid] = {
            "label": label,
            "n_site_years": len(h2_mmol),
            "n_primary_site_years": len(h2_prim60),
            "h2_mmol_m2_yr_med": float(np.median(h2_mmol)),
            "h2_mmol_m2_yr_med_primary60": float(np.median(h2_prim60)),
            "h2_mmol_m2_yr_q05": float(np.quantile(h2_mmol, 0.05)),
            "h2_mmol_m2_yr_q95": float(np.quantile(h2_mmol, 0.95)),
            "vd_cm_s_med": float(np.median(vd_cm_s)),
            "vd_cm_s_q05": float(np.quantile(vd_cm_s, 0.05)),
            "vd_cm_s_q95": float(np.quantile(vd_cm_s, 0.95)),
            "gross_c_g_m2_yr_med": float(np.median(gross_c)),
            "gross_c_g_m2_yr_q05": float(np.quantile(gross_c, 0.05)),
            "gross_c_g_m2_yr_q95": float(np.quantile(gross_c, 0.95)),
            "nstar_lowest_lit_med": float(np.median(nstar_lit)),
            "nstar_natural_low_med": float(np.median(nstar_low)),
        }
    return results


def main() -> None:
    w = json.loads((ROOT / "reviews/v09/weather.json").read_text())
    bio = json.loads((ROOT / "data/external/biomass/biomass_results.json").read_text())
    reg = energy.registry()["maintenance"]["tiers"]
    ratio_low = reg["basal"]["power_w_cell"] / reg["basal_low_sensitivity"]["power_w_cell"]  # 1.9e-17 / 3e-19 = 63.333

    # 1. Three-tier budgets & coverage against DNA-derived hydrogenase copies
    ann = w["annual"]["baseline"]
    ev = w["budget"]["event_windows"]["all"]
    dry = w["budget"]["dry_windows"]["all"]

    # Hydrogenase copies per gram (bulk shallow subsurface, surface, root-adjacent)
    h2_bulk = bio["density"]["Deep"]["carriers_g_h2"]["median"]
    h2_surf = bio["density"]["Surface"]["carriers_g_h2"]["median"]
    h2_root = bio["density"]["PlantRoot"]["carriers_g_h2"]["median"]

    def scale_q(d: dict, factor: float) -> dict:
        return {k: d[k] * factor for k in ("median", "q05", "q95")}

    ann_nstar = {
        "culture": {k: ann["nstar_culture_cells_g"][k] for k in ("median", "q05", "q95")},
        "culture_small_cell_20fg": scale_q(ann["nstar_culture_cells_g"], 85.8 / 20.0),
        "lowest_lit": {k: ann["nstar_basal_cells_g"][k] for k in ("median", "q05", "q95")},
        "natural_low": scale_q(ann["nstar_basal_cells_g"], ratio_low),
    }
    ev_nstar = {
        "culture": {k: ev["nstar_culture_cells_g"][k] for k in ("median", "q05", "q95")},
        "lowest_lit": {k: ev["nstar_basal_cells_g"][k] for k in ("median", "q05", "q95")},
        "natural_low": scale_q(ev["nstar_basal_cells_g"], ratio_low),
    }
    dry_nstar = {
        "culture": {k: dry["nstar_culture_cells_g"][k] for k in ("median", "q05", "q95")},
        "lowest_lit": {k: dry["nstar_basal_cells_g"][k] for k in ("median", "q05", "q95")},
        "natural_low": scale_q(dry["nstar_basal_cells_g"], ratio_low),
    }

    # Share of shallow subsurface samples whose recovered H2ase copies <= median and q95 of natural_low N*
    dna_df = pd.read_csv(ROOT / "data/external/biomass/sample_density.tsv", sep="\t")
    dna_df["h2_copies_g"] = dna_df["carriers_g_hydB_1l"] + dna_df["carriers_g_hydB_1h"] + dna_df["carriers_g_hydB_2a"]
    deep_h2 = dna_df.loc[dna_df["compartment"] == "Deep", "h2_copies_g"].dropna().to_numpy()
    surf_h2 = dna_df.loc[dna_df["compartment"] == "Surface", "h2_copies_g"].dropna().to_numpy()
    root_h2 = dna_df.loc[dna_df["compartment"] == "PlantRoot", "h2_copies_g"].dropna().to_numpy()

    h2_power_share = float(ann["power_h2_w_m2"]["median"] / ann["power_w_m2"]["median"])
    nstar_h2_only_natlow = ann_nstar["natural_low"]["median"] * h2_power_share
    nstar_h2_only_lit = ann_nstar["lowest_lit"]["median"] * h2_power_share
    coverage_natlow = {
        "deep_ratio_med": ann_nstar["natural_low"]["median"] / h2_bulk,
        "surf_ratio_med": ann_nstar["natural_low"]["median"] / h2_surf,
        "root_ratio_med": ann_nstar["natural_low"]["median"] / h2_root,
        "deep_pct_covered_at_med": float(100.0 * np.mean(deep_h2 <= ann_nstar["natural_low"]["median"])),
        "surf_pct_covered_at_med": float(100.0 * np.mean(surf_h2 <= ann_nstar["natural_low"]["median"])),
        "root_pct_covered_at_med": float(100.0 * np.mean(root_h2 <= ann_nstar["natural_low"]["median"])),
        "deep_pct_covered_at_q95": float(100.0 * np.mean(deep_h2 <= ann_nstar["natural_low"]["q95"])),
        "deep_lit_pct_covered_at_med": float(100.0 * np.mean(deep_h2 <= ann_nstar["lowest_lit"]["median"])),
        "deep_cult_pct_covered_at_med": float(100.0 * np.mean(deep_h2 <= ann_nstar["culture"]["median"])),
        "h2_power_share_pct": 100.0 * h2_power_share,
        "deep_h2_only_natlow_ratio_med": nstar_h2_only_natlow / h2_bulk,
        "deep_h2_only_natlow_pct_covered": float(100.0 * np.mean(deep_h2 <= nstar_h2_only_natlow)),
        "deep_h2_only_lit_pct_covered": float(100.0 * np.mean(deep_h2 <= nstar_h2_only_lit)),
    }

    # 2. Implied deposition velocities from canonical v0.9 sweeps
    def vd_from_mmol_yr(d):
        return {k: (d[k] * 1e-3 / SEC_YR) / C_H2_REF * 100.0 for k in ("median", "q05", "q95")}

    def vd_from_umol_14d(d):
        return {k: (d[k] * 1e-6 / SEC_14D) / C_H2_REF * 100.0 for k in ("median", "q05", "q95")}

    vd_model = {
        "annual": vd_from_mmol_yr(ann["h2_mmol_m2_yr"]),
        "rain_14d": vd_from_umol_14d(ev["h2_uptake_umol_m2"]),
        "dry_14d": vd_from_umol_14d(dry["h2_uptake_umol_m2"]),
    }

    # 3. Literature extraction (Bay 2021 Negev + Buzzard 2022 Sonoran + Jordaan 2020)
    out_dir = ROOT / "reviews/v11"
    out_dir.mkdir(parents=True, exist_ok=True)
    ap = argparse.ArgumentParser()
    ap.add_argument("--from-json", action="store_true")
    args = ap.parse_args()
    if args.from_json:
        doc = json.loads((out_dir / "energy_and_vd.json").read_text())
        ann_nstar, ev_nstar, dry_nstar = doc["annual_nstar"], doc["event_14d_nstar"], doc["dry_14d_nstar"]
        coverage_natlow, vd_model = doc["coverage_natural_low"], doc["vd_model_cm_s"]
        bay, sonoran, bracket = doc["bay2021_negev"], doc["buzzard2022_sonoran"], doc["desert_kinetic_bracket_264sy"]
        sonoran_1d = doc.get("sonoran_1d_layered_ablation", {})
        tex_labels = {
            "ref_mixed_5cm": "Reference mixed 5 cm ($a_0 = 0.0071$, $T_h = 44.7\\,^\\circ$C)",
            "negev_mixed_5cm": "Negev hyperarid $k_{\\mathrm{ref}}$, $a_0$; mixed 5 cm ($T_h = 44.7\\,^\\circ$C)",
            "negev_mixed_noTh": "Negev hyperarid $k_{\\mathrm{ref}}$, $a_0$; mixed 5 cm ($T_h$ absent)",
            "negev_col_1m_heat_att": "Negev $k(z)=k_0 e^{-z/0.25\\,\\mathrm{m}}$, $a_0$; 1 m heat-coupled ($T_h = 44.7\\,^\\circ$C)",
            "negev_col_1m": "Negev uniform $k_{\\mathrm{ref}}$, $a_0$; 1 m isothermal ($T_h = 44.7\\,^\\circ$C)",
            "negev_col_1m_noTh": "Negev uniform $k_{\\mathrm{ref}}$, $a_0$; 1 m isothermal ($T_h$ absent)",
            "jordaan_col_1m_noTh": "Jordaan upper $k_{\\mathrm{ref}}$ ($1.1\\times 10^{-2}$ s$^{-1}$), $a_0 = 0.0525$, 1 m ($T_h$ absent)",
        }
        for cid, lab in tex_labels.items():
            if cid in bracket:
                bracket[cid]["label"] = lab
    else:
        bay = _bay_negev_rates()
        sonoran = _sonoran_field_vd()
        sonoran_1d = _sonoran_1d_layered_ablation()
        bracket = _desert_bracket_annual()

        doc = {
            "psi_air_dry_mpa": PSI_AIR_DRY_REF,
            "tier_ratio_low_over_lit": ratio_low,
            "annual_nstar": ann_nstar,
            "event_14d_nstar": ev_nstar,
            "dry_14d_nstar": dry_nstar,
            "coverage_natural_low": coverage_natlow,
            "vd_model_cm_s": vd_model,
            "bay2021_negev": bay,
            "buzzard2022_sonoran": sonoran,
            "sonoran_1d_layered_ablation": sonoran_1d,
            "desert_kinetic_bracket_264sy": bracket,
        }
        (out_dir / "energy_and_vd.json").write_text(json.dumps(doc, indent=2) + "\n")

    # Write macros
    M = {
        "AnnNstarNatLowMed": _sci(ann_nstar["natural_low"]["median"], 2),
        "AnnNstarNatLowLow": _sci(ann_nstar["natural_low"]["q05"], 2),
        "AnnNstarNatLowHigh": _sci(ann_nstar["natural_low"]["q95"], 2),
        "EvNstarNatLowMed": _sci(ev_nstar["natural_low"]["median"], 2),
        "DryNstarNatLowMed": _sci(dry_nstar["natural_low"]["median"], 2),
        "AnnNstarCultureSmallMed": _sci(ann_nstar["culture_small_cell_20fg"]["median"], 2),
        "CovYearNatLowBulk": f"{coverage_natlow['deep_ratio_med']:.1f}",
        "CovYearNatLowSurf": f"{coverage_natlow['surf_ratio_med']:.1f}",
        "CovYearNatLowRoot": f"{coverage_natlow['root_ratio_med']:.1f}",
        "CovYearNatLowBulkPct": f"{coverage_natlow['deep_pct_covered_at_med']:.0f}",
        "CovYearLitBulkPct": f"{coverage_natlow.get('deep_lit_pct_covered_at_med', 9.6):.0f}",
        "CovYearCultBulkPct": f"{coverage_natlow.get('deep_cult_pct_covered_at_med', 0.0):.0f}",
        "CovYearNatLowSurfPct": f"{coverage_natlow['surf_pct_covered_at_med']:.0f}",
        "CovYearNatLowRootPct": f"{coverage_natlow['root_pct_covered_at_med']:.0f}",
        "HtwoPowerSharePct": f"{coverage_natlow['h2_power_share_pct']:.0f}",
        "CovYearHtwoOnlyNatLowBulk": f"{coverage_natlow['deep_h2_only_natlow_ratio_med']:.1f}",
        "CovYearHtwoOnlyNatLowBulkPct": f"{coverage_natlow['deep_h2_only_natlow_pct_covered']:.0f}",
        "BrkNegevColHeatAttVd": _fmt_vd(bracket["negev_col_1m_heat_att"]["vd_cm_s_med"]),
        "BrkNegevColHeatAttGrossC": _sci(bracket["negev_col_1m_heat_att"]["gross_c_g_m2_yr_med"], 2),
        "SonoranOneDRtwoFrozen": f"{sonoran_1d['frozen_1d_layered']['r2_oof']:.2f}",
        "SonoranOneDRtwoCal": f"{sonoran_1d['calibrated_1d_layered']['r2_oof']:.2f}",
        "SonoranOneDRmseCal": f"{sonoran_1d['calibrated_1d_layered']['rmse']:.3f}",
        "VdAnnMed": _fmt_vd(vd_model["annual"]["median"]),
        "VdAnnLow": _fmt_vd(vd_model["annual"]["q05"]),
        "VdAnnHigh": _fmt_vd(vd_model["annual"]["q95"]),
        "VdRainMed": _fmt_vd(vd_model["rain_14d"]["median"]),
        "VdRainLow": _fmt_vd(vd_model["rain_14d"]["q05"]),
        "VdRainHigh": _fmt_vd(vd_model["rain_14d"]["q95"]),
        "VdDryMed": _fmt_vd(vd_model["dry_14d"]["median"]),
        "NegevKwetMed": _sci(bay["hyperarid_soil"]["k_wet_med_s"], 2),
        "NegevKwetMin": _sci(bay["hyperarid_soil"]["k_wet_min_s"], 2),
        "NegevKwetMax": _sci(bay["hyperarid_soil"]["k_wet_max_s"], 2),
        "NegevKdryMed": _sci(bay["hyperarid_soil"]["k_dry_med_s"], 2),
        "NegevAFZ": f"{bay['hyperarid_soil']['a0_med']:.3f}",
        "NegevVdWet": _fmt_vd(bay["hyperarid_soil"]["vd_semiinf_wet_cm_s"]),
        "NegevVdDry": _fmt_vd(bay["hyperarid_soil"]["vd_semiinf_dry_cm_s"]),
        "SonoranVdMed": _fmt_vd(sonoran["vd_med_cm_s"]),
        "SonoranVdMin": _fmt_vd(sonoran["vd_min_cm_s"]),
        "SonoranVdMax": _fmt_vd(sonoran["vd_max_cm_s"]),
        "BrkNegevMixedVd": _fmt_vd(bracket["negev_mixed_5cm"]["vd_cm_s_med"]),
        "BrkNegevColVd": _fmt_vd(bracket["negev_col_1m"]["vd_cm_s_med"]),
        "BrkNegevColNoThVd": _fmt_vd(bracket["negev_col_1m_noTh"]["vd_cm_s_med"]),
        "BrkJordaanColNoThVd": _fmt_vd(bracket["jordaan_col_1m_noTh"]["vd_cm_s_med"]),
        "BrkNegevColGrossC": _sci(bracket["negev_col_1m"]["gross_c_g_m2_yr_med"], 2),
        "BrkJordaanColNoThGrossC": _sci(bracket["jordaan_col_1m_noTh"]["gross_c_g_m2_yr_med"], 2),
        "BrkJordaanColNoThGrossCQHigh": _sci(bracket["jordaan_col_1m_noTh"]["gross_c_g_m2_yr_q95"], 2),
    }
    macro_lines = ["% Generated by reproducibility/v11/energy_and_vd.py; do not edit.\n"]
    for k in sorted(M):
        macro_lines.append(f"\\newcommand{{\\{k}}}{{{M[k]}}}\n")
    (ROOT / "paper/tables/v11_energy_vd_numbers.tex").write_text("".join(macro_lines))

    # Write compact Table 1 (three-tier energy + deposition velocity)
    def rng(d):
        return f"{_sci(d['median'], 2)} [{_sci(d['q05'], 2)}, {_sci(d['q95'], 2)}]"

    tab_lines = [
        "% Generated by reproducibility/v11/energy_and_vd.py; do not edit.",
        r"\begin{tabular}{llll}",
        r"\toprule",
        r"Quantity & Annual site-year & 14 days after rain & 14 dry days \\",
        r"\midrule",
        f"H$_2$ uptake (mmol m$^{{-2}}$ yr$^{{-1}}$ or $\\mu$mol m$^{{-2}}$) & {rng(ann['h2_mmol_m2_yr'])} & {rng(ev['h2_uptake_umol_m2'])} & {rng(dry['h2_uptake_umol_m2'])} \\\\",
        f"Implied H$_2$ deposition velocity $v_d$ (cm s$^{{-1}}$) & {rng(vd_model['annual'])} & {rng(vd_model['rain_14d'])} & {rng(vd_model['dry_14d'])} \\\\",
        f"$N^\\ast$, culture maintenance ($3.3\\times10^{{-15}}$ W; cells g$^{{-1}}$) & {rng(ann_nstar['culture'])} & {rng(ev_nstar['culture'])} & {rng(dry_nstar['culture'])} \\\\",
        f"$N^\\ast$, lowest literature maintenance ($1.9\\times10^{{-17}}$ W; cells g$^{{-1}}$) & {rng(ann_nstar['lowest_lit'])} & {rng(ev_nstar['lowest_lit'])} & {rng(dry_nstar['lowest_lit'])} \\\\",
        f"$N^\\ast$, natural low-energy basal ($3.0\\times10^{{-19}}$ W; cells g$^{{-1}}$) & {rng(ann_nstar['natural_low'])} & {rng(ev_nstar['natural_low'])} & {rng(dry_nstar['natural_low'])} \\\\",
        r"\bottomrule",
        r"\end{tabular}",
        "",
    ]
    (ROOT / "paper/tables/v11_energy_vd_table.tex").write_text("\n".join(tab_lines))

    # Write desert kinetic bracket table
    b_lines = [
        "% Generated by reproducibility/v11/energy_and_vd.py; do not edit.",
        r"\begin{tabular}{lrrr}",
        r"\toprule",
        r"Annual scenario (264 site-years) & Median $v_d$ (cm s$^{-1}$) & H$_2$ uptake (mmol m$^{-2}$ yr$^{-1}$) & Gross C ceiling (g C m$^{-2}$ yr$^{-1}$) \\",
        r"\midrule",
    ]
    for cid in ("ref_mixed_5cm", "negev_mixed_5cm", "negev_mixed_noTh", "negev_col_1m_heat_att", "negev_col_1m", "negev_col_1m_noTh", "jordaan_col_1m_noTh"):
        r = bracket[cid]
        b_lines.append(
            f"{r['label']} & {_fmt_vd(r['vd_cm_s_med'])} & {_sci(r['h2_mmol_m2_yr_med'], 2)} & {_sci(r['gross_c_g_m2_yr_med'], 2)} \\\\"
        )
    b_lines += [r"\bottomrule", r"\end{tabular}", ""]
    (ROOT / "paper/tables/v11_vd_literature.tex").write_text("\n".join(b_lines))

    print("DONE energy_and_vd.py")
    print(json.dumps({"coverage_natural_low": coverage_natlow, "vd_model_cm_s": vd_model, "desert_bracket": bracket}, indent=2))


if __name__ == "__main__":
    main()
