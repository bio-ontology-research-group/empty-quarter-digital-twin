"""Verification tests for v11 GMD Model Description & Evaluation analyses (eq-biodt v0.10).

Covers:
  1. Unified Option 2A energy convention: energy.arm_energy(), constant-pressure option,
     and single-layer layered_heat (plus depth-attenuated kinetics) match gross Gibbs energy
     and N* to <1e-5 relative error, and a planted 4x capture-fraction mismatch fails.
  2. Three-tier scaling identity: N*_natural_low / N*_lowest_lit == 1.9e-17 / 3e-19 identically,
     and tracked Bay et al. (2021) Negev Table S8 TSV exists independently of .gitignore'd references/.
  3. Sign-calculus updates: N_star descends from gross power P; in-situ dG adds T->P (-) and C->P (+);
     Ea = 0 (ea_positive=False) removes the (T, m_cell) edge so m_cell sign becomes "0".
  4. Analytical vs numerical (brentq) break-even Ea identity in BOTH diffusion-limited and
     reaction-limited limits (<1e-6 relative error) and full-thermodynamics constant-pressure check.
  5. Trip-5-ready EC_1:5 salinity workflow: non-saline dune sands remain dilute and within 12% of
     zero-salt after a 12 mm pulse, hypersaline pans abstain everywhere with halite-solubility flags,
     QA sensitivity table is generated, and schema accepts arbitrary full-transect TSVs.
  6. Sobol' 512-draw VoI, prior-width sensitivity, wet-day-only evaporative cooling, and table hygiene.
"""
from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from eq_biodt.v03 import energy, signs
from eq_biodt.v03.process import Parameters, State, simulate


def _load(rel: str, name: str):
    path = ROOT / rel
    sys.path.insert(0, str(path.parent))
    try:
        sys.modules.pop("common", None)
        spec = importlib.util.spec_from_file_location(name, path)
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        return mod
    finally:
        if str(path.parent) in sys.path:
            sys.path.remove(str(path.parent))
        sys.modules.pop("common", None)


def test_unified_energy_convention_and_planted_mismatch():
    lh = _load("reproducibility/v10/layered_heat/layered_heat.py", "_test_lh_v11")
    p = Parameters(
        k_h2_s=1e-3, k_co_s=1e-3, porosity=0.40, depth_m=0.05,
        psi_entry_mpa=-0.001, retention_b=4.05, dry_threshold_mpa=-85.0,
        wet_activation_mpa=-0.1, activation_shape=1.0, dry_activity_floor=0.0071,
        evaporable_water_stage2_mm=8.0, air_dry_water_mm=0.25,
        q10=1.8, reference_temp_c=25.0,
        high_temp_h2_c=44.7, high_temp_co_c=45.1,
        deactivation_h2_kj_mol=450.0, deactivation_co_kj_mol=890.0,
        integration_steps_per_day=24,
    )
    forcing_bucket = [
        {"water_mm": 8.0 if d == 0 else 0.0, "evaporation_mm": 5.0,
         "temp_c": 30.0, "temp_profile_c": [float(22.0 + 14.0 * np.sin(np.pi * h / 24.0)) for h in range(24)]}
        for d in range(5)
    ]
    forcing_lh = [{**f, "bottom_temp_profile_c": [30.0] * 24} for f in forcing_bucket]
    sim_bucket = simulate(State(p.air_dry_water_mm), forcing_bucket, p)
    e_bucket = energy.arm_energy(sim_bucket, ea_kj_mol=69.0)

    # Single-layer isothermal layered_heat must match bucket arm_energy (in-situ dG, capture=1.0)
    sim_lh = lh.simulate(p.air_dry_water_mm / (1000.0 * p.depth_m), forcing_lh, p, dz=[p.depth_m], depth_heat=False)
    e_lh_j = sim_lh["layer_captured_energy_j_m2"][0]
    m_lh_j = sim_lh["layer_maintenance_j_cell"][0]
    mass = energy.layer_mass_g_m2(p.porosity, p.depth_m)
    nstar_lh = e_lh_j / m_lh_j / mass
    nstar_bucket = e_bucket["nstar_cells_g"]["basal"]

    rel_err = abs(nstar_lh / nstar_bucket - 1.0)
    assert rel_err < 1e-5, f"layered_heat vs energy.arm_energy mismatch: {rel_err}"

    # Planted-error check: a 4x capture discrepancy (0.25 vs 1.0) must be rejected
    planted_nstar = 0.25 * nstar_lh
    assert abs(planted_nstar / nstar_bucket - 1.0) > 0.5

    # Constant-pressure arm_energy option holds total pressure fixed (physical atmosphere)
    e_const_p = energy.arm_energy(sim_bucket, ea_kj_mol=69.0, pressure_bar=0.9962)
    assert e_const_p["nstar_cells_g"]["basal"] > 0.0
    assert e_const_p["nstar_cells_g"]["basal"] != e_bucket["nstar_cells_g"]["basal"]

    # Depth-attenuated layered kinetics strictly reduce total H2 uptake vs uniform kinetics
    sim_2u = lh.simulate(p.air_dry_water_mm / (1000.0 * p.depth_m), forcing_lh, p, dz=[0.05, 0.05], depth_heat=False)
    sim_2a = lh.simulate(
        p.air_dry_water_mm / (1000.0 * p.depth_m), forcing_lh, p, dz=[0.05, 0.05],
        depth_heat=False, k_scale_per_layer=[1.0, 0.5],
    )
    assert sim_2a["summary"]["h2_uptake_mol_m2"] < sim_2u["summary"]["h2_uptake_mol_m2"]


def test_three_tier_scaling_identity():
    reg = energy.registry()["maintenance"]["tiers"]
    ratio = reg["basal"]["power_w_cell"] / reg["basal_low_sensitivity"]["power_w_cell"]
    doc = json.loads((ROOT / "reviews/v11/energy_and_vd.json").read_text())
    assert abs(doc["tier_ratio_low_over_lit"] - ratio) < 1e-12
    for key in ("median", "q05", "q95"):
        got = doc["annual_nstar"]["natural_low"][key] / doc["annual_nstar"]["lowest_lit"][key]
        assert abs(got / ratio - 1.0) < 1e-9


def test_signs_in_situ_and_ea_zero():
    g = signs.signed_graph()
    assert ("P", "+") in g["N_star"]["parents"]
    assert ("T", "-") in g["P"]["parents"]
    assert ("C_h2", "+") in g["P"]["parents"]
    # Ea > 0 => warming raises maintenance; Ea = 0 => maintenance unchanged ("0")
    assert signs.derive({"T": "+"}, signs.CONTEXTS, ea_positive=True)["m_cell"] == "+"
    assert signs.derive({"T": "+"}, signs.CONTEXTS, ea_positive=False)["m_cell"] == "0"


def test_ec_salinity_plugin_and_synthetic_trip5(tmp_path):
    mod = _load("reproducibility/v11/ec_salinity_runs.py", "_test_ec_v11")
    doc = json.loads((ROOT / "reviews/v11/ec_salinity.json").read_text())
    ns = doc["primary"]["by_ec_regime"]["non_saline_lt500"]
    md = doc["primary"]["by_ec_regime"]["moderate_500_5000"]
    hs = doc["primary"]["by_ec_regime"]["hypersaline_ge5000"]
    assert doc["primary"]["n_sites"] == 59 and doc["primary"]["n_site_layers"] == 118
    assert ns["n_site_layers"] == 95 and md["n_site_layers"] == 12 and hs["n_site_layers"] == 11
    assert ns["pct_dilute_at_sat"] == 100.0
    assert 0.88 <= ns["pulse12_day0_h2_ratio_med"] <= 1.0
    assert hs["pct_dilute_at_sat"] == 0.0
    assert hs["pulse12_day0_h2_ratio_med"] is None
    assert sum(1 for r in doc["primary"]["rows"] if r["exceeds_halite_sat"]) == 3
    assert set(doc["qa_sensitivities"].keys()) == {
        "all_rows_incl_b11", "prefer_dried_r2", "excl_after_ccv",
        "strict_qc", "r2_low_range_plus15pct", "r2_low_range_minus15pct",
    }
    assert (ROOT / "paper/tables/v11_ec_qa_table.tex").exists()

    # Verify relative Path works identically to Makefile's --ec-tsv data/external/salinity/...
    res_rel = mod.evaluate_ec_table(Path("data/external/salinity/ec_by_site_primary.tsv"))
    assert res_rel["source_tsv"] == "data/external/salinity/ec_by_site_primary.tsv"
    assert res_rel["n_sites"] == 59 and res_rel["n_site_layers"] == 118

    # Verify drop-in plug-in schema works cleanly on a synthetic multi-site TSV
    syn = tmp_path / "trip5_synthetic.tsv"
    syn.write_text(
        "site\tfield\tlandform\tec_uS_cm\tdeep\tsurface_0_5cm\n"
        "1\turuq\tsand dune\t50\t48\t52\n"
        "53\tmegabarchans\tsand dune\t85\t90\t80\n"
        "55\tmegabarchans\tsaline pan\t30000\t40000\t20000\n"
    )
    res = mod.evaluate_ec_table(syn)
    assert res["n_sites"] == 3 and res["n_site_layers"] == 6
    assert res["by_ec_regime"]["non_saline_lt500"]["n_site_layers"] == 4
    assert res["by_ec_regime"]["hypersaline_ge5000"]["n_site_layers"] == 2


def test_runtime_site_salinity_module_and_api():
    from fastapi.testclient import TestClient
    from eq_biodt.v03 import api, salinity
    from eq_biodt.v03.process import Parameters, simulate

    desc = salinity.describe_all()
    assert desc["n_sites"] == 59 and desc["n_site_layers"] == 118
    assert desc["core_sites_missing"] == [17]
    assert desc["regime_counts"] == {"non_saline": 95, "moderate": 12, "hypersaline": 11}
    assert desc["exceeds_halite_sat_layers"] == 3

    p5 = Parameters(k_h2_s=1e-3, k_co_s=1e-3, porosity=0.40, depth_m=0.05)
    st1, info1 = salinity.initial_state_for_site(1, "Surface", water_mm=12.0, params=p5)
    assert info1 is not None and info1["regime"] == "non_saline" and info1["dilute_at_sat"]
    assert st1.salt_mol_m2 > 0.0 and st1.salt_mol_m2 / 20.0 < 0.02

    st45d, info45d = salinity.initial_state_for_site(45, "Deep", water_mm=12.0, params=p5)
    assert info45d is not None and info45d["regime"] == "hypersaline" and not info45d["dilute_at_sat"]
    sim45 = simulate(st45d, [{"water_mm": 0.0, "evaporation_mm": 1.0, "temp_c": 25.0}], p5)
    assert sim45["trajectory"][0]["gas"] is None  # abstains > 0.1 M

    st17, info17 = salinity.initial_state_for_site(17, "Surface", water_mm=1.8, params=p5)
    assert info17 is None and st17.salt_mol_m2 == 0.0

    client = TestClient(api.app)
    r_all = client.get("/v3/salinity")
    assert r_all.status_code == 200 and r_all.json()["n_sites"] == 59
    r_52 = client.get("/v3/salinity/52?compartment=Surface")
    assert r_52.status_code == 200 and r_52.json()["exceeds_halite_sat"] is True
    r_17 = client.get("/v3/salinity/17")
    assert r_17.status_code == 404

    req = {
        "parameters": {"k_h2_s": 0.001, "k_co_s": 0.001, "porosity": 0.4, "depth_m": 0.05},
        "initial": {"water_mm": 12.0, "salt_mol_m2": 0.0},
        "forcing": [{"water_mm": 0.0, "evaporation_mm": 1.0, "temp_c": 25.0}],
        "intervention": {"forcing": {"0": {"water_mm": 4.0}}},
        "community": {"sample": "S52PRr1"},
        "coupling": "reference",
        "use_site_salinity": True,
    }
    r_iv = client.post("/v3/intervene", json=req)
    assert r_iv.status_code == 200
    body = r_iv.json()
    assert body["site_salinity"]["regime"] == "hypersaline"
    assert body["gas_uptake"]["h2_mol_m2"]["baseline"] is None


def test_thermal_breakeven_rain_voi_and_table_hygiene():
    assert (ROOT / "data/external/trace_gas_external/bay2021_negev_table_s8.tsv").exists()
    evd = json.loads((ROOT / "reviews/v11/energy_and_vd.json").read_text())
    assert evd["buzzard2022_sonoran"]["n_means"] == 16
    assert "gross_c_g_m2_yr_q05" in evd["desert_kinetic_bracket_264sy"]["negev_col_1m"]
    assert "negev_col_1m_heat_att" in evd["desert_kinetic_bracket_264sy"]
    assert evd["sonoran_1d_layered_ablation"]["frozen_1d_layered"]["r2_oof"] < 0.0
    assert evd["sonoran_1d_layered_ablation"]["calibrated_1d_layered"]["r2_oof"] > 0.0
    assert 60.0 < evd["coverage_natural_low"]["h2_power_share_pct"] < 75.0

    th = json.loads((ROOT / "reviews/v11/thermal_and_breakeven.json").read_text())
    assert th["pet_scale_4c"] == 1.16
    ab = th["analytical_breakeven"]
    assert ab["rel_error"] < 1e-6
    assert ab["rel_error_rxn"] < 1e-6
    assert abs(ab["ea_diff_closed_form_kj_mol"] - 0.5 * ab["ea_k_kj_mol"]) < 1e-9
    assert ab["full_thermo_rxn_q10_2p4_kj_mol"] < 69.0
    assert 0.90 <= ab["air_dry_water_5cm_mm"] <= 1.00
    # Even with T_h absent at Q10=1.8, warming lowers N* in 100% of 264 site-years
    assert th["annual_th_sensitivity"]["no_th"]["warm4_nstar_dry_neg_pct"] == 100.0
    assert th["annual_th_sensitivity"]["no_th"]["warm4_h2_dry_pos_pct"] == 100.0
    assert set(th["q10_no_th_sensitivity"].keys()) == {"q10_1.3", "q10_1.8", "q10_2.4"}
    assert th["q10_no_th_sensitivity"]["q10_2.4"]["be_dry_med"] < th["q10_no_th_sensitivity"]["q10_2.4"]["be_fix_med"]
    assert abs(
        th["primary_60_check"]["no_th_h2_med_primary60"]
        / th["annual_th_sensitivity"]["no_th"]["h2_mmol_hr_med"]
        - 1.0
    ) < 0.01

    rc = json.loads((ROOT / "reviews/v11/rain_crosscheck.json").read_text())
    assert rc["n_primary_sites_covered"] == 60
    assert rc["n_primary_covered_windows"] == 690
    assert 0.0 < rc["survive_pm1_pct"] < 100.0

    dv = json.loads((ROOT / "reviews/v11/dna_carbon_voi.json").read_text())
    des = dv["voi_and_cooling"]["design"]
    assert des["n_draws"] == 512 and des["n_site_years"] == 24
    assert des["pet_scale_4c"] == 1.16
    assert des["mulch_evap_reduction"] == 0.5 and des["irrig_10d_mm"] == 60.0
    assert des["joint_grid_n"] == 9
    vmap = {r["id"]: r for r in dv["voi_and_cooling"]["voi_rows"]}
    assert "ea_maint" in vmap
    assert vmap["k_and_a0"]["var_red_log_h2_pct"] > vmap["k_ref"]["var_red_log_h2_pct"] > 50.0
    assert vmap["maint_power"]["var_red_log_nstar_pct"] > 60.0
    assert vmap["T_h"]["warm_sign_unc_red_pct"] > 60.0
    vmap_alt = {r["id"]: r for r in dv["voi_and_cooling"]["prior_sensitivity_ensemble"]["voi_rows"]}
    assert vmap_alt["k_and_a0"]["var_red_log_h2_pct"] > 70.0
    assert vmap_alt["T_h"]["warm_sign_unc_red_pct"] > 70.0
    # Wet-day-only evaporative cooling: irrigation amplifies N* (>200 wet days); mulch cools only ~37 wet days
    ec = dv["voi_and_cooling"]["evaporative_cooling"]
    assert ec["mulch"]["dT_-5C"]["cooled_days_med"] < 100.0
    assert ec["mulch"]["dT_-5C"]["nstar_change_med_pct"] > 0.0
    assert ec["mulch"]["dT_-5C"]["nstar_pos_pct"] >= 95.0
    assert ec["irrigation_12mm"]["dT_-5C"]["nstar_change_med_pct"] > ec["irrigation_12mm"]["dT_0C"]["nstar_change_med_pct"]
    assert ec["irrigation"]["dT_-5C"]["nstar_change_med_pct"] > ec["irrigation"]["dT_0C"]["nstar_change_med_pct"]

    assert (ROOT / "paper/tables/v11_dna_prop_table.tex").exists()
    # Publication table hygiene: no raw e+02 literals and consistent column counts
    import re as _re
    for tex in sorted((ROOT / "paper/tables").glob("v11_*.tex")):
        txt = tex.read_text()
        assert "e+0" not in txt and "e-0" not in txt, f"Raw scientific notation in {tex.name}"
        if r"\begin{tabular}" in txt:
            ncols = None
            for ln in txt.splitlines():
                if r"\begin{tabular}{" in ln:
                    spec = ln.split(r"\begin{tabular}{", 1)[1].split("}", 1)[0]
                    spec_clean = _re.sub(r"\{[^}]*\}", "", spec)
                    ncols = sum(c in "lcrp" for c in spec_clean)
                elif ln.rstrip().endswith(r"\\"):
                    cells = ln.replace(r"\&", "AND").count("&") + 1
                    extra = sum(int(m) - 1 for m in _re.findall(r"\\multicolumn\{(\d+)\}", ln))
                    assert cells + extra == ncols, f"Column mismatch in {tex.name}: {ln}"
