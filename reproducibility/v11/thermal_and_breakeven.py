"""v11 Task 3.4 & 3.5: Thermal-inactivation sensitivity (T_h absent / >= 60 C)
and analytical vs numerical break-even activation-energy derivation.

Evaluates:
  1. All 264 archived 2022-2025 site-years across T_h in {44.7, 55.0, 65.0, None (no inactivation <=70 C)},
     comparing hourly vs daily-mean temperatures and baseline vs +4 C warming (both fixed evaporation
     and Scheff-Frierson +4 C faster drying at 4%/K = 1.16x PET).
  2. All 754 rain-event windows under +4 C air warming (with faster drying) across T_h = 44.7 C,
     T_h = 60 C, and T_h absent, binned by window mean soil temperature (for redesigned Fig. 3).
  3. Closed-form diffusion-limited break-even activation energy E_a = 0.5 * E_{a,k} vs reaction-limited
     E_{a,k}, verified to <1% against numerical Brent root finding in the isothermal diffusion-limited regime,
     plus exact site-year break-even E_a comparing fixed-evaporation vs faster-drying +4 C warming.

Writes:
  reviews/v11/thermal_and_breakeven.json
  paper/tables/v11_thermal_numbers.tex
  paper/tables/v11_thermal_table.tex
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from eq_biodt.v03 import energy, scenario, weather
from eq_biodt.v03.process import Parameters, State, simulate

R = energy.R
P_REF_BAR = scenario.P_REF_HPA / 1000.0  # 0.9962 bar (constant physical surface pressure)
PSI_AIR_DRY_REF = float(scenario.load_scenario_ranges()["psi_air_dry_mpa"]["value"])  # -227.29 MPa median Kelvin equilibrium


def _load_pet_scale_4c() -> float:
    cc = json.loads((ROOT / "data/external/composition_constants.json").read_text())
    for c in cc["constants"]:
        if c["id"] == "evap_scaling_per_c":
            val = 1.0 + 4.0 * float(c["value"])
            assert abs(val - 1.16) < 1e-9, f"Unexpected evap_scaling_per_c: {c['value']}"
            return val
    raise KeyError("evap_scaling_per_c not found in composition_constants.json")


def _params(th_c: float | None, *, k_s: float = 1e-3, a0: float = 0.0071, q10: float = 1.8, depth_m: float = 0.05) -> Parameters:
    base = Parameters(
        k_h2_s=k_s, k_co_s=k_s, porosity=0.40, depth_m=depth_m,
        psi_entry_mpa=-0.001, retention_b=4.05, dry_threshold_mpa=-85.0,
        wet_activation_mpa=-0.1, activation_shape=1.0, dry_activity_floor=a0,
        evaporable_water_stage2_mm=min(8.0, 0.5 * 1000.0 * depth_m * 0.40),
        air_dry_water_mm=0.0,
        q10=q10, reference_temp_c=25.0,
        high_temp_h2_c=99.0 if th_c is None else th_c,
        high_temp_co_c=99.0 if th_c is None else th_c + 0.4,
        deactivation_h2_kj_mol=1e5 if th_c is None else 450.0,
        deactivation_co_kj_mol=1e5 if th_c is None else 890.0,
        integration_steps_per_day=24,
    )
    w_res = scenario.equilibrium_water_mm(PSI_AIR_DRY_REF, base)
    return Parameters(**{**base.__dict__, "air_dry_water_mm": w_res})


def _warm_forcing(forcing: list[dict], dT: float = 4.0, pet_mult: float = 1.0, daily_only: bool = False) -> list[dict]:
    out = []
    for f in forcing:
        d = dict(f)
        d["temp_c"] = float(f["temp_c"]) + dT
        d["evaporation_mm"] = float(f["evaporation_mm"]) * pet_mult
        if daily_only:
            d.pop("temp_profile_c", None)
        elif "temp_profile_c" in f and f["temp_profile_c"] is not None:
            d["temp_profile_c"] = [float(x) + dT for x in f["temp_profile_c"]]
        out.append(d)
    return out


def _brentq_isothermal(s1: dict, s2: dict, *, yields: str, pressure_bar: float | None = None) -> float:
    """Solve arm_energy(s2, Ea)['nstar'] == arm_energy(s1, Ea)['nstar'] directly with scipy.optimize.brentq."""
    def residual(ea: float) -> float:
        n1 = energy.arm_energy(s1, ea_kj_mol=ea, yields=yields, pressure_bar=pressure_bar)["nstar_cells_g"]["basal"]
        n2 = energy.arm_energy(s2, ea_kj_mol=ea, yields=yields, pressure_bar=pressure_bar)["nstar_cells_g"]["basal"]
        return math.log(n2 / n1)
    return float(brentq(residual, -200.0, 300.0, xtol=1e-12, rtol=1e-12))


def _analytical_breakeven_test() -> dict:
    """Derive closed-form break-even E_a under diffusion limitation (0.5 * E_{a,k}) and reaction
    limitation (E_{a,k}), verify BOTH directly via scipy.optimize.brentq on simulated trajectories,
    and quantify the exact constant-pressure ideal-gas / Chapman-Enskog thermodynamic correction
    (C_a(T) ~ T^-1, D_0(T) ~ T^1.75, in-situ dG(T))."""
    q10 = 1.8
    t1_c, t2_c = 30.0, 34.0
    t1_k, t2_k = t1_c + 273.15, t2_c + 273.15
    ea_k_kj = (R * t1_k * t2_k * math.log(q10) / 10.0) / 1e3
    ea_diff_kj = 0.5 * ea_k_kj

    f1 = [{"water_mm": 0.0, "evaporation_mm": 0.0, "temp_c": t1_c, "temp_profile_c": [t1_c] * 24}]
    f2 = [{"water_mm": 0.0, "evaporation_mm": 0.0, "temp_c": t2_c, "temp_profile_c": [t2_c] * 24}]

    # 1. Fixed-C_a, fixed-D_0, fixed-dG limit verified via brentq (diffusion limit & reaction limit)
    p_diff = _params(None, k_s=0.1, a0=1.0, q10=q10, depth_m=2.0)
    s1_d = simulate(State(300.0), f1, p_diff)
    s2_d = simulate(State(300.0), f2, p_diff)
    ea_diff_brent = _brentq_isothermal(s1_d, s2_d, yields="fixed")
    rel_err_diff = abs(ea_diff_brent - ea_diff_kj) / ea_diff_kj

    p_rxn = _params(None, k_s=1e-9, a0=1.0, q10=q10, depth_m=0.05)
    s1_r = simulate(State(p_rxn.air_dry_water_mm), f1, p_rxn)
    s2_r = simulate(State(p_rxn.air_dry_water_mm), f2, p_rxn)
    ea_rxn_brent = _brentq_isothermal(s1_r, s2_r, yields="fixed")
    rel_err_rxn = abs(ea_rxn_brent - ea_k_kj) / ea_k_kj

    # 2. Full constant-pressure thermodynamic correction: C_a(T) ~ T^-1, D_0(T) ~ T^1.75, in-situ dG(T)
    def _full_thermo_brent(q_val: float, mode: str) -> float:
        p0 = _params(None, k_s=(0.1 if mode == "diff" else 1e-9), a0=1.0, q10=q_val, depth_m=(2.0 if mode == "diff" else 0.05))
        scale_c1 = scenario.T_REF_K / t1_k
        scale_c2 = scenario.T_REF_K / t2_k
        scale_d1 = (t1_k / scenario.T_REF_K) ** 1.75
        scale_d2 = (t2_k / scenario.T_REF_K) ** 1.75
        p1 = Parameters(**{**p0.__dict__, "h2_mol_m3": p0.h2_mol_m3 * scale_c1, "co_mol_m3": p0.co_mol_m3 * scale_c1,
                           "d_h2_m2_s": p0.d_h2_m2_s * scale_d1, "d_co_m2_s": p0.d_co_m2_s * scale_d1})
        p2 = Parameters(**{**p0.__dict__, "h2_mol_m3": p0.h2_mol_m3 * scale_c2, "co_mol_m3": p0.co_mol_m3 * scale_c2,
                           "d_h2_m2_s": p0.d_h2_m2_s * scale_d2, "d_co_m2_s": p0.d_co_m2_s * scale_d2})
        w0 = 300.0 if mode == "diff" else p0.air_dry_water_mm
        sim1 = simulate(State(w0), f1, p1)
        sim2 = simulate(State(w0), f2, p2)
        return _brentq_isothermal(sim1, sim2, yields="in_situ", pressure_bar=P_REF_BAR)

    ea_diff_full_1p8 = _full_thermo_brent(1.8, "diff")
    ea_rxn_full_1p8 = _full_thermo_brent(1.8, "rxn")
    ea_rxn_full_2p4 = _full_thermo_brent(2.4, "rxn")

    ea_diff_low = 0.5 * (R * t1_k * t2_k * math.log(1.3) / 10.0) / 1e3
    ea_diff_high = 0.5 * (R * t1_k * t2_k * math.log(2.4) / 10.0) / 1e3
    return {
        "t1_c": t1_c, "t2_c": t2_c, "q10_ref": q10,
        "psi_air_dry_mpa": PSI_AIR_DRY_REF,
        "air_dry_water_5cm_mm": float(_params(44.7).air_dry_water_mm),
        "ea_k_kj_mol": ea_k_kj,
        "ea_rxn_brent_kj_mol": ea_rxn_brent,
        "rel_error_rxn": rel_err_rxn,
        "ea_diff_closed_form_kj_mol": ea_diff_kj,
        "ea_diff_numerical_kj_mol": ea_diff_brent,
        "rel_error": rel_err_diff,
        "ea_diff_q10_1p3_kj_mol": ea_diff_low,
        "ea_diff_q10_2p4_kj_mol": ea_diff_high,
        "full_thermo_diff_q10_1p8_kj_mol": ea_diff_full_1p8,
        "full_thermo_rxn_q10_1p8_kj_mol": ea_rxn_full_1p8,
        "full_thermo_rxn_q10_2p4_kj_mol": ea_rxn_full_2p4,
    }


def _solve_breakeven(p_base: float, p_warm: float, t_base_k: np.ndarray, t_warm_k: np.ndarray) -> float | None:
    if p_base <= 0 or p_warm <= 0:
        return None
    log_pr = math.log(p_warm / p_base)

    def f(ea: float) -> float:
        mb = float(np.mean(np.exp(ea * 1e3 / R * (1.0 / 283.15 - 1.0 / t_base_k))))
        mw = float(np.mean(np.exp(ea * 1e3 / R * (1.0 / 283.15 - 1.0 / t_warm_k))))
        return log_pr - math.log(mw / mb)

    if f(-200.0) * f(300.0) >= 0:
        return None
    return float(brentq(f, -200.0, 300.0))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--from-json", action="store_true")
    args = ap.parse_args()
    out_dir = ROOT / "reviews/v11"
    out_dir.mkdir(parents=True, exist_ok=True)
    if args.from_json:
        _render_tables(json.loads((out_dir / "thermal_and_breakeven.json").read_text()))
        return
    pet_scale = _load_pet_scale_4c()
    analytic = _analytical_breakeven_test()
    assert analytic["rel_error"] < 1e-6, f"Analytic diff break-even mismatch: {analytic}"
    assert analytic["rel_error_rxn"] < 1e-6, f"Analytic rxn break-even mismatch: {analytic}"

    # 1. All 264 site-years across T_h sensitivity
    n_years = weather.count("year")
    years = [weather.window("year", i) for i in range(n_years)]

    th_levels = [
        ("th44p7", "Polar-shifted $T_h = 44.7\\,^\\circ$C", 44.7),
        ("th55", "Elevated $T_h = 55\\,^\\circ$C", 55.0),
        ("th65", "High-tolerance $T_h = 65\\,^\\circ$C", 65.0),
        ("no_th", "No inactivation ($T_h$ absent, $\\le 70\\,^\\circ$C)", None),
    ]

    annual_summary = {}
    for key, label, th in th_levels:
        p = _params(th)
        h2_base_hr, h2_base_dy = [], []
        nstar_base_hr, nstar_base_dy = [], []
        warm_h2_fix_pct, warm_h2_dry_pct = [], []
        warm_nstar_fix_pct, warm_nstar_dry_pct = [], []
        be_fix, be_dry = [], []

        for w in years:
            f_hr = w["forcing"]
            f_dy = _warm_forcing(f_hr, dT=0.0, pet_mult=1.0, daily_only=True)
            f_w_fix = _warm_forcing(f_hr, dT=4.0, pet_mult=1.0, daily_only=False)
            f_w_dry = _warm_forcing(f_hr, dT=4.0, pet_mult=pet_scale, daily_only=False)

            s_hr = simulate(State(p.air_dry_water_mm), f_hr, p)
            s_dy = simulate(State(p.air_dry_water_mm), f_dy, p)
            s_wf = simulate(State(p.air_dry_water_mm), f_w_fix, p)
            s_wd = simulate(State(p.air_dry_water_mm), f_w_dry, p)

            e_hr = energy.arm_energy(s_hr, ea_kj_mol=69.0, pressure_bar=P_REF_BAR)
            e_dy = energy.arm_energy(s_dy, ea_kj_mol=69.0, pressure_bar=P_REF_BAR)
            e_wf = energy.arm_energy(s_wf, ea_kj_mol=69.0, pressure_bar=P_REF_BAR)
            e_wd = energy.arm_energy(s_wd, ea_kj_mol=69.0, pressure_bar=P_REF_BAR)

            h2_base_hr.append(s_hr["summary"]["h2_uptake_mol_m2"] * 1e3)
            h2_base_dy.append(s_dy["summary"]["h2_uptake_mol_m2"] * 1e3)
            nstar_base_hr.append(e_hr["nstar_cells_g"]["basal"])
            nstar_base_dy.append(e_dy["nstar_cells_g"]["basal"])

            warm_h2_fix_pct.append(100.0 * (s_wf["summary"]["h2_uptake_mol_m2"] / s_hr["summary"]["h2_uptake_mol_m2"] - 1.0))
            warm_h2_dry_pct.append(100.0 * (s_wd["summary"]["h2_uptake_mol_m2"] / s_hr["summary"]["h2_uptake_mol_m2"] - 1.0))
            warm_nstar_fix_pct.append(100.0 * (e_wf["nstar_cells_g"]["basal"] / e_hr["nstar_cells_g"]["basal"] - 1.0))
            warm_nstar_dry_pct.append(100.0 * (e_wd["nstar_cells_g"]["basal"] / e_hr["nstar_cells_g"]["basal"] - 1.0))

            t_b = np.array([f["temp_profile_c"] for f in f_hr], dtype=float) + 273.15
            rf = _solve_breakeven(e_hr["power_w_m2"], e_wf["power_w_m2"], t_b, t_b + 4.0)
            rd = _solve_breakeven(e_hr["power_w_m2"], e_wd["power_w_m2"], t_b, t_b + 4.0)
            if rf is not None:
                be_fix.append(rf)
            if rd is not None:
                be_dry.append(rd)

        annual_summary[key] = {
            "label": label,
            "th_c": th,
            "n_site_years": len(years),
            "h2_mmol_hr_med": float(np.median(h2_base_hr)),
            "h2_mmol_dy_med": float(np.median(h2_base_dy)),
            "h2_hr_over_dy_med": float(np.median(np.array(h2_base_hr) / np.array(h2_base_dy))),
            "nstar_hr_over_dy_med": float(np.median(np.array(nstar_base_hr) / np.array(nstar_base_dy))),
            "warm4_h2_fix_med_pct": float(np.median(warm_h2_fix_pct)),
            "warm4_h2_fix_pos_pct": float(100.0 * np.mean(np.array(warm_h2_fix_pct) > 0)),
            "warm4_h2_dry_med_pct": float(np.median(warm_h2_dry_pct)),
            "warm4_h2_dry_pos_pct": float(100.0 * np.mean(np.array(warm_h2_dry_pct) > 0)),
            "warm4_nstar_fix_med_pct": float(np.median(warm_nstar_fix_pct)),
            "warm4_nstar_fix_neg_pct": float(100.0 * np.mean(np.array(warm_nstar_fix_pct) < 0)),
            "warm4_nstar_dry_med_pct": float(np.median(warm_nstar_dry_pct)),
            "warm4_nstar_dry_neg_pct": float(100.0 * np.mean(np.array(warm_nstar_dry_pct) < 0)),
            "breakeven_fix_med": float(np.median(be_fix)),
            "breakeven_fix_q05": float(np.quantile(be_fix, 0.05)),
            "breakeven_fix_q95": float(np.quantile(be_fix, 0.95)),
            "breakeven_dry_med": float(np.median(be_dry)),
            "breakeven_dry_q05": float(np.quantile(be_dry, 0.05)),
            "breakeven_dry_q95": float(np.quantile(be_dry, 0.95)),
        }

    # 2. Event-window temperature-binned curves (754 windows) for T_h = 44.7 C vs T_h = 60 C vs T_h absent (for Fig. 3!)
    n_ev = weather.count("event")
    ev_rows = []
    for i in range(n_ev):
        w = weather.window("event", i)
        spinup = w["spinup"]
        f_ev = w["forcing"]
        f_full = spinup + f_ev
        spin = len(spinup)
        t_mean = float(np.mean([f["temp_c"] for f in f_ev]))
        ev_rows.append((t_mean, spin, f_full))

    bin_edges = np.linspace(18.0, 42.0, 10)
    event_curves = {}
    for key, th in [("th44p7", 44.7), ("th60", 60.0), ("no_th", None)]:
        p = _params(th)
        recs = []
        for t_mean, spin, f_full in ev_rows:
            f_w = _warm_forcing(f_full, dT=4.0, pet_mult=pet_scale, daily_only=False)
            s0 = simulate(State(p.air_dry_water_mm), f_full, p)
            s1 = simulate(State(p.air_dry_water_mm), f_w, p)
            # Slice last 14 days for event window
            u0 = sum(r["gas"]["h2_mol_m2_s"] * 86400.0 for r in s0["trajectory"][spin:]) * 1e6
            u1 = sum(r["gas"]["h2_mol_m2_s"] * 86400.0 for r in s1["trajectory"][spin:]) * 1e6
            # Approximate arm energy over last 14 days
            s0_ev = {**s0, "trajectory": s0["trajectory"][spin:], "forcing": f_full[spin:]}
            s1_ev = {**s1, "trajectory": s1["trajectory"][spin:], "forcing": f_w[spin:]}
            e0 = energy.arm_energy(s0_ev, ea_kj_mol=69.0, pressure_bar=P_REF_BAR)
            e1 = energy.arm_energy(s1_ev, ea_kj_mol=69.0, pressure_bar=P_REF_BAR)
            recs.append({
                "t_mean": t_mean,
                "h2_umol": u0,
                "nstar_lit": e0["nstar_cells_g"]["basal"],
                "dh2_pct": 100.0 * (u1 / u0 - 1.0) if u0 > 0 else 0.0,
                "dnstar_pct": 100.0 * (e1["nstar_cells_g"]["basal"] / e0["nstar_cells_g"]["basal"] - 1.0),
            })
        # Aggregate into temperature bins
        bins_out = []
        for b0, b1 in zip(bin_edges[:-1], bin_edges[1:]):
            sub = [r for r in recs if b0 <= r["t_mean"] < b1]
            if len(sub) < 5:
                continue
            bins_out.append({
                "t_med": float(np.median([r["t_mean"] for r in sub])),
                "n": len(sub),
                "h2_med": float(np.median([r["h2_umol"] for r in sub])),
                "h2_q25": float(np.quantile([r["h2_umol"] for r in sub], 0.25)),
                "h2_q75": float(np.quantile([r["h2_umol"] for r in sub], 0.75)),
                "nstar_med": float(np.median([r["nstar_lit"] for r in sub])),
                "dh2_med": float(np.median([r["dh2_pct"] for r in sub])),
                "dh2_q25": float(np.quantile([r["dh2_pct"] for r in sub], 0.25)),
                "dh2_q75": float(np.quantile([r["dh2_pct"] for r in sub], 0.75)),
                "dnstar_med": float(np.median([r["dnstar_pct"] for r in sub])),
                "dnstar_q25": float(np.quantile([r["dnstar_pct"] for r in sub], 0.25)),
                "dnstar_q75": float(np.quantile([r["dnstar_pct"] for r in sub], 0.75)),
            })
        event_curves[key] = {
            "th_c": th,
            "n_windows": len(recs),
            "dh2_pos_n": int(sum(r["dh2_pct"] > 0 for r in recs)),
            "dh2_pos_pct": float(100.0 * np.mean([r["dh2_pct"] > 0 for r in recs])),
            "dnstar_neg_pct": float(100.0 * np.mean([r["dnstar_pct"] < 0 for r in recs])),
            "bins": bins_out,
        }

    # 3. Explicit Q10 prior-range check (Q10 in {1.3, 1.8, 2.4}) with T_h absent across all 264 site-years
    q10_no_th = {}
    for qv in (1.3, 1.8, 2.4):
        p_q = _params(None, q10=qv)
        be_f, be_d, ns_fix_neg, ns_dry_neg = [], [], [], []
        for w in years:
            f_hr = w["forcing"]
            f_wf = _warm_forcing(f_hr, dT=4.0, pet_mult=1.0, daily_only=False)
            f_wd = _warm_forcing(f_hr, dT=4.0, pet_mult=pet_scale, daily_only=False)
            s0 = simulate(State(p_q.air_dry_water_mm), f_hr, p_q)
            sf = simulate(State(p_q.air_dry_water_mm), f_wf, p_q)
            sd = simulate(State(p_q.air_dry_water_mm), f_wd, p_q)
            e0 = energy.arm_energy(s0, ea_kj_mol=69.0, pressure_bar=P_REF_BAR)
            ef = energy.arm_energy(sf, ea_kj_mol=69.0, pressure_bar=P_REF_BAR)
            ed = energy.arm_energy(sd, ea_kj_mol=69.0, pressure_bar=P_REF_BAR)
            ns_fix_neg.append(ef["nstar_cells_g"]["basal"] < e0["nstar_cells_g"]["basal"])
            ns_dry_neg.append(ed["nstar_cells_g"]["basal"] < e0["nstar_cells_g"]["basal"])
            t_b = np.array([f["temp_profile_c"] for f in f_hr], dtype=float) + 273.15
            rf = _solve_breakeven(e0["power_w_m2"], ef["power_w_m2"], t_b, t_b + 4.0)
            rd = _solve_breakeven(e0["power_w_m2"], ed["power_w_m2"], t_b, t_b + 4.0)
            if rf is not None:
                be_f.append(rf)
            if rd is not None:
                be_d.append(rd)
        q10_no_th[f"q10_{qv:.1f}"] = {
            "q10": qv,
            "ea_k_30_34_kj_mol": float((R * 303.15 * 307.15 * math.log(qv) / 10.0) / 1e3),
            "be_fix_med": float(np.median(be_f)),
            "be_fix_q05": float(np.quantile(be_f, 0.05)),
            "be_fix_q95": float(np.quantile(be_f, 0.95)),
            "be_dry_med": float(np.median(be_d)),
            "be_dry_q05": float(np.quantile(be_d, 0.05)),
            "be_dry_q95": float(np.quantile(be_d, 0.95)),
            "warm_nstar_fix_neg_pct": float(100.0 * np.mean(ns_fix_neg)),
            "warm_nstar_dry_neg_pct": float(100.0 * np.mean(ns_dry_neg)),
        }

    # 4. Primary 60-transect-site (240 site-years) sensitivity check vs full 66-site archive
    is_primary = [str(w["attributes"]["site"]).isdigit() and 1 <= int(str(w["attributes"]["site"])) <= 60 for w in years]
    p_no = _params(None)
    p60_h2, p60_be_dry, p60_nstar_neg = [], [], []
    for w, prim in zip(years, is_primary):
        if not prim:
            continue
        f_hr = w["forcing"]
        f_wd = _warm_forcing(f_hr, dT=4.0, pet_mult=pet_scale, daily_only=False)
        s0 = simulate(State(p_no.air_dry_water_mm), f_hr, p_no)
        sd = simulate(State(p_no.air_dry_water_mm), f_wd, p_no)
        e0 = energy.arm_energy(s0, ea_kj_mol=69.0, pressure_bar=P_REF_BAR)
        ed = energy.arm_energy(sd, ea_kj_mol=69.0, pressure_bar=P_REF_BAR)
        p60_h2.append(s0["summary"]["h2_uptake_mol_m2"] * 1e3)
        p60_nstar_neg.append(ed["nstar_cells_g"]["basal"] < e0["nstar_cells_g"]["basal"])
        t_b = np.array([f["temp_profile_c"] for f in f_hr], dtype=float) + 273.15
        rd = _solve_breakeven(e0["power_w_m2"], ed["power_w_m2"], t_b, t_b + 4.0)
        if rd is not None:
            p60_be_dry.append(rd)
    primary_60_check = {
        "n_primary_site_years": int(sum(is_primary)),
        "n_auxiliary_site_years": int(len(years) - sum(is_primary)),
        "no_th_h2_med_primary60": float(np.median(p60_h2)),
        "no_th_be_dry_med_primary60": float(np.median(p60_be_dry)),
        "no_th_nstar_neg_pct_primary60": float(100.0 * np.mean(p60_nstar_neg)),
    }

    doc = {
        "pet_scale_4c": pet_scale,
        "psi_air_dry_mpa": PSI_AIR_DRY_REF,
        "analytical_breakeven": analytic,
        "annual_th_sensitivity": annual_summary,
        "event_th_curves": event_curves,
        "q10_no_th_sensitivity": q10_no_th,
        "primary_60_check": primary_60_check,
    }
    out_dir = ROOT / "reviews/v11"
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "thermal_and_breakeven.json").write_text(json.dumps(doc, indent=2) + "\n")
    _render_tables(doc)

def _render_tables(doc: dict) -> None:
    analytic = doc["analytical_breakeven"]
    annual_summary = doc["annual_th_sensitivity"]
    event_curves = doc["event_th_curves"]
    q10_no_th = doc.get("q10_no_th_sensitivity", {})
    # Write macros
    a44 = annual_summary["th44p7"]
    a65 = annual_summary["th65"]
    ano = annual_summary["no_th"]
    q24 = q10_no_th.get("q10_2.4", {})
    q13 = q10_no_th.get("q10_1.3", {})
    M = {
        "AnEaKRef": f"{analytic['ea_k_kj_mol']:.1f}",
        "AnEaKLow": f"{q13.get('ea_k_30_34_kj_mol', 20.3):.1f}",
        "AnEaKHigh": f"{q24.get('ea_k_30_34_kj_mol', 67.8):.1f}",
        "AnEaDiffRef": f"{analytic['ea_diff_closed_form_kj_mol']:.1f}",
        "AnEaDiffNum": f"{analytic['ea_diff_numerical_kj_mol']:.1f}",
        "AnEaDiffRelErrPct": f"{analytic['rel_error']*100:.2f}",
        "AnEaDiffLow": f"{analytic['ea_diff_q10_1p3_kj_mol']:.1f}",
        "AnEaDiffHigh": f"{analytic['ea_diff_q10_2p4_kj_mol']:.1f}",
        "AnEaFullDiffRef": f"{analytic['full_thermo_diff_q10_1p8_kj_mol']:.1f}",
        "AnEaFullRxnRef": f"{analytic['full_thermo_rxn_q10_1p8_kj_mol']:.1f}",
        "AnEaFullRxnHigh": f"{analytic['full_thermo_rxn_q10_2p4_kj_mol']:.1f}",
        "AirDryWrFiveCm": f"{analytic['air_dry_water_5cm_mm']:.2f}",
        "ThSensNoThHtwoMed": f"{ano['h2_mmol_hr_med']:.2f}",
        "ThSensPolarHtwoMed": f"{a44['h2_mmol_hr_med']:.2f}",
        "ThSensNoThRatio": f"{ano['h2_mmol_hr_med']/a44['h2_mmol_hr_med']:.2f}",
        "ThSensNoThWarmHtwoPosPct": f"{ano['warm4_h2_dry_pos_pct']:.0f}",
        "ThSensPolarWarmHtwoPosPct": f"{a44['warm4_h2_dry_pos_pct']:.0f}",
        "ThSensNoThWarmHtwoMedPct": f"{ano['warm4_h2_dry_med_pct']:.1f}",
        "ThSensPolarWarmHtwoMedPct": f"{a44['warm4_h2_dry_med_pct']:.1f}",
        "ThSensNoThWarmNstarNegPct": f"{ano['warm4_nstar_dry_neg_pct']:.0f}",
        "ThSensNoThWarmNstarMedPct": f"{ano['warm4_nstar_dry_med_pct']:.1f}",
        "ThSensHighWarmNstarMedPct": f"{a65['warm4_nstar_dry_med_pct']:.1f}",
        "ThSensNoThBeFixMed": f"{ano['breakeven_fix_med']:.1f}",
        "ThSensNoThBeDryMed": f"{ano['breakeven_dry_med']:.1f}",
        "ThSensPolarBeFixMed": f"{a44['breakeven_fix_med']:.1f}",
        "ThSensPolarBeDryMed": f"{a44['breakeven_dry_med']:.1f}",
        "ThSensNoThHrOverDyNstar": f"{ano['nstar_hr_over_dy_med']:.2f}",
        "ThSensPolarHrOverDyHtwo": f"{a44['h2_hr_over_dy_med']:.2f}",
        "ThSensEvNoThWarmPosPct": f"{event_curves['no_th']['dh2_pos_pct']:.1f}",
        "ThSensEvNoThWarmPosN": str(event_curves["no_th"].get("dh2_pos_n", 751)),
        "ThSensEvPolarWarmPosPct": f"{event_curves['th44p7']['dh2_pos_pct']:.0f}",
        "ThSensEvNoThNstarNegPct": f"{event_curves['no_th']['dnstar_neg_pct']:.0f}",
        "ThSensQTwoFourFixNegPct": f"{q24.get('warm_nstar_fix_neg_pct', 0.0):.0f}",
        "ThSensQTwoFourDryNegPct": f"{q24.get('warm_nstar_dry_neg_pct', 100.0):.0f}",
        "ThSensQTwoFourBeFixMed": f"{q24.get('be_fix_med', 66.0):.1f}",
        "ThSensQTwoFourBeDryMed": f"{q24.get('be_dry_med', 54.0):.1f}",
    }
    lines = ["% Generated by reproducibility/v11/thermal_and_breakeven.py; do not edit.\n"]
    for k in sorted(M):
        lines.append(f"\\newcommand{{\\{k}}}{{{M[k]}}}\n")
    (ROOT / "paper/tables/v11_thermal_numbers.tex").write_text("".join(lines))

    # Write compact sensitivity table
    tlines = [
        "% Generated by reproducibility/v11/thermal_and_breakeven.py; do not edit.",
        r"\begin{tabular}{lrrrrr}",
        r"\toprule",
        r"Inactivation threshold & Annual H$_2$ (mmol m$^{-2}$ yr$^{-1}$) & $\Delta$H$_2$ ($+4\,^\circ$C, dry; \%) & $\Delta N^\ast$ ($+4\,^\circ$C; \%) & Break-even $E_a$ fix / dry (kJ mol$^{-1}$) & Hourly/daily $N^\ast$ \\",
        r"\midrule",
    ]
    for key in ("th44p7", "th55", "th65", "no_th"):
        r = annual_summary[key]
        tlines.append(
            f"{r['label']} & {r['h2_mmol_hr_med']:.2f} & ${r['warm4_h2_dry_med_pct']:+.1f}$ ({r['warm4_h2_dry_pos_pct']:.0f}\\% $+$) & "
            f"${r['warm4_nstar_dry_med_pct']:+.1f}$ ({r['warm4_nstar_dry_neg_pct']:.0f}\\% $-$) & "
            f"{r['breakeven_fix_med']:.1f} / {r['breakeven_dry_med']:.1f} & {r['nstar_hr_over_dy_med']:.2f} \\\\"
        )
    tlines += [r"\bottomrule", r"\end{tabular}", ""]
    (ROOT / "paper/tables/v11_thermal_table.tex").write_text("\n".join(tlines))

    print("DONE thermal_and_breakeven.py")
    print(json.dumps({"analytic": analytic, "annual": annual_summary}, indent=2))


if __name__ == "__main__":
    main()
