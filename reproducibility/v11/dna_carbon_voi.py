"""v11 Tasks 3.6, 3.7, 3.11:
  1. Propagated DNA-to-copies uncertainty incorporating staged prokaryotic contig-base
     shares (99.2-99.5% across 546 assembled libraries; data/external/biomass/dna_origin_by_compartment.tsv),
     extraction recovery [0.1, 1.0], living-cell fraction [0.2, 1.0] (relic DNA 0-80%), and
     genome copies per cell [1, 4], joined to the three maintenance power tiers.
  2. All-sample carbon-fixation upper bound across all 550 mapped libraries by compartment
     (replacing the single-sample F14Dr1 headline), distinguishing open vs read-only unresolved
     CBB-candidate gates and evaluating gross vs net ceilings across maintenance tiers.
  3. Quantitative Value-of-Measurement / Identifiability ranking: conditional variance reduction
     and feasible-interval collapse on annual log10(N*) and 14-day warming/rain-splitting signs
     when each of the five empirical quantities (k_ref, a0, T_h, retention b / depth L,
     maintenance power/Ea) is fixed individually.
  4. Bounded evaporative-cooling sensitivity (-2 C and -5 C under irrigation and mulch) verifying
     that omitted latent-heat cooling reinforces positive N* responses.

Writes:
  reviews/v11/dna_carbon_voi.json
  paper/tables/v11_dna_carbon_voi_numbers.tex
  paper/tables/v11_voi_table.tex
  paper/tables/v11_carbon_compartments.tex
"""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
import math
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import qmc

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from dataclasses import replace

from eq_biodt.v03 import energy, scenario, weather
from eq_biodt.v03.process import Parameters, State, simulate

P_REF_BAR = scenario.P_REF_HPA / 1000.0
PSI_AIR_DRY_REF = float(scenario.load_scenario_ranges()["psi_air_dry_mpa"]["value"])  # -227.29 MPa median Kelvin equilibrium

def _tri_icdf(u: float, low: float, mode: float, high: float) -> float:
    fc = (mode - low) / (high - low)
    if u < fc:
        return low + math.sqrt(max(0.0, u * (high - low) * (mode - low)))
    return high - math.sqrt(max(0.0, (1.0 - u) * (high - low) * (high - mode)))

YIELD_CO2_PER_H2 = 1.0 / 6.0
MOLAR_MASS_C = 12.011
BIOCRUST_REF_G_C_M2_YR = 10.0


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


def dna_propagation() -> dict:
    """Propagate DNA-conversion uncertainty + staged prokaryotic contig-base shares across all 436 positive-DNA samples."""
    dna_origin = pd.read_csv(ROOT / "data/external/biomass/dna_origin_by_compartment.tsv", sep="\t")
    sample_df = pd.read_csv(ROOT / "data/external/biomass/sample_density.tsv", sep="\t")
    sample_df["h2_copies_g"] = (
        sample_df["carriers_g_hydB_1l"] + sample_df["carriers_g_hydB_1h"] + sample_df["carriers_g_hydB_2a"]
    )
    w = json.loads((ROOT / "reviews/v09/weather.json").read_text())
    ann = w["annual"]["baseline"]
    reg = energy.registry()["maintenance"]["tiers"]
    ratio_low = reg["basal"]["power_w_cell"] / reg["basal_low_sensitivity"]["power_w_cell"]

    # Map compartment names between staged DNA-origin table and sample_density.tsv
    prok_map = {
        "Deep": float(dna_origin.loc[dna_origin["compartment"] == "Deep", "prok_assembled_median"].iloc[0]),
        "Surface": float(dna_origin.loc[dna_origin["compartment"] == "Surface", "prok_assembled_median"].iloc[0]),
        "PlantRoot": float(dna_origin.loc[dna_origin["compartment"] == "RootAdjacent", "prok_assembled_median"].iloc[0]),
    }
    prok_p05_map = {
        "Deep": float(dna_origin.loc[dna_origin["compartment"] == "Deep", "prok_assembled_p05"].iloc[0]),
        "Surface": float(dna_origin.loc[dna_origin["compartment"] == "Surface", "prok_assembled_p05"].iloc[0]),
        "PlantRoot": float(dna_origin.loc[dna_origin["compartment"] == "RootAdjacent", "prok_assembled_p05"].iloc[0]),
    }
    plant_max = float(dna_origin["plant_reads_max"].max())
    plant_med = float(dna_origin["plant_reads_median"].median())

    # Living hydrogenase-carrying cells per gram = h2_copies_g * (f_prok * f_living) / (r_ext * n_g)
    # Sample conversion multiplier M_dna = (f_prok * f_living) / (r_ext * n_g):
    #   r_ext ~ log-uniform [0.1, 1.0] (10% to 100% extraction recovery in desert sand)
    #   f_living = 1 - f_relic ~ uniform [0.2, 1.0] (0 to 80% relic DNA; Carini 2016, Lennon 2018)
    #   n_g ~ uniform [1.0, 4.0] (1 to 4 genome copies per cell)
    #   f_prok ~ triangular(p05, median, 1.0) per compartment
    rng = np.random.default_rng(20261208)
    n_mc = 20000
    r_ext = 10.0 ** rng.uniform(-1.0, 0.0, size=n_mc)
    f_living = rng.uniform(0.2, 1.0, size=n_mc)
    n_g = rng.uniform(1.0, 4.0, size=n_mc)

    # Asymmetric piecewise-lognormal draw preserving exact q05, median, and q95 of canonical v0.9 annual N*
    def draw_nstar(q05, med, q95):
        z = rng.normal(0.0, 1.0, size=n_mc)
        sig_lo = (math.log10(med) - math.log10(q05)) / 1.64485
        sig_hi = (math.log10(q95) - math.log10(med)) / 1.64485
        log_v = math.log10(med) + np.where(z < 0.0, z * sig_lo, z * sig_hi)
        return 10.0 ** log_v

    nstar_draws = {
        "culture": draw_nstar(ann["nstar_culture_cells_g"]["q05"], ann["nstar_culture_cells_g"]["median"], ann["nstar_culture_cells_g"]["q95"]),
        "lowest_lit": draw_nstar(ann["nstar_basal_cells_g"]["q05"], ann["nstar_basal_cells_g"]["median"], ann["nstar_basal_cells_g"]["q95"]),
        "natural_low": draw_nstar(ann["nstar_basal_cells_g"]["q05"] * ratio_low, ann["nstar_basal_cells_g"]["median"] * ratio_low, ann["nstar_basal_cells_g"]["q95"] * ratio_low),
    }

    comp_out = {}
    for comp in ("Deep", "Surface", "PlantRoot"):
        vals = sample_df.loc[sample_df["compartment"] == comp, "h2_copies_g"].dropna().to_numpy()
        f_prok_med = prok_map[comp]
        f_prok_draw = rng.triangular(prok_p05_map[comp], f_prok_med, 1.0, size=n_mc)
        m_dna = (f_prok_draw * f_living) / (r_ext * n_g)
        med_copies = float(np.median(vals))
        living_med_draws = med_copies * m_dna
        emp_sample_draws = rng.choice(vals, size=n_mc, replace=True) * m_dna
        tier_res = {}
        for t, ns in nstar_draws.items():
            cov = ns / living_med_draws
            cov_spatial = ns / emp_sample_draws
            tier_res[t] = {
                "cov_q05": float(np.quantile(cov, 0.05)),
                "cov_med": float(np.quantile(cov, 0.50)),
                "cov_q95": float(np.quantile(cov, 0.95)),
                "share_ge_one_pct": float(100.0 * np.mean(cov >= 1.0)),
                "span_orders": float(math.log10(np.quantile(cov, 0.95) / np.quantile(cov, 0.05))),
                "spatial_share_ge_one_pct": float(100.0 * np.mean(cov_spatial >= 1.0)),
                "spatial_span_orders": float(math.log10(np.quantile(cov_spatial, 0.95) / np.quantile(cov_spatial, 0.05))),
            }
        comp_out[comp] = {
            "n_samples": int(len(vals)),
            "prok_median": f_prok_med,
            "prok_p05": prok_p05_map[comp],
            "recovered_h2_copies_med": med_copies,
            "dna_multiplier_q05": float(np.quantile(m_dna, 0.05)),
            "dna_multiplier_med": float(np.quantile(m_dna, 0.50)),
            "dna_multiplier_q95": float(np.quantile(m_dna, 0.95)),
            "living_h2_cells_q05": float(np.quantile(living_med_draws, 0.05)),
            "living_h2_cells_med": float(np.quantile(living_med_draws, 0.50)),
            "living_h2_cells_q95": float(np.quantile(living_med_draws, 0.95)),
            "tiers": tier_res,
        }

    return {
        "prokaryotic_dna_medians": prok_map,
        "plant_reads_median_pct": 100.0 * plant_med,
        "plant_reads_max_pct": 100.0 * plant_max,
        "conversion_assumptions": {"r_ext": [0.1, 1.0], "f_living": [0.2, 1.0], "n_g": [1.0, 4.0]},
        "compartments": comp_out,
    }


def all_sample_carbon_ceiling() -> dict:
    """Compute gross and net H2-supported carbon fixation across all 550 mapped libraries,
    replacing the single-sample F14Dr1 headline."""
    ev = pd.read_csv(ROOT / "data/v03/sample_evidence.tsv", sep="\t")
    ev = ev[ev["mapped_read_pct"] > 0].copy()
    w = json.loads((ROOT / "reviews/v09/weather.json").read_text())
    ann = w["annual"]["baseline"]
    h2_med_mol = ann["h2_mmol_m2_yr"]["median"] * 1e-3
    h2_q05_mol = ann["h2_mmol_m2_yr"]["q05"] * 1e-3
    h2_q95_mol = ann["h2_mmol_m2_yr"]["q95"] * 1e-3

    # Under gamma=1 (main-text model), areal H2 uptake is identical across communities whenever
    # the CBB-candidate gate is open; when CBB candidate share == 0 (read-only unresolved),
    # the lower bound is 0 and the upper bound is the open-gate ceiling!
    # Gross carbon fixation if 100% of H2 uptake fuels CBB at culture yield (1/6 mol CO2 / mol H2):
    gross_open_med = h2_med_mol * YIELD_CO2_PER_H2 * MOLAR_MASS_C
    gross_open_q05 = h2_q05_mol * YIELD_CO2_PER_H2 * MOLAR_MASS_C
    gross_open_q95 = h2_q95_mol * YIELD_CO2_PER_H2 * MOLAR_MASS_C

    # Also compute proportional-share-allocated upper bound (multiplying by candidate share / H2 carrier share)
    # and check how many samples have open vs unresolved CBB-candidate gates per compartment
    ev["cand_open"] = ev["h2_cbb_all_steps_share_mapped"] > 0
    ev["cand_frac_of_h2"] = np.where(
        ev["h2_carrier_union_share_mapped"] > 0,
        ev["h2_cbb_all_steps_share_mapped"] / ev["h2_carrier_union_share_mapped"],
        0.0,
    )
    ev["alloc_gross_c_med"] = gross_open_med * ev["cand_frac_of_h2"]
    ev["alloc_gross_c_q95"] = gross_open_q95 * ev["cand_frac_of_h2"]

    comp_rows = {}
    for comp in ("Deep", "Surface", "PlantRoot", "All"):
        sub = ev if comp == "All" else ev[ev["compartment"] == comp]
        comp_rows[comp] = {
            "n_mapped": int(len(sub)),
            "n_cand_open": int(sub["cand_open"].sum()),
            "n_cand_unresolved": int((~sub["cand_open"]).sum()),
            "cand_share_med_pct": float(100.0 * sub["h2_cbb_all_steps_share_mapped"].median()),
            "cand_share_q95_pct": float(100.0 * sub["h2_cbb_all_steps_share_mapped"].quantile(0.95)),
            "cand_frac_of_h2_med": float(sub["cand_frac_of_h2"].median()),
            "alloc_gross_c_med": float(sub["alloc_gross_c_med"].median()),
            "alloc_gross_c_max": float(sub["alloc_gross_c_med"].max()),
            "alloc_gross_c_q95_max": float(sub["alloc_gross_c_q95"].max()),
        }

    # Check F14Dr1 percentile among all mapped samples for transparency
    f14_share = float(ev.loc[ev["sample"] == "F14Dr1", "h2_cbb_all_steps_share_mapped"].iloc[0])
    f14_pct_rank = float(100.0 * (ev["h2_cbb_all_steps_share_mapped"] <= f14_share).mean())

    return {
        "gross_all_h2_g_c_m2_yr": {
            "median": gross_open_med, "q05": gross_open_q05, "q95": gross_open_q95,
            "pct_of_biocrust_med": 100.0 * gross_open_med / BIOCRUST_REF_G_C_M2_YR,
            "pct_of_biocrust_q95": 100.0 * gross_open_q95 / BIOCRUST_REF_G_C_M2_YR,
        },
        "f14dr1_context": {"cand_share_pct": 100.0 * f14_share, "percentile_among_550": f14_pct_rank},
        "compartments": comp_rows,
    }


_WORKER_FORCINGS: list | None = None


def _load_constants() -> dict[str, float]:
    cc = json.loads((ROOT / "data/external/composition_constants.json").read_text())
    cmap = {c["id"]: float(c["value"]) for c in cc["constants"]}
    pet_scale = 1.0 + 4.0 * cmap["evap_scaling_per_c"]
    assert abs(pet_scale - 1.16) < 1e-9
    return {
        "pet_scale_4c": pet_scale,
        "mulch_evap_reduction": cmap["mulch_evap_reduction_frac"],
        "crop_etc_mm_per_day": cmap["crop_etc_mm_per_day"],
    }


def _eval_batch(args):
    """Evaluate a fixed-column ensemble in a worker process with canonical Kelvin W_r and constant atmospheric pressure."""
    U_arr, yr_forcings, fix_spec, pet_scale_4c, prior_mode = args
    uu = U_arr.copy()
    for col, qv in fix_spec:
        uu[:, col] = qv
    log_h2, log_nstar, warm_h2_pos, warm_nstar_neg = [], [], [], []
    for row in uu:
        # Canonical priors aligned with data/external/twin_parameter_ranges.json (S31 Table)
        k_s = 10.0 ** (-4.0 + 2.0 * row[0])
        a0 = 10.0 ** (math.log10(9.7e-4) + (math.log10(5.16e-2) - math.log10(9.7e-4)) * row[1])
        if prior_mode == "canonical":
            th = _tri_icdf(float(row[2]), 30.8, 44.7, 55.3)
            p_m = 10.0 ** (math.log10(3e-19) + (math.log10(3.333e-15) - math.log10(3e-19)) * row[5])
        else:  # wide-Th + narrower 2-order Pm sensitivity
            th = 30.8 + (65.0 - 30.8) * float(row[2])
            p_m = 10.0 ** (math.log10(1e-18) + (math.log10(1e-16) - math.log10(1e-18)) * row[5])
        L_m = 10.0 ** (math.log10(0.02) + (math.log10(0.20) - math.log10(0.02)) * row[3])
        b_exp = _tri_icdf(float(row[4]), 2.0, 4.0, 6.0)
        ea = 69.0 + 41.0 * float(row[6])
        f = yr_forcings[min(int(row[7] * len(yr_forcings)), len(yr_forcings) - 1)]

        p0 = Parameters(
            k_h2_s=k_s, k_co_s=k_s, porosity=0.40, depth_m=L_m,
            psi_entry_mpa=-0.001, retention_b=b_exp, dry_threshold_mpa=-85.0,
            wet_activation_mpa=-0.1, activation_shape=1.0, dry_activity_floor=a0,
            evaporable_water_stage2_mm=0.0, air_dry_water_mm=0.0,
            q10=1.8, reference_temp_c=25.0,
            high_temp_h2_c=th, high_temp_co_c=th + 0.4,
            deactivation_h2_kj_mol=450.0, deactivation_co_kj_mol=890.0,
            integration_steps_per_day=24,
        )
        w_res = scenario.equilibrium_water_mm(PSI_AIR_DRY_REF, p0)
        w_max = 1000.0 * L_m * 0.40
        w_c = min(8.0, 0.5 * max(0.0, w_max - w_res))
        p = replace(p0, air_dry_water_mm=w_res, evaporable_water_stage2_mm=w_c)

        s0 = simulate(State(p.air_dry_water_mm), f, p)
        e0 = energy.arm_energy(s0, ea_kj_mol=ea, pressure_bar=P_REF_BAR)
        nstar_val = e0["nstar_cells_g"]["basal"] * (1.9e-17 / p_m)
        log_h2.append(math.log10(max(s0["summary"]["h2_uptake_mol_m2"] * 1e3, 1e-12)))
        log_nstar.append(math.log10(max(nstar_val, 1e-12)))

        fw = [
            {**d, "temp_c": d["temp_c"] + 4.0, "evaporation_mm": d["evaporation_mm"] * pet_scale_4c,
             "temp_profile_c": [x + 4.0 for x in d["temp_profile_c"]]}
            for d in f
        ]
        s1 = simulate(State(p.air_dry_water_mm), fw, p)
        e1 = energy.arm_energy(s1, ea_kj_mol=ea, pressure_bar=P_REF_BAR)
        warm_h2_pos.append(1.0 if s1["summary"]["h2_uptake_mol_m2"] > s0["summary"]["h2_uptake_mol_m2"] else 0.0)
        warm_nstar_neg.append(1.0 if e1["nstar_cells_g"]["basal"] < e0["nstar_cells_g"]["basal"] else 0.0)

    lh = np.array(log_h2)
    ln = np.array(log_nstar)
    p_pos = float(np.mean(warm_h2_pos))
    sign_unc = 4.0 * p_pos * (1.0 - p_pos)
    return {
        "var_log_h2": float(np.var(lh)),
        "width_log_h2_90": float(np.quantile(lh, 0.95) - np.quantile(lh, 0.05)),
        "var_log_nstar": float(np.var(ln)),
        "width_log_nstar_90": float(np.quantile(ln, 0.95) - np.quantile(ln, 0.05)),
        "warm_h2_pos_pct": 100.0 * p_pos,
        "warm_h2_sign_unc": sign_unc,
        "warm_nstar_neg_pct": 100.0 * float(np.mean(warm_nstar_neg)),
    }


def _run_voi_suite(U: np.ndarray, yr_forcings: list, pet_scale: float, prior_mode: str, n_workers: int) -> tuple[dict, list[dict]]:
    single_qs = (0.1, 0.3, 0.5, 0.7, 0.9)
    joint_qs = [(q1, q2) for q1 in (0.2, 0.5, 0.8) for q2 in (0.2, 0.5, 0.8)]
    measurements = [
        ("k_ref", "Reference uptake rate constant $k_{\\mathrm{ref}}$ (wetted assay)", [0], [[(0, q)] for q in single_qs]),
        ("a0", "Dry-state activity floor $a_0$ (air-dry vs wetted assay)", [1], [[(1, q)] for q in single_qs]),
        ("T_h", "Thermal inactivation threshold $T_h$ (20--60\\,$^\\circ$C curve)", [2], [[(2, q)] for q in single_qs]),
        ("L_depth", "Active wetting / reaction layer depth $L$", [3], [[(3, q)] for q in single_qs]),
        ("retention_b", "Soil water-retention exponent $b$", [4], [[(4, q)] for q in single_qs]),
        ("maint_power", "Per-cell maintenance power $P_m$ (activity assay)", [5], [[(5, q)] for q in single_qs]),
        ("ea_maint", "Maintenance activation energy $E_a$ (thermal respiration)", [6], [[(6, q)] for q in single_qs]),
        ("k_and_a0", "Joint uptake assay ($k_{\\mathrm{ref}} + a_0$, $3\\times 3$ grid)", [0, 1], [[(0, q1), (1, q2)] for q1, q2 in joint_qs]),
    ]
    jobs = [(U, yr_forcings, [], pet_scale, prior_mode)]
    counts = []
    for _mid, _label, _cols, specs in measurements:
        counts.append(len(specs))
        for sp in specs:
            jobs.append((U, yr_forcings, sp, pet_scale, prior_mode))
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        job_out = list(ex.map(_eval_batch, jobs))
    base = job_out[0]
    voi_rows = []
    pos = 1
    for (mid, label, _cols, _specs), cnt in zip(measurements, counts):
        sub_res = job_out[pos:pos + cnt]
        pos += cnt
        cond_var_h2 = float(np.mean([r["var_log_h2"] for r in sub_res]))
        cond_var_ns = float(np.mean([r["var_log_nstar"] for r in sub_res]))
        cond_w_h2 = float(np.mean([r["width_log_h2_90"] for r in sub_res]))
        cond_w_ns = float(np.mean([r["width_log_nstar_90"] for r in sub_res]))
        cond_sign_unc = float(np.mean([r["warm_h2_sign_unc"] for r in sub_res]))
        voi_rows.append({
            "id": mid, "label": label, "n_strata": cnt,
            "var_red_log_h2_pct": 100.0 * max(0.0, 1.0 - cond_var_h2 / base["var_log_h2"]),
            "var_red_log_nstar_pct": 100.0 * max(0.0, 1.0 - cond_var_ns / base["var_log_nstar"]),
            "log_width_ratio_h2": base["width_log_h2_90"] / cond_w_h2 if cond_w_h2 > 0 else 1.0,
            "log_width_ratio_nstar": base["width_log_nstar_90"] / cond_w_ns if cond_w_ns > 0 else 1.0,
            "width_ratio_h2": 10.0 ** (base["width_log_h2_90"] - cond_w_h2),
            "width_ratio_nstar": 10.0 ** (base["width_log_nstar_90"] - cond_w_ns),
            "warm_sign_unc_red_pct": 100.0 * max(0.0, 1.0 - cond_sign_unc / base["warm_h2_sign_unc"]) if base["warm_h2_sign_unc"] > 0 else 0.0,
        })
    return base, voi_rows


def value_of_measurement_and_evap_cooling() -> dict:
    """Quantitative identifiability / Value-of-Measurement analysis via scrambled Sobol' ensemble
    (512 draws across 24 stratified site-years, 5 quantiles per single parameter, 3x3 cross-grid
    for joint k_ref + a0, canonical S31 priors + explicit prior-width sensitivity, E_a scored as target),
    plus wet-day-only evaporative-cooling sensitivity (-2 C and -5 C applied strictly on active-evaporation days)."""
    consts = _load_constants()
    pet_scale = consts["pet_scale_4c"]
    mulch_keep = 1.0 - consts["mulch_evap_reduction"]  # 0.50
    irrig_10d_mm = 10.0 * consts["crop_etc_mm_per_day"]  # 60.0 mm every 10 d

    n_yr = weather.count("year")
    yr_idx = np.linspace(0, n_yr - 1, 24, dtype=int)
    yr_forcings = [weather.window("year", int(i))["forcing"] for i in yr_idx]

    sampler = qmc.Sobol(d=8, scramble=True, seed=20261208)
    U = sampler.random_base2(m=9)  # 512 draws
    n_workers = min(12, os.cpu_count() or 4)

    base, voi_rows = _run_voi_suite(U, yr_forcings, pet_scale, "canonical", n_workers)
    base_alt, voi_rows_alt = _run_voi_suite(U, yr_forcings, pet_scale, "alt_prior_width", n_workers)

    # Wet-day-only evaporative-cooling sensitivity (-2 C and -5 C ONLY on days with active evaporation > 0.05 mm/d)
    p_tmp = Parameters(
        k_h2_s=1e-3, k_co_s=1e-3, porosity=0.40, depth_m=0.05,
        psi_entry_mpa=-0.001, retention_b=4.05, dry_threshold_mpa=-85.0,
        wet_activation_mpa=-0.1, activation_shape=1.0, dry_activity_floor=0.0071,
        evaporable_water_stage2_mm=8.0, air_dry_water_mm=0.0,
        q10=1.8, reference_temp_c=25.0,
        high_temp_h2_c=44.7, high_temp_co_c=45.1,
        deactivation_h2_kj_mol=450.0, deactivation_co_kj_mol=890.0,
        integration_steps_per_day=24,
    )
    p_ref = replace(p_tmp, air_dry_water_mm=scenario.equilibrium_water_mm(PSI_AIR_DRY_REF, p_tmp))
    evap_cool = {}
    for action, pulse_mm in (("mulch", 0.0), ("irrigation_12mm", 12.0), ("irrigation", irrig_10d_mm)):
        evap_cool[action] = {}
        for dT in (0.0, -2.0, -5.0):
            h2_ratios, ns_ratios, cooled_days = [], [], []
            for f in yr_forcings:
                s0 = simulate(State(p_ref.air_dry_water_mm), f, p_ref)
                e0 = energy.arm_energy(s0, ea_kj_mol=69.0, pressure_bar=P_REF_BAR)
                # First construct uncooled intervened forcing to identify active-evaporation days
                f_uncooled = []
                for idx_d, d in enumerate(f):
                    nd = dict(d)
                    if action == "mulch":
                        nd["evaporation_mm"] = d["evaporation_mm"] * mulch_keep
                    else:
                        if idx_d % 10 == 0:
                            nd["water_mm"] = d.get("water_mm", 0.0) + pulse_mm
                    f_uncooled.append(nd)
                s_unc = simulate(State(p_ref.air_dry_water_mm), f_uncooled, p_ref)
                active_mask = [r["evaporation_mm"] > 0.05 for r in s_unc["trajectory"]]
                cooled_days.append(sum(active_mask))
                f_int = []
                for nd, is_wet in zip(f_uncooled, active_mask):
                    row = dict(nd)
                    if is_wet and dT != 0.0:
                        row["temp_c"] = max(1.0, row["temp_c"] + dT)
                        row["temp_profile_c"] = [max(1.0, x + dT) for x in row["temp_profile_c"]]
                    f_int.append(row)
                s1 = simulate(State(p_ref.air_dry_water_mm), f_int, p_ref)
                e1 = energy.arm_energy(s1, ea_kj_mol=69.0, pressure_bar=P_REF_BAR)
                h2_ratios.append(100.0 * (s1["summary"]["h2_uptake_mol_m2"] / s0["summary"]["h2_uptake_mol_m2"] - 1.0))
                ns_ratios.append(100.0 * (e1["nstar_cells_g"]["basal"] / e0["nstar_cells_g"]["basal"] - 1.0))
            evap_cool[action][f"dT_{int(dT)}C"] = {
                "h2_change_med_pct": float(np.median(h2_ratios)),
                "h2_pos_pct": float(100.0 * np.mean(np.array(h2_ratios) > 0)),
                "nstar_change_med_pct": float(np.median(ns_ratios)),
                "nstar_pos_pct": float(100.0 * np.mean(np.array(ns_ratios) > 0)),
                "cooled_days_med": float(np.median(cooled_days)),
            }

    return {
        "design": {
            "n_draws": int(len(U)),
            "n_site_years": int(len(yr_forcings)),
            "single_quantiles": [0.1, 0.3, 0.5, 0.7, 0.9],
            "joint_grid_n": 9,
            "ea_range_kj_mol": [69.0, 110.0],
            "pet_scale_4c": pet_scale,
            "psi_air_dry_mpa": PSI_AIR_DRY_REF,
            "mulch_evap_reduction": consts["mulch_evap_reduction"],
            "irrig_10d_mm": irrig_10d_mm,
            "cooling_mode": "active_evaporation_days_gt_0.05mm",
            "canonical_th_prior": "triangular[30.8, 44.7, 55.3]",
            "canonical_b_prior": "triangular[2.0, 4.0, 6.0]",
        },
        "baseline_ensemble": base,
        "voi_rows": voi_rows,
        "prior_sensitivity_ensemble": {
            "description": "Wide T_h ~ U[30.8, 65.0] C and narrower 2-order P_m ~ LogU[1e-18, 1e-16] W",
            "baseline_ensemble": base_alt,
            "voi_rows": voi_rows_alt,
        },
        "evaporative_cooling": evap_cool,
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--from-json", action="store_true", help="Re-render TeX tables from existing reviews/v11/dna_carbon_voi.json")
    args = ap.parse_args()
    out_dir = ROOT / "reviews/v11"
    out_dir.mkdir(parents=True, exist_ok=True)
    if args.from_json:
        doc = json.loads((out_dir / "dna_carbon_voi.json").read_text())
        dna, carb, voi = doc["dna_propagation"], doc["all_sample_carbon"], doc["voi_and_cooling"]
    else:
        dna = dna_propagation()
        carb = all_sample_carbon_ceiling()
        voi = value_of_measurement_and_evap_cooling()
        doc = {"dna_propagation": dna, "all_sample_carbon": carb, "voi_and_cooling": voi}
        (out_dir / "dna_carbon_voi.json").write_text(json.dumps(doc, indent=2) + "\n")

    # Write macros
    d_deep = dna["compartments"]["Deep"]
    d_root = dna["compartments"]["PlantRoot"]
    d_surf = dna["compartments"]["Surface"]
    vmap = {r["id"]: r for r in voi["voi_rows"]}
    M = {
        "ProkDeepPct": f"{100*d_deep['prok_median']:.1f}",
        "ProkSurfPct": f"{100*d_surf['prok_median']:.1f}",
        "ProkRootPct": f"{100*d_root['prok_median']:.1f}",
        "PlantReadsMedPct": f"{dna['plant_reads_median_pct']:.2f}",
        "PlantReadsMaxPct": f"{dna['plant_reads_max_pct']:.1f}",
        "DnaPropDeepLitSpanOrders": f"{d_deep['tiers']['lowest_lit']['span_orders']:.1f}",
        "DnaPropMultSpanOrders": f"{math.log10(d_deep['dna_multiplier_q95'] / d_deep['dna_multiplier_q05']):.2f}",
        "DnaPropDeepLitPctGeOne": f"{d_deep['tiers']['lowest_lit']['share_ge_one_pct']:.0f}",
        "DnaPropDeepNatLowPctGeOne": f"{d_deep['tiers']['natural_low']['share_ge_one_pct']:.0f}",
        "DnaPropDeepCultPctGeOne": f"{d_deep['tiers']['culture']['share_ge_one_pct']:.1f}",
        "CarbAllGrossMed": _sci(carb["gross_all_h2_g_c_m2_yr"]["median"], 2),
        "CarbAllGrossLow": _sci(carb["gross_all_h2_g_c_m2_yr"]["q05"], 2),
        "CarbAllGrossHigh": _sci(carb["gross_all_h2_g_c_m2_yr"]["q95"], 2),
        "CarbAllGrossPctCrustMed": f"{carb['gross_all_h2_g_c_m2_yr']['pct_of_biocrust_med']:.3f}",
        "CarbAllGrossPctCrustHigh": f"{carb['gross_all_h2_g_c_m2_yr']['pct_of_biocrust_q95']:.2f}",
        "CarbOpenAllN": str(carb["compartments"]["All"]["n_cand_open"]),
        "CarbUnresAllN": str(carb["compartments"]["All"]["n_cand_unresolved"]),
        "FOneFourPctRank": f"{carb['f14dr1_context']['percentile_among_550']:.0f}",
        "VoiKRefHtwoVarRed": f"{vmap['k_ref']['var_red_log_h2_pct']:.0f}",
        "VoiAzeroHtwoVarRed": f"{vmap['a0']['var_red_log_h2_pct']:.0f}",
        "VoiJointKAHtwoVarRed": f"{vmap['k_and_a0']['var_red_log_h2_pct']:.0f}",
        "VoiJointLogWidthHtwo": f"{vmap['k_and_a0']['log_width_ratio_h2']:.2f}",
        "VoiKRefLogWidthHtwo": f"{vmap['k_ref']['log_width_ratio_h2']:.2f}",
        "VoiMaintNstarVarRed": f"{vmap['maint_power']['var_red_log_nstar_pct']:.0f}",
        "VoiMaintLogWidthNstar": f"{vmap['maint_power']['log_width_ratio_nstar']:.2f}",
        "VoiEaNstarVarRed": f"{vmap['ea_maint']['var_red_log_nstar_pct']:.1f}",
        "VoiThWarmSignRed": f"{vmap['T_h']['warm_sign_unc_red_pct']:.0f}",
        "VoiThHtwoVarRed": f"{vmap['T_h']['var_red_log_h2_pct']:.1f}",
        "VoiLHtwoVarRed": f"{vmap['L_depth']['var_red_log_h2_pct']:.1f}",
        "VoiBHtwoVarRed": f"{vmap['retention_b']['var_red_log_h2_pct']:.1f}",
        "VoiAltJointHtwoVarRed": f"{next(r for r in voi['prior_sensitivity_ensemble']['voi_rows'] if r['id'] == 'k_and_a0')['var_red_log_h2_pct']:.0f}",
        "VoiAltMaintNstarVarRed": f"{next(r for r in voi['prior_sensitivity_ensemble']['voi_rows'] if r['id'] == 'maint_power')['var_red_log_nstar_pct']:.0f}",
        "VoiAltThWarmSignRed": f"{next(r for r in voi['prior_sensitivity_ensemble']['voi_rows'] if r['id'] == 'T_h')['warm_sign_unc_red_pct']:.0f}",
        "EvapCoolMulchDays": f"{voi['evaporative_cooling']['mulch']['dT_-2C']['cooled_days_med']:.0f}",
        "EvapCoolIrrigTwelveZeroNstar": f"{voi['evaporative_cooling']['irrigation_12mm']['dT_0C']['nstar_change_med_pct']:.0f}",
        "EvapCoolIrrigTwelveFiveNstar": f"{voi['evaporative_cooling']['irrigation_12mm']['dT_-5C']['nstar_change_med_pct']:.0f}",
        "EvapCoolMulchZeroHtwo": f"{voi['evaporative_cooling']['mulch']['dT_0C']['h2_change_med_pct']:.0f}",
        "EvapCoolMulchTwoHtwo": f"{voi['evaporative_cooling']['mulch']['dT_-2C']['h2_change_med_pct']:.0f}",
        "EvapCoolMulchFiveHtwo": f"{voi['evaporative_cooling']['mulch']['dT_-5C']['h2_change_med_pct']:.0f}",
        "EvapCoolMulchZeroNstar": f"{voi['evaporative_cooling']['mulch']['dT_0C']['nstar_change_med_pct']:.0f}",
        "EvapCoolMulchTwoNstar": f"{voi['evaporative_cooling']['mulch']['dT_-2C']['nstar_change_med_pct']:.0f}",
        "EvapCoolMulchFiveNstar": f"{voi['evaporative_cooling']['mulch']['dT_-5C']['nstar_change_med_pct']:.0f}",
        "EvapCoolIrrigZeroHtwo": f"{voi['evaporative_cooling']['irrigation']['dT_0C']['h2_change_med_pct']:.0f}",
        "EvapCoolIrrigTwoHtwo": f"{voi['evaporative_cooling']['irrigation']['dT_-2C']['h2_change_med_pct']:.0f}",
        "EvapCoolIrrigFiveHtwo": f"{voi['evaporative_cooling']['irrigation']['dT_-5C']['h2_change_med_pct']:.0f}",
        "EvapCoolIrrigZeroNstar": f"{voi['evaporative_cooling']['irrigation']['dT_0C']['nstar_change_med_pct']:.0f}",
        "EvapCoolIrrigTwoNstar": f"{voi['evaporative_cooling']['irrigation']['dT_-2C']['nstar_change_med_pct']:.0f}",
        "EvapCoolIrrigFiveNstar": f"{voi['evaporative_cooling']['irrigation']['dT_-5C']['nstar_change_med_pct']:.0f}",
    }
    lines = ["% Generated by reproducibility/v11/dna_carbon_voi.py; do not edit.\n"]
    for k in sorted(M):
        lines.append(f"\\newcommand{{\\{k}}}{{{M[k]}}}\n")
    (ROOT / "paper/tables/v11_dna_carbon_voi_numbers.tex").write_text("".join(lines))

    # Write VoI table
    vlines = [
        "% Generated by reproducibility/v11/dna_carbon_voi.py; do not edit.",
        r"\begin{tabular}{lrrr}",
        r"\toprule",
        r"Empirical quantity measured & $\text{Var}(\log_{10} J_{\mathrm{H_2}})$ reduced (\%) & $\text{Var}(\log_{10} N^\ast)$ reduced (\%) & Warming-sign uncertainty reduced (\%) \\",
        r"\midrule",
    ]
    for r in voi["voi_rows"]:
        vlines.append(
            f"{r['label']} & {r['var_red_log_h2_pct']:.1f} & {r['var_red_log_nstar_pct']:.1f} & {r['warm_sign_unc_red_pct']:.1f} \\\\"
        )
    vlines += [r"\bottomrule", r"\end{tabular}", ""]
    (ROOT / "paper/tables/v11_voi_table.tex").write_text("\n".join(vlines))

    # Write all-sample carbon table by compartment
    clines = [
        "% Generated by reproducibility/v11/dna_carbon_voi.py; do not edit.",
        r"\begin{tabular}{lrrrr}",
        r"\toprule",
        r"Compartment & Mapped libraries & Open / unresolved CBB gate & Median CBB-candidate share (\%) & Share-allocated gross C median (g C m$^{-2}$ yr$^{-1}$) \\",
        r"\midrule",
    ]
    for comp, clab in [("Deep", "Shallow subsurface"), ("Surface", "Surface"), ("PlantRoot", "Root-adjacent"), ("All", "All mapped samples")]:
        r = carb["compartments"][comp]
        clines.append(
            f"{clab} & {r['n_mapped']} & {r['n_cand_open']} / {r['n_cand_unresolved']} & {r['cand_share_med_pct']:.2f} & {_sci(r['alloc_gross_c_med'], 2)} \\\\"
        )
    clines += [r"\bottomrule", r"\end{tabular}", ""]
    (ROOT / "paper/tables/v11_carbon_compartments.tex").write_text("\n".join(clines))

    # Write dedicated DNA-to-living-cell propagation table
    dlines = [
        "% Generated by reproducibility/v11/dna_carbon_voi.py; do not edit.",
        r"\begin{tabular}{llrrr}",
        r"\toprule",
        r"Compartment & Maintenance tier & Coverage median [5--95\%] & Draws $\ge 1$ (\%) & Total span ($\log_{10}$) \\",
        r"\midrule",
    ]
    tier_labels = [
        ("culture", r"Culture ($3.3\times 10^{-15}$ W)"),
        ("lowest_lit", r"Lowest lit.\ ($1.9\times 10^{-17}$ W)"),
        ("natural_low", r"Natural low-energy ($3.0\times 10^{-19}$ W)"),
    ]
    for comp, clab in [("Deep", "Shallow subsurface"), ("Surface", "Surface"), ("PlantRoot", "Root-adjacent")]:
        cobj = dna["compartments"][comp]
        for tkey, tlab in tier_labels:
            tr = cobj["tiers"][tkey]
            dlines.append(
                f"{clab} & {tlab} & {_sci(tr['cov_med'], 2)} [{_sci(tr['cov_q05'], 2)}, {_sci(tr['cov_q95'], 2)}] & {tr['share_ge_one_pct']:.1f} & {tr['span_orders']:.2f} \\\\"
            )
    dlines += [r"\bottomrule", r"\end{tabular}", ""]
    (ROOT / "paper/tables/v11_dna_prop_table.tex").write_text("\n".join(dlines))

    print("DONE dna_carbon_voi.py")
    print(json.dumps({"voi": voi["voi_rows"], "evap_cooling": voi["evaporative_cooling"], "carb": carb["gross_all_h2_g_c_m2_yr"]}, indent=2))


if __name__ == "__main__":
    main()
