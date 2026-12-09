"""Energy budget of trace-gas oxidation (v0.9 design D9).

The process model gives H2 and CO uptake; this module turns the uptake of a run into chemical power with Gibbs
energies computed in situ, and compares it with the maintenance power of cells:

* dG = dG0(T) + R T ln Q for H2 + 1/2 O2 -> H2O(l) and CO + 1/2 O2 -> CO2(g), with NIST-JANAF formation data at
  298.15 K and Gibbs-Helmholtz (constant reaction enthalpy) for the temperature dependence; partial pressures in bar.
* Maintenance power per cell in two tiers, reported separately: culture maintenance (1.68 kJ per C-mol per h at 10 C,
  1.4e14 cells per C-mol, as applied by Ji et al. 2017) and natural basal power (1.9e-17 W per cell, LaRowe & Amend
  2015). Both scale with temperature by Arrhenius with activation energy Ea, referenced at 10 C.
* The supportable cell density N* = (energy over the trajectory) / (maintenance energy per cell over the same
  trajectory) / (layer mass), so that a time-varying temperature is integrated, not averaged. On a day with sub-daily
  temperatures (forcing key temp_profile_c), maintenance power is averaged over those temperatures; when pressure_bar
  is supplied (v0.10 physical evaluation mode), in-situ Gibbs energies are likewise averaged over temp_profile_c at
  constant total pressure, whereas pressure_bar=None preserves v0.9 daily-mean Gibbs evaluation.

`yields='fixed'` reproduces the v0.8 apparent yields (202 kJ per mol H2, 243 kJ per mol CO; theory node P).
"""
from __future__ import annotations

import json
from math import exp, log
from pathlib import Path

R = 8.314462618                  # J mol-1 K-1
T0 = 298.15
SECONDS_PER_DAY = 86400.0
PATH = Path(__file__).resolve().parents[3] / "data" / "external" / "energy_parameters.json"
FIXED_YIELD_J_MOL = {"h2": 202000.0, "co": 243000.0}     # v0.8 apparent yields (process.gas_exchange, theory node P)
N_AIR_REF = 2.13e-5 / 0.53e-6                              # mol m-3 of air of the v0.8 reference (scenario.N_AIR_REF)

_DOC: dict | None = None


def registry() -> dict:
    global _DOC
    if _DOC is None:
        _DOC = json.loads(PATH.read_text())
    return _DOC


def _species(name: str) -> dict:
    return registry()["thermodynamics"]["species"][name]


def reaction_standard(gas: str) -> tuple[float, float]:
    """(dG0, dH0) at 298.15 K and 1 bar, J/mol, for H2 + 1/2 O2 -> H2O(l) ('h2') or CO + 1/2 O2 -> CO2(g) ('co')."""
    if gas == "h2":
        prod, reac = ["H2O_l"], ["H2_g"]
    elif gas == "co":
        prod, reac = ["CO2_g"], ["CO_g"]
    else:
        raise ValueError(f"unknown gas {gas!r}")
    g = sum(_species(s)["dfG_kj_mol"] for s in prod) - sum(_species(s)["dfG_kj_mol"] for s in reac) - .5 * _species("O2_g")["dfG_kj_mol"]
    h = sum(_species(s)["dfH_kj_mol"] for s in prod) - sum(_species(s)["dfH_kj_mol"] for s in reac) - .5 * _species("O2_g")["dfH_kj_mol"]
    return g * 1e3, h * 1e3


def dg0(gas: str, temp_k: float) -> float:
    """Standard reaction Gibbs energy at temp_k (Gibbs-Helmholtz with constant dH0), J/mol."""
    g, h = reaction_standard(gas)
    return g * temp_k / T0 + h * (1. - temp_k / T0)


def dg(gas: str, temp_k: float, *, p_gas_bar: float, p_o2_bar: float, p_co2_bar: float | None = None,
       temperature_corrected: bool = True) -> float:
    """In-situ reaction Gibbs energy (J/mol, negative when favourable). H2O is liquid (activity 1)."""
    if min(p_gas_bar, p_o2_bar) <= 0 or temp_k <= 0:
        raise ValueError("partial pressures and temperature must be positive")
    base = dg0(gas, temp_k) if temperature_corrected else reaction_standard(gas)[0]
    if gas == "h2":
        ln_q = -log(p_gas_bar) - .5 * log(p_o2_bar)
    else:
        if p_co2_bar is None or p_co2_bar <= 0:
            raise ValueError("CO oxidation needs a positive CO2 partial pressure")
        ln_q = log(p_co2_bar) - log(p_gas_bar) - .5 * log(p_o2_bar)
    return base + R * temp_k * ln_q


def co_mixing_ratio_for(dg_target_j_mol: float, temp_k: float, *, p_o2_bar: float, p_co2_bar: float,
                        temperature_corrected: bool = True) -> float:
    """CO partial pressure (bar) at which dg('co') equals dg_target."""
    base = dg0("co", temp_k) if temperature_corrected else reaction_standard("co")[0]
    ln_q = (dg_target_j_mol - base) / (R * temp_k)
    return exp(log(p_co2_bar) - .5 * log(p_o2_bar) - ln_q)


def maintenance_power(temp_c: float, tier: str, ea_kj_mol: float) -> float:
    """Maintenance power per cell (W) of a tier at temp_c; Arrhenius from the 10 C reference."""
    m = registry()["maintenance"]
    p_ref = m["tiers"][tier]["power_w_cell"]
    t_ref = m["reference_temperature_c"] + 273.15
    return p_ref * exp(-ea_kj_mol * 1e3 / R * (1. / (temp_c + 273.15) - 1. / t_ref))


def layer_mass_g_m2(porosity: float, depth_m: float) -> float:
    rho_s = registry()["particle_density_g_cm3"]["value"] * 1e6          # g m-3
    return (1. - porosity) * rho_s * depth_m


def _atm(name: str) -> float:
    return registry()["atmosphere"][name]["value"]


def arm_energy(sim: dict, *, ea_kj_mol: float, yields: str = "in_situ", reference_mass_g_m2: float | None = None,
               pressure_bar: float | None = None) -> dict | None:
    """Energy budget of one simulated arm (process.simulate result). None when the run has no gas output (refused).

    When ``pressure_bar`` is supplied, total atmospheric pressure is held physically constant at ``pressure_bar``
    (preventing implied pressure drift with soil temperature when gas molar concentrations are fixed) and in-situ
    Gibbs reaction yields are averaged over hourly temperatures when ``temp_profile_c`` is present. Leaving
    ``pressure_bar=None`` preserves exact v0.9/v0.10 compatibility.
    """
    rows = sim["trajectory"]
    if any(r["gas"] is None for r in rows):
        return None
    p = sim["parameters"]
    forcing = sim["forcing"]
    x_h2 = _atm("h2_mixing_ratio")
    x_co = x_h2 * (p["co_mol_m3"] / p["h2_mol_m3"]) if p["h2_mol_m3"] > 0 else 1.0e-7
    e = {"h2": 0., "co": 0.}
    e_fixed = 0.
    m_int = {t: 0. for t in registry()["maintenance"]["tiers"]}
    dg_used = {"h2": [], "co": []}
    for r, f in zip(rows, forcing):
        t_c = float(f["temp_c"])
        t_k = t_c + 273.15
        prof = f.get("temp_profile_c")
        c = {"h2": f.get("h2_mol_m3", p["h2_mol_m3"]), "co": f.get("co_mol_m3", p["co_mol_m3"])}
        flux = {"h2": r["gas"]["h2_mol_m2_s"], "co": r["gas"]["co_mol_m2_s"]}
        if pressure_bar is None:
            p_total_bar = p["h2_mol_m3"] / x_h2 * R * t_k / 1e5          # total pressure implied by the run's H2 at 0.53 ppm
            for g in ("h2", "co"):
                if yields == "fixed":
                    y = FIXED_YIELD_J_MOL[g]
                else:
                    y = -dg(g, t_k, p_gas_bar=c[g] * R * t_k / 1e5, p_o2_bar=_atm("o2_mixing_ratio") * p_total_bar,
                            p_co2_bar=_atm("co2_mixing_ratio") * p_total_bar)
                dg_used[g].append(-y)
                e[g] += flux[g] * y * SECONDS_PER_DAY
                e_fixed += flux[g] * FIXED_YIELD_J_MOL[g] * SECONDS_PER_DAY
        else:
            p_total_bar = float(pressure_bar)
            t_ks = [t_k] if prof is None else [float(v) + 273.15 for v in prof]
            for g in ("h2", "co"):
                if yields == "fixed":
                    y = FIXED_YIELD_J_MOL[g]
                else:
                    x_g = x_h2 if g == "h2" else x_co
                    p_g_bar = x_g * p_total_bar * (c[g] / p[f"{g}_mol_m3"]) if p[f"{g}_mol_m3"] > 0 else x_g * p_total_bar
                    ys = [-dg(g, tk, p_gas_bar=p_g_bar, p_o2_bar=_atm("o2_mixing_ratio") * p_total_bar,
                              p_co2_bar=_atm("co2_mixing_ratio") * p_total_bar) for tk in t_ks]
                    y = sum(ys) / len(ys)
                dg_used[g].append(-y)
                e[g] += flux[g] * y * SECONDS_PER_DAY
                e_fixed += flux[g] * FIXED_YIELD_J_MOL[g] * SECONDS_PER_DAY
        for t in m_int:
            if prof is None:
                m_int[t] += maintenance_power(t_c, t, ea_kj_mol) * SECONDS_PER_DAY
            else:       # mean over the sub-daily temperatures of the day (Arrhenius is convex: the daily mean understates it)
                m_int[t] += sum(maintenance_power(float(v), t, ea_kj_mol) for v in prof) / len(prof) * SECONDS_PER_DAY
    dur = len(rows) * SECONDS_PER_DAY
    mass = layer_mass_g_m2(p["porosity"], p["depth_m"])
    reference_mass = mass if reference_mass_g_m2 is None else reference_mass_g_m2
    if reference_mass <= 0:
        raise ValueError("Reference soil mass must be positive")
    total = e["h2"] + e["co"]
    return {"energy_h2_j_m2": e["h2"], "energy_co_j_m2": e["co"],
            "power_h2_w_m2": e["h2"] / dur, "power_co_w_m2": e["co"] / dur, "power_w_m2": total / dur,
            "power_fixed_yield_w_m2": e_fixed / dur,
            "dg_h2_mean_j_mol": sum(dg_used["h2"]) / len(rows), "dg_co_mean_j_mol": sum(dg_used["co"]) / len(rows),
            "maintenance_energy_j_cell": dict(m_int), "mean_maintenance_w_cell": {t: v / dur for t, v in m_int.items()},
            "layer_mass_g_m2": mass, "reference_mass_g_m2": reference_mass,
            "nstar_cells_m2": {t: total / v for t, v in m_int.items()},
            "nstar_reference_cells_g": {t: total / v / reference_mass for t, v in m_int.items()},
            "nstar_cells_g": {t: total / v / mass for t, v in m_int.items()},
            "nstar_h2_cells_g": {t: e["h2"] / v / mass for t, v in m_int.items()},
            "mean_flux_mol_m2_s": {"h2": sum(r["gas"]["h2_mol_m2_s"] for r in rows) / len(rows),
                                   "co": sum(r["gas"]["co_mol_m2_s"] for r in rows) / len(rows)}}


def _pct(new: float | None, old: float | None) -> float | None:
    if new is None or old is None or old == 0:
        return None
    return 100. * (new - old) / old


TIERS = ("culture", "basal")


def energy_outputs(res: dict, *, ea_kj_mol: float, rho_ref_cells_g: float, carrier_share: float,
                   candidate_share: float | None = None, capture_fraction: float = .25,
                   ceiling: bool = False) -> dict:
    """Flat energy outputs of an intervention result (interventions.intervene): intervened arm, change against the
    baseline arm, coverage ratios per tier and, with `ceiling`, the carbon ceiling net of maintenance per tier."""
    a_b = arm_energy(res["baseline"], ea_kj_mol=ea_kj_mol)
    a_i = arm_energy(res["intervened"], ea_kj_mol=ea_kj_mol,
                     reference_mass_g_m2=a_b["layer_mass_g_m2"] if a_b is not None else None)
    out: dict = {}
    if a_i is None:
        return out
    out["power_h2_w_m2"] = a_i["power_h2_w_m2"]
    out["power_co_w_m2"] = a_i["power_co_w_m2"]
    out["power_w_m2"] = a_i["power_w_m2"]
    out["power_fixed_yield_w_m2"] = a_i["power_fixed_yield_w_m2"]
    out["dg_h2_kj_mol"] = a_i["dg_h2_mean_j_mol"] / 1e3
    out["dg_co_kj_mol"] = a_i["dg_co_mean_j_mol"] / 1e3
    carriers = rho_ref_cells_g * carrier_share
    for t in TIERS:
        out[f"nstar_{t}_cells_g"] = a_i["nstar_cells_g"][t]
        out[f"nstar_{t}_reference_cells_g"] = a_i["nstar_reference_cells_g"][t]
        out[f"nstar_{t}_cells_m2"] = a_i["nstar_cells_m2"][t]
        out[f"nstar_h2_{t}_cells_g"] = a_i["nstar_h2_cells_g"][t]
        out[f"coverage_{t}"] = a_i["nstar_cells_g"][t] / carriers if carriers > 0 else None
    if a_b is not None:
        out["power_change_pct"] = _pct(a_i["power_w_m2"], a_b["power_w_m2"])
        out["power_h2_change_pct"] = _pct(a_i["power_h2_w_m2"], a_b["power_h2_w_m2"])
        out["power_co_change_pct"] = _pct(a_i["power_co_w_m2"], a_b["power_co_w_m2"])
        # N* changes by the same factor in both tiers (the per-cell power cancels); reported once
        out["nstar_change_pct"] = _pct(a_i["nstar_reference_cells_g"]["culture"], a_b["nstar_cells_g"]["culture"])
        out["nstar_density_change_pct"] = _pct(a_i["nstar_cells_g"]["culture"], a_b["nstar_cells_g"]["culture"])
        out["maintenance_change_pct"] = _pct(a_i["mean_maintenance_w_cell"]["culture"], a_b["mean_maintenance_w_cell"]["culture"])
    if ceiling:
        from .resources import resource_ceiling
        share = candidate_share if candidate_share is not None else carrier_share
        f = a_i["mean_flux_mol_m2_s"]
        y_h2 = a_i["energy_h2_j_m2"] / (f["h2"] * len(res["intervened"]["trajectory"]) * SECONDS_PER_DAY) if f["h2"] > 0 else FIXED_YIELD_J_MOL["h2"]
        y_co = a_i["energy_co_j_m2"] / (f["co"] * len(res["intervened"]["trajectory"]) * SECONDS_PER_DAY) if f["co"] > 0 else FIXED_YIELD_J_MOL["co"]
        for t in TIERS:
            maint = rho_ref_cells_g * share * a_i["mean_maintenance_w_cell"][t] * a_i["layer_mass_g_m2"]
            if maint <= 0 or f["h2"] <= 0:
                out[f"net_ceiling_{t}_g_c_m2_yr"] = 0.0
                out[f"maintenance_exceeds_power_{t}"] = 1.0
                continue
            # O2 and CO2 are not limiting (twice the respiration demand, and as much CO2 as H2); supplies of the
            # order of the H2 flux keep the LP well scaled
            r = resource_ceiling(h2=f["h2"], co=f["co"], oxygen=f["h2"] + f["co"], external_co2=f["h2"],
                                 capture_fraction=capture_fraction,
                                 maintenance_w_m2=maint, synthesis_j_mol_c=registry()["synthesis_cost_j_mol_c"]["value"],
                                 pathway_supported=True, co_oxidation_supported=False, h2_yield_j_mol=y_h2, co_yield_j_mol=y_co)
            if r["fluxes"] is None:
                out[f"net_ceiling_{t}_g_c_m2_yr"] = 0.0
                out[f"maintenance_exceeds_power_{t}"] = 1.0
            else:
                out[f"net_ceiling_{t}_g_c_m2_yr"] = r["fluxes"]["carbohydrate_c"] * 12.011 * 365.25 * SECONDS_PER_DAY
                out[f"maintenance_exceeds_power_{t}"] = 0.0
            out[f"maintenance_{t}_w_m2"] = maint
    return out
