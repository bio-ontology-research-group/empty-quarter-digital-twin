"""v0.9 D9: energy budget (in-situ Gibbs energies, maintenance tiers, supportable cell density)."""
from math import exp

import numpy as np
import pytest

from eq_biodt.v03 import energy as E
from eq_biodt.v03.process import Parameters, State, simulate
from eq_biodt.v03.questions import QUESTIONS, evaluate
from eq_biodt.v03.resources import resource_ceiling
from eq_biodt.v03.uq import design, energy_inputs, energy_settings, extended_energy_rows, groups_for, inputs_for_spec

T10 = 283.15


def test_janaf_reaction_data():
    g, h = E.reaction_standard("h2")
    assert (g, h) == (pytest.approx(-237141.), pytest.approx(-285830.))
    g, h = E.reaction_standard("co")
    assert (g, h) == (pytest.approx(-257226.), pytest.approx(-282995.))
    # Gibbs-Helmholtz between the JANAF rows: H2O(l) formation at 280 K is -240.123 kJ/mol
    assert E.dg0("h2", 280.) / 1e3 == pytest.approx(-240.123, abs=0.05)


def test_ji_2017_h2_value():
    # Ji et al. 2017: -200.9 kJ/mol at 10 C, 0.53 ppmv H2, ambient O2. With the 298 K standard Gibbs energy (no
    # temperature correction) the Nernst value is -201.3 kJ/mol (0.4 kJ/mol from Ji); the in-situ value with the
    # Gibbs-Helmholtz correction is -203.7 kJ/mol.
    kw = dict(p_gas_bar=0.53e-6, p_o2_bar=0.2095)
    assert E.dg("h2", T10, temperature_corrected=False, **kw) / 1e3 == pytest.approx(-200.9, abs=0.5)
    assert E.dg("h2", T10, **kw) / 1e3 == pytest.approx(-203.7, abs=0.1)


def test_ji_2017_co_value_and_required_mixing_ratio():
    kw = dict(p_o2_bar=0.2095, p_co2_bar=4.2279e-4)
    assert E.dg("co", T10, p_gas_bar=1e-7, **kw) / 1e3 == pytest.approx(-236.2, abs=1.0)
    x = E.co_mixing_ratio_for(-236.2e3, T10, **kw)
    assert E.dg("co", T10, p_gas_bar=x, **kw) / 1e3 == pytest.approx(-236.2)
    assert 5e-8 < x < 1e-7


def test_maintenance_tiers_and_arrhenius():
    assert E.maintenance_power(10., "culture", 69.) == pytest.approx(1.68e3 / 3600 / 1.4e14, rel=1e-6)
    assert E.maintenance_power(10., "basal", 110.) == pytest.approx(1.9e-17)
    r69 = E.maintenance_power(14., "culture", 69.) / E.maintenance_power(10., "culture", 69.)
    assert r69 == pytest.approx(exp(-69e3 / E.R * (1 / 287.15 - 1 / 283.15)))
    assert 1.4 < r69 < 1.6


def _sim(temps):
    p = Parameters(k_h2_s=.001, k_co_s=.001, dry_activity_floor=.0071)
    f = [{"water_mm": 12. if d == 0 else 0., "evaporation_mm": 1., "temp_c": t} for d, t in enumerate(temps)]
    return simulate(State(1.8), f, p)


def test_fixed_yields_reproduce_v08_chemical_power():
    s = _sim([25.] * 14)
    a = E.arm_energy(s, ea_kj_mol=89.5, yields="fixed")
    v08 = np.mean([r["gas"]["chemical_power_w_m2"] for r in s["trajectory"]])
    assert a["power_w_m2"] == pytest.approx(v08, rel=1e-12)
    assert a["power_fixed_yield_w_m2"] == pytest.approx(v08, rel=1e-12)


def test_nstar_integrates_time_varying_temperature():
    s = _sim([10. + d for d in range(14)])
    a = E.arm_energy(s, ea_kj_mol=110.)
    e = a["energy_h2_j_m2"] + a["energy_co_j_m2"]
    m = sum(E.maintenance_power(10. + d, "culture", 110.) * 86400 for d in range(14))
    assert a["nstar_cells_g"]["culture"] == pytest.approx(e / m / a["layer_mass_g_m2"])
    assert a["layer_mass_g_m2"] == pytest.approx(.6 * 2.65e6 * .1)
    # mean power over mean maintenance at the mean temperature is not the same number
    naive = a["power_w_m2"] / E.maintenance_power(16.5, "culture", 110.) / a["layer_mass_g_m2"]
    assert abs(naive / a["nstar_cells_g"]["culture"] - 1) > .01
    ratio = a["nstar_cells_g"]["basal"] / a["nstar_cells_g"]["culture"]
    assert ratio == pytest.approx(3.333333e-15 / 1.9e-17)


def test_resource_ceiling_default_yields_unchanged_and_maintenance_infeasible():
    kw = dict(h2=1e-9, co=1e-8, oxygen=1e-8, external_co2=1e-8, capture_fraction=.25, synthesis_j_mol_c=5e5,
              pathway_supported=True)
    a = resource_ceiling(maintenance_w_m2=1e-5, **kw)
    b = resource_ceiling(maintenance_w_m2=1e-5, h2_yield_j_mol=202000., co_yield_j_mol=243000., **kw)
    assert a["fluxes"] == b["fluxes"]
    assert resource_ceiling(maintenance_w_m2=1., **kw)["fluxes"] is None


def test_energy_outputs_leave_uptake_outputs_unchanged():
    spec = QUESTIONS["hotter"].series[1].levels[3]
    scen = {"temp_c": 30., "evaporation_mm": 6., "psi_air_dry_mpa": -80., "surface_pressure_hpa": 1000., "event_mm": 12.}
    a = evaluate(spec, params={"dry_activity_floor": .0071}, scenario=scen,
                 energy=[{"ea_kj_mol": 89.5, "rho_ref_cells_g": 1e6}])
    b = evaluate(spec, params={"dry_activity_floor": .0071}, scenario=scen)
    assert all(a[k] == b[k] for k in b)
    e = a["__energy__"][0]
    # warming: uptake rises, maintenance rises faster, N* falls
    assert e["power_change_pct"] > 0 and e["maintenance_change_pct"] > 0 and e["nstar_change_pct"] < 0


def test_extended_energy_design_is_block_compatible():
    spec = QUESTIONS["biochar"].series[0].levels[3]
    inps = inputs_for_spec(spec, design="joint")
    n, seed = 8, 123
    d, groups = len(inps), groups_for(inps)
    rows = design(inps, n, seed)
    sets = energy_settings(inps, n, seed, 0, len(rows))
    assert len(sets) == len(rows) and all(len(s) == (3 if k < n else 1) for k, s in enumerate(sets))
    ea_a = [s[0]["ea_kj_mol"] for s in sets[:n]]
    ea_b = [s[0]["ea_kj_mol"] for s in sets[n:2 * n]]
    assert ea_a != ea_b and all(69. <= x <= 110. for x in ea_a + ea_b)
    assert [s[1]["ea_kj_mol"] for s in sets[:n]] == ea_b                   # AB_Ea: Ea from B, density from A
    assert [s[1]["rho_ref_cells_g"] for s in sets[:n]] == [s[0]["rho_ref_cells_g"] for s in sets[:n]]
    fake = [{"__energy__": [{"power_w_m2": float(k)}] * len(s)} for k, s in enumerate(sets)]
    ext = extended_energy_rows(fake, n, d, groups)
    assert len(ext) == n * (d + len(energy_inputs()) + 2 + len(groups))
    assert [r["power_w_m2"] for r in ext[(d + 2) * n:(d + 3) * n]] == [float(k) for k in range(n)]


def test_porosity_change_keeps_reference_mass_for_population_change():
    from copy import deepcopy
    baseline = _sim([25.] * 14)
    intervened = deepcopy(baseline)
    intervened["parameters"]["porosity"] = 0.5
    # Identical areal flux and maintenance: only density per current gram changes.
    out = E.energy_outputs({"baseline": baseline, "intervened": intervened},
                           ea_kj_mol=89.5, rho_ref_cells_g=1e6, carrier_share=1.)
    assert out["nstar_change_pct"] == pytest.approx(0., abs=1e-12)
    assert out["nstar_density_change_pct"] == pytest.approx(20.)
    assert out["nstar_basal_reference_cells_g"] < out["nstar_basal_cells_g"]
