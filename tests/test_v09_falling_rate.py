"""v0.9 D8: two-stage (falling-rate) soil evaporation, FAO-56 chapter 7.

E = E_demand * K_r with K_r = 1 while the evaporable water W_e = W - W_res >= W_c and K_r = W_e / W_c below it;
integrated analytically within each step. W_c = 0 and W_res = 0 reproduce the v0.8 loss term exactly."""
from dataclasses import replace

import pytest

from eq_biodt.v03.process import Parameters, State, evaporation_loss, simulate
from eq_biodt.v03.uq_inputs import load_parameter_ranges

P = Parameters(k_h2_s=.001, k_co_s=.001)


def _dry(evap=8., days=14, rain=12.):
    return [{"water_mm": rain if d == 0 else 0., "evaporation_mm": evap, "temp_c": 30.} for d in range(days)]


def test_zero_stage2_reproduces_v08_loss():
    for w, e in ((5., .1), (.05, .1), (0., .3), (3., 3.)):
        assert evaporation_loss(w, e, P) == min(e, w)


def test_stage1_then_exponential_stage2():
    p = replace(P, evaporable_water_stage2_mm=4.)
    assert evaporation_loss(10., 1., p) == pytest.approx(1.)                  # stage 1, full demand
    import math
    assert evaporation_loss(4., 1., p) == pytest.approx(4. * (1 - math.exp(-1 / 4)))
    # switch inside the step: 1 mm at full rate, then exponential decay for the rest
    got = evaporation_loss(5., 3., p)
    assert got == pytest.approx(1. + 4. * (1 - math.exp(-2. / 4.)))


def test_air_dry_water_is_never_evaporated():
    p = replace(P, air_dry_water_mm=1.9, evaporable_water_stage2_mm=4.)
    r = simulate(State(1.9), _dry(), p)
    assert min(row["water_mm"] for row in r["trajectory"]) >= 1.9 - 1e-12
    assert evaporation_loss(1.9, 5., p) == 0.
    p0 = replace(P, air_dry_water_mm=1.9)
    assert min(row["water_mm"] for row in simulate(State(1.9), _dry(), p0)["trajectory"]) >= 1.9 - 1e-12


def test_result_does_not_depend_on_step_size_without_drainage():
    p = replace(P, evaporable_water_stage2_mm=5., air_dry_water_mm=1., field_capacity_fraction=1.)
    f = _dry(rain=10.)
    w = [simulate(State(1.), f, replace(p, integration_steps_per_day=n))["summary"]["final_water_mm"] for n in (4, 96, 384)]
    assert w[0] == pytest.approx(w[1], rel=1e-9) and w[1] == pytest.approx(w[2], rel=1e-9)


def test_falling_rate_keeps_the_soil_wet_longer():
    fast = simulate(State(1.8), _dry(), P)
    slow = simulate(State(1.8), _dry(), replace(P, evaporable_water_stage2_mm=6.))
    assert slow["trajectory"][3]["water_mm"] > fast["trajectory"][3]["water_mm"]
    assert slow["summary"]["h2_uptake_mol_m2"] > fast["summary"]["h2_uptake_mol_m2"]


def test_registry_entry_from_fao56_table19():
    e = load_parameter_ranges()["evaporable_water_stage2_mm"]
    assert e["since"] == "0.9" and e["reference_value"] == 0. and e["status"] == "verified_in_source"
    assert (e["low"], e["high"]) == (0., 10.) and "Table 19" in e["source"]["page_or_table"]
