"""Layered soil column (src/eq_biodt/v03/layered.py): limits and balances."""
from dataclasses import replace

import pytest

from eq_biodt.v03 import layered
from eq_biodt.v03.process import Parameters, State, deposition_flux, simulate

P = Parameters(k_h2_s=1e-3, k_co_s=1e-3, depth_m=0.1, dry_activity_floor=0.007, evaporable_water_stage2_mm=4.5,
               air_dry_water_mm=1.2, high_temp_h2_c=45.0, high_temp_co_c=45.0)
HOURS = [18 + 14 * (1 - abs(h - 14) / 14) for h in range(24)]
FORCING = [{"water_mm": w, "evaporation_mm": 5.0, "temp_c": sum(HOURS) / 24, "temp_profile_c": HOURS}
           for w in (12.0, 0, 0, 3.0, 0, 0, 0, 60.0, 0, 0, 0, 0, 0, 0)]


def test_one_layer_reproduces_the_bucket():
    theta0 = P.air_dry_water_mm / (1000 * P.depth_m)
    b = simulate(State(P.air_dry_water_mm), FORCING, P)
    c = layered.simulate(theta0, FORCING, P, dz=[P.depth_m])
    for rb, rc in zip(b["trajectory"], c["trajectory"]):
        assert rc["gas"]["h2_mol_m2_s"] == pytest.approx(rb["gas"]["h2_mol_m2_s"], rel=1e-10)
        assert rc["gas"]["co_mol_m2_s"] == pytest.approx(rb["gas"]["co_mol_m2_s"], rel=1e-10)
        assert rc["water_mm"] == pytest.approx(rb["water_mm"], rel=1e-10, abs=1e-12)
        assert rc["outflow_mm"] == pytest.approx(rb["outflow_mm"], rel=1e-10, abs=1e-12)


def test_stack_of_equal_layers_is_one_layer():
    d, k = 2e-5, 3e-4
    one = deposition_flux(1.0, d, k, 0.3)
    assert layered.stack_flux(1.0, [d] * 30, [k] * 30, [0.01] * 30) == pytest.approx(one, rel=1e-12)
    assert layered.stack_flux(1.0, [d, 0.0, d], [k] * 3, [0.1] * 3) == pytest.approx(deposition_flux(1.0, d, k, 0.1))
    inert = layered.stack_flux(1.0, [d, d], [0.0, k], [0.1, 0.1])       # an inert layer is a series resistance
    below = deposition_flux(1.0, d, k, 0.1)
    assert inert == pytest.approx(1 / (0.1 / d + 1 / below))


def test_water_balance_and_wetting_front():
    theta0 = P.air_dry_water_mm / (1000 * P.depth_m)
    dz = layered.grid()
    start = sum(1000 * h * theta0 for h in dz)
    r = layered.simulate(theta0, FORCING, P)
    rows = r["trajectory"]
    rain = sum(x["water_input_mm"] for x in rows)
    lost = sum(x["outflow_mm"] + x["evaporation_mm"] for x in rows)
    assert rows[-1]["water_mm"] == pytest.approx(start + rain - lost, rel=1e-9)
    assert 0 < rows[0]["wetted_depth_m"] < rows[7]["wetted_depth_m"] <= sum(dz) + 1e-9
    assert rows[0]["wetted_depth_m"] >= 12.0 / (1000 * P.porosity) - 1e-9   # at least the saturated depth of the event
    assert all(0 <= t <= P.porosity + 1e-12 for t in r["final_theta"])


def test_small_shower_stays_near_the_surface():
    theta0 = P.air_dry_water_mm / (1000 * P.depth_m)
    f = [{"water_mm": w, "evaporation_mm": 0.0, "temp_c": 25.0} for w in (3.0, 0, 0)]
    r = layered.simulate(theta0, f, replace(P, depth_m=0.1))
    assert r["trajectory"][-1]["wetted_depth_m"] <= 0.05
    assert r["summary"]["outflow_mm"] == 0.0


def test_salt_is_refused():
    with pytest.raises(ValueError):
        layered.simulate(0.01, [{"water_mm": 1.0, "nacl_mol_l": 0.1, "evaporation_mm": 1.0, "temp_c": 25.0}], P)
