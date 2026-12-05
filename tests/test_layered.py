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


def test_stage2_capacity_bound_and_one_layer_equivalence():
    from eq_biodt.v03.process import evaporation_loss
    p = replace(P, depth_m=0.02, porosity=0.4, air_dry_water_mm=1., evaporable_water_stage2_mm=10.)
    bounded = replace(p, evaporable_water_stage2_mm=7.)
    assert evaporation_loss(8., 2., p) == pytest.approx(evaporation_loss(8., 2., bounded))
    b = simulate(State(1.), FORCING, p)
    c = layered.simulate(0.05, FORCING, p, dz=[0.02])
    assert c["summary"]["h2_uptake_mol_m2"] == pytest.approx(b["summary"]["h2_uptake_mol_m2"], rel=1e-10)


def test_stage2_allocation_uses_evaporating_zone(monkeypatch):
    seen = []
    original = layered._evaporate
    def capture(water, demand, wc, residual):
        seen.append(wc)
        return original(water, demand, wc, residual)
    monkeypatch.setattr(layered, "_evaporate", capture)
    p = replace(P, depth_m=0.02, air_dry_water_mm=0., evaporable_water_stage2_mm=6., integration_steps_per_day=1)
    layered.simulate(0., [{"evaporation_mm": 1., "temp_c": 25.}], p, dz=[0.01]*15, evaporation_depth_m=0.145)
    assert len(seen) == 15
    assert sum(seen) == pytest.approx(6.)


def test_partial_cell_exposes_only_overlapping_water():
    p = replace(P, depth_m=.02, air_dry_water_mm=0., evaporable_water_stage2_mm=0.,
                drainage_fraction_day=0., integration_steps_per_day=1)
    r = layered.simulate([0., 0., .2], [{"evaporation_mm": 100., "temp_c": 25.}],
                         p, dz=[.01]*3, evaporation_depth_m=.025)
    assert r['trajectory'][0]['evaporation_mm'] == pytest.approx(1.)
    assert r['trajectory'][0]['water_mm'] == pytest.approx(1.)


@pytest.mark.parametrize('boundary', [.02, .03])
def test_wet_column_continuity_at_evaporation_boundary(boundary):
    p = replace(P, depth_m=.05, air_dry_water_mm=.5, evaporable_water_stage2_mm=5.)
    f = [{"water_mm": 12. if d == 0 else 0., "evaporation_mm": 8., "temp_c": 30.} for d in range(14)]
    results = [layered.simulate(.01, f, p, evaporation_depth_m=z)
               for z in (boundary - 1e-8, boundary, boundary + 1e-8)]
    for r in results:
        rain = sum(x['water_input_mm'] for x in r['trajectory'])
        loss = sum(x['evaporation_mm'] + x['outflow_mm'] for x in r['trajectory'])
        assert r['trajectory'][-1]['water_mm'] == pytest.approx(10. + rain - loss)
    for r in (results[0], results[2]):
        assert r['summary']['h2_uptake_mol_m2'] == pytest.approx(results[1]['summary']['h2_uptake_mol_m2'], rel=1e-3)
        assert sum(x['evaporation_mm'] for x in r['trajectory']) == pytest.approx(
            sum(x['evaporation_mm'] for x in results[1]['trajectory']), rel=1e-3)


def test_wet_column_small_depth_change_has_small_effect():
    p = Parameters(depth_m=.02, porosity=.4, evaporable_water_stage2_mm=5.,
                   air_dry_water_mm=.2, k_h2_s=1e-3, k_co_s=1e-3)
    f = [{"water_mm": 12. if d == 0 else 0., "evaporation_mm": 8., "temp_c": 30.} for d in range(14)]
    results = [layered.simulate(.01, f, replace(p, depth_m=z, air_dry_water_mm=10*z))
               for z in (.0200, .0201, .0250, .0300)]
    evaporation = [sum(x['evaporation_mm'] for x in r['trajectory']) for r in results]
    assert evaporation[1] == pytest.approx(evaporation[0], rel=.01)
    assert results[1]['summary']['h2_uptake_mol_m2'] == pytest.approx(
        results[0]['summary']['h2_uptake_mol_m2'], rel=.01)
    assert evaporation == sorted(evaporation)
    assert results[1]['dz_m'][2] == pytest.approx(.0001)
    # The split grid carries a nonuniform spun-up state into the next simulation.
    continued = layered.simulate(results[1]['final_theta'], f, replace(p, depth_m=.0201), dz=results[1]['dz_m'])
    assert continued['dz_m'] == results[1]['dz_m']
