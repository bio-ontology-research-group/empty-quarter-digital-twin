"""v0.9 real-weather design, part B: hourly temperature in the process model and in the energy budget."""
import hashlib
import json
from dataclasses import replace
from math import sin, pi

import pytest

from eq_biodt.v03 import energy as E
from eq_biodt.v03.interventions import shift_profile
from eq_biodt.v03.process import Parameters, State, gas_exchange, simulate, temperature_domain

P = Parameters(k_h2_s=.001, k_co_s=.001)
PT = replace(P, high_temp_h2_c=44.7, high_temp_co_c=45.1)


def _digest(sim):
    return hashlib.sha256(json.dumps([sim["trajectory"], sim["summary"]], sort_keys=True).encode()).hexdigest()


def test_results_without_a_profile_are_bit_identical_to_the_previous_release():
    """Digests of whole trajectories computed with the process model before the hourly profile was added."""
    ref = [{"water_mm": 12. if d == 0 else 0., "nacl_mol_l": 0., "evaporation_mm": 1., "temp_c": 25.} for d in range(14)]
    sim = simulate(State(1.8), ref, P)
    assert repr(sim["summary"]["h2_uptake_mol_m2"]) == "0.0011023333247692896"
    assert _digest(sim) == "16c9578103092e37198a9ed18e9c039b546fee601674b8922db7c618436b6ee3"
    f = [{"water_mm": 7.3 if d in (0, 5) else 0., "nacl_mol_l": 0.01 if d == 0 else 0., "evaporation_mm": 4.2 + .1 * d,
          "temp_c": 31.5 + d} for d in range(14)]
    p = replace(P, high_temp_h2_c=44.7, high_temp_co_c=45.1, dry_activity_floor=.0071, evaporable_water_stage2_mm=4.5,
                air_dry_water_mm=1.1, q10=1.8)
    sim = simulate(State(2.5), f, p)
    assert repr(sim["summary"]["h2_uptake_mol_m2"]) == "0.0004564303238224185"
    assert _digest(sim) == "f6def0a89875252e5c24c47e1f232d35ea2d86ff1d2ae0d3174946956e144a18"


def _forcing(profile=None, temp=30., days=5):
    f = [{"water_mm": 10. if d == 0 else 0., "evaporation_mm": 2., "temp_c": temp} for d in range(days)]
    if profile is not None:
        for x in f:
            x["temp_profile_c"] = list(profile)
    return f


def test_constant_profile_equals_the_daily_value():
    a = simulate(State(1.8), _forcing(), PT)
    for n in (1, 24, 96):
        b = simulate(State(1.8), _forcing([30.] * n), PT)
        assert b["summary"] == a["summary"]
        assert [r["gas"] for r in b["trajectory"]] == [r["gas"] for r in a["trajectory"]]


def test_profile_with_the_same_mean_lowers_uptake_when_the_peak_crosses_th():
    amp = 18.                                              # mean 38 C, peak 56 C: above T_h = 44.7 C for hours
    prof = [38. + amp * sin(2 * pi * (h - 9) / 24) for h in range(24)]
    assert sum(prof) / 24 == pytest.approx(38.)
    flat = simulate(State(1.8), _forcing(temp=38.), PT)["summary"]["h2_uptake_mol_m2"]
    wavy = simulate(State(1.8), _forcing(prof, temp=38.), PT)["summary"]["h2_uptake_mol_m2"]
    assert wavy < flat
    # without inactivation the convex Q10 response gains from the same amplitude (inside the 0-50 C domain)
    small = [30. + 10. * sin(2 * pi * (h - 9) / 24) for h in range(24)]
    assert simulate(State(1.8), _forcing(small), P)["summary"]["h2_uptake_mol_m2"] > \
        simulate(State(1.8), _forcing(), P)["summary"]["h2_uptake_mol_m2"]


def test_substeps_use_the_profile_value_of_their_hour():
    p4 = replace(PT, integration_steps_per_day=4)
    f = [{"water_mm": 0., "evaporation_mm": 0., "temp_c": 30., "temp_profile_c": [10., 50.]}]
    got = simulate(State(8.), f, p4)["trajectory"][0]["gas"]["h2_mol_m2_s"]
    want = (2 * gas_exchange(8. / 100, 10., p4)["h2_mol_m2_s"] + 2 * gas_exchange(8. / 100, 50., p4)["h2_mol_m2_s"]) / 4
    assert got == pytest.approx(want, rel=1e-12)


def test_temperature_domain_and_profile_validation():
    assert temperature_domain(P) == (0., 50.) and temperature_domain(PT) == (0., 70.)
    assert temperature_domain(replace(P, high_temp_h2_c=40.)) == (0., 50.)      # both gases must be set
    with pytest.raises(ValueError):
        gas_exchange(.05, 60., P)
    assert gas_exchange(.05, 60., PT)["h2_mol_m2_s"] > 0
    for bad in (70.1, -0.1):
        with pytest.raises(ValueError):
            gas_exchange(.05, bad, PT)
    with pytest.raises(ValueError):
        simulate(State(1.8), _forcing([30.] * 23), PT)                        # 23 does not divide 96 substeps
    with pytest.raises(ValueError):
        simulate(State(1.8), _forcing([30.] * 23 + [70.5]), PT)
    with pytest.raises(ValueError):
        simulate(State(1.8), _forcing([30.] * 23 + [-1.]), PT)                # nothing is clamped below 0 C
    with pytest.raises(ValueError):
        simulate(State(1.8), _forcing([30.] * 23 + [55.]), P)                 # 0-50 C without inactivation
    with pytest.raises(ValueError):
        simulate(State(1.8), _forcing([30.] * 23 + [float("nan")]), PT)
    assert simulate(State(1.8), _forcing(temp=60.), PT)["summary"]["h2_uptake_mol_m2"] is not None


def test_maintenance_is_the_mean_of_arrhenius_over_the_profile():
    prof = [30. + 15. * sin(2 * pi * (h - 9) / 24) for h in range(24)]
    f = _forcing(prof, temp=30., days=3)
    a = E.arm_energy(simulate(State(1.8), f, PT), ea_kj_mol=89.5)
    flat = E.arm_energy(simulate(State(1.8), _forcing(temp=30., days=3), PT), ea_kj_mol=89.5)
    for t in ("culture", "basal"):
        want = sum(E.maintenance_power(v, t, 89.5) for v in prof) / 24
        assert a["mean_maintenance_w_cell"][t] == pytest.approx(want, rel=1e-12)
        assert flat["mean_maintenance_w_cell"][t] == pytest.approx(E.maintenance_power(30., t, 89.5), rel=1e-12)
        assert a["mean_maintenance_w_cell"][t] > flat["mean_maintenance_w_cell"][t]       # Jensen: Arrhenius is convex
    assert a["dg_h2_mean_j_mol"] == flat["dg_h2_mean_j_mol"]                             # Gibbs energies: daily mean


def test_shift_profile_steps_and_floor():
    assert shift_profile([10., 20.], 15., 19.) == [14., 24.]
    assert shift_profile([2., 20.], 11., 6.) == [0., 15.]                    # cooling keeps the floor at 0 C
