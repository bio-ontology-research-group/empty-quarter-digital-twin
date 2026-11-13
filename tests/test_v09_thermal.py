"""v0.9 D10: Sharpe-Schoolfield high-temperature inactivation of H2 and CO uptake."""
import json
from dataclasses import replace
from pathlib import Path

import pytest

from eq_biodt.v03.process import Parameters, State, gas_exchange, inactivation, simulate
from eq_biodt.v03.uq_inputs import inputs_for, load_parameter_ranges

ROOT = Path(__file__).resolve().parents[1]
P = Parameters(k_h2_s=.001, k_co_s=.001)


def test_unset_inactivation_reproduces_monotone_q10():
    for t in (5., 25., 41.6, 50.):
        g = gas_exchange(.05, t, P)
        g_far = gas_exchange(.05, t, replace(P, high_temp_h2_c=99.9, high_temp_co_c=99.9, deactivation_h2_kj_mol=5000.,
                                              deactivation_co_kj_mol=5000.))
        assert g_far["h2_mol_m2_s"] == pytest.approx(g["h2_mol_m2_s"], rel=1e-12)
    f = [{"water_mm": 12. if d == 0 else 0., "evaporation_mm": 1., "temp_c": 30.} for d in range(14)]
    assert simulate(State(1.8), f, P)["summary"] == simulate(State(1.8), f, replace(P, high_temp_h2_c=None))["summary"]


def test_inactivation_halves_rate_at_th_and_gives_an_optimum():
    assert inactivation(40., 40., 450.) == pytest.approx(.5)
    assert inactivation(20., None, 450.) == 1.
    p = replace(P, high_temp_h2_c=38., high_temp_co_c=38.)
    k = [gas_exchange(.05, t, p)["h2_mol_m2_s"] for t in (20., 30., 36., 45., 50.)]
    assert k[2] > k[0] and k[4] < k[2]                       # rises, then collapses
    # CO uses its own T_h
    q = replace(P, high_temp_co_c=30.)
    assert gas_exchange(.05, 45., q)["co_mol_m2_s"] < gas_exchange(.05, 45., P)["co_mol_m2_s"]
    assert gas_exchange(.05, 45., q)["h2_mol_m2_s"] == gas_exchange(.05, 45., P)["h2_mol_m2_s"]


def test_registry_d10_entries_and_release_ranges():
    r = load_parameter_ranges()
    assert (r["q10"]["low"], r["q10"]["high"]) == (1.3, 2.4)
    for g in ("h2", "co"):
        e = r[f"high_temp_{g}_c"]
        assert (e["dist"], e["status"]) == ("triangular", "derived_from_companion_predictions")
        assert e["previous_range"] == {"dist": "uniform", "low": 35., "value": 47.5, "high": 60., "status": "modeller_assumption"}
        assert r[f"high_temp_{g}_c"]["reference_value"] is None and r[f"high_temp_{g}_c"]["since"] == "0.9"
    q08 = next(i for i in inputs_for(release="0.8") if i.name == "q10")
    assert (q08.low, q08.high, q08.status) == (1.0, 2.0, "modeller_assumption")
    assert not any(i.name.startswith(("high_temp", "deactivation")) for i in inputs_for(release="0.8"))


def test_deactivation_range_is_the_fitted_iqr():
    fit = json.loads((ROOT / "reviews/v09/thermal_fit.json").read_text())["summary"]
    r = load_parameter_ranges()
    for g in ("h2", "co"):
        s = fit[g]["dhd_kj_mol"]
        assert r[f"deactivation_{g}_kj_mol"]["low"] == pytest.approx(s["q25"], abs=.1)
        assert r[f"deactivation_{g}_kj_mol"]["high"] == pytest.approx(s["q75"], abs=.1)
        assert fit[g]["dhd_kj_mol"]["n"] == 9
