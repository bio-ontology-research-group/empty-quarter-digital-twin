"""v0.9 D1: scenario settings as sampled inputs; the v0.8 reference scenario is the special case."""
import json
from dataclasses import replace

import numpy as np
import pytest

from eq_biodt.v03 import scenario as sc
from eq_biodt.v03.process import Parameters
from eq_biodt.v03.questions import DEFAULT_FORCING, QUESTIONS, evaluate
from eq_biodt.v03.uq import _icdf, design, inputs_for_spec, level_of

P = Parameters(k_h2_s=.001, k_co_s=.001)


def test_registry_statuses_and_sources():
    reg = sc.load_scenario_ranges()
    assert {"temp_c", "evaporation_mm", "psi_air_dry_mpa", "surface_pressure_hpa", "event_mm"} <= set(reg)
    for e in reg.values():
        assert e["status"] in sc.SCENARIO_STATUSES and e["status"] != "modeller_assumption"
        assert e["reference_value"] == sc.REFERENCE[e["id"]]
    assert reg["event_mm"]["occurrence"]["fraction_of_site_days_ge_12mm"] > 0


def test_reference_scenario_reproduces_v08_forcing_and_state():
    s = sc.build(None, P)
    assert s["forcing"] == DEFAULT_FORCING
    assert s["initial"].water_mm == 1.8 and s["params"] == P
    s2 = sc.build(dict(sc.REFERENCE), P)
    assert s2["forcing"] == DEFAULT_FORCING and s2["params"] == P
    assert s2["initial"].water_mm == 1.8          # reference keeps the v0.8 fixed water


def test_kelvin_initial_water_uses_the_runs_retention_curve():
    w1 = sc.equilibrium_water_mm(-227., P)
    w2 = sc.equilibrium_water_mm(-227., replace(P, retention_b=6.))
    assert 0 < w1 < 40 and w2 != w1
    theta = w1 / 100.
    assert P.psi_entry_mpa * (theta / P.porosity) ** (-P.retention_b) == pytest.approx(-227.)


def test_gas_scaling_by_pressure_and_temperature():
    p = sc.build({"surface_pressure_hpa": sc.P_REF_HPA, "temp_c": 25.}, P)["params"]
    assert p.h2_mol_m3 == pytest.approx(P.h2_mol_m3) and p.co_mol_m3 == pytest.approx(P.co_mol_m3)
    p = sc.build({"surface_pressure_hpa": 920., "temp_c": 35.}, P)["params"]
    assert p.h2_mol_m3 == pytest.approx(P.h2_mol_m3 * 920. / sc.P_REF_HPA * 298.15 / 308.15)


def test_empirical_icdf_between_p05_and_p95():
    inp = sc.scenario_inputs()["temp_c"]
    u = np.array([0., .5, 1. - 1e-12])
    x = _icdf(u, inp)
    q = sc.load_scenario_ranges()["temp_c"]["quantiles"]
    assert x[0] == pytest.approx(q["p05"]) and x[1] == pytest.approx(q["p50"]) and x[2] == pytest.approx(q["p95"])


def test_v08_input_space_and_design_are_unchanged():
    spec = level_of("rain-pattern", x="single")
    v08 = inputs_for_spec(spec, release="0.8")
    assert len(v08) == 13 and all(i.kind == "parameter" for i in v08)
    assert design(v08, 8, 1).shape == (8 * 18, 13)
    joint = inputs_for_spec(spec, design="joint")
    assert {i.name for i in joint if i.kind == "scenario"} >= {"temp_c", "psi_air_dry_mpa", "surface_pressure_hpa"}


def test_evaluate_with_scenario_runs_and_event_rescales_schedules():
    spec = level_of("rain-pattern", x="four")
    base = evaluate(spec, params={"dry_activity_floor": .007})
    hot = evaluate(spec, params={"dry_activity_floor": .007},
                   scenario={"temp_c": 38., "psi_air_dry_mpa": -150., "surface_pressure_hpa": 950., "event_mm": 6.})
    assert base["__refused__"] is None and hot["__refused__"] is None
    assert hot["h2_uptake_umol_m2"] != base["h2_uptake_umol_m2"]
    t = evaluate(spec, scenario={"event_mm": 6.}, keep_twin_result=True)["__twin__"]
    w = [f["water_mm"] for f in t["result"]["intervened"]["forcing"]]
    assert sum(w) == pytest.approx(6.)


def test_strata_split_at_registry_medians_and_wording():
    import sys
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from reproducibility.v09.uq import strata_masks, summarise
    spec = level_of("rain-pattern", x="four")
    inps = inputs_for_spec(spec, design="joint")
    rows = design(inps, 64, 3)[:128]
    m = strata_masks(inps, rows)
    assert {"hot_fast", "mild_slow", "dry_start", "wet_start", "small_event", "large_event"} <= set(m)
    assert not (m["hot_fast"] & m["mild_slow"]).any()
    assert (m["dry_start"] ^ m["wet_start"]).all()
    s = summarise([-1.0] * 96 + [1.0] * 4)
    assert s["determined"] and s["direction"] == "decrease" and s["frac_neg"] == 0.96
    assert not summarise([-1.0] * 90 + [1.0] * 10)["determined"]
