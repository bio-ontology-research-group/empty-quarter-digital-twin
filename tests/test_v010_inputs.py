"""v0.10: layer depth and evaporation demand as sampled inputs, the baseline porosity of relative treatments, the
overflow diagnostic, the Saltelli bookkeeping of dropped columns, and reproduction of the v0.8 and v0.9 values."""
from __future__ import annotations

import json
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

from eq_biodt.v03 import uq_weather as UW
from eq_biodt.v03 import weather as WX
from eq_biodt.v03.process import Parameters, State, overflow_mm, simulate
from eq_biodt.v03.questions import QUESTIONS, evaluate, excluded_params
from eq_biodt.v03.scenario import scale_evaporation
from eq_biodt.v03.uq import analyse, design, evaluate_rows, inputs_for_spec, level_of, task_seed
from eq_biodt.v03.uq_inputs import inputs_for, load_parameter_ranges

ROOT = Path(__file__).resolve().parents[1]
NEW = ("depth_m", "evaporation_demand_factor")
REFERENCE_NEW = {"depth_m": 0.1, "evaporation_demand_factor": 1.0}
VALUE_KEYS = ("h2_uptake_umol_m2", "co_uptake_umol_m2", "h2_uptake_contrast_umol_m2", "co_uptake_contrast_umol_m2",
              "final_water_mm", "active_days", "porosity")


def _pct(r):
    return 100 * r["h2_uptake_contrast_umol_m2"] / (r["h2_uptake_umol_m2"] - r["h2_uptake_contrast_umol_m2"])


def test_registry_entries_and_release_spaces():
    reg = load_parameter_ranges()
    d, f = reg["depth_m"], reg["evaporation_demand_factor"]
    assert (d["dist"], d["low"], d["value"], d["high"], d["status"], d["since"]) == (
        "loguniform", 0.02, 0.1, 0.2, "modeller_assumption", "0.10")
    assert (f["dist"], f["low"], f["value"], f["high"], f["status"], f["since"]) == (
        "triangular", 0.6, 1.0, 1.3, "modeller_assumption", "0.10")
    assert "window" in d["note"] and "FAO" in f["source"]["title"] + f["source"]["authors"] + f["source"]["page_or_table"]
    now = {i.name for i in inputs_for(())}
    assert set(NEW) <= now
    for rel in ("0.8", "0.9"):
        assert not set(NEW) & {i.name for i in inputs_for((), release=rel)}
    assert set(NEW) <= {i.name for i in UW.common_inputs()}
    assert not set(NEW) & {i.name for i in UW.common_inputs("0.9")}


@pytest.mark.parametrize("slug,series,li", [("rain-pattern", "rain-schedule", 2), ("mulch-shade", "mulch-only", 2),
                                             ("solar-park", "panel-cover", 2), ("hotter", "warmer-climate", 3),
                                             ("salty-water", "daily-irrigation", 1)])
def test_reference_depth_and_factor_reproduce_v09_rows(slug, series, li):
    """Rows of the v0.9 Saltelli design evaluated as in v0.9 and with depth 0.10 m and factor 1 added: identical."""
    spec = next(s for s in QUESTIONS[slug].series if s.id == series).levels[li]
    inps = inputs_for_spec(spec, release="0.9", design="joint")
    rows = design(inps, 4, task_seed(f"v010-test|{slug}|{li}"))[:12]
    old = evaluate_rows(spec, inps, rows, release="0.9")
    new = evaluate_rows(spec, inps, rows, fixed_params=REFERENCE_NEW)
    for a, b in zip(old, new):
        assert a["__refused__"] == b["__refused__"]
        for k in VALUE_KEYS:
            assert a[k] == b[k], (k, a[k], b[k])


def test_reference_depth_and_factor_reproduce_v09_weather_draws():
    spec = level_of("rain-pattern", series="rain-schedule", x="four")
    cin = UW.constant_inputs(spec)
    seed = task_seed("v09|weather|rain-pattern|rain-schedule|2")
    for d in UW.draws("weather", 0, 3, cin, seed, release="0.9"):
        win = WX.window("event", d["window_index"])
        a = UW.evaluate_draw(spec, d, win, release="0.9")
        b = UW.evaluate_draw(spec, {**d, "params": {**d["params"], **REFERENCE_NEW}}, win)
        for k in VALUE_KEYS:
            assert a[k] == b[k], (k, a[k], b[k])


def test_central_values_of_stored_process_design_reproduce():
    """Central evaluations (registry central values, now including depth 0.10 m and factor 1) equal the stored ones."""
    from reproducibility.v09.uq import central_params
    cp = central_params()
    assert cp["depth_m"] == 0.1 and cp["evaporation_demand_factor"] == 1.0
    checked = 0
    for slug in ("rain-pattern", "mulch-shade", "compaction", "biochar"):
        doc = json.loads((ROOT / "reviews/v09/uq/process" / f"{slug}.json").read_text())
        for s in doc["series"]:
            for lvl in s["levels"]:
                spec = next(x for x in QUESTIONS[slug].series if x.id == s["id"]).levels[lvl["level"]]
                cen = evaluate(spec, params=cp)
                for k, v in lvl["central"].items():
                    if isinstance(v, float) and cen.get(k) is not None:
                        assert cen[k] == pytest.approx(v, rel=1e-5, abs=1e-9), (slug, s["id"], lvl["level"], k)
                        checked += 1
    assert checked > 50


def test_release_08_central_values_unchanged():
    spec = level_of("rain-pattern", series="rain-schedule", x="four")
    a = evaluate(spec, release="0.8")
    b = evaluate(spec, params=REFERENCE_NEW)
    assert all(a[k] == b[k] for k in VALUE_KEYS)


def test_baseline_porosity_flows_through_relative_treatments():
    """Astra 4a.5: the treated porosity of vehicle passes and biochar is computed from the baseline, so the sampled
    baseline must reach both arms. Up to release 0.9 it was ignored (the same answer for every baseline)."""
    comp = level_of("compaction", series="offroad-passes", x=50.0)
    bio = level_of("biochar", series="biochar-dose", x=5.0)
    for spec in (comp, bio):
        assert "porosity" in spec.relative_params and "porosity" not in excluded_params(spec)
        assert "porosity" in excluded_params(spec, "0.9")
        old = [_pct(evaluate(spec, params={"porosity": p}, release="0.9")) for p in (0.35, 0.40, 0.50)]
        new = [_pct(evaluate(spec, params={"porosity": p})) for p in (0.35, 0.40, 0.50)]
        assert max(old) - min(old) < 1e-12
        assert len({round(x, 6) for x in new}) == 3
        assert new[1] == pytest.approx(old[1], rel=1e-12)     # the reference baseline 0.40 gives the v0.9 answer
    pc = [_pct(evaluate(comp, params={"porosity": p})) for p in (0.35, 0.40, 0.50)]
    assert pc == pytest.approx([-12.34, -1.49, 10.64], abs=0.02)        # the reviewer's values
    pb = [_pct(evaluate(bio, params={"porosity": p})) for p in (0.35, 0.40, 0.50)]
    assert pb == pytest.approx([-0.25, -2.26, -4.09], abs=0.02)
    # the treated porosity follows the baseline; the absolute clamp (porosity 0.30) does not
    r35, r50 = evaluate(comp, params={"porosity": 0.35}), evaluate(comp, params={"porosity": 0.5})
    assert r50["porosity"] - r35["porosity"] == pytest.approx(0.15, abs=1e-9)
    clamp = next(s for s in QUESTIONS["compaction"].series if s.id == "direct-porosity-v06").levels[0]
    assert "porosity" in excluded_params(clamp)
    assert evaluate(clamp, params={"porosity": 0.35})["porosity"] == 0.3
    assert {i.name for i in inputs_for_spec(comp)} >= {"porosity"}
    assert "porosity" not in {i.name for i in inputs_for_spec(comp, release="0.9")}
    assert "porosity" not in {i.name for i in inputs_for_spec(clamp)}


def test_overflow_of_thin_layer():
    spec = level_of("rain-pattern", series="rain-schedule", x="four")
    thin = evaluate(spec, params={"depth_m": 0.02, "porosity": 0.4})
    ref = evaluate(spec)
    assert ref["baseline_overflow_mm"] == 0.0 and ref["overflow_mm"] == 0.0
    # 12 mm into a layer holding 8 mm (2 cm x 0.4): 1.8 mm x 0.2 start + 12 mm - 8 mm leaves the layer on day 1
    assert thin["baseline_overflow_mm"] == pytest.approx(0.36 + 12 - 8, abs=1e-9)
    assert thin["overflow_mm"] == 0.0                                  # 3 mm showers fit
    p = Parameters(k_h2_s=.001, k_co_s=.001, depth_m=.02)
    sim = simulate(State(0.36), [{"water_mm": 12.0, "evaporation_mm": 1.0, "temp_c": 25.0}], p)
    row = sim["trajectory"][0]
    assert overflow_mm(sim) == pytest.approx(0.36 + 12 - 8)
    assert row["outflow_mm"] >= overflow_mm(sim) and abs(row["water_balance_residual_mm"]) < 1e-9


def test_evaporation_factor_reaches_both_arms_before_interventions():
    spec = level_of("mulch-shade", series="mulch-only", x=1.0)
    r = evaluate(spec, params={"evaporation_demand_factor": 1.3}, keep_twin_result=True)
    res = r["__twin__"]["result"]
    base = [f["evaporation_mm"] for f in res["baseline"]["forcing"]]
    treated = [f["evaporation_mm"] for f in res["intervened"]["forcing"]]
    assert base == pytest.approx([1.3] * 14)
    from eq_biodt.v03.composition import load_constants
    k = 1 - load_constants()["mulch_evap_reduction_frac"]["value"]
    assert treated == pytest.approx([1.3 * k] * 14)
    assert scale_evaporation([{"evaporation_mm": 2.0, "temp_c": 1.0}], 1.0) == [{"evaporation_mm": 2.0, "temp_c": 1.0}]
    # the real-weather spin-up carries the factor too
    win = WX.window("event", 0)
    p = Parameters(k_h2_s=.001, k_co_s=.001)
    b1, b2 = WX.build(win, None, p), WX.build(win, None, p, evaporation_factor=0.6)
    assert [f["evaporation_mm"] for f in b2["forcing"]] == pytest.approx([0.6 * f["evaporation_mm"] for f in b1["forcing"]])
    assert b2["initial"].water_mm >= b1["initial"].water_mm


def test_thin_layer_starts_at_reference_water_content():
    spec = level_of("rain-pattern", series="rain-schedule", x="single")
    r = evaluate(spec, params={"depth_m": 0.05}, keep_twin_result=True)
    assert r["__twin__"]["result"]["baseline"]["initial"]["water_mm"] == pytest.approx(0.9)


def test_dropped_columns_are_recorded():
    from eq_biodt.v03.uq import uniform_inputs
    inps = uniform_inputs(3, 0.0, 1.0)
    n = 64
    rows = design(inps, n, 7)
    outs = []
    for k, x in enumerate(rows):
        y = None if (k // n in (0, 3) and k % n < 2) else float(x[0] + x[1])     # 2 columns refused
        outs.append({"y": y, "__deduced__": []})
    res = analyse(inps, n, outs, ["y"], boot=0)["y"]
    assert res["mode"] == "variance" and res["conditional_on_valid_runs"]
    assert res["dropped_column_fraction"] == pytest.approx(2 / n)
    clean = analyse(inps, n, [{"y": float(x[0]), "__deduced__": []} for x in rows], ["y"], boot=0)["y"]
    assert clean["dropped_column_fraction"] == 0.0 and not clean["conditional_on_valid_runs"]


def test_replicate_seeds_differ():
    spec = level_of("rain-pattern", series="rain-schedule", x="four")
    cin = UW.constant_inputs(spec)
    a = UW.draws("weather", 0, 4, cin, 11)
    b = UW.draws("weather", 0, 4, cin, 11, rep=1)
    assert UW.common_seed("weather", 0) == task_seed("v09|weather|common")
    assert [d["window_index"] for d in a] != [d["window_index"] for d in b] or a[0]["params"] != b[0]["params"]
    assert np.isfinite(a[0]["params"]["depth_m"]) and 0.02 <= a[0]["params"]["depth_m"] <= 0.2


def test_vanishing_water_content_does_not_overflow():
    from eq_biodt.v03.process import PSI_OVERFLOW_MPA, activation, water_potential
    p = Parameters(k_h2_s=.001, k_co_s=.001, retention_b=6.0, dry_activity_floor=0.01)
    psi = water_potential(1e-300, p)
    assert psi == PSI_OVERFLOW_MPA
    assert activation(psi, p) == pytest.approx(0.01)
