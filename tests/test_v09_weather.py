"""v0.9 real-weather design, part C: weather library, windows, spin-up, interventions on real forcing and the
quasi-Monte-Carlo designs."""
import gzip
import hashlib
import json
from dataclasses import replace
from math import sin, pi
from pathlib import Path

import numpy as np
import pytest

from eq_biodt.v03 import uq_weather as UW
from eq_biodt.v03 import weather as W
from eq_biodt.v03.composition import load_constants
from eq_biodt.v03.process import Parameters, State, simulate
from eq_biodt.v03.questions import QUESTIONS, evaluate
from eq_biodt.v03.scenario import equilibrium_water_mm

ROOT = Path(__file__).resolve().parents[1]
P = Parameters(k_h2_s=.001, k_co_s=.001)
PT = replace(P, high_temp_h2_c=44.7, high_temp_co_c=45.1)
REG = load_constants()


# ---------------------------------------------------------------- C: library and windows

def test_window_rules_on_synthetic_rain():
    rain = np.zeros(60)
    rain[[3, 20, 21, 50]] = [5., 2.34, 2.33, 9.]
    assert W.event_window_starts(rain).tolist() == [20]            # day 3 lacks the spin-up, day 50 the 14 days, 2.33 < 2.34
    rain2 = np.zeros(60)
    rain2[30] = .1
    c = W.dry_window_candidates(rain2)
    assert c.min() == 14 and 16 in c and 17 not in c and 30 not in c and 31 in c and c.max() == 46
    assert W.pick_evenly(np.arange(100), 4).tolist() == [12, 37, 62, 87]
    assert W.pick_evenly(np.arange(3), 8).tolist() == [0, 1, 2]
    assert [W.season_of(m) for m in (12, 1, 3, 6, 9, 11)] == ["DJF", "DJF", "MAM", "JJA", "SON", "SON"]


def test_library_matches_its_provenance_and_a_source_file():
    lib = W.load_library()
    prov = json.loads((W.LIBRARY_PATH.parent / "weather_library.provenance.json").read_text())
    assert prov["npz_sha256"] == lib["sha256"]
    assert (len(lib["sites"]), len(lib["dates"])) == (prov["sites"], prov["days"]) == (66, 1461)
    assert W.count("event") == prov["counts"]["event_windows"] and W.count("dry") == prov["counts"]["dry_windows"]
    assert W.count("year") == prov["counts"]["site_years"] == 264
    assert not np.isnan(lib["soil"]).any() and prov["missing"]["site_days_incomplete"] == 0
    assert prov["temperature"]["site_days_any_hour_below_0"] == int((lib["soil"].min(axis=2) < 0).sum()) == 0
    # one site against the raw download (parsed as data)
    s = lib["sites"].index("7")
    src = ROOT / "data/external/openmeteo_sites/site_7.json.gz"
    assert prov["source"]["files"]["site_7.json.gz"]["sha256"] == hashlib.sha256(src.read_bytes()).hexdigest()
    r = json.loads(gzip.open(src).read())["response"]
    d = 400
    assert str(lib["dates"][d]) == r["daily"]["time"][d]
    assert lib["soil"][s, d].tolist() == pytest.approx(r["hourly"]["soil_temperature_0_to_7cm"][24 * d:24 * d + 24], abs=1e-9)
    assert lib["rain"][s].tolist() == pytest.approx(r["daily"]["precipitation_sum"], abs=1e-9)
    assert lib["et0"][s].tolist() == pytest.approx(r["daily"]["et0_fao_evapotranspiration"], abs=1e-9)


def test_event_and_dry_windows_follow_the_rules():
    lib = W.load_library()
    for i in (0, 123, W.count("event") - 1):
        w = W.window("event", i)
        s, d = (int(v) for v in lib["event"][i])
        assert len(w["forcing"]) == 14 and len(w["spinup"]) == 14
        assert w["forcing"][0]["water_mm"] >= W.EVENT_THRESHOLD_MM == 2.34
        assert [f["water_mm"] for f in w["forcing"]] == lib["rain"][s, d:d + 14].tolist()
        assert [f["water_mm"] for f in w["spinup"]] == lib["rain"][s, d - 14:d].tolist()
        assert all(len(f["temp_profile_c"]) == 24 and f["temp_c"] == pytest.approx(sum(f["temp_profile_c"]) / 24) for f in w["forcing"])
        assert w["attributes"]["event_mm"] == w["forcing"][0]["water_mm"]
    every = sum(len(W.event_window_starts(lib["rain"][s])) for s in range(66))
    assert every == W.count("event")
    for i in (0, 1000, W.count("dry") - 1):
        w = W.window("dry", i)
        assert max(f["water_mm"] for f in w["forcing"]) < W.DRY_THRESHOLD_MM
    per = {}
    for s, d in lib["dry"]:
        per[(int(s), (int(lib["month"][d]) % 12) // 3)] = per.get((int(s), (int(lib["month"][d]) % 12) // 3), 0) + 1
    assert len(per) == 66 * 4 and set(per.values()) == {W.DRY_PER_SITE_SEASON}
    y = W.window("year", 5)
    assert len(y["forcing"]) in (365, 366) and y["spinup"] == [] and y["attributes"]["season"] == "year"
    st = W.strata("event")
    assert (st["hot"] ^ st["mild"]).all() and (st["small_event"] ^ st["large_event"]).all()
    assert sum(st[f"season_{s}"].sum() for s in ("djf", "mam", "jja", "son")) == W.count("event")
    assert (st["soil_above_50"] ^ st["soil_below_50"]).all()


def _synthetic_window():
    """14 days with rain on days 0, 3 and 9 and a daily temperature wave; spin-up with rain on its day 12."""
    def day(rain, base):
        prof = [base + 12. * sin(2 * pi * (h - 9) / 24) for h in range(24)]
        return {"water_mm": rain, "nacl_mol_l": 0., "evaporation_mm": 6., "temp_c": sum(prof) / 24, "temp_profile_c": prof}
    forcing = [day({0: 8., 3: 4., 9: 1.5}.get(d, 0.), 30. + .5 * d) for d in range(14)]
    spin = [day(5. if d == 12 else 0., 29.) for d in range(14)]
    return {"kind": "event", "id": "event:test:0", "forcing": forcing, "spinup": spin, "attributes": {}}


def test_spin_up_sets_the_initial_state():
    win = _synthetic_window()
    p = replace(PT, evaporable_water_stage2_mm=4.5)
    scen = {"psi_air_dry_mpa": -120., "surface_pressure_hpa": 950.}
    b = W.build(win, scen, p)
    dry = equilibrium_water_mm(-120., p)
    assert b["params"].air_dry_water_mm == dry and b["air_dry_water_mm"] == dry
    end = simulate(State(dry, 0.), win["spinup"], b["params"])["summary"]["final_water_mm"]
    assert b["initial"].water_mm == end > dry                       # rain two days before the event is still in the layer
    nospin = W.build({**win, "spinup": []}, scen, p)
    assert nospin["initial"].water_mm == dry
    assert b["event_mm"] == 8. and b["window"] == "event:test:0"
    assert b["params"].h2_mol_m3 == pytest.approx(P.h2_mol_m3 * (950. / 996.2) * (298.15 / (b["temp_c"] + 273.15)), rel=1e-3)
    # a spin-up outside the temperature domain refuses the run
    hot = {**win, "spinup": [{**f, "temp_profile_c": [75.] * 24} for f in win["spinup"]]}
    spec = QUESTIONS["cloud-seeding"].series[0].levels[2]
    assert evaluate(spec, params={"high_temp_h2_c": 44.7, "high_temp_co_c": 45.1}, scenario=scen, window=hot)["__refused__"]


def _arms(slug, sid, li, constants=None, params=None, abstains=False, real_baseline=True):
    spec = next(s for s in QUESTIONS[slug].series if s.id == sid).levels[li]
    win = _synthetic_window()
    r = evaluate(spec, constants=constants, params={"high_temp_h2_c": 44.7, "high_temp_co_c": 45.1, **(params or {})},
                 scenario={"psi_air_dry_mpa": -120., "surface_pressure_hpa": 950.}, window=win, keep_twin_result=True)
    assert (r["__refused__"] is not None) == abstains, r["__refused__"]
    res = r["__twin__"]["result"]
    if real_baseline:
        assert res["baseline"]["forcing"] == win["forcing"]         # the baseline arm is the real window
    assert res["baseline"]["initial"] == res["intervened"]["initial"]
    return win["forcing"], res["intervened"]["forcing"], res, r


def _c(cid, end="value"):
    return float(REG[cid][end])


@pytest.mark.parametrize("end,factor", [("value", 1.05), ("low", 1.0), ("high", 1.15)])
def test_cloud_seeding_multiplies_every_rain_day(end, factor):
    assert 1 + _c("cloud_seeding_rain_increase_frac", end) == pytest.approx(factor)
    base, iv, _, _ = _arms("cloud-seeding", "seeding-intensity", 2, {"cloud_seeding_rain_increase_frac": _c("cloud_seeding_rain_increase_frac", end)})
    assert [f["water_mm"] for f in iv] == pytest.approx([f["water_mm"] * factor for f in base])
    assert [f["temp_profile_c"] for f in iv] == [f["temp_profile_c"] for f in base]
    assert sum(f["water_mm"] > 0 for f in iv) == 3


def test_warming_shifts_the_whole_hourly_profile_and_scales_et0():
    base, iv, _, _ = _arms("hotter", "warmer-climate", 3)
    step = _c("soil_temp_per_air_temp_warming") * 4
    for b, i in zip(base, iv):
        assert i["temp_profile_c"] == pytest.approx([v + step for v in b["temp_profile_c"]])
        assert i["temp_c"] == pytest.approx(b["temp_c"] + step)
        assert i["evaporation_mm"] == pytest.approx(b["evaporation_mm"] * (1 + _c("evap_scaling_per_c") * 4))
        assert i["water_mm"] == b["water_mm"]
    base, iv, _, _ = _arms("hotter", "warmer-soil-only", 4)                  # +10 C soil at unchanged demand
    for b, i in zip(base, iv):
        assert i["temp_profile_c"] == pytest.approx([v + 10. for v in b["temp_profile_c"]])
        assert i["evaporation_mm"] == b["evaporation_mm"] and i["water_mm"] == b["water_mm"]


def test_shade_and_panel_cover_lower_every_hour_by_the_cooling_step():
    base, iv, _, _ = _arms("mulch-shade", "shade-only", 2)
    for b, i in zip(base, iv):
        assert i["temp_profile_c"] == pytest.approx([v - _c("shade_net_soil_temp_reduction_c") for v in b["temp_profile_c"]])
        assert i["evaporation_mm"] == b["evaporation_mm"] and i["water_mm"] == b["water_mm"]
    base, iv, _, _ = _arms("solar-park", "panel-cover", 2)
    wash = {d for d in range(14) if (d + 1) % int(round(_c("panel_wash_interval_days"))) == 0}
    for d, (b, i) in enumerate(zip(base, iv)):
        assert i["temp_profile_c"] == pytest.approx([v - _c("solar_panel_soil_temp_reduction_c") for v in b["temp_profile_c"]])
        assert i["evaporation_mm"] == pytest.approx(b["evaporation_mm"] * (1 - _c("solar_panel_evap_reduction_frac")))
        assert i["water_mm"] == pytest.approx(b["water_mm"] + (_c("panel_wash_l_m2_per_wash") if d in wash else 0.))


def test_rain_splitting_redistributes_the_day0_event_only():
    base, iv, _, _ = _arms("rain-pattern", "rain-schedule", 2)               # four showers on days 1, 4, 8, 11
    want = [f["water_mm"] for f in base]
    want[0] = 2.
    for d in (3, 7, 10):
        want[d] += 2.                                                       # 8 mm event in four parts of 2 mm
    assert [f["water_mm"] for f in iv] == pytest.approx(want)
    assert sum(f["water_mm"] for f in iv) == pytest.approx(sum(f["water_mm"] for f in base))
    base, iv, _, _ = _arms("rain-pattern", "rain-schedule", 3)               # drizzle: 8/14 mm per day plus later rain
    assert [f["water_mm"] for f in iv] == pytest.approx([8. / 14 + (f["water_mm"] if d else 0.) for d, f in enumerate(base)])
    base, iv, _, _ = _arms("rain-pattern", "rain-schedule", 0)               # no event: later rain stays
    assert [f["water_mm"] for f in iv] == pytest.approx([0.] + [f["water_mm"] for f in base[1:]])
    base, iv, _, r = _arms("rain-pattern", "rain-schedule", 1)               # one event: the window itself
    assert iv == base                                                        # exactly: no rounding of the depth
    assert r["h2_uptake_contrast_umol_m2"] == 0.
    for depth in (2.34, 7.3, 13.1, 66.8):                                    # depths that 12 * (depth / 12) does not return
        assert 12. / 12. * depth == depth


def test_other_interventions_on_real_forcing_act_as_in_the_scenario_design():
    base, iv, _, _ = _arms("drip-or-flood", "irrigation-interval", 2)        # every 10 d: pulses on days 0 and 10
    pulse = _c("crop_etc_mm_per_day") * 14 / 2
    assert [f["water_mm"] for f in iv] == pytest.approx([f["water_mm"] + (pulse if d in (0, 10) else 0.) for d, f in enumerate(base)])
    base, iv, _, _ = _arms("mulch-shade", "mulch-only", 2)
    assert [f["evaporation_mm"] for f in iv] == pytest.approx([f["evaporation_mm"] * (1 - _c("mulch_evap_reduction_frac")) for f in base])
    assert [f["temp_profile_c"] for f in iv] == [f["temp_profile_c"] for f in base]
    for slug, sid, li in (("compaction", "offroad-passes", 3), ("biochar", "biochar-dose", 3)):
        base, iv, res, _ = _arms(slug, sid, li)
        assert iv == base and res["intervened"]["parameters"]["porosity"] != res["baseline"]["parameters"]["porosity"]
    # only the day-0 event is saline; under the real demand the solution passes 0.1 mol/L and the twin abstains
    base, iv, _, _ = _arms("salty-water", "salty-rain-once", 2, abstains=True)
    assert [f["nacl_mol_l"] for f in iv] == [.05] + [0.] * 13 and [f["water_mm"] for f in iv] == [f["water_mm"] for f in base]
    base, iv, res, _ = _arms("air-hydrogen", "h2-multiplier", 2)
    assert all(f["h2_mol_m3"] == pytest.approx(2 * res["baseline"]["parameters"]["h2_mol_m3"]) for f in iv)
    base, iv, res, _ = _arms("carbon-fixation", "wet-36mm", 1, real_baseline=False)     # the 36 mm storm replaces day 0 only
    assert [f["water_mm"] for f in res["baseline"]["forcing"]] == pytest.approx([36.] + [f["water_mm"] for f in base[1:]])
    assert [f["temp_profile_c"] for f in res["baseline"]["forcing"]] == [f["temp_profile_c"] for f in base]


# ---------------------------------------------------------------- C: designs

def test_sobol_rows_do_not_depend_on_the_chunking_and_extend():
    a = UW.sobol_rows(5, 7, 0, 64)
    assert np.array_equal(np.vstack([UW.sobol_rows(5, 7, 0, 24), UW.sobol_rows(5, 7, 24, 64)]), a)
    assert np.array_equal(UW.sobol_rows(5, 7, 0, 128)[:64], a)
    assert UW.sobol_rows(0, 7, 3, 9).shape == (6, 0)


def test_weather_draws_share_windows_and_parameters_across_levels():
    s1 = QUESTIONS["cloud-seeding"].series[0].levels[2]
    s2 = QUESTIONS["hotter"].series[1].levels[3]
    names = [i.name for i in UW.common_inputs()]
    assert names[0] == "window_u" and {"psi_air_dry_mpa", "surface_pressure_hpa", "maintenance_activation_energy_kj_mol",
                                       "reference_cell_density_cells_g", "high_temp_h2_c", "k_h2_s", "porosity"} <= set(names)
    assert not {"temp_c", "evaporation_mm", "event_mm"} & set(names)       # these come from the window
    d1 = UW.draws("weather", 0, 16, UW.constant_inputs(s1), 11)
    d2 = UW.draws("weather", 0, 16, UW.constant_inputs(s2), 22)
    for a, b in zip(d1, d2):
        assert (a["window_index"], a["params"], a["scenario"], a["energy"]) == (b["window_index"], b["params"], b["scenario"], b["energy"])
    assert set(d1[0]["constants"]) == {"cloud_seeding_rain_increase_frac"}
    assert set(d2[0]["constants"]) == {"evap_scaling_per_c", "soil_temp_per_air_temp_warming"}
    assert UW.draws("weather", 8, 16, UW.constant_inputs(s1), 11) == d1[8:]
    assert all(0 <= d["window_index"] < W.count("event") for d in d1)
    assert UW.draws("annual", 0, 4, [], 0)[0]["window_index"] < W.count("year")


def test_evaluate_draw_is_a_paired_comparison_in_one_real_window():
    spec = QUESTIONS["hotter"].series[1].levels[3]
    d = UW.draws("weather", 0, 3, UW.constant_inputs(spec), 5)[2]
    win = W.window("event", d["window_index"])
    o = UW.evaluate_draw(spec, d, win, keep_twin_result=True)
    res = o.pop("__result__")
    assert o["refused"] is None
    k = d["params"]["evaporation_demand_factor"]                      # v0.10: the sampled factor scales ET0 in both arms
    assert res["baseline"]["forcing"] == [{**f, "evaporation_mm": f["evaporation_mm"] * k} for f in win["forcing"]]
    assert o["baseline"]["h2_umol_m2"] == pytest.approx(o["h2_uptake_umol_m2"] - o["h2_uptake_contrast_umol_m2"])
    assert o["intervened"]["h2_umol_m2"] == pytest.approx(o["h2_uptake_umol_m2"])
    assert o["energy"]["nstar_change_pct"] == pytest.approx(
        100 * (o["intervened"]["nstar_basal_cells_g"] / o["baseline"]["nstar_basal_cells_g"] - 1))
    assert o["energy"]["maintenance_change_pct"] > 0                       # +4 C raises the maintenance power


def test_annual_draw_and_event_share():
    win = W.window("year", 0)
    short = {**win, "forcing": win["forcing"][:40]}
    short["forcing"][5] = {**short["forcing"][5], "water_mm": 10.}
    d = UW.draws("annual", 0, 1, UW.annual_constant_inputs(), 3)[0]
    levels = {k: UW.ANNUAL_LEVELS[k] for k in ("cloud_seeding_low", "cloud_seeding_high", "air_plus_4")}
    o = UW.annual_draw(d, short, levels)
    assert o["baseline_refused"] is None and o["baseline"]["days"] == 40
    assert o["levels"]["cloud_seeding_low"]["h2_change_pct"] == pytest.approx(0., abs=1e-9)     # efficacy 0
    assert o["levels"]["cloud_seeding_high"]["h2_change_pct"] > 0
    assert o["levels"]["air_plus_4"]["maintenance_change_pct"] > 0
    assert 0 < o["baseline"]["event_share_h2"] <= 1
    th = d["params"]["high_temp_h2_c"]
    assert o["baseline"]["days_max_above_th_h2"] == sum(max(f["temp_profile_c"]) > th for f in short["forcing"])
    sim = {"trajectory": [{"gas": {"h2_mol_m2_s": 1.}} for _ in range(40)]}
    f = [{"water_mm": 5. if d_ in (3, 30) else 0.} for d_ in range(40)]
    assert UW.event_share(sim, f) == pytest.approx((14 + 10) / 40)


# ---------------------------------------------------------------- D: half-sample check, tasks, gathering

def _sweep():
    import sys
    sys.path.insert(0, str(ROOT))
    from reproducibility.v09 import weather_sweep
    return weather_sweep


def test_half_sample_check_flags_shifts_above_five_percent_of_the_width():
    S = _sweep()
    rng = np.random.default_rng(1)
    x = rng.normal(size=4000).tolist()
    ok = S.half_sample(x)
    assert ok["checked"] and not ok["median_flagged"] and not ok["outer_flagged"]
    drift = (rng.normal(size=2000) + 1.0).tolist() + rng.normal(size=2000).tolist()      # first half shifted by one sd
    bad = S.half_sample(drift)
    assert bad["median_flagged"] and bad["median_shift"] > .05
    whole = S.half_sample([float(v) for v in rng.integers(0, 14, size=4000)])
    assert whole["discrete"] and not whole["median_flagged"] and not whole["outer_flagged"]   # integer-valued: not flagged
    assert S.half_sample([None, 1.0])["checked"] is False
    assert S.half_sample([0.0] * 100)["median_shift"] == 0.0
    s = S.summarise([-1.0] * 96 + [1.0] * 4 + [None] * 5)
    assert (s["direction"], s["determined"], s["refused"], s["n"]) == ("decrease", True, 5, 100)


def test_tasks_extend_a_run_without_touching_its_draws(tmp_path):
    S = _sweep()
    first = S.enumerate_tasks({"weather": 2048, "annual": 32}, chunk={"weather": 1024, "annual": 16})
    more = S.enumerate_tasks({"weather": 4096, "annual": 64}, start={"weather": 2048, "annual": 32}, chunk={"weather": 1024, "annual": 16})
    assert not {t["key"] for t in first} & {t["key"] for t in more}
    assert sum(t["design"] == "weather" for t in first) == 111 * 2 and sum(t["design"] == "annual" for t in more) == 2
    lv = [t for t in first + more if t["design"] == "weather" and (t["slug"], t["series"], t["level"]) == ("biochar", "biochar-dose", 3)]
    assert sorted(t["rows"] for t in lv) == [[0, 1024], [1024, 2048], [2048, 3072], [3072, 4096]]
    assert S.levels_of("weather_daily") == [("hotter", s.id, i) for s in QUESTIONS["hotter"].series for i in range(len(s.levels))]


def test_run_gather_and_tables_on_a_small_run(tmp_path):
    pd = pytest.importorskip("pandas")
    pytest.importorskip("pyarrow")
    S = _sweep()
    tasks = [{"key": f"weather|cloud-seeding|seeding-intensity|2|{c}", "design": "weather", "slug": "cloud-seeding",
              "series": "seeding-intensity", "level": 2, "rows": [8 * c, 8 * c + 8]} for c in range(2)]
    tasks += [{"key": "weather_daily|hotter|warmer-climate|3|0", "design": "weather_daily", "slug": "hotter", "series": "warmer-climate",
               "level": 3, "rows": [0, 4]},
              {"key": "weather_dry|baseline|dry-window|0|0", "design": "weather_dry", "slug": "baseline", "series": "dry-window",
               "level": 0, "rows": [0, 4]}]
    raw = tmp_path / "raw"
    for i in range(len(tasks)):
        S.run_task(tasks, i, raw)
    whole = S.run_task([{**tasks[0], "key": "weather|cloud-seeding|seeding-intensity|2|9", "rows": [0, 16]}], 0, tmp_path / "whole")
    a = json.loads(whole.read_text())["outputs"]
    b = [r for c in range(2) for r in json.loads((raw / f"weather__cloud-seeding__seeding-intensity__2__{c}.json").read_text())["outputs"]]
    assert a == b                                                   # chunking does not change a draw
    daily = json.loads((raw / "weather_daily__hotter__warmer-climate__3__0.json").read_text())
    assert daily["common_seed"] == json.loads(whole.read_text())["common_seed"]     # the same draws as the weather design
    written = S.gather(raw, tmp_path / "uq")
    doc = json.loads((tmp_path / "uq/weather/cloud-seeding.json").read_text())
    lvl = doc["series"][0]["levels"][0]
    assert lvl["n"] == 16 and lvl["level"] == 2 and "h2_uptake_change_pct" in lvl["joint"] and "base_nstar_basal_cells_g" in lvl["joint"]
    assert set(lvl["strata"]) == set(W.strata("event")) and len(written) == 3
    dry = json.loads((tmp_path / "uq/weather_dry/baseline.json").read_text())["series"][0]["levels"][0]
    assert dry["joint"]["h2_uptake_change_pct"]["frac_zero"] == 1.0          # no intervention in a dry window
    files = S.tables(raw, tmp_path / "runs")
    t = pd.read_parquet(tmp_path / "runs/weather/cloud-seeding__seeding-intensity__2.parquet")
    assert len(files) == 3 and len(t) == 16
    need = {"draw", "window_index", "window_id", "site", "window_mean_soil_temp_c", "window_event_mm", "window_season",
            "stratum_hot", "in_psi_air_dry_mpa", "in_ea_kj_mol", "in_rho_ref_cells_g", "in_k_h2_s", "in_high_temp_h2_c",
            "const_cloud_seeding_rain_increase_frac", "refused", "h2_uptake_umol_m2", "base_h2_umol_m2", "int_h2_umol_m2",
            "base_power_w_m2", "int_power_w_m2", "base_nstar_basal_cells_g", "int_nstar_culture_cells_g",
            "base_maintenance_basal_w_cell", "int_maintenance_culture_w_cell", "nstar_change_pct"}
    assert need <= set(t.columns), need - set(t.columns)
    assert t["window_event_mm"].min() >= W.EVENT_THRESHOLD_MM and not t["refused"].any()
    assert (t["int_h2_umol_m2"] - t["h2_uptake_umol_m2"]).abs().max() < 1e-6
