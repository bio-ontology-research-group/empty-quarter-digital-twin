"""v0.9 real-weather design: the generated summaries, tables and macros agree with each other."""
import json
import re
from pathlib import Path

import pytest

from eq_biodt.v03 import weather as W
from eq_biodt.v03.questions import QUESTIONS

ROOT = Path(__file__).resolve().parents[1]
UQ = ROOT / "reviews/v09/uq"
DOC = ROOT / "reviews/v09/weather.json"
pytestmark = pytest.mark.skipif(not DOC.exists(), reason="real-weather outputs not generated")


def _doc():
    return json.loads(DOC.read_text())


def test_every_question_level_has_a_weather_summary_on_the_committed_library():
    n = set()
    for slug, q in QUESTIONS.items():
        d = json.loads((UQ / "weather" / f"{slug}.json").read_text())
        assert d["weather_library_sha256"] == W.library_sha256() and d["windows"] == W.count("event")
        assert [s["id"] for s in d["series"]] == [s.id for s in q.series]
        for s, qs in zip(d["series"], q.series):
            assert [l["level"] for l in s["levels"]] == list(range(len(qs.levels)))
            for l in s["levels"]:
                n.add(l["n"])
                assert set(l["strata"]) == set(W.strata("event"))
                assert l["strata"]["hot"]["share_of_runs"] + l["strata"]["mild"]["share_of_runs"] == pytest.approx(1.)
    assert min(n) >= 8192          # one N for all levels, except levels extended for the half-sample check
    a = json.loads((UQ / "annual" / "annual.json").read_text())
    assert a["n"] >= 2048 and a["site_years"] == W.count("year") == 264 and len(a["per_site"]) == 66
    lons = [s["longitude"] for s in a["per_site"]]
    assert lons == sorted(lons)                                   # west to east


def test_one_event_level_is_the_real_window_itself():
    d = json.loads((UQ / "weather" / "rain-pattern.json").read_text())
    l = d["series"][0]["levels"][1]
    j = l["joint"]
    assert j["h2_uptake_change_pct"]["frac_zero"] == pytest.approx(1.)      # redistributing one event into one event
    assert j["base_h2_umol_m2"]["median"] == pytest.approx(j["h2_uptake_umol_m2"]["median"], rel=1e-9)
    assert j["base_nstar_basal_cells_g"]["median"] == pytest.approx(j["nstar_basal_cells_g"]["median"], rel=1e-9)


def test_weather_json_repeats_the_gathered_summaries_and_the_medians_converged():
    doc = _doc()
    assert len(doc["answers"]) == 17 and doc["library"]["event_windows"] == W.count("event")
    for r in doc["answers"]:
        d = json.loads((UQ / "weather" / f"{r['slug']}.json").read_text())
        l = next(x for s in d["series"] if s["id"] == r["series"] for x in s["levels"] if x["level"] == r["level"])
        b = l["joint"][r["output"]]
        if r["weather"] is None:                                  # the twin abstains in every run of this level
            assert b["n"] == 0 and r["refusal_fraction"] == 1.0
            continue
        if b["refused"] > 0.99 * (b["n"] + b["refused"]):     # v0.10: fewer than 1 % evaluable runs is an abstention
            assert r["weather"]["direction"] == "abstains" and not r["weather"]["determined"] and r["weather"]["median"] is None
            assert (r["weather"]["frac_neg"], r["weather"]["frac_pos"]) == (b["frac_neg"], b["frac_pos"])
            continue
        assert (r["weather"]["median"], r["weather"]["frac_neg"], r["weather"]["frac_pos"]) == (b["median"], b["frac_neg"], b["frac_pos"])
        assert r["strata"]["hot"]["frac_neg"] == l["strata"]["hot"]["outputs"][r["output"]]["frac_neg"]
    for design in ("weather", "weather_daily", "weather_dry", "annual"):
        # v0.10: with the layer depth sampled, a few runs of levels in which the twin abstained in every v0.9 run are
        # evaluable (deep layer, low evaporation); their medians rest on a few dozen runs and may move between N/2 and N.
        # Every other median converged.
        for tag in doc["convergence"][design]["median_flagged"]:
            slug, sid, li, _ = tag.split("|")
            d = json.loads((UQ / design / f"{slug}.json").read_text())
            lvl = next(x for s in d["series"] if s["id"] == sid for x in s["levels"] if x["level"] == int(li))
            assert lvl["refusal_fraction"] > 0.999, (design, tag)


def test_macros_and_tables_come_from_weather_json():
    import sys
    sys.path.insert(0, str(ROOT))
    from reproducibility.v09.paper_numbers import v09_weather_macros
    text = (ROOT / "paper/tables/v09_numbers.tex").read_text()
    defs = dict(re.findall(r"\\newcommand\{\\([A-Za-z]+)\}\{(.*)\}", text))
    macros = v09_weather_macros()
    assert len(macros) > 500
    for name, val, _ in macros:
        assert re.fullmatch(r"[A-Za-z]+", name) and defs[name].replace(r"\ensuremath{-}", "-") == val, name
    doc = _doc()
    for name, key in (("WxEventWindows", "event_windows"), ("WxSiteYears", "site_years"), ("WxDryWindows", "dry_windows")):
        assert int(defs[name].replace("{,}", "")) == doc["library"][key]
    rows = [ln for ln in (ROOT / "paper/tables/v09_answers.tex").read_text().splitlines() if ln.endswith(r"\\") and "&" in ln]
    assert len(rows) == 1 + 17 and "Real weather" in rows[0] and "Saltelli joint" in rows[0]
    for f in ("v09_energy_answers.tex", "v09_energy_budget.tex", "v09_annual_budget.tex", "v09_answers_saltelli.tex",
              "v09_energy_answers_saltelli.tex", "v09_energy_budget_saltelli.tex"):
        assert (ROOT / "paper/tables" / f).exists(), f
    for f in ("v09_weather_directions", "v09_annual_transect", "v09_weather_temperature", "v09_weather_nstar"):
        assert (ROOT / "paper/figures" / f"{f}.pdf").stat().st_size > 5000, f


def test_macro_names_are_unique_across_the_generated_number_files():
    seen: dict = {}
    for f in sorted((ROOT / "paper/tables").glob("v09_*numbers*.tex")):
        for name in re.findall(r"\\newcommand\{\\([A-Za-z]+)\}", f.read_text()):
            assert name not in seen, f"\\{name} defined in {seen.get(name)} and {f.name}"
            seen[name] = f.name
