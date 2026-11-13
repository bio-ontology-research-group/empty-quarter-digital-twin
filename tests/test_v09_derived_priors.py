"""v0.9 real-weather design, part A: the derived priors in the registries equal their JSON sources."""
import json
from pathlib import Path

import pytest

from eq_biodt.v03.questions import QUESTIONS
from eq_biodt.v03.uq import energy_inputs, groups_for, inputs_for_spec
from eq_biodt.v03.uq_inputs import load_parameter_ranges

ROOT = Path(__file__).resolve().parents[1]


def test_inactivation_temperature_prior_equals_the_transfer():
    prior = json.loads((ROOT / "data/external/thermal_prior/thermal_prior.json").read_text())["th_prior"]
    reg = load_parameter_ranges()
    for g in ("h2", "co"):
        e = reg[f"high_temp_{g}_c"]
        assert e["dist"] == "triangular" and e["status"] == "derived_from_companion_predictions"
        assert e["low"] == round(prior[g]["th_q05"], 1)
        assert e["value"] == round(prior[g]["th_median"], 1)
        assert e["high"] == round(prior[g]["th_q95"], 1)
        assert e["reference_value"] is None                       # the default model has no inactivation
        assert "thermal_prior.json" in e["source"]["doi_or_url"]


def test_cell_density_prior_equals_the_extract_dna_quantiles():
    d = json.loads((ROOT / "data/external/biomass/biomass_results.json").read_text())["density"]["all"]["genomes_g"]
    rho = next(i for i in energy_inputs() if i.name == "reference_cell_density_cells_g")
    assert (rho.dist, rho.status) == ("loguniform", "derived_from_measurement")
    assert rho.low == pytest.approx(d["q05"], rel=5e-3)
    assert rho.value == pytest.approx(d["median"], rel=5e-3)
    assert rho.high == pytest.approx(d["q95"], rel=5e-3)


def test_derived_status_forms_its_own_input_group():
    spec = QUESTIONS["hotter"].series[0].levels[1]
    inps = inputs_for_spec(spec, design="joint")
    g = groups_for(inps)
    assert "derived_from_companion_predictions" in g and "modeller_assumption" in g
    members = {i.name for i in inps if i.status == "derived_from_companion_predictions"}
    assert members == {"high_temp_h2_c", "high_temp_co_c"}
    assert groups_for(inps) == groups_for(inps + energy_inputs())     # the energy inputs add no group


def test_registry_script_is_idempotent():
    import importlib.util
    spec = importlib.util.spec_from_file_location("derived_priors", ROOT / "reproducibility/v09/derived_priors.py")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    reg = load_parameter_ranges()
    for g in ("h2", "co"):
        assert m.th_values(g) == {k: reg[f"high_temp_{g}_c"][k] for k in ("low", "value", "high")}
    e = json.loads(m.ENERGY.read_text())["reference_cell_density_cells_g"]
    assert {k: e[k] for k in ("low", "value", "high")} == {k: m.density_values()[k] for k in ("low", "value", "high")}
