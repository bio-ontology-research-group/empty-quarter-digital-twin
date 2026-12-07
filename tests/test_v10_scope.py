"""Verification tests for the energy-feasibility, depth-resolved layered heat,
CMIP6 climate-forcing, dynamic active--dormant biomass and external whole-soil holdout analyses."""
from __future__ import annotations

import importlib.util
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
R = ROOT / "reviews/v10"


def _load(rel: str, name: str):
    path = ROOT / rel
    sys.path.insert(0, str(path.parent))
    try:
        sys.modules.pop("common", None)
        spec = importlib.util.spec_from_file_location(name, path)
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        return mod
    finally:
        if str(path.parent) in sys.path:
            sys.path.remove(str(path.parent))
        sys.modules.pop("common", None)


def test_scope_macro_file_and_tables_match_sources():
    mod = _load("reproducibility/v10/scope/scope_numbers.py", "_test_scope_numbers")
    res = mod.compute_all()
    text = (ROOT / "paper/tables/v10_scope_numbers.tex").read_text()
    found = dict(re.findall(r"\\newcommand\{\\(\w+)\}\{(.*)\}\n", text))
    assert found == res["macros"]
    assert all(re.fullmatch(r"[A-Za-z]+", k) for k in found)
    for fname, expected in res["tables"].items():
        assert (ROOT / "paper/tables" / fname).read_text() == expected


def test_every_scope_macro_used_in_manuscript_is_defined():
    mod = _load("reproducibility/v10/scope/scope_numbers.py", "_test_scope_numbers_used")
    defined = set(mod.values())
    for name in ("main.tex", "supplementary.tex"):
        used = set(re.findall(r"\\((?:Ef|Lh|Cm|Dy|Eh)[A-Za-z]+)", (ROOT / "paper" / name).read_text()))
        assert used <= defined, sorted(used - defined)


def test_heat_physics_analytic_and_uniform_invariance():
    hg = _load("reproducibility/v10/layered_heat/heat_gate.py", "_test_heat_gate")
    num = hg.tests()
    assert num["constant_error"] < 1e-10
    assert num["analytic_heatwave_rmse_c"] < 0.1

    lh = _load("reproducibility/v10/layered_heat/layered_heat.py", "_test_layered_heat")
    from eq_biodt.v03 import layered as canonical

    p = hg.params()
    forcing = [
        {"water_mm": 6.0 if d == 0 else 0.0, "evaporation_mm": 5.0,
         "temp_c": 30.0, "temp_profile_c": [22.0 + 12.0 * np.sin(np.pi * h / 24.0) for h in range(24)],
         "bottom_temp_profile_c": [28.0] * 24}
        for d in range(3)
    ]
    a = lh.simulate(0.02, forcing, p, depth_heat=False)
    b = canonical.simulate(0.02, forcing, p)
    rel_err = abs(a["summary"]["h2_uptake_mol_m2"] / b["summary"]["h2_uptake_mol_m2"] - 1.0)
    assert rel_err < 1e-10
    c = lh.simulate(0.02, forcing, p, depth_heat=True)
    assert abs(sum(c["layer_h2_mol_m2"]) - c["summary"]["h2_uptake_mol_m2"]) < 1e-10


def test_dynamic_biomass_conservation():
    db = _load("reproducibility/v10/dynamic_biomass/dynamic_biomass.py", "_test_dynamic_biomass")

    p = db.params()
    forcing = [
        {"water_mm": 10.0 if d in (2, 15) else 0.0, "evaporation_mm": 6.0,
         "temp_c": 30.0, "temp_profile_c": [24.0 + 10.0 * np.sin(np.pi * h / 24.0) for h in range(24)]}
        for d in range(20)
    ]
    out = db.run(forcing, p, rate=0.05, decay=1e-4, ea=69.0, active0=0.1, dynamic=True)
    assert out["h2_mol_m2"] > 0
    assert out["active_cells_g"] >= 0 and out["final_cells_g"] >= out["active_cells_g"]
    assert out["max_daily_fractional_change"] < 0.2


def test_stored_table_integrity():
    dna = pd.read_csv(ROOT / "data/external/biomass/sample_density.tsv", sep="\t", dtype={"site": str})
    spec = pd.read_csv(R / "energy_feasibility/specimen_feasibility_reference.tsv.gz", sep="\t", dtype={"site": str})
    assert len(dna) == 436
    assert spec["sample"].nunique() == 432
    missing_sites = set(dna.loc[~dna["sample"].isin(set(spec["sample"])), "site"])
    assert missing_sites == {"62", "64"}

    gate = json.loads((R / "layered_heat/all_site_gate.json").read_text())
    assert gate["pass_gate"] and gate["n_sites"] == 66 and gate["max_rmse_c"] < 1.5

    proj = pd.read_csv(R / "climate_sensitivity/site_uptake_projections.tsv.gz", sep="\t", dtype={"site": str})
    assert len(proj) == 95040 and proj["ratio"].isna().sum() == 0

    reji = pd.read_csv(R / "external_holdout/reji_soil_holdout.tsv", sep="\t")
    assert len(reji) == 77 * 3 and reji["soil"].nunique() == 3

    manifest = json.loads((ROOT / "data/external/cluster_inputs_manifest.json").read_text())
    assert manifest["cmip6_zarr_archives"]["store_count"] == 30
