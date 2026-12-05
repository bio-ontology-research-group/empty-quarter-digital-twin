"""v0.9 generated outputs: candidate gates (D5), hydrogenase groups (D4), scenario registry (D1)."""
import json
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
V09 = ROOT / "reviews/v09"


def test_candidate_gate_counts_and_default_unchanged():
    d = json.loads((V09 / "candidate_gates.json").read_text())
    g = d["gates"]
    assert g["none"]["counts_lower"] == {"232": 232, "136": 136, "100": 100, "34": 34}
    assert g["gunc_pass"]["counts_lower"] == {"232": 199, "136": 119, "100": 88, "34": 30}
    assert g["gunc_not_fail"]["counts_lower"] == {"232": 216, "136": 134, "100": 99, "34": 34}
    assert g["bona_fide_rubisco"]["counts_lower"] == {"232": 187, "136": 110, "100": 89, "34": 30}
    assert g["bona_fide_rubisco"]["counts_upper"] == {"232": 225, "136": 133, "100": 97, "34": 33}
    assert g["strict"]["counts_lower"] == {"232": 158, "136": 95, "100": 78, "34": 27}
    c = g["none"]["downstream_lower"]["contrast_cbb_share_shallow_subsurface_minus_root_adjacent"]
    assert (round(c["mean_pp"], 2), c["visits"]) == (4.39, 107)           # canonical mapping after probable-contaminant exclusion


def test_candidate_table_matches_reasoner_classes():
    t = pd.read_csv(ROOT / "data/sources/cbb_candidates/cbb_candidate_evidence.tsv", sep="\t")
    mag = pd.read_csv(ROOT / "data/v03/mag_evidence.tsv", sep="\t")
    assert set(t.mag_id) == set(mag.loc[mag.cbb_all_steps_detected, "rep"])
    assert set(t.loc[t.in_136, "mag_id"]) == set(mag.loc[mag.h2_cbb_all_steps, "rep"])


def test_hydrogenase_decomposition():
    d = json.loads((V09 / "hydrogenase_groups.json").read_text())
    c = d["contrasts_mapped_share_pp"]
    parts = ("only_1l", "only_1h", "only_2a", "multi")
    tot = sum(c[p]["shallow_subsurface_minus_root_adjacent"]["mean_pp"] for p in parts)
    assert tot == pytest.approx(c["union"]["shallow_subsurface_minus_root_adjacent"]["mean_pp"], rel=1e-3)
    assert sum(d["gamma_proportional_decomposition"]["mean_fraction_of_union_share"].values()) == pytest.approx(1, abs=1e-3)
    assert d["mag_counts"]["h2_1l"] == 597 and d["mag_counts"]["h2_1h"] == 410 and d["mag_counts"]["h2_2a"] == 134


def test_scenario_registry_is_generated_from_the_site_ranges():
    import sys
    sys.path.insert(0, str(ROOT))
    from reproducibility.v09.scenario_registry import build
    assert build()["inputs"] == json.loads((ROOT / "data/external/twin_scenario_ranges.json").read_text())["inputs"]
