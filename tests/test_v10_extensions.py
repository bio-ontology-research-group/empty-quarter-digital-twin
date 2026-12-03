"""Macros and stored summaries of the analyses of 3 December 2026 (layered column, markers, optimum, direction test,
flat benchmark, gate stability)."""
import importlib.util
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
R = ROOT / "reviews/v10"


def _numbers():
    spec = importlib.util.spec_from_file_location("_v10_extension_numbers", ROOT / "reproducibility/v10/extensions/numbers.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_macro_file_matches_stored_summaries():
    mod = _numbers()
    text = (ROOT / "paper/tables/v10_extension_numbers.tex").read_text()
    found = dict(re.findall(r"\\newcommand\{\\(\w+)\}\{(.*)\}\n", text))
    assert found == mod.values()
    assert all(re.fullmatch(r"[A-Za-z]+", k) for k in found)


def test_every_extension_macro_used_in_the_manuscript_is_defined():
    defined = set(_numbers().values())
    for name in ("main.tex", "supplementary.tex"):
        used = set(re.findall(r"\\((?:Mk|Dw|Ly|Rd|Fb|Gs)[A-Za-z]+)", (ROOT / "paper" / name).read_text()))
        assert used <= defined, sorted(used - defined)


def test_benchmark_summary_is_consistent():
    b = json.loads((R / "flat_benchmark/benchmark.json").read_text())
    s = b["summary"]
    assert s["erroneous_requests"] == len(b["cases"]) == s["semantic"] + s["numeric"]
    assert s["formal_stopped"] == s["formal_rejected"] + s["formal_refused"] + s["formal_qualified"]
    assert s["formal_computed"] == 0 and s["semantic_flat_computed"] + s["semantic_flat_error"] == s["semantic"]
    assert b["equality"]["max_relative_difference"] < 1e-12 and b["valid_agree"] == len(b["valid_requests"])


def test_layered_summary_is_consistent():
    L = json.loads((R / "layered/layered.json").read_text())
    for v in L["levels"].values():
        assert v["one_layer_check_max_relative_error"] < 1e-12
        assert 0 <= v["layered_increase"] + v["layered_decrease"] <= 1 + 1e-12
    assert L["levels"]["mulch"]["bucket_direction"] == L["levels"]["mulch"]["layered_direction"] == "increase"


def test_direction_and_gate_counts_add_up():
    t = json.loads((R / "regime_test/regime_test.json").read_text())
    assert t["observed_increase"] + t["observed_decrease"] == t["pairs"] == sum(v["pairs"] for v in t["by_study"].values())
    assert t["predictors"]["wetter_higher"]["correct"] == t["observed_increase"]
    g = json.loads((R / "gate_stability/gate_stability.json").read_text())
    d = g["depth_total"]
    assert d["reads_alone_shallow"] == d["reads_alone_shallow_open_full"] + d["reads_alone_both"] == g["score"]["library_gates"]
    k = json.loads((R / "markers/cbb_markers.json").read_text())
    assert k["mags"]["module_without_marker"] == 0 and k["mags"]["module_and_marker"] == k["mags"]["module"]
