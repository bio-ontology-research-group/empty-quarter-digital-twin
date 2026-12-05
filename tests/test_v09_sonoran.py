"""Tests for reproducibility/v09/sonoran_stats.py (Sonoran field-test statistics).

Expected values are those of the internal review (2026-11-10),
reviews/review-2026-11-10/sonoran/part_a_results.json, copied here so the test
does not depend on the review directory being present.
"""
import importlib.util
import json
import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
_spec = importlib.util.spec_from_file_location("v09_sonoran_stats", ROOT / "reproducibility/v09/sonoran_stats.py")
SS = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(SS)

REL = 2e-5  # outputs are rounded to 6 significant digits

# part_a_results.json: reproduction_loco
REVIEW_LOCO = {
    "calibrated_retention": {"rmse": 0.6920747945963167, "mae": 0.529130267812858, "r2_oof": -0.19120019154668566},
    "training_mean": {"rmse": 0.7879977758798986, "mae": 0.6378125000000001, "r2_oof": -0.5442893378310125},
    "frozen_reference": {"rmse": 1.6461807856412043, "mae": 1.4841947193181366, "r2_oof": -5.739594172586409},
    "calibrated_kinetics": {"rmse": 1.7168623144014412, "mae": 1.4336621270086742, "r2_oof": -6.330770529655749},
    "calibrated_diffusion_only": {"rmse": 1.724459859526877, "mae": 1.4399355592054186, "r2_oof": -6.395795072963391},
    "linear_moisture_temperature": {"rmse": 1.3532075209511443, "mae": 1.1873796105726868, "r2_oof": -3.5541517246099064},
}
# part_a_results.json: inference_calibrated_vs_training_mean
REVIEW_OBSERVED = {
    "rmse_diff": -0.0959229812835819,
    "mae_diff": -0.10868223218714212,
    "mse_diff": -0.1419729734761329,
}
REVIEW_PAIRED_16 = {
    "rmse_diff_ci95": [-0.20795591575267205, 0.03876639369302267],
    "rmse_diff_se": 0.06217611591598918,
    "prob_cal_worse_or_equal": 0.0702,
    "mae_diff_ci95": [-0.27293653665355244, 0.06719952786942444],
}
REVIEW_CAMPAIGN = {
    "rmse_diff_ci95": [-0.21743589434072086, 0.16436647590208237],
    "rmse_diff_se": 0.0953219666364933,
    "prob_cal_worse_or_equal": 0.14453125,
}
# out_a/task_a_results.json (same exact enumeration; MAE interval)
REVIEW_CAMPAIGN_MAE_CI = [-0.30235314442075784, 0.15597752215923777]
REVIEW_PLOT_CLUSTER = {"rmse_diff_ci95": [-0.15257120324636636, 0.0056864188078055156], "prob_cal_worse_or_equal": 0.03515625}
REVIEW_HIER = {"rmse_diff_ci95": [-0.26078341692805473, 0.16837164147776848], "prob_cal_worse_or_equal": 0.181}
REVIEW_CROSSED = {"rmse_diff_ci95": [-0.27987260336195136, 0.18702987446065755], "prob_cal_worse_or_equal": 0.19775}
REVIEW_SIGN_FLIP_16 = {
    "p_two_sided_rmse": 0.179595947265625,
    "p_one_sided_rmse": 0.0897979736328125,
    "p_two_sided_mse": 0.179595947265625,
    "p_two_sided_mae": 0.241973876953125,
}
REVIEW_SIGN_FLIP_4 = {"p_two_sided_rmse": 0.5, "p_one_sided_rmse": 0.25}
# part_a_results.json: leave_one_plot_out.metrics
REVIEW_LOPO = {
    "calibrated_retention": {"rmse": 0.5482717618962821, "mae": 0.4493921503063104, "r2_oof": 0.25239801327619515},
    "same_campaign_training_mean": {"rmse": 0.46323814969552457, "mae": 0.32645833333333335, "r2_oof": 0.46631213726453613},
    "training_mean": {"rmse": 0.660351715391755, "mae": 0.5337760416666667, "r2_oof": -0.08449938549154479},
}


@pytest.fixture(scope="module")
def runs(tmp_path_factory):
    out = []
    for i in range(2):
        d = tmp_path_factory.mktemp(f"v09_sonoran_{i}")
        SS.main(out_json=d / "sonoran_stats.json", out_tex=d / "v09_sonoran_numbers.tex")
        out.append(((d / "sonoran_stats.json").read_bytes(), (d / "v09_sonoran_numbers.tex").read_bytes()))
    return out


@pytest.fixture(scope="module")
def stats(runs):
    return json.loads(runs[0][0])


def _close(a, b):
    if isinstance(b, list):
        assert len(a) == len(b)
        for x, y in zip(a, b):
            _close(x, y)
    else:
        assert a == pytest.approx(b, rel=REL, abs=1e-9)


def test_deterministic(runs):
    assert runs[0][0] == runs[1][0]
    assert runs[0][1] == runs[1][1]


def test_json_sorted_and_rounded(runs, stats):
    assert runs[0][0].decode() == json.dumps(stats, indent=2, sort_keys=True, allow_nan=False) + "\n"

    def walk(x):
        if isinstance(x, dict):
            for v in x.values():
                walk(v)
        elif isinstance(x, list):
            for v in x:
                walk(v)
        elif isinstance(x, float):
            assert x == float(f"{x:.6g}")

    walk(stats)


def test_loco_metrics_and_r2(stats):
    loco = stats["loco"]
    assert loco["n_means"] == 16 and loco["n_campaigns"] == 4
    assert "plot-campaign means" in loco["evaluation_unit"]
    for model, exp in REVIEW_LOCO.items():
        for key, val in exp.items():
            _close(loco["models"][model][key], val)


def test_paired_comparison(stats):
    pc = stats["calibrated_vs_training_mean"]
    for key, val in REVIEW_OBSERVED.items():
        _close(pc["observed"][key], val)
    for key, val in REVIEW_PAIRED_16.items():
        _close(pc["paired_bootstrap_16"][key], val)
    for key, val in REVIEW_CAMPAIGN.items():
        _close(pc["campaign_cluster_bootstrap_exact_256"][key], val)
    _close(pc["campaign_cluster_bootstrap_exact_256"]["mae_diff_ci95"], REVIEW_CAMPAIGN_MAE_CI)
    for key, val in REVIEW_PLOT_CLUSTER.items():
        _close(pc["plot_cluster_bootstrap_exact_256"][key], val)
    for key, val in REVIEW_HIER.items():
        _close(pc["hierarchical_two_stage_bootstrap"][key], val)
    for key, val in REVIEW_CROSSED.items():
        _close(pc["crossed_campaign_plot_bootstrap"][key], val)
    for key, val in REVIEW_SIGN_FLIP_16.items():
        _close(pc["sign_flip_permutation_16_exact"][key], val)
    for key, val in REVIEW_SIGN_FLIP_4.items():
        _close(pc["sign_flip_permutation_4_campaigns_exact"][key], val)


def test_lopo(stats):
    lopo = stats["lopo"]
    for model, exp in REVIEW_LOPO.items():
        for key, val in exp.items():
            _close(lopo["models"][model][key], val)


def test_macros_defined_once(runs, stats):
    tex = runs[0][1].decode()
    names = re.findall(r"\\newcommand\{\\([^}]*)\}", tex)
    assert len(names) >= 15
    assert len(names) == len(set(names))
    assert all(re.fullmatch(r"SonoranVNine[A-Za-z]+", n) for n in names)
    lines = [ln for ln in tex.splitlines() if ln.strip() and not ln.startswith("%")]
    assert all(ln.startswith("\\newcommand{") for ln in lines)
    macros = dict(re.findall(r"\\newcommand\{\\([^}]*)\}\{([^}]*)\}", tex.replace(r"\ensuremath{-}", "-")))
    assert macros["SonoranVNineRtwoCalibrated"] == "-0.19"
    assert macros["SonoranVNineRtwoTrainingMean"] == "-0.54"
    assert macros["SonoranVNineSignFlipP"] == "0.180"
    assert macros["SonoranVNineLopoRmseCalibrated"] == "0.548"
    assert macros["SonoranVNineLopoRmseSameCampaignMean"] == "0.463"


def test_repo_outputs_current(stats):
    """The committed outputs match a fresh run (only when they have been generated)."""
    js = ROOT / "reviews/v09/sonoran_stats.json"
    if not js.exists():
        pytest.skip("reviews/v09/sonoran_stats.json not generated")
    assert json.loads(js.read_text()) == stats
