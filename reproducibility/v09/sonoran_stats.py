"""Out-of-fold statistics for the external Sonoran field test (release 0.9).

The manuscript's field test (reproducibility/v05/external_transfer.py, Table
``v05_external``) reports RMSE and MAE only. This script adds, on the same 16
plot-campaign means and the same leave-one-campaign-out (LOCO) protocol:

* out-of-fold R2 for every Table row, in particular the calibrated soil-response
  model (``calibrated_retention``) and the training mean;
* the paired comparison calibrated model minus training mean (RMSE, MSE and MAE
  differences) with a paired bootstrap over the 16 means, an exact
  campaign-cluster bootstrap (all 4**4 resamples of the 4 campaigns), the
  further cluster bootstraps of the review, and exact sign-flip tests;
* the leave-one-plot-out (LOPO) comparison of the calibrated model with the
  same-campaign training mean.

Definitions, seeds and draw counts follow the internal review
reviews/review-2026-11-10/sonoran/task_a_sonoran_field.py and reproduce
part_a_results.json. Runs in a few seconds.

Usage: uv run python reproducibility/v09/sonoran_stats.py
"""
from __future__ import annotations

import importlib.util
import json
import math
from dataclasses import replace
from itertools import product
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar

ROOT = Path(__file__).resolve().parents[2]
OUT_JSON = ROOT / "reviews" / "v09" / "sonoran_stats.json"
OUT_TEX = ROOT / "paper" / "tables" / "v09_sonoran_numbers.tex"

_spec = importlib.util.spec_from_file_location("v05_external_transfer", ROOT / "reproducibility/v05/external_transfer.py")
et = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(et)

SEED = 42  # review seed
DRAWS = 20000  # review draw count (part_a_results.json)
UNIT = "nmol H2 m-2 s-1"
EVALUATION_UNIT = "16 plot-campaign means (4 campaigns x 4 plots, each the mean of 4 collars)"
R2_DEFINITION = ("Out-of-fold R2 = 1 - sum((y - yhat_oof)^2) / sum((y - mean(y))^2), pooled over the 16 "
                 "plot-campaign means; yhat_oof is the prediction from the fold that held the mean out, "
                 "mean(y) is the mean of all 16 observed means (not the training mean of the fold).")
LOCO_MODELS = ["frozen_reference", "calibrated_kinetics", "calibrated_diffusion_only",
               "training_mean", "linear_moisture_temperature", "calibrated_retention"]


def load_means() -> pd.DataFrame:
    """The 16 plot-campaign means exactly as external_transfer.sonoran() builds them."""
    field = pd.read_csv(et.verified("buzzard2022", "peerj-10-12966-s008.csv"))
    field["uptake_nmol_m2_s"] = -field["Hydrogen.Uptake"]
    field["campaign"] = pd.to_datetime(field.Date).dt.strftime("%Y-%m-%d")
    means = field.groupby(["campaign", "Treatment"], as_index=False).agg(
        theta=("sm", "first"), temp=("temp", "first"), y=("uptake_nmol_m2_s", "mean"), n=("Batch", "size"))
    if len(means) != 16 or not means.n.eq(4).all():
        raise ValueError("Expected 16 plot-campaign means of 4 collars each")
    return means.sort_values(["campaign", "Treatment"]).reset_index(drop=True)


def metrics(y, yhat) -> dict:
    y = np.asarray(y, float)
    err = y - np.asarray(yhat, float)
    mse = float(np.mean(err ** 2))
    return {"rmse": math.sqrt(mse), "mae": float(np.mean(np.abs(err))), "mse": mse,
            "r2_oof": 1.0 - float(np.sum(err ** 2)) / float(np.sum((y - y.mean()) ** 2))}


def loco_predictions(means: pd.DataFrame) -> pd.DataFrame:
    """Leave-one-campaign-out predictions of the six Table rows (external_transfer protocol)."""
    rows = []
    for campaign in sorted(means.campaign.unique()):
        train, test = means[means.campaign.ne(campaign)], means[means.campaign.eq(campaign)]
        preds, _ = et.evaluate_sonoran_fold(train, test)
        for model, pred in preds.items():
            for r, v in zip(test.itertuples(), pred):
                rows.append({"campaign": campaign, "plot": r.Treatment, "model": model, "observed": r.y, "predicted": float(v)})
    return (pd.DataFrame(rows).pivot(index=["campaign", "plot", "observed"], columns="model", values="predicted")
            .reset_index().sort_values(["campaign", "plot"]).reset_index(drop=True))


def _predict(g: pd.DataFrame, p) -> np.ndarray:
    return np.array([et.flux(r.theta, r.temp, p) for r in g.itertuples()])


def _fit_k(train: pd.DataFrame, p):
    """Scalar log10(k) fit, identical to the nested fit in et.evaluate_sonoran_fold.

    That fit refuses folds with shared campaigns, so LOPO needs this copy.
    """
    def loss(logk):
        return np.mean((_predict(train, replace(p, k_h2_s=10 ** logk)) - train.y.to_numpy()) ** 2)
    opt = minimize_scalar(loss, bounds=(-9, 2), method="bounded", options={"xatol": 1e-9})
    if not opt.success:
        raise RuntimeError("Scalar kinetic fit failed to converge")
    return replace(p, k_h2_s=10 ** opt.x), float(opt.fun)


def lopo(means: pd.DataFrame) -> dict:
    """Leave-one-plot-out: calibrated soil-response model vs same-campaign and pooled training means."""
    preds = {"calibrated_retention": [], "same_campaign_training_mean": [], "training_mean": []}
    obs, fits = [], []
    for plot in sorted(means.Treatment.unique()):
        train, test = means[means.Treatment.ne(plot)], means[means.Treatment.eq(plot)]
        obs.extend(test.y.to_numpy())
        tuned, loss = min((_fit_k(train, p) for p in et.CANDIDATES), key=lambda x: x[1])
        preds["calibrated_retention"].extend(_predict(test, tuned))
        preds["same_campaign_training_mean"].extend(test.campaign.map(train.groupby("campaign").y.mean()).to_numpy())
        preds["training_mean"].extend(np.repeat(train.y.mean(), len(test)))
        fits.append({"heldout_plot": plot, "tuned": {"k": tuned.k_h2_s, "phi": tuned.porosity, "b": tuned.retention_b,
                                                    "entry": tuned.psi_entry_mpa, "q10": tuned.q10},
                     "tuned_training_mse": loss})
    return {"protocol": "Leave-one-plot-out: four folds, each holding out one plot (4 campaign means); "
                        "same_campaign_training_mean predicts the mean of the other three plots in the same campaign",
            "evaluation_unit": EVALUATION_UNIT,
            "models": {k: metrics(obs, v) for k, v in preds.items()}, "fits": fits}


def _ci(x) -> list:
    return [float(np.quantile(x, 0.025)), float(np.quantile(x, 0.975))]


def _rmse_diff(sq_cal, sq_mean, axis):
    return np.sqrt(sq_cal.mean(axis=axis)) - np.sqrt(sq_mean.mean(axis=axis))


def _boot_summary(rmse_diff, mae_diff=None, mse_diff=None) -> dict:
    out = {"rmse_diff_ci95": _ci(rmse_diff), "rmse_diff_se": float(np.std(rmse_diff, ddof=1)),
           "prob_cal_worse_or_equal": float(np.mean(rmse_diff >= 0)), "draws": int(len(rmse_diff))}
    if mae_diff is not None:
        out["mae_diff_ci95"] = _ci(mae_diff)
    if mse_diff is not None:
        out["mse_diff_ci95"] = _ci(mse_diff)
    return out


def paired_comparison(wide: pd.DataFrame) -> dict:
    """Calibrated retention model minus training mean on the 16 LOCO means (review section A.1)."""
    y = wide.observed.to_numpy()
    e_cal = wide.calibrated_retention.to_numpy() - y
    e_mean = wide.training_mean.to_numpy() - y
    sq_cal, sq_mean, abs_cal, abs_mean = e_cal ** 2, e_mean ** 2, np.abs(e_cal), np.abs(e_mean)
    obs_rmse = float(math.sqrt(sq_cal.mean()) - math.sqrt(sq_mean.mean()))
    obs_mae = float(abs_cal.mean() - abs_mean.mean())
    obs_mse = float(np.mean(sq_cal - sq_mean))
    # rows are sorted by campaign, then plot: matrices are campaign x plot
    S, M, A, Am = (v.reshape(4, 4) for v in (sq_cal, sq_mean, abs_cal, abs_mean))

    rng = np.random.default_rng(SEED)
    idx = rng.integers(0, 16, size=(DRAWS, 16))
    paired = _boot_summary(_rmse_diff(sq_cal[idx], sq_mean[idx], 1), abs_cal[idx].mean(1) - abs_mean[idx].mean(1),
                           (sq_cal[idx] - sq_mean[idx]).mean(1))
    paired["seed"] = SEED

    exact = np.array(list(product(range(4), repeat=4)))
    campaign = _boot_summary(_rmse_diff(S[exact], M[exact], (1, 2)), (A - Am)[exact].mean((1, 2)), (S - M)[exact].mean((1, 2)))
    plot = _boot_summary(_rmse_diff(S[:, exact], M[:, exact], (0, 2)), (A - Am)[:, exact].mean((0, 2)), (S - M)[:, exact].mean((0, 2)))

    c_idx = rng.integers(0, 4, size=(DRAWS, 4, 1))
    p_idx = rng.integers(0, 4, size=(DRAWS, 4, 4))
    hier = _boot_summary(_rmse_diff(S[c_idx, p_idx], M[c_idx, p_idx], (1, 2)), (A - Am)[c_idx, p_idx].mean((1, 2)))
    hier["seed"] = SEED
    c2 = rng.integers(0, 4, size=(DRAWS, 4))
    p2 = rng.integers(0, 4, size=(DRAWS, 4))
    ci, pj = c2[:, :, None], p2[:, None, :]
    crossed = _boot_summary(_rmse_diff(S[ci, pj], M[ci, pj], (1, 2)))
    crossed["seed"] = SEED

    bits16 = ((np.arange(1 << 16)[:, None] >> np.arange(16)) & 1).astype(bool)
    pc, pm = np.where(bits16, sq_mean, sq_cal).mean(1), np.where(bits16, sq_cal, sq_mean).mean(1)
    perm_rmse = np.sqrt(pc) - np.sqrt(pm)
    pac, pam = np.where(bits16, abs_mean, abs_cal).mean(1), np.where(bits16, abs_cal, abs_mean).mean(1)
    flip16 = {"n_flips": 1 << 16,
              "p_two_sided_rmse": float(np.mean(np.abs(perm_rmse) >= abs(obs_rmse) - 1e-15)),
              "p_one_sided_rmse": float(np.mean(perm_rmse <= obs_rmse + 1e-15)),
              "p_two_sided_mse": float(np.mean(np.abs(pc - pm) >= abs(obs_mse) - 1e-15)),
              "p_two_sided_mae": float(np.mean(np.abs(pac - pam) >= abs(obs_mae) - 1e-15))}
    bits4 = ((np.arange(1 << 4)[:, None] >> np.arange(4)) & 1).astype(bool)
    cm_cal, cm_mean = S.mean(1), M.mean(1)
    p4 = np.sqrt(np.where(bits4, cm_mean, cm_cal).mean(1)) - np.sqrt(np.where(bits4, cm_cal, cm_mean).mean(1))
    flip4 = {"n_flips": 1 << 4,
             "p_two_sided_rmse": float(np.mean(np.abs(p4) >= abs(obs_rmse) - 1e-15)),
             "p_one_sided_rmse": float(np.mean(p4 <= obs_rmse + 1e-15))}

    return {
        "difference": "calibrated_retention minus training_mean (negative favours the calibrated model)",
        "evaluation_unit": EVALUATION_UNIT,
        "observed": {"rmse_calibrated": math.sqrt(sq_cal.mean()), "rmse_training_mean": math.sqrt(sq_mean.mean()),
                     "rmse_diff": obs_rmse, "mse_diff": obs_mse, "mae_diff": obs_mae,
                     "n_means_cal_abs_error_smaller": int(np.sum(abs_cal < abs_mean)),
                     "n_campaigns_cal_mse_smaller": int(np.sum(cm_cal < cm_mean))},
        "paired_bootstrap_16": paired,
        "campaign_cluster_bootstrap_exact_256": campaign,
        "plot_cluster_bootstrap_exact_256": plot,
        "hierarchical_two_stage_bootstrap": hier,
        "crossed_campaign_plot_bootstrap": crossed,
        "sign_flip_permutation_16_exact": flip16,
        "sign_flip_permutation_4_campaigns_exact": flip4,
        "notes": {
            "paired_bootstrap_16": "Resample the 16 paired means with replacement; statistic recomputed per draw",
            "campaign_cluster_bootstrap_exact_256": "All 4**4 resamples of the 4 campaigns (each with its 4 plots); exact, no seed",
            "plot_cluster_bootstrap_exact_256": "All 4**4 resamples of the 4 plots (each with its 4 campaigns)",
            "hierarchical_two_stage_bootstrap": "Resample 4 campaigns, then 4 plots within each",
            "crossed_campaign_plot_bootstrap": "Resample 4 campaigns and 4 plots independently; take the crossed cells",
            "sign_flip_permutation_16_exact": "All 2**16 swaps of the paired errors of the 16 means",
            "sign_flip_permutation_4_campaigns_exact": "All 2**4 swaps of campaign-level MSEs",
            "ci95": "Percentile intervals (2.5 and 97.5 per cent quantiles, numpy linear interpolation)",
        },
    }


def _round(x):
    if isinstance(x, dict):
        return {k: _round(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_round(v) for v in x]
    if isinstance(x, (bool, np.bool_)):
        return bool(x)
    if isinstance(x, (int, np.integer)):
        return int(x)
    if isinstance(x, (float, np.floating)):
        v = float(f"{float(x):.6g}")
        return 0.0 if v == 0 else v
    return x


def compute() -> dict:
    means = load_means()
    wide = loco_predictions(means)
    loco = {"protocol": "Leave-one-campaign-out, four entire campaigns (external_transfer.evaluate_sonoran_fold)",
            "evaluation_unit": EVALUATION_UNIT, "n_means": int(len(wide)), "n_campaigns": int(wide.campaign.nunique()),
            "ss_total": float(np.sum((wide.observed - wide.observed.mean()) ** 2)),
            "models": {m: metrics(wide.observed, wide[m]) for m in LOCO_MODELS}}
    return _round({"source": "reproducibility/v09/sonoran_stats.py", "unit": UNIT, "r2_definition": R2_DEFINITION,
                   "review_reference": "reviews/review-2026-11-10/sonoran/part_a_results.json",
                   "loco": loco, "calibrated_vs_training_mean": paired_comparison(wide), "lopo": lopo(means)})


def _f(v: float, decimals: int) -> str:
    s = f"{v:.{decimals}f}"
    return "0" + s[2:] if s.startswith("-0") and float(s) == 0 else s


def macros(stats: dict) -> list[tuple[str, str]]:
    loco, pc, lp = stats["loco"]["models"], stats["calibrated_vs_training_mean"], stats["lopo"]["models"]
    pb, cb, f16, f4 = (pc["paired_bootstrap_16"], pc["campaign_cluster_bootstrap_exact_256"],
                       pc["sign_flip_permutation_16_exact"], pc["sign_flip_permutation_4_campaigns_exact"])
    m = [
        ("NumMeans", str(stats["loco"]["n_means"])),
        ("NumCampaigns", str(stats["loco"]["n_campaigns"])),
        ("RmseCalibrated", _f(loco["calibrated_retention"]["rmse"], 3)),
        ("RmseTrainingMean", _f(loco["training_mean"]["rmse"], 3)),
        ("RtwoCalibrated", _f(loco["calibrated_retention"]["r2_oof"], 2)),
        ("RtwoTrainingMean", _f(loco["training_mean"]["r2_oof"], 2)),
        ("RtwoLinear", _f(loco["linear_moisture_temperature"]["r2_oof"], 2)),
        ("RtwoFrozen", _f(loco["frozen_reference"]["r2_oof"], 2)),
        ("RmseDiff", _f(pc["observed"]["rmse_diff"], 3)),
        ("MseDiff", _f(pc["observed"]["mse_diff"], 3)),
        ("MaeDiff", _f(pc["observed"]["mae_diff"], 3)),
        ("PairedDraws", f"{pb['draws']:,}".replace(",", "{,}")),
        ("PairedRmseDiffLow", _f(pb["rmse_diff_ci95"][0], 3)),
        ("PairedRmseDiffHigh", _f(pb["rmse_diff_ci95"][1], 3)),
        ("PairedMaeDiffLow", _f(pb["mae_diff_ci95"][0], 3)),
        ("PairedMaeDiffHigh", _f(pb["mae_diff_ci95"][1], 3)),
        ("CampaignDraws", str(cb["draws"])),
        ("CampaignRmseDiffLow", _f(cb["rmse_diff_ci95"][0], 3)),
        ("CampaignRmseDiffHigh", _f(cb["rmse_diff_ci95"][1], 3)),
        ("CampaignMaeDiffLow", _f(cb["mae_diff_ci95"][0], 3)),
        ("CampaignMaeDiffHigh", _f(cb["mae_diff_ci95"][1], 3)),
        ("CampaignProbWorse", _f(cb["prob_cal_worse_or_equal"], 2)),
        ("SignFlipP", _f(f16["p_two_sided_rmse"], 3)),
        ("SignFlipPOneSided", _f(f16["p_one_sided_rmse"], 3)),
        ("SignFlipPMae", _f(f16["p_two_sided_mae"], 3)),
        ("CampaignSignFlipP", _f(f4["p_two_sided_rmse"], 2)),
        ("LopoRmseCalibrated", _f(lp["calibrated_retention"]["rmse"], 3)),
        ("LopoRmseSameCampaignMean", _f(lp["same_campaign_training_mean"]["rmse"], 3)),
        ("LopoRmseTrainingMean", _f(lp["training_mean"]["rmse"], 3)),
        ("LopoRtwoCalibrated", _f(lp["calibrated_retention"]["r2_oof"], 2)),
        ("LopoRtwoSameCampaignMean", _f(lp["same_campaign_training_mean"]["r2_oof"], 2)),
    ]
    return [("SonoranVNine" + k, r"\ensuremath{-}" + v[1:] if v.startswith("-") else v) for k, v in m]


def render_tex(stats: dict) -> str:
    lines = ["% Generated by reproducibility/v09/sonoran_stats.py; do not edit by hand.",
             "% Sonoran field test: 16 plot-campaign means, nmol H2 m-2 s-1; differences are calibrated minus training mean."]
    lines += [f"\\newcommand{{\\{k}}}{{{v}}}" for k, v in macros(stats)]
    return "\n".join(lines) + "\n"


def main(out_json: Path = OUT_JSON, out_tex: Path = OUT_TEX) -> dict:
    stats = compute()
    out_json, out_tex = Path(out_json), Path(out_tex)
    out_json.parent.mkdir(parents=True, exist_ok=True)
    out_tex.parent.mkdir(parents=True, exist_ok=True)
    out_json.write_text(json.dumps(stats, indent=2, sort_keys=True, allow_nan=False) + "\n")
    out_tex.write_text(render_tex(stats))
    return stats


if __name__ == "__main__":
    main()
