#!/usr/bin/env python3
"""Summary of the paired sweep of the one-layer bucket and the layered column (sweep.py).

For every level: runs evaluated, share of runs in which the 14-day hydrogen uptake rises under each structure, share
of runs in which the two structures give the same sign, median relative change. For the layered column, the single
threshold of an input that best separates increases from decreases, chosen on half of the synoptic rain episodes and
scored on the remaining episodes, with four-fold episode validation. Variants of the column (depth, layer thickness, evaporation depth) are summarised by
the share of increases on their subsample, next to the default column on the same draws.

Usage: analyse.py --raw DIR      (DIR holds default_*.jsonl and <variant>_*.jsonl)
Writes reviews/v10/layered/layered.json
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from eq_biodt.v03.validation import storm_date_split, episode_cv_splits

ROOT = Path(__file__).resolve().parents[3]
OUT = ROOT / "reviews/v10/layered/layered.json"
FEATURES = ("event_mm", "rain_mm", "evaporation_mm", "mean_temp_c", "depth_m", "retention_b", "k_h2_s", "porosity",
            "dry_activity_floor", "evaporable_water_stage2_mm", "field_capacity_fraction", "drainage_fraction_day")
DETERMINED = 0.95


def load(raw: Path, variant: str):
    rows = []
    for p in sorted(raw.glob(f"{variant}_*.jsonl")):
        with open(p) as fh:
            rows += [json.loads(line) for line in fh]
    if any("stale" in str(v.get("refused", "")).lower() for r in rows for v in r["levels"].values()):
        raise ValueError(f"Stale evidence in {variant} sweep; rebuild evidence before rerunning")
    if rows:
        ids = [r["draw"] for r in rows]
        expected = 32768 if variant == "default" else 4096
        if len(ids) != expected or set(ids) != set(range(expected)):
            raise ValueError(f"Incomplete or repeated {variant} draws: {len(ids)} / {expected}")
    return rows


def sign(a, b):
    return np.sign(np.asarray(a) - np.asarray(b))


def best_threshold(x, up, train):
    """Single threshold on x (either orientation) with the highest accuracy on the training runs."""
    best = (-1., None, None)
    for q in np.unique(np.quantile(x[train], np.linspace(.02, .98, 97))):
        above = x > q
        for orient in (1, -1):
            pred = above if orient == 1 else ~above
            acc = float((pred[train] == up[train]).mean())
            if acc > best[0]:
                best = (acc, float(q), orient)
    return best


def level_summary(rows, name, with_rule=True):
    ok = [r for r in rows if name in r["levels"] and r["levels"][name]["refused"] is None]
    L = [r["levels"][name] for r in ok]
    if not L:
        return None
    bb, bi = np.array([x["bucket_base"] for x in L]), np.array([x["bucket_iv"] for x in L])
    lb, li = np.array([x["layered_base"] for x in L]), np.array([x["layered_iv"] for x in L])
    sb, sl = sign(bi, bb), sign(li, lb)
    rel = lambda a, b: float(np.median(100 * (a - b) / np.where(b > 0, b, np.nan))) if len(a) else None
    res = {"runs": int(len(L)), "refused": int(sum(1 for r in rows if name in r["levels"] and r["levels"][name]["refused"] is not None)),
           "bucket_increase": float((sb > 0).mean()), "bucket_decrease": float((sb < 0).mean()),
           "layered_increase": float((sl > 0).mean()), "layered_decrease": float((sl < 0).mean()),
           "same_sign": float((sb == sl).mean()),
           "bucket_median_change_pct": float(np.nanmedian(100 * (bi - bb) / np.where(bb > 0, bb, np.nan))),
           "layered_median_change_pct": float(np.nanmedian(100 * (li - lb) / np.where(lb > 0, lb, np.nan))),
           "one_layer_check_max_relative_error": float(np.max(np.abs(np.array([x["bucket_check"] for x in L]) - bb) / np.maximum(bb, 1e-300)))}
    for tag, s in (("bucket", sb), ("layered", sl)):
        inc, dec = float((s > 0).mean()), float((s < 0).mean())
        res[f"{tag}_direction"] = "increase" if inc >= DETERMINED else "decrease" if dec >= DETERMINED else "varies"
    if with_rule:
        X = {k: np.array([r["inputs"][k] for r in ok]) for k in FEATURES}
        X["wetted_depth_m"] = np.array([x["wet_event_base_m"] for x in L])
        win = np.array([r["window_index"] for r in ok])
        train, split = storm_date_split(win)
        test = ~train
        res["split"] = split
        up = sl > 0
        cand = []
        for k, x in X.items():
            acc, q, orient = best_threshold(x, up, train)
            pred = (x > q) if orient == 1 else ~(x > q)
            cand.append((acc, k, q, orient, float((pred[test] == up[test]).mean())))
        acc, k, q, orient, held = max(cand)
        x = X[k]
        res["layered_rule"] = {"quantity": k, "threshold": q, "increase_above": bool(orient == 1),
                               "increase_share_above": float(up[x > q].mean()) if (x > q).any() else None,
                               "increase_share_at_or_below": float(up[x <= q].mean()) if (x <= q).any() else None,
                               "runs_above": int((x > q).sum()), "held_out_accuracy": held,
                               "held_out_frequent_sign": float((up[test] == (up[train].mean() >= 0.5)).mean())}
        cv = []
        for fit, hold, groups in episode_cv_splits(win):
            candidates = []
            for name, xx in X.items():
                accuracy, threshold, orientation = best_threshold(xx, up, fit)
                candidates.append((accuracy, name, threshold, orientation))
            _, name, threshold, orientation = max(candidates)
            pred = X[name] > threshold if orientation == 1 else X[name] <= threshold
            _, fixed_threshold, fixed_orientation = best_threshold(X[k], up, fit)
            cv.append({"test_episodes": groups, "quantity": name, "threshold": threshold,
                       "increase_above": bool(orientation == 1), "test_runs": int(hold.sum()),
                       "majority_accuracy_test": float((up[hold] == (up[fit].mean() >= 0.5)).mean()),
                       "reported_quantity_accuracy": float(((X[k][hold] > fixed_threshold if fixed_orientation == 1 else X[k][hold] <= fixed_threshold) == up[hold]).mean()),
                       "test_accuracy": float((pred[hold] == up[hold]).mean()),
                       "reported_quantity": k, "reported_quantity_threshold": fixed_threshold})
        res["episode_cv"] = cv
        ev = X["event_mm"]
        res["layered_increase_by_event_tercile"] = [float(up[(ev >= a) & (ev <= b)].mean()) for a, b in
                                                    zip(np.quantile(ev, [0, 1 / 3, 2 / 3]), np.quantile(ev, [1 / 3, 2 / 3, 1]))]
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw", required=True)
    a = ap.parse_args()
    raw = Path(a.raw)
    rows = load(raw, "default")
    names = list(rows[0]["levels"])
    res = {"draws": len(rows), "windows": int(len({r["window_index"] for r in rows})), "determined_share": DETERMINED,
           "levels": {n: level_summary(rows, n) for n in names}}
    four = [r for r in rows if r["levels"]["four"]["refused"] is None]
    base = [r["levels"]["four"] for r in four]
    lb, bb = np.array([x["layered_base"] for x in base]), np.array([x["bucket_base"] for x in base])
    wet = np.array([x["wet_event_base_m"] for x in base])
    depth = np.array([r["inputs"]["depth_m"] for r in four])
    res["baseline"] = {
        "runs": int(len(base)),
        "bucket_uptake_umol_m2": {"q05": float(np.quantile(bb, .05)), "median": float(np.median(bb)), "q95": float(np.quantile(bb, .95))},
        "layered_uptake_umol_m2": {"q05": float(np.quantile(lb, .05)), "median": float(np.median(lb)), "q95": float(np.quantile(lb, .95))},
        "ratio_layered_to_bucket": {"q05": float(np.quantile(lb / bb, .05)), "median": float(np.median(lb / bb)), "q95": float(np.quantile(lb / bb, .95))},
        "share_layered_higher": float((lb > bb).mean()),
        "wetted_depth_event_day_m": {"q05": float(np.quantile(wet, .05)), "median": float(np.median(wet)), "q95": float(np.quantile(wet, .95))},
        "wetted_depth_max_m": float(np.median([x["wet_base_m"] for x in base])),
        "share_wetted_deeper_than_bucket_layer": float((wet > depth + 1e-9).mean()),
        "share_with_outflow_from_column": float(np.mean([x["outflow_base_mm"] > 1e-9 for x in base])),
        "share_with_outflow_from_column_four": float(np.mean([x["outflow_iv_mm"] > 1e-9 for x in base])),
        "share_bucket_overflow": float(np.mean([(x["bucket_overflow_base_mm"] or 0) > 1e-9 for x in base])),
    }
    res["agreement"] = {
        "both_determined_same": sorted(n for n, v in res["levels"].items() if v["bucket_direction"] != "varies" and v["bucket_direction"] == v["layered_direction"]),
        "bucket_determined_layered_varies": sorted(n for n, v in res["levels"].items() if v["bucket_direction"] != "varies" and v["layered_direction"] == "varies"),
        "both_vary": sorted(n for n, v in res["levels"].items() if v["bucket_direction"] == "varies" and v["layered_direction"] == "varies"),
        "layered_determined_bucket_varies": sorted(n for n, v in res["levels"].items() if v["bucket_direction"] == "varies" and v["layered_direction"] != "varies"),
    }
    res["variants"] = {}
    for v in ("column05", "column2", "evap10cm", "evap15cm", "fine5mm"):
        vr = load(raw, v)
        if not vr:
            continue
        ids = {r["draw"] for r in vr}
        sub = [r for r in rows if r["draw"] in ids]
        res["variants"][v] = {"draws": len(vr), "levels": {}}
        for n in vr[0]["levels"]:
            a_, d_ = level_summary(vr, n, with_rule=False), level_summary(sub, n, with_rule=False)
            if a_ is None or d_ is None:
                continue
            res["variants"][v]["levels"][n] = {"layered_increase": a_["layered_increase"], "default_increase_same_draws": d_["layered_increase"],
                                               "layered_direction": a_["layered_direction"], "runs": a_["runs"]}
    res["variant_range"] = {n: {"min": float(min([res["levels"][n]["layered_increase"]] + [v["levels"][n]["layered_increase"] for v in res["variants"].values() if n in v["levels"]])),
                                "max": float(max([res["levels"][n]["layered_increase"]] + [v["levels"][n]["layered_increase"] for v in res["variants"].values() if n in v["levels"]]))}
                            for n in names}
    sources = ("src/eq_biodt/v03/layered.py", "src/eq_biodt/v03/validation.py",
               "reproducibility/v10/layered/sweep.py", "reproducibility/v10/layered/analyse.py")
    res["source_sha256"] = {p: hashlib.sha256((ROOT / p).read_bytes()).hexdigest() for p in sources}
    res["raw_manifest"] = [{"file": p.name, "bytes": p.stat().st_size,
                             "sha256": hashlib.sha256(p.read_bytes()).hexdigest()} for p in sorted(raw.glob("*.jsonl"))]
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(res, indent=1, sort_keys=True) + "\n")
    print(json.dumps(res, indent=1, sort_keys=True))


if __name__ == "__main__":
    main()
