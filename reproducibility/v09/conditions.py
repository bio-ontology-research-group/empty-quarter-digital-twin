#!/usr/bin/env python3
"""Conditions under which an undetermined answer of the real-weather design takes each sign.

For every question whose direction is not shared by 95 % of the runs, the per-run tables of the `weather` design
(reviews/v09/runs/weather, written by the sweep) hold the sampled inputs, the attributes of the real window and the
change of hydrogen uptake. This script ranks every sampled input and window attribute, and two derived margins (the
inactivation temperature of hydrogen uptake minus the mean and minus the maximum soil temperature of the window), by
how well one threshold on it predicts the sign of the change. Thresholds are chosen on half of the event windows and
scored on the other half; whole synoptic episodes stay together. Four-fold validation repeats feature selection. It then adds one further threshold on each side.

Usage: conditions.py --runs <dir with weather/*.parquet> [--out reviews/v09/conditions.json]
                     [--macros paper/tables/v09_conditions_numbers.tex]
"""
from __future__ import annotations

import argparse
import glob
import json
import math
from pathlib import Path

import numpy as np
from eq_biodt.v03.validation import storm_date_split, episode_cv_splits

try:  # the macros can be rewritten from the stored JSON without pandas
    import pandas as pd
except ImportError:  # pragma: no cover
    pd = None

ROOT = Path(__file__).resolve().parents[2]

# question level -> macro key; the level is the full intervention of each question
LEVELS = {
    "WarmSoil": ("hotter__warmer-soil-only", 4, "soil +10 C at fixed evaporation"),
    "WarmAir": ("hotter__warmer-climate", 3, "air +4 C with faster drying"),
    "Shade": ("mulch-shade__shade-only", 2, "full shade net"),
    "Panel": ("solar-park__panel-cover", 2, "full panel cover"),
    "Showers": ("rain-pattern__rain-schedule", 2, "four showers against one event"),
    "Drizzle": ("rain-pattern__rain-schedule", 3, "daily drizzle against one event"),
    "Seed": ("cloud-seeding__seeding-intensity", 2, "cloud seeding, central efficacy"),
    "Compact": ("compaction__offroad-passes", 3, "50 vehicle passes"),
    "Biochar": ("biochar__biochar-dose", 3, "biochar 5 % w/w"),
}
SKIP = {"window_index", "window_site_index", "window_year", "window_longitude", "window_latitude", "window_month"}
OUTPUT = "h2_uptake_change_pct"


def stump(x: np.ndarray, y: np.ndarray) -> tuple[float, float, str]:
    """Best single threshold on x for the boolean y: accuracy, threshold, side on which y is predicted true."""
    order = np.argsort(x, kind="stable")
    xs, ys = x[order], y[order].astype(int)
    n = len(ys)
    c = np.cumsum(ys)
    last = np.r_[xs[1:] != xs[:-1], True]  # a threshold may only fall between distinct values
    below_true = c + ((n - np.arange(1, n + 1)) - (c[-1] - c))  # true at or below the threshold
    above_true = n - below_true
    below_true = np.where(last, below_true, -1)
    above_true = np.where(last, above_true, -1)
    i, j = int(below_true.argmax()), int(above_true.argmax())
    if above_true[j] >= below_true[i]:
        return above_true[j] / n, float(xs[j]), "above"
    return below_true[i] / n, float(xs[i]), "below"


def predict(x: np.ndarray, thr: float, side: str) -> np.ndarray:
    return x > thr if side == "above" else x <= thr


def predictors(d: pd.DataFrame) -> dict[str, np.ndarray]:
    out = {}
    for c in d.columns:
        if not c.startswith(("in_", "window_", "const_")) or c in SKIP or not pd.api.types.is_numeric_dtype(d[c]):
            continue
        x = d[c].to_numpy(dtype=float)
        if np.unique(x).size >= 3:
            out[c] = x
    out["margin_mean_c"] = (d.in_high_temp_h2_c - d.window_mean_soil_temp_c).to_numpy(dtype=float)
    out["margin_max_c"] = (d.in_high_temp_h2_c - d.window_max_soil_temp_c).to_numpy(dtype=float)
    return out


def analyse(d: pd.DataFrame, seed: int) -> dict:
    d = d[~d.refused].reset_index(drop=True)
    y = (d[OUTPUT] > 0).to_numpy()
    X = predictors(d)
    windows = np.sort(d.window_index.unique())
    tr, split = storm_date_split(d.window_index.to_numpy(), seed=seed)
    te = ~tr
    ranked = []
    for name, x in X.items():
        acc, thr, side = stump(x[tr], y[tr])
        ranked.append({"predictor": name, "threshold": thr, "increase_side": side, "train_accuracy": float(acc),
                       "test_accuracy": float((predict(x[te], thr, side) == y[te]).mean())})
    ranked.sort(key=lambda r: -r["train_accuracy"])
    best = ranked[0]
    x = X[best["predictor"]]
    above = x > best["threshold"]
    res = {
        "split": split, "n": int(len(d)), "windows": int(len(windows)), "share_increase": float(y.mean()),
        "median_change_pct": float(d[OUTPUT].median()),
        "majority_accuracy_test": float((y[te] == (y[tr].mean() >= 0.5)).mean()),
        "ranking": ranked[:8], "first": best,
        "share_runs_above": float(above.mean()),
        "share_increase_above": float(y[above].mean()), "share_increase_below": float(y[~above].mean()),
        "median_change_above_pct": float(d[OUTPUT][above].median()),
        "median_change_below_pct": float(d[OUTPUT][~above].median()),
    }
    # a threshold is reported as a condition only when both sides hold at least 5 % of the runs and the share of
    # increasing runs differs by at least 30 points between them
    minor = min(res["share_runs_above"], 1 - res["share_runs_above"])
    res["informative"] = bool(minor >= 0.05 and abs(res["share_increase_above"] - res["share_increase_below"]) >= 0.3)
    # one further threshold on each side, chosen on the training windows
    pred = np.zeros(len(d), dtype=bool)
    second = {}
    for label, part in (("above", above), ("below", ~above)):
        majority = bool(y[part & tr].mean() > 0.5) if (part & tr).any() else False
        cand = []
        if (part & tr).sum() >= 200:
            for name, x2 in X.items():
                acc, thr, side = stump(x2[part & tr], y[part & tr])
                cand.append((acc, name, thr, side))
        base = max(y[part & tr].mean(), 1 - y[part & tr].mean()) if (part & tr).any() else 1.0
        # a further threshold is kept only when it gains at least two points of accuracy on the training windows
        if not cand or max(cand)[0] - base < 0.02:
            pred[part] = majority
            second[label] = None
            continue
        acc, name, thr, side = max(cand)
        p = predict(X[name], thr, side)
        pred[part] = p[part]
        inside = part & (X[name] > thr)
        outside = part & ~(X[name] > thr)
        second[label] = {"predictor": name, "threshold": float(thr), "increase_side": side,
                         "share_runs_above": float(inside.sum() / part.sum()),
                         "share_increase_above": float(y[inside].mean()) if inside.any() else None,
                         "share_increase_below": float(y[outside].mean()) if outside.any() else None}
    stability = []
    for fit, hold, groups in episode_cv_splits(d.window_index.to_numpy(), seed=seed):
        candidates = []
        for name, xx in X.items():
            acc, thr, side = stump(xx[fit], y[fit])
            candidates.append((acc, name, thr, side))
        acc, name, thr, side = max(candidates)
        _, fixed_thr, fixed_side = stump(X[best["predictor"]][fit], y[fit])
        stability.append({"test_episodes": groups, "predictor": name, "threshold": thr,
                          "increase_side": side, "test_runs": int(hold.sum()),
                          "majority_accuracy_test": float((y[hold] == (y[fit].mean() >= 0.5)).mean()),
                          "reported_predictor_train_above": int((X[best["predictor"]][fit] > fixed_thr).sum()),
                          "test_accuracy": float((predict(X[name][hold], thr, side) == y[hold]).mean()),
                          "reported_predictor": best["predictor"], "reported_predictor_threshold": fixed_thr,
                          "reported_predictor_accuracy": float((predict(X[best["predictor"]][hold], fixed_thr, fixed_side) == y[hold]).mean())})
    res["episode_cv"] = stability
    res["second"] = second
    res["two_level_test_accuracy"] = float((pred[te] == y[te]).mean())
    return res


def maintenance_against_uptake(d: pd.DataFrame) -> dict:
    """Temperature sensitivity of maintenance (Arrhenius) against that of uptake (Q10), per run, between 25 and 35 C."""
    d = d[~d.refused]
    r = 8.314462618e-3
    q10_m = np.exp(d.in_ea_kj_mol.to_numpy() * 10.0 / (r * 298.15 * 308.15))
    q10_u = d.in_q10.to_numpy()
    return {"maintenance_q10_min": float(q10_m.min()), "maintenance_q10_max": float(q10_m.max()),
            "uptake_q10_min": float(q10_u.min()), "uptake_q10_max": float(q10_u.max()),
            "ea_min_kj_mol": float(d.in_ea_kj_mol.min()), "ea_max_kj_mol": float(d.in_ea_kj_mol.max()),
            "share_maintenance_more_sensitive": float((q10_m > q10_u).mean()),
            "share_nstar_decrease": float((d.nstar_change_pct < 0).mean()),
            "share_nstar_decrease_where_uptake_more_sensitive":
                float((d.nstar_change_pct[q10_m <= q10_u] < 0).mean()) if (q10_m <= q10_u).any() else None}


def fmt(v: float, digits: int = 3) -> str:
    if abs(v) < 1e-3:
        return "0"
    if abs(v) >= 100:
        return f"{v:.0f}"
    return f"{v:.{max(0, digits - 1 - int(math.floor(math.log10(abs(v)))))}f}"


def macros(res: dict) -> str:
    lines = ["% Generated by reproducibility/v09/conditions.py; do not edit."]

    def m(name: str, value: str) -> None:
        lines.append(f"\\newcommand{{\\{name}}}{{{value}}}")

    split = next(iter(res["questions"].values()))["split"]
    m("CondEpisodes", str(len(split["episodes"])))
    for key, r in res["questions"].items():
        f = r["first"]
        m(f"Cond{key}Thr", (f"{f['threshold']:.1f}" if key in ("WarmSoil", "WarmAir") else fmt(f["threshold"], 2)))
        cv = r.get("episode_cv", [])
        if cv:
            vals = [v["reported_predictor_threshold"] for v in cv]
            m(f"Cond{key}CvThrMin", f"{min(vals):.1f}")
            m(f"Cond{key}CvThrMax", f"{max(vals):.1f}")
        m(f"Cond{key}Gain", f"{100 * (f['test_accuracy'] - r['majority_accuracy_test']):.1f}")
        m(f"Cond{key}Acc", f"{100 * f['test_accuracy']:.1f}")
        m(f"Cond{key}Majority", f"{100 * r['majority_accuracy_test']:.1f}")
        m(f"Cond{key}TwoAcc", f"{100 * r['two_level_test_accuracy']:.1f}")
        m(f"Cond{key}RunsAbove", f"{100 * r['share_runs_above']:.1f}")
        m(f"Cond{key}UpAbove", f"{100 * r['share_increase_above']:.1f}")
        m(f"Cond{key}UpBelow", f"{100 * r['share_increase_below']:.1f}")
        m(f"Cond{key}MedAbove", fmt(r["median_change_above_pct"]))
        m(f"Cond{key}MedBelow", fmt(r["median_change_below_pct"]))
        for side, s in r["second"].items():
            if s is None:
                continue
            tag = "SecA" if side == "above" else "SecB"
            m(f"Cond{key}{tag}Thr", fmt(s["threshold"], 2))
            for nm, k in (("UpAbove", "share_increase_above"), ("UpBelow", "share_increase_below")):
                m(f"Cond{key}{tag}{nm}", "n/a" if s[k] is None else f"{100 * s[k]:.1f}")
    gains = [100 * (res['questions'][k]['first']['test_accuracy'] - res['questions'][k]['majority_accuracy_test'])
             for k in ('Showers', 'Drizzle', 'Seed', 'Compact', 'Biochar')]
    m('CondRainGainMin', f"{min(gains):.1f}".replace('-', r'\ensuremath{-}'))
    m('CondRainGainMax', f"{max(gains):.1f}")
    first_fold = [res['questions'][k]['episode_cv'][0] for k in ('Showers', 'Drizzle', 'Seed', 'Compact', 'Biochar')]
    m('CondMonsoonSwitches', str(sum(v['predictor'] != v['reported_predictor'] for v in first_fold)))
    m('CondRainRules', str(len(first_fold)))
    m('CondMonsoonForcedRain', f"{res['questions']['Seed']['episode_cv'][0]['reported_predictor_threshold']:.1f}")
    m('CondMonsoonTrainAbove', str(res['questions']['Seed']['episode_cv'][0]['reported_predictor_train_above']))
    diag = res["episode_diagnostics"]
    for key, value in diag["manuscript_values"].items():
        m("Cond" + key, str(value))
    for key, r in res["maintenance"].items():
        m(f"Cond{key}MaintQtenMin", fmt(r["maintenance_q10_min"]))
        m(f"Cond{key}MaintQtenMax", fmt(r["maintenance_q10_max"]))
        m(f"Cond{key}UptakeQtenMin", fmt(r["uptake_q10_min"]))
        m(f"Cond{key}UptakeQtenMax", fmt(r["uptake_q10_max"]))
        m(f"Cond{key}MaintMoreSens", f"{100 * r['share_maintenance_more_sensitive']:.1f}")
        m(f"Cond{key}NstarDown", f"{100 * r['share_nstar_decrease']:.1f}")
    return "\n".join(lines) + "\n"



def episode_diagnostics(res):
    """Window counts and split temperatures from the complete frozen weather library."""
    from eq_biodt.v03.weather import load_library, attributes
    from eq_biodt.v03.validation import storm_episodes
    lib = load_library()
    dates, unique, groups = storm_episodes(lib)
    row_groups = groups[np.searchsorted(unique, dates.astype('datetime64[D]'))]
    attrs = [attributes('event', i, lib) for i in range(len(dates))]
    rain = np.array([a['rain_total_mm'] for a in attrs])
    temp = np.array([a['mean_soil_temp_c'] for a in attrs])
    event = np.array([a['event_mm'] for a in attrs])
    spin = np.array([a['spinup_rain_mm'] for a in attrs])
    q = res['questions']
    split = q['WarmAir']['split']
    train, _ = storm_date_split(np.arange(len(dates)), seed=res['seed'], library=lib)
    inventory = [dict(e, windows=int((row_groups == e['episode']).sum()),
                      mean_soil_temp_c=float(temp[row_groups == e['episode']].mean()))
                 for e in split['episodes']]
    dominant = max(inventory, key=lambda e:e['windows'])
    dom = row_groups == dominant['episode']
    wet = rain > q['Seed']['first']['threshold']
    secondary = q['Showers']['second']['below']
    branch = (event <= q['Showers']['first']['threshold']) & (spin > secondary['threshold'])
    means = [e['mean_soil_temp_c'] for e in inventory]
    values = {'MonsoonWindows': int(dom.sum()), 'TotalWindows': len(dates),
              'MonsoonWetWindows': int((dom & wet).sum()), 'WetWindows': int(wet.sum()),
              'WetRainThreshold': f"{q['Seed']['first']['threshold']:.1f}",
              'TrainEpisodes': len(split['training_episodes']), 'TestEpisodes': len(split['test_episodes']),
              'TrainTempMin': f"{min(e['mean_soil_temp_c'] for e in inventory if e['training']):.1f}",
              'TrainTempMax': f"{max(e['mean_soil_temp_c'] for e in inventory if e['training']):.1f}",
              'CoolTempMin': f"{min(means):.1f}", 'CoolTempMax': f"{sorted(means)[2]:.1f}"}
    return {'weather_sha256': lib['sha256'], 'episodes': inventory,
            'dominant_episode': dominant['episode'], 'wet_test_windows': int((wet & ~train).sum()),
            'secondary_windows': int(branch.sum()), 'secondary_dominant_windows': int((branch & dom).sum()),
            'secondary_test_windows': int((branch & ~train).sum()), 'manuscript_values': values}


def stability_table(res: dict) -> str:
    labels = {'WarmSoil': r'Soil $+10~^\circ$C', 'WarmAir': r'Air $+4~^\circ$C',
              'Showers': 'Four showers', 'Drizzle': 'Daily drizzle', 'Seed': 'Cloud seeding',
              'Compact': 'Compaction', 'Biochar': 'Biochar'}
    variables = {'margin_mean_c': r'Thermal margin ($^\circ$C)',
                 'window_event_mm': 'Event rain (mm)', 'window_rain_total_mm': 'Window rain (mm)'}
    lines = [r'\begin{tabular}{@{}llrr@{}}', r'\toprule',
             r'Action & Quantity (folds selected) & Threshold range & Accuracy range (\%)\\', r'\midrule']
    for key, label in labels.items():
        r = res['questions'][key]
        cv = r['episode_cv']
        feature = r['first']['predictor']
        count = sum(x['predictor'] == feature for x in cv)
        vals = [x['reported_predictor_threshold'] for x in cv]
        acc = [100*x['reported_predictor_accuracy'] for x in cv]
        lines.append(f'{label} & {variables[feature]} ({count}/{len(cv)}) & '
                     f'{min(vals):.1f}--{max(vals):.1f} & {min(acc):.1f}--{max(acc):.1f}' + r'\\')
    return '\n'.join(lines + [r'\bottomrule', r'\end{tabular}', ''])



def fold_table(res, layered):
    """Every independently selected rule and its training-majority comparator."""
    labels = {'WarmSoil': r'Soil $+10~^\circ$C', 'WarmAir': r'Air $+4~^\circ$C',
              'Showers': 'Four showers', 'Drizzle': 'Daily drizzle', 'Seed': 'Cloud seeding',
              'Compact': 'Compaction', 'Biochar': 'Biochar'}
    variables = {'margin_mean_c': (r'Thermal margin ($^\circ$C)', 1),
                 'window_event_mm': ('Event rain (mm)', 1), 'event_mm': ('Event rain (mm)', 1),
                 'window_rain_total_mm': ('Window rain (mm)', 1), 'rain_mm': ('Window rain (mm)', 1),
                 'in_depth_m': ('Mixed-layer depth (cm)', 100), 'depth_m': ('Mixed-layer depth (cm)', 100),
                 'in_retention_b': ('Retention exponent', 1), 'retention_b': ('Retention exponent', 1),
                 'const_offroad_bd_max_increase_g_cm3': (r'Density increment (g cm$^{-3}$)', 1),
                 'wetted_depth_m': ('Wetted depth (cm)', 100),
                 'window_event_days': ('Rain-event days', 1),
                 'dry_activity_floor': ('Dry activity floor', 1)}
    head = r'Action & Fold & Selected quantity & Increase when & Rule (\%) & Frequent (\%)\\'
    lines = [r'\begin{longtable}{@{}lllr rr@{}}',
             r'\caption{Sign prediction in each held-out episode fold. Each rule selects its quantity and threshold on the training episodes; the comparator predicts their more frequent sign. Fold A holds out the July 2022 monsoon episode. Thresholds for the quantities selected in the primary split are summarised in Table~\ref{tab:condition_stability}.}\label{tab:condition_folds}\\',
             r'\toprule', head, r'\midrule\endfirsthead', r'\toprule', head, r'\midrule\endhead',
             r'\bottomrule\endfoot', r'\multicolumn{6}{l}{Mixed layer}\\']
    def rows(label, cv, field):
        for fold, v in zip('ABCD', cv):
            name, scale = variables[v[field]]
            thr = v['threshold'] * scale
            precision = 3 if v[field] == 'const_offroad_bd_max_increase_g_cm3' else 3 if v[field] == 'dry_activity_floor' else 2 if 'retention_b' in v[field] else 1
            side = v.get("increase_side") == "above" if "increase_side" in v else v["increase_above"]
            symbol = ">" if side else r"\le"
            lines.append(f"{label} & {fold} & {name} & ${symbol} {thr:.{precision}f}$ & {100*v['test_accuracy']:.1f} & {100*v['majority_accuracy_test']:.1f}" + r'\\')
    for key, label in labels.items():
        rows(label, res['questions'][key]['episode_cv'], 'predictor')
    lines.append(r'\midrule\multicolumn{6}{l}{Layered column}\\')
    for key, label in [('four','Four showers'), ('drizzle','Daily drizzle'),
                       ('irrigation10','Irrigation, 10 d'), ('compaction50','Compaction')]:
        rows(label, layered['levels'][key]['episode_cv'], 'quantity')
    return '\n'.join(lines + [r'\end{longtable}', ''])

def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--runs")
    ap.add_argument("--macros-only", action="store_true", help="rewrite the macros from the stored JSON")
    ap.add_argument("--out", default=str(ROOT / "reviews/v09/conditions.json"))
    ap.add_argument("--macros", default=str(ROOT / "paper/tables/v09_conditions_numbers.tex"))
    ap.add_argument("--seed", type=int, default=20261113)
    a = ap.parse_args()
    if a.macros_only:
        res = json.loads(Path(a.out).read_text())
        Path(a.macros).write_text(macros(res))
        (Path(a.macros).parent / "v10_condition_stability.tex").write_text(stability_table(res))
        layered = json.loads((ROOT / "reviews/v10/layered/layered.json").read_text())
        (Path(a.macros).parent / "v10_condition_folds.tex").write_text(fold_table(res, layered))
        return
    if not a.runs:
        raise SystemExit("--runs is required")
    res = {"output": OUTPUT, "design": "weather", "seed": a.seed, "questions": {}, "maintenance": {}}
    for key, (stem, level, label) in LEVELS.items():
        files = glob.glob(f"{a.runs}/weather/{stem}__{level}.parquet")
        if len(files) != 1:
            raise SystemExit(f"missing per-run table for {stem} level {level}")
        d = pd.read_parquet(files[0])
        r = analyse(d, a.seed)
        r.update(level=f"{stem}__{level}", label=label)
        res["questions"][key] = r
        if key in ("WarmSoil", "WarmAir"):
            res["maintenance"][key] = maintenance_against_uptake(d)
        f = r["first"]
        print(f"{key:9s} up {r['share_increase']:.3f} med {r['median_change_pct']:.3g} | {f['predictor']} "
              f"{f['increase_side']} {f['threshold']:.4g}: test {f['test_accuracy']:.3f} "
              f"(majority {r['majority_accuracy_test']:.3f}), two-level {r['two_level_test_accuracy']:.3f}; "
              f"up above {r['share_increase_above']:.3f} below {r['share_increase_below']:.3f}; "
              f"runs above {r['share_runs_above']:.3f}; informative {r['informative']}")
        for side, s in r["second"].items():
            if s is None:
                continue
            print(f"            {side}: {s['predictor']} {s['increase_side']} {s['threshold']:.4g} "
                  f"up above {s['share_increase_above']} below {s['share_increase_below']}")
        for q in r["ranking"][1:5]:
            print(f"            next: {q['predictor']} {q['increase_side']} {q['threshold']:.4g} test {q['test_accuracy']:.3f}")
    res["episode_diagnostics"] = episode_diagnostics(res)
    Path(a.out).write_text(json.dumps(res, indent=1) + "\n")
    Path(a.macros).write_text(macros(res))
    (Path(a.macros).parent / "v10_condition_stability.tex").write_text(stability_table(res))
    print(json.dumps(res["maintenance"], indent=1))


if __name__ == "__main__":
    main()
