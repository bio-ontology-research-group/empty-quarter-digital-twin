"""Real-weather sweep (v0.9): task enumeration, one task, gathering, convergence and per-run tables.

Designs (src/eq_biodt/v03/uq_weather.py): plain quasi-Monte-Carlo, scrambled Sobol' points, no Saltelli blocks.
  weather        every question level as a paired comparison in a real 14-day event window (hourly soil temperature);
  weather_daily  the levels of the warming question in the same windows and draws with the daily mean temperature only;
  weather_dry    baseline in dry windows (energy budget without rain);
  annual         annual budget per site-year and its change under eight interventions.
Draw i is point i of the Sobol' sequences, so `tasks --start N --n 2N` adds the draws N..2N-1 to an existing run.

Usage:
  python reproducibility/v09/weather_sweep.py tasks --n 8192 [--start 0] [--n-annual 2048] [--n-dry 8192] --out DIR/tasks.json
  python reproducibility/v09/weather_sweep.py run --tasks DIR/tasks.json --task-index I --out RAW
  python reproducibility/v09/weather_sweep.py gather --raw RAW [--out reviews/v09/uq] [-j 16]
  python reproducibility/v09/weather_sweep.py tables --raw RAW [--out reviews/v09/runs] [-j 16]
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
for p in (ROOT / "src", ROOT):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

from eq_biodt.v03 import uq_weather as UW  # noqa: E402
from eq_biodt.v03 import weather as WX  # noqa: E402
from eq_biodt.v03.composition import constants_sha256  # noqa: E402
from eq_biodt.v03.questions import QUESTIONS, LevelSpec  # noqa: E402
from eq_biodt.v03.scenario import scenario_ranges_sha256  # noqa: E402
from eq_biodt.v03.uq import ENERGY_RAW_KEYS, task_seed  # noqa: E402
from eq_biodt.v03.uq_inputs import parameter_ranges_sha256  # noqa: E402
from reproducibility.v08.gather import _add_relative_changes, _round_floats  # noqa: E402

DEFAULT_OUT = ROOT / "reviews" / "v09" / "uq"
RUNS_OUT = ROOT / "reviews" / "v09" / "runs"
DETERMINED = 0.95
SHIFT_LIMIT = 0.05
DRY_SPEC = LevelSpec("Dry window, no intervention", "dry", {}, [], {}, [])
DAILY_SLUGS = ("hotter",)
ENERGY_HEADLINE = ("power_w_m2", "nstar_culture_cells_g", "nstar_basal_cells_g", "power_change_pct", "nstar_change_pct")
BIN_KEYS = ("h2_uptake_change_pct", "co_uptake_change_pct", "power_change_pct", "nstar_change_pct", "maintenance_change_pct",
            "base_h2_umol_m2", "base_co_umol_m2", "base_power_w_m2", "base_nstar_culture_cells_g", "base_nstar_basal_cells_g",
            "base_maintenance_culture_w_cell", "base_maintenance_basal_w_cell", "h2_uptake_umol_m2", "nstar_basal_cells_g")
TEMP_EDGES = [10.0, 12.5, 15.0, 17.5, 20.0, 22.5, 25.0, 27.5, 30.0, 32.5, 35.0, 37.5, 40.0, 42.5, 45.0]


def level_key(design: str, slug: str, series: str, level: int) -> str:
    return f"v09|{design}|{slug}|{series}|{int(level)}"


def spec_of(design: str, slug: str, series: str, level: int) -> LevelSpec:
    if design == "weather_dry":
        return DRY_SPEC
    return next(s for s in QUESTIONS[slug].series if s.id == series).levels[int(level)]


def base_design(design: str) -> str:
    return "weather" if design == "weather_daily" else design


def levels_of(design: str) -> list[tuple[str, str, int]]:
    if design == "weather_dry":
        return [("baseline", "dry-window", 0)]
    if design == "annual":
        return [("annual", "site-years", 0)]
    slugs = DAILY_SLUGS if design == "weather_daily" else tuple(QUESTIONS)
    return [(slug, s.id, li) for slug in slugs for s in QUESTIONS[slug].series for li in range(len(s.levels))]


def enumerate_tasks(n: dict, start: dict | None = None, chunk: dict | None = None, rep: int = 0,
                    levels: set | None = None) -> list[dict]:
    """n, start, chunk: per design. A task is the draws [a, b) of one level; chunk index = a // chunk rows.
    rep > 0: replicate rep of the design with independent scramble seeds (sign-stability check, v0.10); levels: only
    these (slug, series, level) triples."""
    tasks = []
    for design, nd in n.items():
        if not nd:
            continue
        ch = int((chunk or {}).get(design, 16 if design == "annual" else 1024))
        s0 = int((start or {}).get(design, 0))
        if s0 % ch:
            raise ValueError("start must be a multiple of the chunk length")
        for slug, sid, li in levels_of(design):
            if levels is not None and (slug, sid, li) not in levels:
                continue
            for a in range(s0, int(nd), ch):
                t = {"key": f"{design}|{slug}|{sid}|{li}|{a // ch}", "design": design, "slug": slug, "series": sid,
                     "level": li, "rows": [a, min(a + ch, int(nd))]}
                if rep:
                    t["rep"] = int(rep)
                tasks.append(t)
    return tasks


def strip_profile(win: dict) -> dict:
    """The same window with the daily mean temperature only (no hourly profile), spin-up included."""
    drop = lambda days: [{k: v for k, v in f.items() if k != "temp_profile_c"} for f in days]
    return {**win, "forcing": drop(win["forcing"]), "spinup": drop(win["spinup"])}


def run_task(tasks, idx: int, out_dir: Path) -> Path:
    t = (json.loads(Path(tasks).read_text()) if isinstance(tasks, (str, Path)) else tasks)[int(idx)]
    a, b = t["rows"]
    design = t["design"]
    rep = int(t.get("rep", 0))
    if rep and design != "weather":
        raise ValueError("replicates are defined for the weather design only")
    if design == "annual":
        outputs = UW.run_annual_rows(a, b)
        seed = task_seed("v09|annual|constants")
    else:
        spec = spec_of(design, t["slug"], t["series"], t["level"])
        # the daily-mean variant uses the draws and constants of the weather design (paired with it draw by draw)
        seed = task_seed(level_key(base_design(design), t["slug"], t["series"], t["level"]))
        if design == "weather_daily":
            outputs = []
            for d in UW.draws("weather", a, b, UW.constant_inputs(spec), seed):
                o = UW.evaluate_draw(spec, d, strip_profile(WX.window("event", d["window_index"])))
                o["draw"], o["window_index"] = d["draw"], d["window_index"]
                outputs.append(o)
        else:
            outputs = UW.run_rows(design, spec, seed, a, b, rep=rep)
            seed = UW.replicate_seed(seed, rep)
    payload = {**t, "level_seed": seed, "common_seed": UW.common_seed(base_design(design), rep),
               "constants_sha256": constants_sha256(), "parameter_ranges_sha256": parameter_ranges_sha256(),
               "scenario_ranges_sha256": scenario_ranges_sha256(), "weather_library_sha256": WX.library_sha256(),
               "outputs": outputs}
    out = Path(out_dir) / (t["key"].replace("|", "__") + ".json")
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = out.with_suffix(".tmp")
    tmp.write_text(json.dumps(payload, sort_keys=True, allow_nan=False) + "\n")
    tmp.replace(out)
    return out


# ---------------------------------------------------------------- summaries

def summarise(values) -> dict:
    v = np.array([float(x) for x in values if x is not None], dtype=float)
    total = len(values)
    if v.size == 0:
        return {"n": 0, "refused": int(total)}
    q05, q25, q50, q75, q95 = (float(x) for x in np.quantile(v, [.05, .25, .5, .75, .95]))
    fn, fz, fp = (float(np.mean(v < 0)), float(np.mean(v == 0)), float(np.mean(v > 0)))
    return {"n": int(v.size), "refused": int(total - v.size), "median": q50, "q05": q05, "q25": q25, "q75": q75,
            "q95": q95, "frac_neg": fn, "frac_zero": fz, "frac_pos": fp, "determined": bool(max(fn, fp) >= DETERMINED),
            "direction": "decrease" if fn >= DETERMINED else "increase" if fp >= DETERMINED else "not determined"}


def half_sample(values) -> dict:
    """Half-sample check of the rule used for the Saltelli design (uq.analyse): the median and the 5 and 95 % quantiles
    of the first half of the draws against all draws, as a fraction of the 5-95 % width of all draws. Integer-valued
    outputs are not flagged. Also the direction shares of both samples."""
    full = np.array([float(x) for x in values if x is not None], dtype=float)
    half = np.array([float(x) for x in values[: len(values) // 2] if x is not None], dtype=float)
    if full.size < 2 or half.size < 2:
        return {"checked": False}
    qf, qh = np.quantile(full, [.05, .5, .95]), np.quantile(half, [.05, .5, .95])
    span = float(qf[2] - qf[0])
    discrete = bool(np.all(full == np.round(full)))
    if span <= 1e-15 * max(1.0, abs(float(qf[1]))):
        sh = [0.0, 0.0, 0.0]
    else:
        sh = [float(abs(a - b) / span) for a, b in zip(qh, qf)]
    return {"checked": True, "discrete": discrete, "q05_shift": sh[0], "median_shift": sh[1], "q95_shift": sh[2],
            "median_flagged": bool(sh[1] > SHIFT_LIMIT and not discrete),
            "outer_flagged": bool(max(sh[0], sh[2]) > SHIFT_LIMIT and not discrete),
            "frac_neg_half": float(np.mean(half < 0)), "frac_pos_half": float(np.mean(half > 0)),
            "frac_neg_full": float(np.mean(full < 0)), "frac_pos_full": float(np.mean(full > 0))}


def flatten(row: dict) -> dict:
    """One raw row as a flat record: outputs of evaluate, energy outputs, and both arms (prefix base_ / int_)."""
    out = {k: v for k, v in row.items() if k not in ("energy", "baseline", "intervened", "deduced", "refused", "draw",
                                                      "window_index")}
    for k, v in (row.get("energy") or {}).items():
        out[k] = v
    for arm, pre in (("baseline", "base_"), ("intervened", "int_")):
        for k, v in (row.get(arm) or {}).items():
            out[pre + k] = v
    return out


def _load_level(paths: list[Path]) -> tuple[list[dict], dict]:
    chunks = sorted((json.loads(fp.read_text()) for fp in paths), key=lambda c: c["rows"][0])
    rows, pos = [], chunks[0]["rows"][0]
    if pos != 0:
        raise ValueError(f"{chunks[0]['key']}: draws do not start at 0")
    for c in chunks:
        if c["rows"][0] != pos:
            raise ValueError(f"gap in {c['key']} at draw {pos}")
        rows.extend(c["outputs"])
        pos = c["rows"][1]
    return rows, chunks[0]


def _strata_of(design: str) -> dict[str, np.ndarray]:
    return WX.strata(UW.WINDOW_KIND[base_design(design)])


def _gather_level(item) -> tuple:
    (design, slug, sid, li), paths = item
    rows, head = _load_level(paths)
    n = len(rows)
    spec = spec_of(design, slug, sid, li)
    flat = [flatten(r) for r in rows]
    _add_relative_changes(flat)
    keys = list(dict.fromkeys(k for f in flat for k in f if not isinstance(f[k], (str, list, dict, bool))))
    widx = np.array([r["window_index"] for r in rows])
    masks = {name: m[widx] for name, m in _strata_of(design).items()}
    col = {k: [f.get(k) for f in flat] for k in keys}
    refused = [r.get("refused") for r in rows]
    reasons: dict = {}
    for r in refused:
        if r is not None:
            key = r[:80]
            reasons[key] = reasons.get(key, 0) + 1
    lvl = {"level": li, "label": spec.label, "x": spec.x, "n": n, "level_seed": head["level_seed"],
           "common_seed": head["common_seed"], "refusal_fraction": float(np.mean([r is not None for r in refused])),
           "refusal_reasons": reasons,
           "joint": {k: summarise(col[k]) for k in keys},
           "convergence": {k: half_sample(col[k]) for k in keys},
           "strata": {name: {"share_of_runs": float(m.mean()),
                             "outputs": {k: summarise([col[k][i] for i in np.flatnonzero(m)]) for k in keys}}
                      for name, m in masks.items()},
           "deduced": sorted({k for r in rows for k in r.get("deduced", ())})}
    attrs = WX.attribute_table(UW.WINDOW_KIND[base_design(design)])
    tmean = attrs["mean_soil_temp_c"][widx]
    bins = []
    for lo, hi in zip(TEMP_EDGES[:-1], TEMP_EDGES[1:]):
        m = (tmean >= lo) & (tmean < hi)
        if m.sum() < 20:
            continue
        idx = np.flatnonzero(m)
        bins.append({"temp_c": [lo, hi], "runs": int(m.sum()), "mean_temp_c": float(tmean[m].mean()),
                     "outputs": {k: summarise([col[k][i] for i in idx]) for k in keys if k in BIN_KEYS}})
    lvl["by_temperature"] = bins
    return design, slug, sid, lvl


def _gather_annual(paths: list[Path]) -> dict:
    rows, head = _load_level(paths)
    n = len(rows)
    lib = WX.load_library()
    widx = np.array([r["window_index"] for r in rows])
    site = lib["years"][widx, 0]
    year = lib["years"][widx, 1]
    b = [r.get("baseline") or {} for r in rows]
    scale = lambda v: None if v is None else v / 1e3                      # umol -> mmol
    base = {"h2_mmol_m2_yr": [scale(x.get("h2_umol_m2")) for x in b], "co_mmol_m2_yr": [scale(x.get("co_umol_m2")) for x in b],
            "power_w_m2": [x.get("power_w_m2") for x in b], "power_h2_w_m2": [x.get("power_h2_w_m2") for x in b],
            "power_co_w_m2": [x.get("power_co_w_m2") for x in b],
            "nstar_culture_cells_g": [x.get("nstar_culture_cells_g") for x in b],
            "nstar_basal_cells_g": [x.get("nstar_basal_cells_g") for x in b],
            "maintenance_culture_w_cell": [x.get("maintenance_culture_w_cell") for x in b],
            "maintenance_basal_w_cell": [x.get("maintenance_basal_w_cell") for x in b],
            "event_share_h2": [x.get("event_share_h2") for x in b], "event_share_co": [x.get("event_share_co") for x in b],
            "days_max_above_th_h2": [x.get("days_max_above_th_h2") for x in b]}
    doc = {"design": "annual", "n": n, "common_seed": head["common_seed"], "constants_seed": head["level_seed"],
           "site_years": int(len(lib["years"])), "sites": int(len(lib["sites"])),
           "baseline_refusal_fraction": float(np.mean([r.get("baseline_refused") is not None for r in rows])),
           "baseline": {k: summarise(v) for k, v in base.items()},
           "baseline_convergence": {k: half_sample(v) for k, v in base.items()}, "levels": {}, "per_site": [],
           "per_year": {}}
    for name, (slug, sid, li, over) in UW.ANNUAL_LEVELS.items():
        lv = [r["levels"][name] for r in rows]
        keys = ("h2_change_pct", "co_change_pct", "power_change_pct", "nstar_change_pct", "maintenance_change_pct",
                "h2_umol_m2", "nstar_basal_cells_g", "nstar_culture_cells_g")
        doc["levels"][name] = {"question": slug, "series": sid, "level": li, "label": UW.annual_spec(slug, sid, li).label,
                               "constants_fixed": over or {},
                               "refusal_fraction": float(np.mean([x["refused"] is not None for x in lv])),
                               "outputs": {k: summarise([x.get(k) for x in lv]) for k in keys},
                               "convergence": {k: half_sample([x.get(k) for x in lv]) for k in keys}}
    order = np.argsort(lib["lon"])
    for s in order:
        m = np.flatnonzero(site == s)
        doc["per_site"].append({"site": lib["sites"][s], "longitude": float(lib["lon"][s]), "latitude": float(lib["lat"][s]),
                                "runs": int(len(m)),
                                **{k: summarise([base[k][i] for i in m]) for k in
                                   ("h2_mmol_m2_yr", "co_mmol_m2_yr", "nstar_basal_cells_g", "nstar_culture_cells_g",
                                    "event_share_h2", "days_max_above_th_h2")}})
    for y in sorted(set(year.tolist())):
        m = np.flatnonzero(year == y)
        doc["per_year"][str(y)] = {"runs": int(len(m)), **{k: summarise([base[k][i] for i in m]) for k in
                                                           ("h2_mmol_m2_yr", "nstar_basal_cells_g", "event_share_h2")}}
    return doc


def _group(raw_dir: Path) -> dict:
    by_level: dict = {}
    for fp in sorted(Path(raw_dir).glob("*.json")):
        design, slug, sid, li, _chunk = fp.stem.split("__")
        by_level.setdefault((design, slug, sid, int(li)), []).append(fp)
    return by_level


def gather(raw_dir: Path, out_dir: Path = DEFAULT_OUT, jobs: int = 1) -> list[Path]:
    by_level = _group(raw_dir)
    written = []
    annual = [v for k, v in by_level.items() if k[0] == "annual"]
    items = sorted((k, v) for k, v in by_level.items() if k[0] != "annual")
    if jobs > 1:
        from concurrent.futures import ProcessPoolExecutor
        with ProcessPoolExecutor(max_workers=jobs) as pool:
            results = list(pool.map(_gather_level, items, chunksize=1))
    else:
        results = [_gather_level(it) for it in items]
    docs: dict = {}
    for design, slug, sid, lvl in results:
        if design == "weather_dry":
            doc = docs.setdefault(design, {}).setdefault(slug, {"slug": slug, "design": design, "series": {}})
            doc["series"].setdefault(sid, {"id": sid, "levels": []})["levels"].append(lvl)
            continue
        q = QUESTIONS[slug]
        doc = docs.setdefault(design, {}).setdefault(slug, {"slug": slug, "theme": q.theme, "design": design,
                                                           "headline": list(q.headline), "series": {}})
        doc["series"].setdefault(sid, {"id": sid, "label_plain": next(s.label_plain for s in q.series if s.id == sid),
                                       "label_science": next(s.label_science for s in q.series if s.id == sid),
                                       "levels": []})["levels"].append(lvl)
    lib = WX.load_library()
    for design, by_slug in docs.items():
        for slug, doc in by_slug.items():
            order = [s.id for s in QUESTIONS[slug].series] if slug in QUESTIONS else list(doc["series"])
            doc["series"] = [doc["series"][s] for s in order if s in doc["series"]]
            for s in doc["series"]:
                s["levels"].sort(key=lambda l: l["level"])
            kind = UW.WINDOW_KIND[base_design(design)]
            doc.update({"constants_sha256": constants_sha256(), "parameter_ranges_sha256": parameter_ranges_sha256(),
                        "scenario_ranges_sha256": scenario_ranges_sha256(), "weather_library_sha256": lib["sha256"],
                        "windows": WX.count(kind), "window_kind": kind,
                        "strata_share_of_windows": {k: float(m.mean()) for k, m in WX.strata(kind).items()},
                        "wording": "direction shares are shares of model runs under the sampled assumptions in real "
                                   "windows, not probabilities"})
            p = Path(out_dir) / design / f"{slug}.json"
            p.parent.mkdir(parents=True, exist_ok=True)
            p.write_text(json.dumps(_round_floats(doc), indent=1, sort_keys=True, allow_nan=False) + "\n")
            written.append(p)
    if annual:
        doc = _gather_annual(annual[0])
        doc.update({"constants_sha256": constants_sha256(), "parameter_ranges_sha256": parameter_ranges_sha256(),
                    "scenario_ranges_sha256": scenario_ranges_sha256(), "weather_library_sha256": lib["sha256"]})
        p = Path(out_dir) / "annual" / "annual.json"
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(json.dumps(_round_floats(doc), indent=1, sort_keys=True, allow_nan=False) + "\n")
        written.append(p)
    return written


# ---------------------------------------------------------------- convergence record

def convergence(uq_dir: Path = DEFAULT_OUT) -> dict:
    """Half-sample check over every level of the weather design (headline uptake output of the question and the energy
    outputs), of the dry design and of the annual design. Returns counts and the list of flagged outputs."""
    out: dict = {"rule": "median, 5 % and 95 % quantile of the first N/2 draws against all N draws; flagged when the shift "
                         "exceeds 5 % of the 5-95 % width of all draws (integer-valued outputs excluded)"}
    for design in ("weather", "weather_daily", "weather_dry"):
        d = Path(uq_dir) / design
        if not d.exists():
            continue
        levels = checked = 0
        med, outer, n_draws = [], [], set()
        for f in sorted(d.glob("*.json")):
            doc = json.loads(f.read_text())
            for s in doc["series"]:
                for lvl in s["levels"]:
                    levels += 1
                    n_draws.add(lvl["n"])
                    keys = [k for k in (*doc.get("headline", ()), *(x for x in lvl["joint"] if x.endswith("change_pct")),
                                        *ENERGY_HEADLINE) if k in lvl["convergence"]]
                    for k in dict.fromkeys(keys):
                        c = lvl["convergence"][k]
                        if not c.get("checked"):
                            continue
                        checked += 1
                        tag = f"{doc['slug']}|{s['id']}|{lvl['level']}|{k}"
                        if c["median_flagged"]:
                            med.append(tag)
                        if c["outer_flagged"]:
                            outer.append(tag)
        out[design] = {"n": sorted(n_draws), "levels": levels, "outputs_checked": checked, "median_flagged": med,
                       "outer_flagged": outer, "levels_median_flagged": len({t.rsplit("|", 1)[0] for t in med}),
                       "levels_outer_flagged": len({t.rsplit("|", 1)[0] for t in outer})}
    a = Path(uq_dir) / "annual" / "annual.json"
    if a.exists():
        doc = json.loads(a.read_text())
        med, outer, checked = [], [], 0
        groups = [("baseline", doc["baseline_convergence"])] + [(k, v["convergence"]) for k, v in doc["levels"].items()]
        for name, conv in groups:
            for k, c in conv.items():
                if not c.get("checked"):
                    continue
                checked += 1
                if c["median_flagged"]:
                    med.append(f"{name}|{k}")
                if c["outer_flagged"]:
                    outer.append(f"{name}|{k}")
        out["annual"] = {"n": [doc["n"]], "outputs_checked": checked, "median_flagged": med, "outer_flagged": outer}
    return out


# ---------------------------------------------------------------- per-run tables

def _table_level(item) -> tuple:
    (design, slug, sid, li), paths, out_dir = item
    import pandas as pd
    rows, head = _load_level(paths)
    n = len(rows)
    kind = UW.WINDOW_KIND[base_design(design)]
    lib = WX.load_library()
    if design == "annual":
        cin, seed = UW.annual_constant_inputs(), task_seed("v09|annual|constants")
    else:
        spec = spec_of(design, slug, sid, li)
        cin, seed = UW.constant_inputs(spec), head["level_seed"]
    dr = UW.draws(base_design(design), 0, n, cin, seed)
    widx = np.array([d["window_index"] for d in dr])
    if any(r["window_index"] != d["window_index"] or r["draw"] != d["draw"] for r, d in zip(rows, dr)):
        raise ValueError(f"{design}|{slug}|{sid}|{li}: the stored draws do not match the regenerated design")
    cols: dict = {"draw": [d["draw"] for d in dr], "window_index": widx}
    tab = lib[{"event": "event", "dry": "dry", "year": "years"}[kind]]
    cols["window_id"] = [f"{kind}:{lib['sites'][int(tab[i, 0])]}:" + (str(int(tab[i, 1])) if kind == "year" else str(lib["dates"][int(tab[i, 1])]))
                         for i in widx]
    cols["site"] = [lib["sites"][int(tab[i, 0])] for i in widx]
    attrs = WX.attribute_table(kind)
    for k, v in attrs.items():
        cols["window_" + k] = v[widx]
    if kind != "year":
        cols["window_season"] = [WX.season_of(m) for m in attrs["month"][widx]]
    for name, m in WX.strata(kind).items():
        cols["stratum_" + name] = m[widx]
    for group, pre in (("scenario", "in_"), ("energy", "in_"), ("params", "in_"), ("constants", "const_")):
        for k in dr[0][group]:
            cols[pre + k] = [d[group][k] for d in dr]
    written = []
    out_dir = Path(out_dir) / design
    out_dir.mkdir(parents=True, exist_ok=True)
    if design == "annual":
        for name in UW.ANNUAL_LEVELS:
            c = dict(cols)
            c["baseline_refused"] = [r.get("baseline_refused") is not None for r in rows]
            for k in sorted({k for r in rows for k in (r.get("baseline") or {})}):
                c["base_" + k] = [(r.get("baseline") or {}).get(k) for r in rows]
            lv = [r["levels"][name] for r in rows]
            c["refused"] = [x["refused"] is not None for x in lv]
            c["refusal_reason"] = [x["refused"] or "" for x in lv]
            for k in lv[0]:
                if k != "refused":
                    c["int_" + k] = [x.get(k) for x in lv]
            f = out_dir / f"annual__{name}.parquet"
            pd.DataFrame(c).to_parquet(f, compression="zstd", index=False)
            written.append(f)
        return design, written
    flat = [flatten(r) for r in rows]
    _add_relative_changes(flat)
    cols["refused"] = [r.get("refused") is not None for r in rows]
    cols["refusal_reason"] = [r.get("refused") or "" for r in rows]
    for k in dict.fromkeys(k for f in flat for k in f):
        v = [f.get(k) for f in flat]
        if any(isinstance(x, (dict, list)) for x in v):
            continue
        cols[k] = v
    f = out_dir / f"{slug}__{sid}__{li}.parquet"
    df = pd.DataFrame(cols)
    for c in df.columns:
        if df[c].dtype == object and c not in ("window_id", "site", "refusal_reason", "window_season"):
            df[c] = pd.to_numeric(df[c], errors="coerce")
    df.to_parquet(f, compression="zstd", index=False)
    written.append(f)
    return design, written


def tables(raw_dir: Path, out_dir: Path = RUNS_OUT, jobs: int = 1) -> list[Path]:
    items = [(k, v, out_dir) for k, v in sorted(_group(raw_dir).items())]
    if jobs > 1:
        from concurrent.futures import ProcessPoolExecutor
        with ProcessPoolExecutor(max_workers=jobs) as pool:
            res = list(pool.map(_table_level, items, chunksize=1))
    else:
        res = [_table_level(it) for it in items]
    return [f for _, fs in res for f in fs]


def raw_digest(raw_dir: Path) -> str:
    h = hashlib.sha256()
    for fp in sorted(Path(raw_dir).glob("*.json")):
        h.update(hashlib.sha256(fp.read_bytes()).hexdigest().encode())
    return h.hexdigest()


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("tasks")
    a.add_argument("--n", type=int, default=8192)
    a.add_argument("--start", type=int, default=0)
    a.add_argument("--n-daily", type=int, default=None)
    a.add_argument("--n-dry", type=int, default=None)
    a.add_argument("--n-annual", type=int, default=2048)
    a.add_argument("--start-annual", type=int, default=0)
    a.add_argument("--designs", default="weather,weather_daily,weather_dry,annual")
    a.add_argument("--slugs", default=None)
    a.add_argument("--chunk", type=int, default=1024)
    a.add_argument("--chunk-annual", type=int, default=16)
    a.add_argument("--rep", type=int, default=0, help="replicate with independent scramble seeds (weather design)")
    a.add_argument("--levels", type=Path, default=None, help="JSON list of [slug, series, level] to run")
    a.add_argument("--out", type=Path, required=True)
    r = sub.add_parser("run")
    r.add_argument("--tasks", type=Path, required=True)
    r.add_argument("--task-index", type=int, required=True)
    r.add_argument("--out", type=Path, required=True)
    for name in ("gather", "tables"):
        g = sub.add_parser(name)
        g.add_argument("--raw", type=Path, required=True)
        g.add_argument("--out", type=Path, default=DEFAULT_OUT if name == "gather" else RUNS_OUT)
        g.add_argument("-j", "--jobs", type=int, default=1)
    c = sub.add_parser("convergence")
    c.add_argument("--uq", type=Path, default=DEFAULT_OUT)
    args = ap.parse_args(argv)
    if args.cmd == "tasks":
        want = set(args.designs.split(","))
        n = {"weather": args.n, "weather_daily": args.n_daily or args.n, "weather_dry": args.n_dry or args.n,
             "annual": args.n_annual}
        start = {"weather": args.start, "weather_daily": args.start, "weather_dry": args.start, "annual": args.start_annual}
        chunk = {"weather": args.chunk, "weather_daily": args.chunk, "weather_dry": args.chunk, "annual": args.chunk_annual}
        lv = {tuple(x) for x in json.loads(args.levels.read_text())} if args.levels else None
        t = enumerate_tasks({k: v for k, v in n.items() if k in want}, start, chunk, args.rep, lv)
        if args.slugs:
            keep = set(args.slugs.split(","))
            t = [x for x in t if x["slug"] in keep]
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(t, indent=1) + "\n")
        print(f"{len(t)} tasks, {sum(x['rows'][1] - x['rows'][0] for x in t)} draws -> {args.out}")
    elif args.cmd == "run":
        print(run_task(args.tasks, args.task_index, args.out))
    elif args.cmd == "gather":
        w = gather(args.raw, args.out, args.jobs)
        print(f"gathered {len(w)} files; raw digest {raw_digest(args.raw)}")
    elif args.cmd == "tables":
        w = tables(args.raw, args.out, args.jobs)
        print(f"wrote {len(w)} tables, {sum(f.stat().st_size for f in w) / 1e6:.1f} MB")
    else:
        print(json.dumps(convergence(args.uq), indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
