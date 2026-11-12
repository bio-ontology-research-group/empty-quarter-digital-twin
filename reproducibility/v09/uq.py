"""v0.9 uncertainty sweep: task enumeration, one task, gathering with scenario strata (design D1).

Four input designs per question level (src/eq_biodt/v03/uq.py:DESIGNS):
  process     scenario fixed at the v0.8 reference (25 C, 1 mm/day, 1.8 mm, 996.2 hPa, 12 mm); process parameters
              (now including the dry-activity floor a0) and the chain's literature constants sampled;   -> answer (i)
  joint12     plus temperature, evaporative demand, air-dry water potential and pressure; 12 mm event; -> answer (ii)
  joint       plus the event depth from observed wet days (primary rain product);                   -> answer (ii)
  joint_nasa  as joint with the second rain product (sensitivity).
Strata (answer iii) are subsets of the A and B base rows of a joint design, split at the registry median (p50) of
the scenario input: hot_fast / mild_slow (temperature and, when sampled, evaporative demand both above / both below),
dry_start / wet_start (air-dry water potential below / above), and for designs with an event depth small_event /
large_event. Gate rule: v0.9 ('reads'). Direction shares are shares of model runs under the sampled assumptions.

Usage:
  python reproducibility/v09/uq.py tasks --n 1024 --out DIR/tasks.json [--designs process,joint12,joint,joint_nasa]
  python reproducibility/v09/uq.py run --tasks DIR/tasks.json --task-index I --out RAW
  python reproducibility/v09/uq.py gather --raw RAW --out reviews/v09/uq
"""
from __future__ import annotations

import argparse
from dataclasses import asdict
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
for p in (ROOT / "src", ROOT):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

from eq_biodt.v03.composition import constants_sha256  # noqa: E402
from eq_biodt.v03.questions import QUESTIONS, evaluate  # noqa: E402
from eq_biodt.v03.scenario import load_scenario_ranges, scenario_ranges_sha256  # noqa: E402
from eq_biodt.v03.uq import (analyse, design, energy_central, energy_inputs, energy_settings, evaluate_rows,  # noqa: E402
                             extended_energy_rows, groups_for, inputs_for_spec, task_seed)
from eq_biodt.v03.uq_inputs import parameter_ranges_sha256  # noqa: E402
from reproducibility.v08.gather import _add_relative_changes, _round_floats  # noqa: E402

DEFAULT_OUT = ROOT / "reviews" / "v09" / "uq"
ALL_DESIGNS = ("process", "joint12", "joint", "joint_nasa")
DETERMINED = 0.95
CENTRAL_A0 = None          # central evaluation uses the registry value of a0 (set in central_params)


def level_key(design_name: str, slug: str, series: str, level: int) -> str:
    return f"v09|{design_name}|{slug}|{series}|{int(level)}"


def _spec(slug: str, series: str, level: int):
    q = QUESTIONS[slug]
    return next(s for s in q.series if s.id == series).levels[int(level)]


def enumerate_tasks(n: int = 1024, chunk_rows: int = 1000, designs=ALL_DESIGNS, n_by_design: dict | None = None) -> list[dict]:
    tasks = []
    for dname in designs:
        nd = int((n_by_design or {}).get(dname, n))
        for slug, q in QUESTIONS.items():
            for s in q.series:
                for li, spec in enumerate(s.levels):
                    inps = inputs_for_spec(spec, design=dname)
                    total = nd * (len(inps) + 2 + len(groups_for(inps)))
                    for c, start in enumerate(range(0, total, chunk_rows)):
                        tasks.append({"key": f"{dname}|{slug}|{s.id}|{li}|{c}", "design": dname, "slug": slug,
                                      "series": s.id, "level": li, "rows": [start, min(start + chunk_rows, total)],
                                      "n": nd, "d": len(inps), "total_rows": total})
    return tasks


def run_task(tasks, idx: int, out_dir: Path) -> Path:
    t = (json.loads(Path(tasks).read_text()) if isinstance(tasks, (str, Path)) else tasks)[int(idx)]
    spec = _spec(t["slug"], t["series"], t["level"])
    inps = inputs_for_spec(spec, design=t["design"])
    seed = task_seed(level_key(t["design"], t["slug"], t["series"], t["level"]))
    rows = design(inps, int(t["n"]), seed)[t["rows"][0]:t["rows"][1]]
    en = energy_settings(inps, int(t["n"]), seed, t["rows"][0], t["rows"][1])     # v0.9 D9 energy budget
    outputs = evaluate_rows(spec, inps, rows, closure="reads", energy=en)
    for o in outputs:                                           # keep the JSON small and serialisable
        o.pop("__capacity__", None)
    payload = {**t, "level_seed": seed, "constants_sha256": constants_sha256(),
               "parameter_ranges_sha256": parameter_ranges_sha256(), "scenario_ranges_sha256": scenario_ranges_sha256(),
               "outputs": outputs}
    out = Path(out_dir) / (t["key"].replace("|", "__") + ".json")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(payload, sort_keys=True, allow_nan=False) + "\n")
    return out


def central_params() -> dict:
    from eq_biodt.v03.uq_inputs import load_parameter_ranges
    reg = load_parameter_ranges()
    return {k: float(e["value"]) for k, e in reg.items() if e.get("since", "0.8") != "0.8"}   # a0, W_c at central values


def strata_masks(inps, base_rows: np.ndarray) -> dict[str, np.ndarray]:
    """Boolean masks over the 2n base rows (A then B) for each stratum present in the design."""
    reg = load_scenario_ranges()
    col = {i.name: j for j, i in enumerate(inps) if i.kind == "scenario"}
    med = {k: float(reg[k]["quantiles"]["p50"]) for k in col}
    out: dict[str, np.ndarray] = {}
    if "temp_c" in col:
        hot = base_rows[:, col["temp_c"]] > med["temp_c"]
        mild = ~hot
        if "evaporation_mm" in col:
            fast = base_rows[:, col["evaporation_mm"]] > med["evaporation_mm"]
            hot, mild = hot & fast, mild & ~fast
        out["hot_fast"], out["mild_slow"] = hot, mild
    if "psi_air_dry_mpa" in col:
        dry = base_rows[:, col["psi_air_dry_mpa"]] < med["psi_air_dry_mpa"]
        out["dry_start"], out["wet_start"] = dry, ~dry
    for ev in ("event_mm", "event_mm_nasapower"):
        if ev in col:
            small = base_rows[:, col[ev]] < med[ev]
            out["small_event"], out["large_event"] = small, ~small
    return out


def summarise(values: list) -> dict:
    v = np.array([float(x) for x in values if x is not None], dtype=float)
    if v.size == 0:
        return {"n": 0, "refused": len(values)}
    q05, q25, q50, q75, q95 = (float(x) for x in np.quantile(v, [.05, .25, .5, .75, .95]))
    fn, fz, fp = (float(np.mean(v < 0)), float(np.mean(v == 0)), float(np.mean(v > 0)))
    return {"n": int(v.size), "refused": int(len(values) - v.size), "median": q50, "q05": q05, "q25": q25, "q75": q75,
            "q95": q95, "frac_neg": fn, "frac_zero": fz, "frac_pos": fp, "determined": bool(max(fn, fp) >= DETERMINED),
            "direction": "decrease" if fn >= DETERMINED else "increase" if fp >= DETERMINED else "not determined"}


def _gather_level(item) -> tuple:
    (dname, slug, sid, li), paths, boot = item
    chunks = sorted((json.loads(fp.read_text()) for fp in paths), key=lambda c: c["rows"][0])
    n = int(chunks[0]["n"])
    spec = _spec(slug, sid, li)
    inps = inputs_for_spec(spec, design=dname)
    nb = len(inps) + 2 + len(groups_for(inps))
    rows, pos = [], 0
    for c in chunks:
        if c["rows"][0] != pos:
            raise ValueError(f"gap in {dname}|{slug}|{sid}|{li} at row {pos}")
        rows.extend(c["outputs"])
        pos = c["rows"][1]
    if pos != n * nb:
        raise ValueError(f"incomplete {dname}|{slug}|{sid}|{li}: {pos} of {n * nb}")
    _add_relative_changes(rows)
    q = QUESTIONS[slug]
    keys = list(dict.fromkeys([*q.headline, *(k for k in rows[0] if not k.startswith("__"))]))
    seed = task_seed(level_key(dname, slug, sid, li))
    analysed = analyse(inps, n, rows, keys, boot=boot, seed=seed)
    strata = {}
    if dname != "process":
        base = design(inps, n, seed)[: 2 * n]
        for sname, m in strata_masks(inps, base).items():
            strata[sname] = {"share_of_runs": float(m.mean()),
                             "outputs": {k: summarise([rows[i].get(k) for i in np.flatnonzero(m)]) for k in keys}}
    energy = None
    if "__energy__" in rows[0]:
        ext = inps + energy_inputs()
        erows = extended_energy_rows(rows, n, len(inps), groups_for(inps))
        ekeys = [k for k in erows[0]]
        energy = {"inputs": [asdict(i) for i in energy_inputs()],
                  "outputs": analyse(ext, n, erows, ekeys, boot=boot, seed=seed),
                  "joint": {k: summarise([r.get(k) for r in erows[: 2 * n]]) for k in ekeys}, "strata": {}}
        if dname != "process":
            base = design(inps, n, seed)[: 2 * n]
            for sname, m in strata_masks(inps, base).items():
                energy["strata"][sname] = {"share_of_runs": float(m.mean()),
                                           "outputs": {k: summarise([erows[i].get(k) for i in np.flatnonzero(m)]) for k in ekeys}}
            tcol = next((j for j, i in enumerate(inps) if i.name == "temp_c"), None)
            if tcol is not None:                      # D10: energy outputs and uptake by soil-temperature bin
                edges = [15., 20., 25., 30., 35., 40., 45.]
                tv = base[:, tcol]
                bins = []
                for lo, hi in zip(edges[:-1], edges[1:]):
                    m = (tv >= lo) & (tv < hi)
                    if m.sum() == 0:
                        continue
                    idx = np.flatnonzero(m)
                    bins.append({"temp_c": [lo, hi], "runs": int(m.sum()),
                                 "outputs": {k: summarise([erows[i].get(k) for i in idx]) for k in ekeys},
                                 "uptake": {k: summarise([rows[i].get(k) for i in idx]) for k in keys}})
                energy["by_temperature"] = bins
    lvl = {"level": li, "label": spec.label, "x": spec.x, "n": n, "d": len(inps), "level_seed": seed,
           "inputs": [asdict(i) for i in inps], "outputs": analysed, "strata": strata,
           "joint": {k: summarise([r.get(k) for r in rows[: 2 * n]]) for k in keys}}
    if energy is not None:
        lvl["energy"] = energy
    if dname == "process":
        cen = evaluate(spec, params=central_params(), energy=[energy_central()] if energy is not None else None)
        if energy is not None:
            energy["central"] = (cen.get("__energy__") or [{}])[0]
        lvl.update({"central": {k: v for k, v in cen.items() if not k.startswith("__")},
                    "central_refused": cen.get("__refused__"), "central_deduced": cen.get("__deduced__", []),
                    "central_capacity": cen.get("__capacity__")})
    return dname, slug, sid, lvl


def _gather_docs(raw_dir: Path, boot: int = 500, jobs: int = 1) -> dict:
    # file names are <design>__<slug>__<series>__<level>__<chunk>.json; group by name, load one level at a time
    by_level: dict = {}
    for fp in sorted(Path(raw_dir).glob("*.json")):
        dname, slug, sid, li, _chunk = fp.stem.split("__")
        by_level.setdefault((dname, slug, sid, int(li)), []).append(fp)
    docs: dict = {}
    items = [(k, v, boot) for k, v in sorted(by_level.items())]
    if jobs > 1:
        from concurrent.futures import ProcessPoolExecutor
        with ProcessPoolExecutor(max_workers=jobs) as pool:
            results = list(pool.map(_gather_level, items, chunksize=1))
    else:
        results = [_gather_level(it) for it in items]
    for dname, slug, sid, lvl in results:
        q = QUESTIONS[slug]
        doc = docs.setdefault(dname, {}).setdefault(slug, {"slug": slug, "theme": q.theme, "design": dname,
                                                           "headline": list(q.headline), "series": {}})
        doc["series"].setdefault(sid, {"id": sid, "label_plain": next(s.label_plain for s in q.series if s.id == sid),
                                       "label_science": next(s.label_science for s in q.series if s.id == sid),
                                       "levels": []})["levels"].append(lvl)
    for dname, by_slug in docs.items():
        for slug, doc in by_slug.items():
            order = [s.id for s in QUESTIONS[slug].series]
            doc["series"] = [doc["series"][s] for s in order if s in doc["series"]]
            for s in doc["series"]:
                s["levels"].sort(key=lambda l: l["level"])
            doc.update({"constants_sha256": constants_sha256(), "parameter_ranges_sha256": parameter_ranges_sha256(),
                        "scenario_ranges_sha256": scenario_ranges_sha256(),
                        "wording": "direction shares are shares of model runs under the sampled assumptions, not probabilities"})
    return docs


def gather(raw_dir: Path, out_dir: Path = DEFAULT_OUT, boot: int = 500, jobs: int = 1) -> list[Path]:
    docs = _round_floats(_gather_docs(raw_dir, boot, jobs))
    written = []
    for dname, by_slug in docs.items():
        for slug, doc in by_slug.items():
            p = Path(out_dir) / dname / f"{slug}.json"
            p.parent.mkdir(parents=True, exist_ok=True)
            p.write_text(json.dumps(doc, indent=1, sort_keys=True, allow_nan=False) + "\n")
            written.append(p)
    return written


def raw_digest(raw_dir: Path) -> str:
    h = hashlib.sha256()
    for fp in sorted(Path(raw_dir).glob("*.json")):
        h.update(hashlib.sha256(fp.read_bytes()).hexdigest().encode())
    return h.hexdigest()


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("tasks")
    a.add_argument("--n", type=int, default=1024)
    a.add_argument("--n-nasa", type=int, default=None)
    a.add_argument("--n-process", type=int, default=None)
    a.add_argument("--n-joint12", type=int, default=None)
    a.add_argument("--chunk-rows", type=int, default=1000)
    a.add_argument("--designs", default=",".join(ALL_DESIGNS))
    a.add_argument("--slugs", default=None)
    a.add_argument("--out", type=Path, required=True)
    r = sub.add_parser("run")
    r.add_argument("--tasks", type=Path, required=True)
    r.add_argument("--task-index", type=int, required=True)
    r.add_argument("--out", type=Path, required=True)
    g = sub.add_parser("gather")
    g.add_argument("--raw", type=Path, required=True)
    g.add_argument("--out", type=Path, default=DEFAULT_OUT)
    g.add_argument("--boot", type=int, default=500)
    g.add_argument("-j", "--jobs", type=int, default=1)
    args = ap.parse_args(argv)
    if args.cmd == "tasks":
        nbd = {k: v for k, v in (("joint_nasa", args.n_nasa), ("process", args.n_process), ("joint12", args.n_joint12)) if v}
        t = enumerate_tasks(args.n, args.chunk_rows, tuple(args.designs.split(",")), nbd)
        if args.slugs:
            keep = set(args.slugs.split(","))
            t = [x for x in t if x["slug"] in keep]
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(t, indent=1) + "\n")
        print(f"{len(t)} tasks, {sum(x['rows'][1] - x['rows'][0] for x in t)} evaluations -> {args.out}")
    elif args.cmd == "run":
        print(run_task(args.tasks, args.task_index, args.out))
    else:
        w = gather(args.raw, args.out, args.boot, args.jobs)
        print(f"gathered {len(w)} files; raw digest {raw_digest(args.raw)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
