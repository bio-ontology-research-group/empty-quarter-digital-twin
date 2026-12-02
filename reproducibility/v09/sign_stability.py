"""Sign stability of near-threshold answers in the primary real-weather design (v0.10).

An answer is near the threshold when the share of runs with the majority sign of the change in H2 uptake
(h2_uptake_change_pct) lies in [0.90, 0.99) in the primary design (reviews/v09/uq/weather). Each such level is rerun in
REPS further independent replicates of the design: other scramble seeds of the common stream (window, scenario, energy
inputs, process parameters) and of the level's constant stream (src/eq_biodt/v03/uq_weather.py, `rep`), the same number
of draws as the primary run. The range of the majority-sign share over the primary run and the replicates is reported.

Usage:
  python reproducibility/v09/sign_stability.py select [--primary reviews/v09/uq/weather] --out LEVELS.json
  python reproducibility/v09/sign_stability.py tasks --levels LEVELS.json [--reps 5] --out TASKS.json
      (then run TASKS.json with reproducibility/v09/run_tasks.py --script weather into RAW)
  python reproducibility/v09/sign_stability.py gather --raw RAW [--primary reviews/v09/uq/weather]
Writes reviews/v09/uq/sign_stability.json, paper/tables/v09_sign_stability_numbers.tex (macros) and
paper/tables/v09_sign_stability_table.tex (supplement table).
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
for p in (ROOT / "src", ROOT):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

import numpy as np  # noqa: E402

LOW, HIGH = 0.90, 0.99
KEY = "h2_uptake_change_pct"
REPS = 5
PRIMARY = ROOT / "reviews/v09/uq/weather"
OUT_JSON = ROOT / "reviews/v09/uq/sign_stability.json"
OUT_MACROS = ROOT / "paper/tables/v09_sign_stability_numbers.tex"
OUT_TABLE = ROOT / "paper/tables/v09_sign_stability_table.tex"
WORDS = ("Zero", "One", "Two", "Three", "Four", "Five", "Six", "Seven", "Eight", "Nine")


def majority(s: dict) -> tuple[str, float]:
    fn, fp = float(s["frac_neg"]), float(s["frac_pos"])
    return ("decrease", fn) if fn >= fp else ("increase", fp)


def near_threshold(primary: Path = PRIMARY) -> list[dict]:
    out = []
    for f in sorted(Path(primary).glob("*.json")):
        doc = json.loads(f.read_text())
        for s in doc["series"]:
            for lvl in s["levels"]:
                j = lvl["joint"].get(KEY) or {}
                if "frac_neg" not in j:
                    continue
                sign, share = majority(j)
                if LOW <= share < HIGH:
                    out.append({"slug": doc["slug"], "series": s["id"], "level": int(lvl["level"]),
                                "label": f"{doc['slug'].replace('-', ' ')}: {lvl['label']}",
                                "n": int(lvl["n"]), "sign": sign, "share": share})
    return out


def macro_prefix(slug: str, series: str, level: int) -> str:
    from reproducibility.v09.paper_numbers import WX_PREFIXES
    p = WX_PREFIXES.get((slug, series, int(level)))
    if p:
        return p
    camel = lambda t: "".join(w.capitalize() for w in t.replace("_", "-").split("-") if w.isalpha())
    return "Q" + camel(slug) + camel(series) + WORDS[int(level)]


def tasks(levels: list[dict], reps: int = REPS) -> list[dict]:
    from reproducibility.v09.weather_sweep import enumerate_tasks
    out = []
    for rep in range(1, reps + 1):
        for lv in levels:
            for t in enumerate_tasks({"weather": lv["n"]}, rep=rep, levels={(lv["slug"], lv["series"], lv["level"])}):
                t["key"] = t["key"].rsplit("|", 1)[0] + f"|r{rep}c{t['key'].rsplit('|', 1)[1]}"
                out.append(t)
    return out


def gather(raw: Path, primary: Path = PRIMARY) -> dict:
    from reproducibility.v08.gather import _add_relative_changes
    from reproducibility.v09.weather_sweep import flatten
    levels = {(x["slug"], x["series"], x["level"]): x for x in near_threshold(primary)}
    vals: dict = {}
    for fp in sorted(Path(raw).glob("*.json")):
        c = json.loads(fp.read_text())
        flat = [flatten(r) for r in c["outputs"]]
        _add_relative_changes(flat)
        vals.setdefault((c["slug"], c["series"], int(c["level"]), int(c["rep"])), []).append((c["rows"][0], flat))
    out = []
    for key, lv in levels.items():
        reps = []
        for (slug, sid, li, rep), chunks in sorted(vals.items()):
            if (slug, sid, li) != key:
                continue
            chunks.sort(key=lambda x: x[0])
            v = np.array([r[KEY] for _, fl in chunks for r in fl if r.get(KEY) is not None], dtype=float)
            n = sum(len(fl) for _, fl in chunks)
            if n != lv["n"]:
                raise ValueError(f"{key} replicate {rep}: {n} of {lv['n']} draws")
            share = float(np.mean(v < 0)) if lv["sign"] == "decrease" else float(np.mean(v > 0))
            reps.append({"rep": rep, "draws": n, "evaluated": int(v.size), "share": share})
        shares = [lv["share"]] + [r["share"] for r in reps]
        out.append({**lv, "prefix": macro_prefix(*key), "replicates": reps, "share_min": min(shares),
                    "share_max": max(shares), "replicate_min": min((r["share"] for r in reps), default=None),
                    "replicate_max": max((r["share"] for r in reps), default=None),
                    "crosses_threshold": bool(min(shares) < 0.95 <= max(shares))})
    return {"rule": f"levels of the primary real-weather design whose majority-sign share of {KEY} lies in "
                    f"[{LOW}, {HIGH}); each rerun in independent replicates with other scramble seeds of every Sobol' "
                    "stream, at the draw count of the primary run",
            "threshold_determined": 0.95, "replicates": max((len(x["replicates"]) for x in out), default=0),
            "levels": out}


def write(doc: dict) -> None:
    OUT_JSON.write_text(json.dumps(doc, indent=1) + "\n")
    pct = lambda x: f"{100 * x:.1f}"
    m = ["% Generated by reproducibility/v09/sign_stability.py from reviews/v09/uq/sign_stability.json; do not edit.",
         f"\\newcommand{{\\SignStabLevels}}{{{len(doc['levels'])}}}",
         f"\\newcommand{{\\SignStabReplicates}}{{{doc['replicates']}}}",
         f"\\newcommand{{\\SignStabCrossing}}{{{sum(x['crosses_threshold'] for x in doc['levels'])}}}"]
    rows = []
    for x in doc["levels"]:
        p = x["prefix"]
        m += [f"\\newcommand{{\\{p}SignShareMin}}{{{pct(x['share_min'])}}}",
              f"\\newcommand{{\\{p}SignShareMax}}{{{pct(x['share_max'])}}}"]
        label = x["label"].replace("%", r"\%").replace("_", r"\_")
        rows.append(f"{label} & {x['sign']} & {pct(x['share'])} & "
                    f"{pct(x['share_min'])}--{pct(x['share_max'])} & {'yes' if x['crosses_threshold'] else 'no'} \\\\")
    OUT_MACROS.write_text("\n".join(m) + "\n")
    OUT_TABLE.write_text(
        "\\begin{tabular}{@{}p{5.2cm}lrrl@{}}\n\\toprule\n"
        "Answer (real-weather design) & Majority sign & Primary run (\\%) & Range over runs (\\%) & Crosses 95\\,\\% \\\\\n"
        "\\midrule\n" + "\n".join(rows) + "\n\\bottomrule\n\\end{tabular}\n")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("select")
    a.add_argument("--primary", type=Path, default=PRIMARY)
    a.add_argument("--out", type=Path, required=True)
    b = sub.add_parser("tasks")
    b.add_argument("--levels", type=Path, required=True)
    b.add_argument("--reps", type=int, default=REPS)
    b.add_argument("--out", type=Path, required=True)
    c = sub.add_parser("gather")
    c.add_argument("--raw", type=Path, required=True)
    c.add_argument("--primary", type=Path, default=PRIMARY)
    args = ap.parse_args(argv)
    if args.cmd == "select":
        lv = near_threshold(args.primary)
        args.out.write_text(json.dumps(lv, indent=1) + "\n")
        print(f"{len(lv)} levels near the threshold")
    elif args.cmd == "tasks":
        t = tasks(json.loads(args.levels.read_text()), args.reps)
        args.out.write_text(json.dumps(t, indent=1) + "\n")
        print(f"{len(t)} tasks, {sum(x['rows'][1] - x['rows'][0] for x in t)} draws")
    else:
        doc = gather(args.raw, args.primary)
        write(doc)
        print(f"{len(doc['levels'])} levels; crossing 95 %: {sum(x['crosses_threshold'] for x in doc['levels'])}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
