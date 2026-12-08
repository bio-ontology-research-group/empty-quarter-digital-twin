#!/usr/bin/env python3
"""Sign calculus of the causal knowledge graph against the simulated directions of the site-weather design.

Derives, for the 13 canonical actions and four outputs, the sign that the calculus of eq_biodt.v03.signs assigns on
the graph of the model, and compares it with the shares of runs of reviews/v09/weather.json.

Writes reviews/v11/sign_calculus.json, paper/tables/v11_sign_calculus.tex and paper/tables/v11_sign_numbers.tex.
`expectations()` returns {macro name: printed value} for the number checker."""
from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "src"))
from eq_biodt.v03 import signs  # noqa: E402

WEATHER = ROOT / "reviews/v09/weather.json"
OUT = ROOT / "reviews/v11/sign_calculus.json"
TABLES = ROOT / "paper/tables"
TEX_LABEL = {"+4 $^\\circ$C air with faster drying": "+4 °C air with faster drying",
             "+10 $^\\circ$C soil, fixed evaporation": "+10 °C soil, fixed evaporation",
             "Twice background H$_2$": "Twice background H2"}
SIM_KEY = {"P": "power_change_pct", "N_star": "nstar_change_pct", "m_cell": "maintenance_change_pct"}
NODE_TEX = {"I": "water input", "c": "salt input", "W": "water storage", "T": "temperature", "A": "activation",
            "D_h2": "gas diffusivity", "k_h2": "rate coefficient", "phi": "porosity", "theta": "water content",
            "Evap": "evaporative demand", "J_h2": "hydrogen uptake", "J_co": "CO uptake", "P_cap": "captured power",
            "m_cell": "maintenance power"}
SRC_TEX = {"I": "I", "c": "c", "T": "T", "Evap": "E", "phi": "\\phi", "C_h2": "C_{\\mathrm{H_2}}"}
SIGN_TEX = {"+": "$+$", "-": "$-$", "0": "0", "?": "?"}
DETERMINED = .95


def simulated() -> dict:
    rows = {}
    for a in json.loads(WEATHER.read_text())["answers"]:
        label = TEX_LABEL.get(a["change"], a["change"])
        if label not in signs.ACTIONS:
            continue
        rec = {"J_h2": a["weather"], **{k: a["energy"][v] for k, v in SIM_KEY.items()}}
        rows[label] = {"tex": a["change"], "question": a["question"], "abstained_fraction": a["refusal_fraction"],
                       "outputs": {k: {"neg": v["frac_neg"], "pos": v["frac_pos"],
                                       "zero": 1 - v["frac_neg"] - v["frac_pos"], "n": v["n"]} for k, v in rec.items()}}
    missing = set(signs.ACTIONS) - set(rows)
    if missing:
        raise SystemExit(f"Actions without simulated answer: {sorted(missing)}")
    return rows


def agrees(sign: str, s: dict) -> bool:
    return {"+": s["neg"] == 0, "-": s["pos"] == 0, "0": s["neg"] == 0 and s["pos"] == 0}[sign]


def collect() -> dict:
    sim = simulated()
    general = {(r["action"], r["output"]): r["sign"] for r in signs.judgments()}
    rows = []
    for r in signs.judgments(signs.CONTEXTS):
        s = sim[r["action"]]["outputs"][r["output"]]
        det = r["sign"] != "?"
        rows.append({**r, "sign_without_context": general[(r["action"], r["output"])], "simulated": s,
                     "abstained_fraction": sim[r["action"]]["abstained_fraction"], "tex": sim[r["action"]]["tex"],
                     "question": sim[r["action"]]["question"], "determined": det,
                     "agrees": agrees(r["sign"], s) if det else None,
                     "simulated_majority": max(s["neg"], s["pos"])})
    det = [r for r in rows if r["determined"]]
    abst = [r for r in rows if not r["determined"]]
    usable = [r for r in abst if r["abstained_fraction"] < .99]
    summary = {
        "actions": len(signs.ACTIONS), "outputs": len(signs.OUTPUTS), "judgments": len(rows),
        "determined": len(det), "determined_without_context": sum(r["sign_without_context"] != "?" for r in rows),
        "determined_agree": sum(r["agrees"] for r in det), "abstained": len(abst),
        "determined_nonzero": sum(r["sign"] in "+-" for r in det), "determined_zero": sum(r["sign"] == "0" for r in det),
        "runs_per_action": max(r["simulated"]["n"] for r in rows),
        "abstained_simulated_determined": sum(r["simulated_majority"] >= DETERMINED for r in usable),
        "abstained_simulated_open": sum(r["simulated_majority"] < DETERMINED for r in usable),
        "abstained_majority_min_pct": 100 * min(r["simulated_majority"] for r in usable),
        "abstained_majority_max_pct": 100 * max(r["simulated_majority"] for r in usable),
        "graph_nodes": len(signs.signed_graph()), "graph_edges": sum(len(v["parents"]) for v in signs.signed_graph().values()),
        "edges_unsigned": sum(e == "?" for v in signs.signed_graph().values() for _, e in v["parents"]),
        "wet_signs": {k: signs.derive({"I": "+"}, signs.CONTEXTS)[k] for k in ("W", "theta", "psi", "A", "k_h2", "D_h2", "J_h2")},
    }
    return {"summary": summary, "judgments": rows}


def _share(s: dict) -> str:
    return f"{100 * s['neg']:.0f}/{100 * s['pos']:.0f}"


def _routes(opposed: list[str]) -> str:
    parts = []
    for item in opposed:
        node, sg = item.split(":")
        parts.append(f"{NODE_TEX[node]} ({SIGN_TEX[sg]})")
    return ", ".join(parts)


def write_tables(doc: dict) -> None:
    lines = ["% Generated by reproducibility/v11/sign_calculus/sign_numbers.py; do not edit.",
             "\\begin{tabular}{lllrlrlrlrl}", "\\toprule",
             " &  & \\multicolumn{2}{c}{Hydrogen uptake} & \\multicolumn{2}{c}{Chemical power} & "
             "\\multicolumn{2}{c}{Supportable population} & \\multicolumn{2}{c}{Maintenance power} & \\\\",
             "Action & Inputs changed & Derived & Runs & Derived & Runs & Derived & Runs & Derived & Runs & "
             "Contributions that leave uptake open \\\\", "\\midrule"]
    by = {}
    for r in doc["judgments"]:
        by.setdefault(r["action"], {})[r["output"]] = r
    for action, src in signs.ACTIONS.items():
        o = by[action]
        first = o["J_h2"]
        srctex = ", ".join(f"${SRC_TEX[k]}${{}}{SIGN_TEX[v]}" for k, v in src.items())
        cells = []
        for out in signs.OUTPUTS:
            r = o[out]
            runs = "abst." if r["abstained_fraction"] >= .99 else _share(r["simulated"])
            cells += [SIGN_TEX[r["sign"]], runs]
        label = f"{first['question']}: {first['tex']}".replace(" %", "~\\%")
        lines.append(" & ".join([label, srctex, *cells, _routes(first["opposed"])]) + " \\\\")
    lines += ["\\bottomrule", "\\end{tabular}", ""]
    (TABLES / "v11_sign_calculus.tex").write_text("\n".join(lines))
    lines = ["% Generated by reproducibility/v11/sign_calculus/sign_numbers.py from reviews/v11/sign_calculus.json and "
             "reviews/v09/weather.json; do not edit."]
    lines += [f"\\newcommand{{\\{k}}}{{{v}}}" for k, v in sorted(expectations(doc).items())]
    (TABLES / "v11_sign_numbers.tex").write_text("\n".join(lines) + "\n")


def expectations(doc: dict | None = None) -> dict:
    s = (doc or collect())["summary"]
    return {"SgActions": str(s["actions"]), "SgJudgments": str(s["judgments"]), "SgDetermined": str(s["determined"]),
            "SgDeterminedGeneral": str(s["determined_without_context"]), "SgDeterminedAgree": str(s["determined_agree"]),
            "SgDeterminedNonzero": str(s["determined_nonzero"]), "SgDeterminedZero": str(s["determined_zero"]),
            "SgAbstained": str(s["abstained"]), "SgRuns": f"{s['runs_per_action']:,}",
            "SgAbstSimDetermined": str(s["abstained_simulated_determined"]),
            "SgAbstSimOpen": str(s["abstained_simulated_open"]),
            "SgAbstMajorityMin": f"{s['abstained_majority_min_pct']:.0f}",
            "SgAbstMajorityMax": f"{s['abstained_majority_max_pct']:.0f}",
            "SgGraphNodes": str(s["graph_nodes"]), "SgGraphEdges": str(s["graph_edges"]),
            "SgEdgesUnsigned": str(s["edges_unsigned"])}


def main() -> int:
    doc = collect()
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(doc, indent=1, sort_keys=True) + "\n")
    write_tables(doc)
    print(json.dumps(doc["summary"], indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
