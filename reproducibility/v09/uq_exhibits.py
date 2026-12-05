"""v0.9 exhibits from the uncertainty sweep (design D1): answers by scenario stratum, direction shares, Sobol indices.

Reads reviews/v09/uq/<design>/<slug>.json (and the stored v0.8.3 summaries in reviews/v08/uq for continuity); writes
  reviews/v09/answers.json                         every item, v0.8.3 and v0.9 answers jointly and by stratum
  paper/tables/v09_answers_saltelli.tex            Saltelli designs: one column per answer and scenario stratum, model-property
                                                   flag (the answers table of the paper, v09_answers.tex, is written by
                                                   weather_exhibits.py from the real-weather design with the joint column)
  paper/figures/v09_directions.{pdf,png}           Fig. 6a: share of runs by direction, per intervention and stratum
  paper/figures/v09_sobol.{pdf,png}                Fig. 6b: total-order Sobol indices including the scenario inputs
Direction shares are shares of model runs under the sampled assumptions, not probabilities; 'determined' means at least
95 % of runs share the sign of the change.
Usage: uv run python reproducibility/v09/uq_exhibits.py
"""
from __future__ import annotations

import json
from pathlib import Path
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
for p in (ROOT / "src", ROOT):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

from reproducibility.v08.paper_figures import READABLE_NAMES  # noqa: E402

V09_NAMES = {"depth_m": "layer depth $L$", "evaporation_demand_factor": "evaporation demand factor", "dry_activity_floor": "dry-activity floor $a_0$", "evaporable_water_stage2_mm": "critical evaporable water $W_c$", "high_temp_h2_c": "H$_2$ inactivation temperature $T_h$", "high_temp_co_c": "CO inactivation temperature $T_h$", "deactivation_h2_kj_mol": "H$_2$ deactivation enthalpy", "deactivation_co_kj_mol": "CO deactivation enthalpy", "temp_c": "soil temperature",
             "evaporation_mm": "evaporative demand", "psi_air_dry_mpa": "air-dry water potential",
             "surface_pressure_hpa": "surface pressure", "event_mm": "rain event depth",
             "event_mm_nasapower": "rain event depth (2nd product)"}


def readable_name(k: str) -> str:
    return V09_NAMES.get(k) or READABLE_NAMES.get(k, k)

UQ = ROOT / "reviews/v09/uq"
V08 = ROOT / "reviews/v08/uq"
FIG, TAB = ROOT / "paper/figures", ROOT / "paper/tables"
OUT = ROOT / "reviews/v09/answers.json"
MM = 1 / 25.4
DET = 0.95
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 6.4, "axes.spines.top": False, "axes.spines.right": False,
                     "pdf.fonttype": 42, "ps.fonttype": 42, "savefig.dpi": 300, "mathtext.fontset": "dejavusans",
                     "svg.hashsalt": "eq-biodt-v09-uq"})
INK = "#26323A"

# (question, change, slug, series, level, output, model-property note or None)
ITEMS = [
    ("Rain pattern", "Four equal showers vs one event", "rain-pattern", "rain-schedule", 2, "h2_uptake_change_pct", None),
    ("Rain pattern", "Daily drizzle vs one event", "rain-pattern", "rain-schedule", 3, "h2_uptake_change_pct", None),
    ("Drip or flood", "Irrigation every 10 d vs reference", "drip-or-flood", "irrigation-interval", 2, "h2_uptake_change_pct", None),
    ("Cloud seeding", "+5 % rain", "cloud-seeding", "seeding-intensity", 2, "h2_uptake_change_pct", None),   # v0.10: no longer
    # a structural direction: with a sampled layer depth the added rain can exceed the pore space of a thin layer
    ("Salty water", "Daily irrigation, 8 dS/m", "salty-water", "daily-irrigation", 3, "h2_uptake_change_pct", None),
    ("Hotter", "+4 $^\\circ$C air with faster drying", "hotter", "warmer-climate", 3, "h2_uptake_change_pct", None),
    ("Hotter", "+10 $^\\circ$C soil, fixed evaporation", "hotter", "warmer-soil-only", 4, "h2_uptake_change_pct", None),
    ("Mulch or shade", "Full mulch", "mulch-shade", "mulch-only", 2, "h2_uptake_change_pct", None),
    ("Mulch or shade", "Full shade net", "mulch-shade", "shade-only", 2, "h2_uptake_change_pct", None),
    ("Solar park", "Full panel cover", "solar-park", "panel-cover", 2, "h2_uptake_change_pct", None),
    ("Compaction", "50 vehicle passes", "compaction", "offroad-passes", 3, "h2_uptake_change_pct", None),
    ("Biochar", "5 % w/w", "biochar", "biochar-dose", 3, "h2_uptake_change_pct", None),
    ("Adding microbes", "1 % CO carrier (proportional)", "adding-microbes", "V53PRr2-proportional", 1, "co_uptake_change_pct",
     "follows from the assumed proportionality"),
    ("Air hydrogen", "Twice background H$_2$", "air-hydrogen", "h2-multiplier", 2, "h2_uptake_change_pct",
     "follows from first-order uptake"),
    ("Alfalfa bacterium", "SA187 relative yield (fitted)", "alfalfa-bacterium", "C_fitted_fresh", 4,
     "relative_yield_alfalfa_sa187", None),
    ("Missing CO genes", "CO uptake, open sample V53PRr2", "missing-co-genes", "co-gate-samples", 6, "co_uptake_umol_m2", None),
    ("Carbon fixation", "Bound, F14Dr1 (g C m$^{-2}$ yr$^{-1}$)", "carbon-fixation", "baseline-12mm", 1, "c_fixed_upper_bound_g_m2_yr", None),
]
COLUMNS = [("v083", "Fixed reference scenario"), ("reference_scenario", "Ref.\\ scenario"), ("joint_12mm", "Joint, 12 mm"),
           ("joint_wc0", "Joint, $W_c{=}0$"), ("joint", "Joint"), ("hot_fast", "Hot"), ("mild_slow", "Mild"), ("dry_start", "Dry start"), ("wet_start", "Wetter start"),
           ("small_event", "Small event"), ("large_event", "Large event"), ("joint_nasa", "Joint, 2nd rain product")]
DESIGN_OF = {"reference_scenario": "process", "joint_12mm": "joint12", "joint_wc0": "joint_wc0", "joint": "joint",
             "joint_nasa": "joint_nasa"}
STRATA = ("hot_fast", "mild_slow", "dry_start", "wet_start", "small_event", "large_event")


def _doc(design: str, slug: str) -> dict | None:
    f = (V08 if design == "v083" else UQ / design) / f"{slug}.json"
    return json.loads(f.read_text()) if f.exists() else None


def _lvl(doc, sid, li):
    if not doc:
        return None
    s = next((x for x in doc["series"] if x["id"] == sid), None)
    return next((l for l in s["levels"] if int(l["level"]) == li), None) if s else None


ABSTAIN = 0.99   # v0.10: a level with fewer than 1 % evaluable runs is reported as an abstention, never as a direction


def abstain_share(b: dict) -> float:
    """Share of runs in which the model abstains: refused / (evaluable + refused), or the stored refusal fraction."""
    n, r = b.get("n"), b.get("refused")
    if n is not None and r is not None and n + r > 0:
        return float(r) / float(n + r)
    return float(b.get("refusal_fraction") or 0.0)


def abstention_mark(a: dict) -> str:
    """Table cell of a level in which the model abstains in more than 99 % of runs: the share of abstaining runs."""
    frac = a["abstain_share"]
    return r"abst.~$>99.9$" if .9995 <= frac < 1 else f"abst.~{100 * frac:.1f}"


def _direction(b: dict | None) -> dict | None:
    if not b or b.get("frac_neg") is None:
        return None
    fn, fp = float(b["frac_neg"]), float(b["frac_pos"])
    ab = abstain_share(b)
    if ab > ABSTAIN:
        return {"median": None, "q05": None, "q95": None, "frac_neg": fn, "frac_pos": fp, "frac_zero": b.get("frac_zero"),
                "direction": "abstains", "determined": False, "abstain_share": ab}
    d = "decrease" if fn >= DET else "increase" if fp >= DET else "not determined"
    return {"median": b.get("median"), "q05": b.get("q05"), "q95": b.get("q95"), "frac_neg": fn, "frac_pos": fp,
            "frac_zero": b.get("frac_zero"), "direction": d, "determined": d != "not determined"}


def collect() -> list[dict]:
    rows = []
    for q, change, slug, sid, li, key, note in ITEMS:
        rec = {"question": q, "change": change, "slug": slug, "series": sid, "level": li, "output": key,
               "model_property": note, "answers": {}}
        l08 = _lvl(_doc("v083", slug), sid, li)
        rec["answers"]["v083"] = _direction((l08 or {}).get("outputs", {}).get(key))
        for col, design in DESIGN_OF.items():
            l = _lvl(_doc(design, slug), sid, li)
            if l:
                rec["answers"][col] = _direction(l.get("joint", {}).get(key))
                if col == "joint":
                    for st in STRATA:
                        if st in l.get("strata", {}):
                            b = l["strata"][st]["outputs"].get(key)
                            rec["answers"][st] = _direction(b)
                            if rec["answers"][st]:
                                rec["answers"][st]["share_of_runs"] = l["strata"][st]["share_of_runs"]
                    rec["ST_joint"] = {k: v[0] for k, v in (l["outputs"].get(key, {}).get("ST") or {}).items()}
                    rec["group_ST_joint"] = {k: v[0] for k, v in (l["outputs"].get(key, {}).get("group_ST") or {}).items()}
        dets = [a["determined"] for c, a in rec["answers"].items() if a and c in ("joint", *STRATA)]
        rec["determined_jointly"] = bool(rec["answers"].get("joint") and rec["answers"]["joint"]["determined"])
        rec["determined_in_every_stratum"] = bool(dets) and all(dets)
        reversals = [st for st in STRATA if rec["answers"].get(st) and rec["answers"].get("joint")
                     and rec["answers"][st]["direction"] != "not determined"
                     and rec["answers"]["joint"]["direction"] != "not determined"
                     and rec["answers"][st]["direction"] != rec["answers"]["joint"]["direction"]]
        rec["strata_reversing"] = reversals
        rows.append(rec)
    return rows


def _tex(t: str) -> str:
    """Escape LaTeX specials in generated plain text (%, &, #, _) unless already escaped; $...$ math is kept."""
    out, math = [], False
    for i, ch in enumerate(t):
        if ch == "$" and (i == 0 or t[i - 1] != "\\"):
            math = not math
        if not math and ch in "%&#_" and (i == 0 or t[i - 1] != "\\"):
            out.append("\\" + ch)
        else:
            out.append(ch)
    return "".join(out)


def _cell(a: dict | None) -> str:
    if not a:
        return "--"
    if a["direction"] == "abstains":
        return abstention_mark(a)
    if a["direction"] == "decrease":
        s = f"$\\downarrow${100 * a['frac_neg']:.0f}"
    elif a["direction"] == "increase":
        s = f"$\\uparrow${100 * a['frac_pos']:.0f}"
    else:
        s = f"{100 * a['frac_neg']:.0f}/{100 * a['frac_pos']:.0f}"
    return f"\\textbf{{{s}}}" if a["determined"] else s


def write_table(rows: list[dict]) -> None:
    cols = [c for c, _ in COLUMNS if any(r["answers"].get(c) for r in rows)]
    head = [n for c, n in COLUMNS if c in cols]
    lines = [r"% Generated by reproducibility/v09/uq_exhibits.py; do not edit.",
             r"% Cells: share of model runs (%) under the sampled assumptions; arrow and bold: at least 95 % share one sign;",
             r"% a/b: % decreasing / % increasing. Dagger: the direction follows from a prior or the functional form.",
             r"\begin{tabular}{ll" + "r" * len(cols) + "}", r"\toprule",
             "Question & Change & " + " & ".join(head) + r" \\", r"\midrule"]
    for r in rows:
        mark = r"$^\dagger$" if r["model_property"] else ""
        lines.append(f"{_tex(r['question'])} & {_tex(r['change'])}{mark} & " + " & ".join(_cell(r["answers"].get(c)) for c in cols) + r" \\")
    lines += [r"\bottomrule", r"\end{tabular}", ""]
    TAB.mkdir(parents=True, exist_ok=True)
    (TAB / "v09_answers_saltelli.tex").write_text("\n".join(lines))


def _save(fig, stem, *, tight=False):
    FIG.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG / f"{stem}.pdf", bbox_inches="tight" if tight else None, metadata={"CreationDate": None, "ModDate": None, "Producer": None})
    fig.savefig(FIG / f"{stem}.png", dpi=300, bbox_inches="tight" if tight else None, metadata={"Software": None})
    plt.close(fig)


def directions_figure(rows: list[dict]) -> None:
    cols = [c for c, _ in COLUMNS if any(r["answers"].get(c) for r in rows)]
    names = {c: n.replace("\\ ", " ") for c, n in COLUMNS}
    items = [r for r in rows if r["output"].endswith("change_pct")]
    ncol = 3
    nrow = int(np.ceil(len(items) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(180 * MM, 36 * MM * nrow), sharex=True, sharey=True)
    y = np.arange(len(cols))
    for k, (ax, r) in enumerate(zip(axes.ravel(), items)):
        shown = {c: (r["answers"].get(c) if (r["answers"].get(c) or {}).get("direction") != "abstains" else None) for c in cols}
        neg = [100 * (shown[c] or {}).get("frac_neg", np.nan) for c in cols]
        pos = [100 * (shown[c] or {}).get("frac_pos", np.nan) for c in cols]
        ax.barh(y, [-v for v in neg], color="#196B75", height=.7)
        ax.barh(y, pos, color="#D27A36", height=.7)
        for c_i, c in enumerate(cols):
            a = r["answers"].get(c)
            if a is None or a.get("direction") == "abstains":
                t = "model abstains" if a is None else ("model abstains in >99.9% of runs" if .9995 <= a["abstain_share"] < 1 else f"model abstains in {100 * a['abstain_share']:.1f}% of runs")
                ax.text(0, c_i, t, ha="center", va="center", fontsize=4.8, color="#5A6872", zorder=5,
                        bbox=dict(fc="white", ec="none", pad=1.2))
        for x in (-95, 95):
            ax.axvline(x, color=INK, lw=.5, ls=":")
        ax.axvline(0, color=INK, lw=.4)
        ax.set_yticks(y, [names[c] for c in cols], fontsize=5.0)
        ax.set_xlim(-100, 100)
        ax.set_title(f"{r['question']}\n{r['change']}" + (" †" if r["model_property"] else ""), fontsize=5.8, loc="left")
    axes.ravel()[0].invert_yaxis()
    for ax in axes.ravel()[len(items):]:
        ax.axis("off")
    for ax in axes.ravel()[len(items) - ncol:len(items)]:
        ax.set_xticks([-100, -50, 0, 50, 100], ["100", "50", "0", "50", "100"])
        ax.set_xlabel("% of runs: decreasing | increasing", fontsize=5.4)
        ax.xaxis.set_tick_params(labelbottom=True)
    fig.text(.01, .002, "† direction follows from a prior or the functional form; dotted lines: 95 % of runs",
             fontsize=5.2, color="#5A6872")
    fig.tight_layout(rect=(0, .015, 1, 1))
    _save(fig, "v09_directions")


def sobol_figure(rows: list[dict]) -> None:
    items = [r for r in rows if r.get("ST_joint")]
    inputs = sorted({k for r in items for k, v in r["ST_joint"].items() if v >= .05},
                    key=lambda k: -max(r["ST_joint"].get(k, 0) for r in items))
    mat = np.array([[max(0.0, r["ST_joint"].get(k, 0.0)) for k in inputs] for r in items])
    fig, ax = plt.subplots(figsize=(180 * MM, 6 + 4.2 * MM * len(items)))
    im = ax.imshow(mat, aspect="auto", cmap="YlOrBr", vmin=0, vmax=1)
    scen = {"temp_c", "evaporation_mm", "psi_air_dry_mpa", "surface_pressure_hpa", "event_mm", "event_mm_nasapower"}
    labels = [("● " if k in scen else "") + readable_name(k) for k in inputs]
    ax.set_xticks(range(len(inputs)), labels, rotation=45, ha="right", fontsize=5.4)
    ax.set_yticks(range(len(items)), [f"{r['question']}: {r['change']}" for r in items], fontsize=5.4)
    for i in range(len(items)):
        for j in range(len(inputs)):
            if mat[i, j] >= .1:
                ax.text(j, i, f"{mat[i, j]:.2f}", ha="center", va="center", fontsize=4.6, color="white" if mat[i, j] > .65 else INK)
    fig.colorbar(im, ax=ax, fraction=.02, label="total-order Sobol index $S_T$ (joint design; ● scenario input)")
    fig.tight_layout()
    _save(fig, "v09_sobol", tight=True)


def main() -> int:
    rows = collect()
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(rows, indent=1, sort_keys=True) + "\n")
    write_table(rows)
    directions_figure(rows)
    sobol_figure(rows)
    det = sum(r["determined_jointly"] for r in rows)
    det08 = sum(bool(r["answers"].get("v083") and r["answers"]["v083"]["determined"]) for r in rows)
    print(f"{len(rows)} items; determined v0.8.3 {det08}, jointly {det}, in every stratum "
          f"{sum(r['determined_in_every_stratum'] for r in rows)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
