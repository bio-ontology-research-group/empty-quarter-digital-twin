"""v0.9 exhibits of the real-weather designs (primary analysis for directions, medians and the energy budget).

Reads reviews/v09/uq/{weather,weather_daily,weather_dry}/<slug>.json, reviews/v09/uq/annual/annual.json, the Saltelli
joint design (reviews/v09/uq/joint, which supplies the Sobol indices and one column) and the weather library provenance;
writes
  reviews/v09/weather.json                         every item: weather answer, strata, energy outputs, Saltelli answer;
                                                   budget in event and dry windows; annual budget; convergence; counts
  paper/tables/v09_answers.tex                     answers: real weather, its strata and the Saltelli joint design
  paper/tables/v09_energy_answers.tex              uptake, chemical power, N* and maintenance power per intervention
  paper/tables/v09_energy_budget.tex               power, N* per tier, coverage and carbon ceiling in event and dry windows
  paper/tables/v09_annual_budget.tex               annual budget and its change under eight interventions
  paper/figures/v09_weather_directions.{pdf,png}   direction shares in real weather with the Saltelli design alongside
  paper/figures/v09_annual_transect.{pdf,png}      annual N* (basal power) and H2 uptake per site, west to east
  paper/figures/v09_weather_temperature.{pdf,png}  uptake, N* and the warming response against window mean soil
                                                   temperature, hourly profile and daily mean compared
  paper/figures/v09_weather_nstar.{pdf,png}        N* per tier and stratum in event windows, and in dry windows
The former tables of the Saltelli design are written by uq_exhibits.py and energy_exhibits.py as v09_*_saltelli.tex.
Direction shares are shares of model runs under the sampled assumptions, not probabilities.
Usage: uv run python reproducibility/v09/weather_exhibits.py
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

from eq_biodt.v03 import energy as E  # noqa: E402
from reproducibility.v09.uq_exhibits import ITEMS, _direction, _doc, _lvl, _tex, abstention_mark  # noqa: E402
from reproducibility.v09.energy_exhibits import _g  # noqa: E402

UQ = ROOT / "reviews/v09/uq"
OUT = ROOT / "reviews/v09/weather.json"
FIG, TAB = ROOT / "paper/figures", ROOT / "paper/tables"
PROV = ROOT / "data/external/weather_library/weather_library.provenance.json"
MM = 1 / 25.4
INK = "#26323A"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 6.4, "axes.spines.top": False, "axes.spines.right": False,
                     "pdf.fonttype": 42, "ps.fonttype": 42, "savefig.dpi": 300, "mathtext.fontset": "dejavusans",
                     "svg.hashsalt": "eq-biodt-v09-weather"})

STRATA = ("hot", "mild", "small_event", "large_event", "soil_above_50", "soil_below_50",
          "season_djf", "season_mam", "season_jja", "season_son")
STRATUM_LABEL = {"all": "All windows", "hot": "Hot", "mild": "Mild", "small_event": "Small event",
                 "large_event": "Large event", "soil_above_50": "Soil above 50 °C", "soil_below_50": "Soil at most 50 °C",
                 "season_djf": "Dec-Feb", "season_mam": "Mar-May", "season_jja": "Jun-Aug", "season_son": "Sep-Nov"}
TABLE_STRATA = ("hot", "mild", "small_event", "large_event", "soil_above_50")
ENERGY_KEYS = ("power_change_pct", "nstar_change_pct", "maintenance_change_pct")
BUDGET_KEYS = ("power_h2_w_m2", "power_co_w_m2", "power_w_m2", "nstar_culture_cells_g", "nstar_basal_cells_g",
               "coverage_culture", "coverage_basal", "h2_uptake_umol_m2", "co_uptake_umol_m2")
TIER_LABEL = {"culture": "culture maintenance", "basal": "lowest lit. maintenance"}
ANNUAL_LABEL = {"cloud_seeding_low": "Cloud seeding, low efficacy", "cloud_seeding_central": "Cloud seeding, central efficacy",
                "cloud_seeding_high": "Cloud seeding, high efficacy", "irrigation_10d": "Irrigation every 10 d",
                "mulch_full": "Full mulch", "shade_full": "Full shade net", "panel_full": "Full panel cover",
                "air_plus_4": "Air +4 °C with faster drying"}


def _wdir(lvl: dict | None, key: str, where: str | None = None) -> dict | None:
    """Direction record of `key` for all runs of a weather level (where None) or one stratum."""
    if not lvl:
        return None
    b = (lvl["joint"] if where is None else (lvl["strata"].get(where) or {}).get("outputs", {})).get(key)
    d = _direction(b)
    if d:
        d.update({"q25": b.get("q25"), "q75": b.get("q75"), "n": b.get("n"), "refused": b.get("refused")})
        if where is not None:
            d["share_of_runs"] = lvl["strata"][where]["share_of_runs"]
    return d


def answers() -> list[dict]:
    rows = []
    for q, change, slug, sid, li, key, note in ITEMS:
        w = _lvl(_doc("weather", slug), sid, li)
        j = _lvl(_doc("joint", slug), sid, li)
        rec = {"question": q, "change": change, "slug": slug, "series": sid, "level": li, "output": key,
               "model_property": note, "weather": _wdir(w, key),
               "strata": {st: _wdir(w, key, st) for st in STRATA} if w else {},
               "saltelli": _direction((j or {}).get("joint", {}).get(key)),
               "saltelli_ST": {k: v[0] for k, v in ((j or {}).get("outputs", {}).get(key, {}).get("ST") or {}).items()}}
        if w:
            rec["n"] = w["n"]
            rec["refusal_fraction"] = w["refusal_fraction"]
            rec["convergence"] = w["convergence"].get(key)
            rec["energy"] = {k: _wdir(w, k) for k in ENERGY_KEYS}
            rec["energy_strata"] = {k: {st: _wdir(w, k, st) for st in STRATA} for k in ENERGY_KEYS}
            rec["energy_convergence"] = {k: w["convergence"].get(k) for k in ENERGY_KEYS}
        if j and j.get("energy"):
            rec["energy_saltelli"] = {k: _direction(j["energy"]["joint"].get(k)) for k in ENERGY_KEYS}
        a, s = rec["weather"], rec["saltelli"]
        rec["agrees_with_saltelli"] = bool(a and s and a["direction"] == s["direction"])
        # v0.10: a stratum without any evaluable run (the twin abstains in all of its runs) does not count as determined
        dets = [bool(x and x["determined"]) for x in rec["strata"].values()]
        rec["determined"] = bool(a and a["determined"])
        rec["determined_in_every_stratum"] = bool(dets) and all(dets) and rec["determined"]
        rec["strata_reversing"] = [st for st, x in rec["strata"].items() if x and a and x["determined"] and a["determined"]
                                   and x["direction"] != a["direction"]]
        u, n = rec["weather"], (rec.get("energy") or {}).get("nstar_change_pct")
        rec["nstar_opposite_sign"] = bool(u and n and u["median"] is not None and n["median"] is not None
                                          and np.sign(u["median"]) * np.sign(n["median"]) < 0)
        rows.append(rec)
    return rows


def budget() -> dict:
    out: dict = {}
    w = _lvl(_doc("weather", "rain-pattern"), "rain-schedule", 1)          # one event: the real window itself
    if w:
        out["event_windows"] = {"n": w["n"], "refusal_fraction": w["refusal_fraction"],
                                "all": {k: w["joint"].get(k) for k in BUDGET_KEYS},
                                "strata": {st: {k: w["strata"][st]["outputs"].get(k) for k in BUDGET_KEYS} for st in STRATA},
                                "share_of_runs": {st: w["strata"][st]["share_of_runs"] for st in STRATA},
                                "convergence": {k: w["convergence"].get(k) for k in BUDGET_KEYS}}
        nb = w["joint"].get("nstar_basal_cells_g") or {}
        ratio = (E.registry()["maintenance"]["tiers"]["basal"]["power_w_cell"]
                 / E.registry()["maintenance"]["tiers"]["basal_low_sensitivity"]["power_w_cell"])
        out["event_windows"]["basal_low_sensitivity_nstar"] = {k: nb[k] * ratio for k in ("median", "q05", "q95") if nb.get(k) is not None}
    d = _doc("weather_dry", "baseline")
    if d:
        l = d["series"][0]["levels"][0]
        out["dry_windows"] = {"n": l["n"], "refusal_fraction": l["refusal_fraction"],
                              "all": {k: l["joint"].get(k) for k in BUDGET_KEYS},
                              "strata": {st: {k: l["strata"][st]["outputs"].get(k) for k in BUDGET_KEYS} for st in l["strata"]},
                              "convergence": {k: l["convergence"].get(k) for k in BUDGET_KEYS}}
    c = _lvl(_doc("weather", "carbon-fixation"), "baseline-12mm", 1)
    if c:
        out["carbon_fixation_F14Dr1"] = {
            "infeasible_share": {t: (c["joint"].get(f"maintenance_exceeds_power_{t}") or {}).get("frac_pos") for t in E.TIERS},
            "net_ceiling_g_c_m2_yr": {t: c["joint"].get(f"net_ceiling_{t}_g_c_m2_yr") for t in E.TIERS},
            "nstar": {t: c["joint"].get(f"nstar_{t}_cells_g") for t in E.TIERS},
            "coverage": {t: c["joint"].get(f"coverage_{t}") for t in E.TIERS},
            "gross_bound_g_c_m2_yr": c["joint"].get("c_fixed_upper_bound_g_m2_yr")}
    for name, design in (("saltelli_single_event", "joint"),):
        j = _lvl(_doc(design, "rain-pattern"), "rain-schedule", 1)
        if j and j.get("energy"):
            out[name] = {k: j["energy"]["joint"].get(k) for k in BUDGET_KEYS if k in j["energy"]["joint"]}
        j0 = _lvl(_doc(design, "rain-pattern"), "rain-schedule", 0)
        if j0 and j0.get("energy"):
            out["saltelli_no_rain"] = {k: j0["energy"]["joint"].get(k) for k in BUDGET_KEYS if k in j0["energy"]["joint"]}
    return out


def temperature() -> dict:
    """Uptake, N* and the +4 C response by window mean soil temperature, hourly profile against daily mean."""
    out: dict = {}
    for name, design in (("hourly", "weather"), ("daily_mean", "weather_daily")):
        l = _lvl(_doc(design, "hotter"), "warmer-climate", 3)
        if not l:
            continue
        keys = ("h2_uptake_change_pct", "nstar_change_pct", "maintenance_change_pct", "base_h2_umol_m2",
                "base_nstar_basal_cells_g", "base_nstar_culture_cells_g", "base_maintenance_basal_w_cell")
        out[name] = {"n": l["n"], "refusal_fraction": l["refusal_fraction"],
                     "all": {k: l["joint"].get(k) for k in keys},
                     "strata": {st: {k: l["strata"][st]["outputs"].get(k) for k in keys} for st in l["strata"]},
                     "bins": [{"temp_c": b["temp_c"], "mean_temp_c": b["mean_temp_c"], "runs": b["runs"],
                               **{k: b["outputs"].get(k) for k in keys}} for b in l["by_temperature"]]}
        l10 = _lvl(_doc(design, "hotter"), "warmer-soil-only", 4)
        if l10:
            out[name]["plus10_soil"] = {"refusal_fraction": l10["refusal_fraction"],
                                        "h2_uptake_change_pct": l10["joint"].get("h2_uptake_change_pct"),
                                        "nstar_change_pct": l10["joint"].get("nstar_change_pct")}
    return out


def collect() -> dict:
    from reproducibility.v09.weather_sweep import convergence
    prov = json.loads(PROV.read_text())
    ann_f = UQ / "annual" / "annual.json"
    rows = answers()
    doc = {"library": {"period": prov["period"], "sites": prov["sites"], "days": prov["days"], "site_days": prov["site_days"],
                       **prov["counts"], "temperature": prov["temperature"], "missing": {k: v for k, v in prov["missing"].items() if k != "per_site"},
                       "rules": prov["rules"], "npz_sha256": prov["npz_sha256"]},
           "answers": rows, "budget": budget(), "temperature": temperature(),
           "annual": json.loads(ann_f.read_text()) if ann_f.exists() else None, "convergence": convergence(UQ),
           "determined": sum(r["determined"] for r in rows),
           "determined_in_every_stratum": [f"{r['question']}: {r['change']}" for r in rows if r["determined_in_every_stratum"]],
           "disagree_with_saltelli": [f"{r['question']}: {r['change']}" for r in rows
                                      if r["weather"] and r["saltelli"] and not r["agrees_with_saltelli"]]}
    return doc


# ---------------------------------------------------------------- tables

def _cell(a: dict | None, med: bool = False) -> str:
    if not a or a.get("frac_neg") is None:
        return "--"
    if a["direction"] == "abstains":
        return abstention_mark(a)
    if a["direction"] == "decrease":
        s = f"$\\downarrow${100 * a['frac_neg']:.0f}"
    elif a["direction"] == "increase":
        s = f"$\\uparrow${100 * a['frac_pos']:.0f}"
    else:
        s = f"{100 * a['frac_neg']:.0f}/{100 * a['frac_pos']:.0f}"
    s = f"\\textbf{{{s}}}" if a["determined"] else s
    return s + (f" ({_g(a['median'])})" if med and a.get("median") is not None else "")


def write_tables(doc: dict) -> None:
    rows = doc["answers"]
    TAB.mkdir(parents=True, exist_ok=True)
    head = ["Real weather", "median"] + [STRATUM_LABEL[s].replace("°C", r"$^\circ$C") for s in TABLE_STRATA] + ["Saltelli joint"]
    lines = [r"% Generated by reproducibility/v09/weather_exhibits.py; do not edit.",
             r"% Cells: share of model runs (%) under the sampled assumptions; arrow and bold: at least 95 % share one sign;",
             r"% a/b: % decreasing / % increasing. Real weather: paired runs in real 14-day event windows with hourly soil",
             r"% temperature; strata by window attributes. Saltelli joint: independent settings (supplies the Sobol indices).",
             r"% Dagger: the direction follows from a prior or the functional form.",
             r"\begin{tabular}{ll" + "r" * len(head) + "}", r"\toprule",
             "Question & Change & " + " & ".join(head) + r" \\", r"\midrule"]
    for r in rows:
        mark = r"$^\dagger$" if r["model_property"] else ""
        a = r["weather"]
        med = _g(a["median"]) if a and a.get("median") is not None else "--"
        cells = [_cell(a), med] + [_cell(r["strata"].get(s)) for s in TABLE_STRATA] + [_cell(r["saltelli"])]
        lines.append(f"{_tex(r['question'])} & {_tex(r['change'])}{mark} & " + " & ".join(cells) + r" \\")
    lines += [r"\bottomrule", r"\end{tabular}", ""]
    (TAB / "v09_answers.tex").write_text("\n".join(lines))

    lines = [r"% Generated by reproducibility/v09/weather_exhibits.py; do not edit.",
             r"% Real-weather design. Cells: share of runs (%) decreasing/increasing with the median change (%); bold arrow: at least 95 % share one sign.",
             r"\begin{tabular}{llllll}", r"\toprule",
             r"Question & Change & Uptake & Chemical power & Supportable cells $N^\ast$ & Maintenance power per cell \\", r"\midrule"]
    for r in rows:
        if r["output"] not in ("h2_uptake_change_pct", "co_uptake_change_pct") or not r.get("energy"):
            continue
        mark = r"$^\dagger$" if r["model_property"] else ""
        e = r["energy"]
        lines.append(f"{_tex(r['question'])} & {_tex(r['change'])}{mark} & {_cell(r['weather'], True)} & {_cell(e['power_change_pct'], True)}"
                     f" & {_cell(e['nstar_change_pct'], True)} & {_cell(e['maintenance_change_pct'], True)} \\\\")
    lines += [r"\bottomrule", r"\end{tabular}", ""]
    (TAB / "v09_energy_answers.tex").write_text("\n".join(lines))

    bud = doc["budget"]
    b, f = (bud.get("event_windows") or {}).get("all", {}), (bud.get("dry_windows") or {}).get("all", {})

    def energy_fmt(x):
        if x is not None and 0 < abs(x) < .001:
            mantissa, exponent = f"{x:.2e}".split('e')
            return f"${float(mantissa):g}\\times10^{{{int(exponent)}}}$"
        return _g(x)

    def q(d, k, scale=1.):
        v = d.get(k) or {}
        if v.get("median") is None:
            return "--"
        return f"{energy_fmt(v['median'] * scale)} [{energy_fmt(v['q05'] * scale)}, {energy_fmt(v['q95'] * scale)}]"
    lines = [r"% Generated by reproducibility/v09/weather_exhibits.py; do not edit.",
             r"% Real-weather design: median [5 %, 95 %] of runs in real 14-day windows with hourly soil temperature.",
             r"\begin{tabular}{lll}", r"\toprule", r"Quantity & 14 days from a rain event & 14 dry days \\", r"\midrule",
             f"H$_2$ uptake ($\\mu$mol m$^{{-2}}$) & {q(b, 'h2_uptake_umol_m2')} & {q(f, 'h2_uptake_umol_m2')} \\\\",
             f"Chemical power from H$_2$ (W m$^{{-2}}$) & {q(b, 'power_h2_w_m2')} & {q(f, 'power_h2_w_m2')} \\\\",
             f"Chemical power from CO (W m$^{{-2}}$) & {q(b, 'power_co_w_m2')} & {q(f, 'power_co_w_m2')} \\\\",
             f"$N^\\ast$, culture maintenance (cells g$^{{-1}}$) & {q(b, 'nstar_culture_cells_g')} & {q(f, 'nstar_culture_cells_g')} \\\\",
             f"$N^\\ast$, lowest lit.\\ maintenance (cells g$^{{-1}}$) & {q(b, 'nstar_basal_cells_g')} & {q(f, 'nstar_basal_cells_g')} \\\\",
             f"Coverage of carriers, culture maintenance & {q(b, 'coverage_culture')} & {q(f, 'coverage_culture')} \\\\",
             f"Coverage of carriers, lowest lit.\\ maintenance & {q(b, 'coverage_basal')} & {q(f, 'coverage_basal')} \\\\"]
    cf = bud.get("carbon_fixation_F14Dr1")
    if cf:
        for t in E.TIERS:
            inf = cf["infeasible_share"][t]
            net = cf["net_ceiling_g_c_m2_yr"][t] or {}
            lines.append(f"Maintenance exceeds power, {TIER_LABEL[t]} (\\%) & "
                         f"{energy_fmt(100 * inf) if inf is not None else '--'} & -- \\\\")
            lines.append(f"Net carbon ceiling, {TIER_LABEL[t]} (g C m$^{{-2}}$ yr$^{{-1}}$) & "
                         f"{energy_fmt(net.get('median')) if net.get('median') is not None else '--'} [{energy_fmt(net.get('q05'))}, {energy_fmt(net.get('q95'))}] & -- \\\\")
    lines += [r"\bottomrule", r"\end{tabular}", ""]
    (TAB / "v09_energy_budget.tex").write_text("\n".join(lines))

    ann = doc.get("annual")
    if ann:
        ab = ann["baseline"]

        def qa(k, scale=1.):
            return q(ab, k, scale)
        lines = [r"% Generated by reproducibility/v09/weather_exhibits.py; do not edit.",
                 r"% Annual design: median [5 %, 95 %] of runs over site-years with hourly soil temperature; changes: share of runs",
                 r"% (%) decreasing/increasing with the median change (%); bold arrow: at least 95 % share one sign.",
                 r"\begin{tabular}{lll}", r"\toprule", r"Quantity & Value & \\", r"\midrule",
                 f"Annual H$_2$ uptake (mmol m$^{{-2}}$ yr$^{{-1}}$) & {qa('h2_mmol_m2_yr')} & \\\\",
                 f"Annual CO uptake (mmol m$^{{-2}}$ yr$^{{-1}}$) & {qa('co_mmol_m2_yr')} & \\\\",
                 f"Annual mean chemical power (W m$^{{-2}}$) & {qa('power_w_m2')} & \\\\",
                 f"$N^\\ast$, culture maintenance (cells g$^{{-1}}$) & {qa('nstar_culture_cells_g')} & \\\\",
                 f"$N^\\ast$, lowest lit.\\ maintenance (cells g$^{{-1}}$) & {qa('nstar_basal_cells_g')} & \\\\",
                 f"Share of H$_2$ uptake within 14 days after an event (\\%) & {qa('event_share_h2', 100.)} & \\\\",
                 f"Days per year with soil maximum above $T_h$ of H$_2$ & {qa('days_max_above_th_h2')} & \\\\",
                 r"\midrule", r"Intervention & Change of annual H$_2$ uptake & Change of $N^\ast$ \\", r"\midrule"]
        for name in ANNUAL_LABEL:
            lv = ann["levels"][name]
            o = lv["outputs"]
            lines.append(f"{_tex(ANNUAL_LABEL[name]).replace('°C', '$^\\circ$C')} & {_cell(_direction(o['h2_change_pct']), True)} & "
                         f"{_cell(_direction(o['nstar_change_pct']), True)} \\\\")
        lines += [r"\bottomrule", r"\end{tabular}", ""]
        (TAB / "v09_annual_budget.tex").write_text("\n".join(lines))


# ---------------------------------------------------------------- figures

def _save(fig, stem):
    FIG.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG / f"{stem}.pdf", metadata={"CreationDate": None, "ModDate": None, "Producer": None})
    fig.savefig(FIG / f"{stem}.png", dpi=300, metadata={"Software": None})
    plt.close(fig)


def directions_figure(doc: dict) -> None:
    cols = [("weather", "Real weather")] + [(s, STRATUM_LABEL[s]) for s in STRATA] + [("saltelli", "Saltelli joint")]
    items = [r for r in doc["answers"] if r["output"].endswith("change_pct")]
    ncol = 3
    nrow = int(np.ceil(len(items) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(180 * MM, 38 * MM * nrow), sharex=True, sharey=True)
    y = np.arange(len(cols))

    def get(r, c):
        return r["weather"] if c == "weather" else r["saltelli"] if c == "saltelli" else r["strata"].get(c)

    def shown(r, c):          # a level with fewer than 1 % evaluable runs carries no bars, only the abstention mark
        a = get(r, c)
        return None if a and a.get("direction") == "abstains" else a
    for ax, r in zip(axes.ravel(), items):
        neg = [100 * (shown(r, c) or {}).get("frac_neg", np.nan) for c, _ in cols]
        pos = [100 * (shown(r, c) or {}).get("frac_pos", np.nan) for c, _ in cols]
        colours = ["#196B75"] * (len(cols) - 1) + ["#8FA9AE"]
        ax.barh(y, [-v for v in neg], color=colours, height=.7)
        ax.barh(y, pos, color=["#D27A36"] * (len(cols) - 1) + ["#E3B58F"], height=.7)
        for c_i, (c, _) in enumerate(cols):
            a = get(r, c)
            if a is None or a.get("direction") == "abstains":
                t = "model abstains" if a is None else ("model abstains in >99.9% of runs" if .9995 <= a["abstain_share"] < 1 else f"model abstains in {100 * a['abstain_share']:.1f}% of runs")
                ax.text(0, c_i, t, ha="center", va="center", fontsize=4.8, color="#5A6872", bbox=dict(fc="white", ec="none", boxstyle="square,pad=0.02"), zorder=5)
        for x in (-95, 95):
            ax.axvline(x, color=INK, lw=.5, ls=":")
        ax.axvline(0, color=INK, lw=.4)
        ax.axhline(len(cols) - 1.5, color=INK, lw=.3)
        ax.axhline(.5, color=INK, lw=.3)
        ax.set_yticks(y, [n for _, n in cols], fontsize=4.8)
        ax.set_xlim(-100, 100)
        ax.set_title(f"{r['question']}\n{r['change']}".replace(" C air", " °C air").replace(" C soil", " °C soil").replace("H2", "H$_2$") + (" †" if r["model_property"] else ""), fontsize=5.8, loc="left")
    axes.ravel()[0].invert_yaxis()
    for ax in axes.ravel()[len(items):]:
        ax.axis("off")
    for ax in axes.ravel()[max(0, len(items) - ncol):len(items)]:
        ax.set_xticks([-100, -50, 0, 50, 100], ["100", "50", "0", "50", "100"])
        ax.set_xlabel("% of runs: decreasing | increasing", fontsize=5.4)
        ax.xaxis.set_tick_params(labelbottom=True)
    fig.text(.01, .002, "† direction follows from a prior or the functional form; dotted lines: 95 % of runs; "
             "pale bars: Saltelli design with independent settings", fontsize=5.2, color="#5A6872")
    fig.tight_layout(rect=(0, .015, 1, 1))
    _save(fig, "v09_weather_directions")


def _range(ax, x, v, colour="#196B75", label=None, horizontal=False):
    if not v or v.get("median") is None:
        return
    if horizontal:
        ax.plot([v["q25"], v["q75"]], [x, x], color=colour, lw=3.0, solid_capstyle="butt")
        ax.plot([v["q05"], v["q95"]], [x, x], color=INK, lw=.8)
        ax.plot(v["median"], x, "o", color="#D27A36", ms=3, zorder=3, label=label)
    else:
        ax.plot([x, x], [v["q25"], v["q75"]], color=colour, lw=2.4, solid_capstyle="butt")
        ax.plot(x, v["median"], "o", color="#D27A36", ms=2.2, zorder=3, label=label)


def transect_figure(doc: dict) -> None:
    ann = doc.get("annual")
    if not ann:
        return
    sites = ann["per_site"]                                    # ordered west to east by gather
    x = np.arange(len(sites))
    fig, axes = plt.subplots(2, 1, figsize=(180 * MM, 110 * MM), sharex=True)
    for ax, key, lab, pan in ((axes[0], "nstar_basal_cells_g", "Supportable cell density $N^\\ast$\nat basal power (cells g$^{-1}$)", "a"),
                              (axes[1], "h2_mmol_m2_yr", "Annual H$_2$ uptake\n(mmol m$^{-2}$ yr$^{-1}$)", "b")):
        for i, s in enumerate(sites):
            _range(ax, i, s[key], label="median" if i == 0 else None)
        ax.plot([], [], color="#196B75", lw=2.4, label="interquartile range of runs")
        if any((s_[key] or {}).get("median") for s_ in sites):
            ax.set_yscale("log")
        ax.set_ylabel(lab)
        ax.text(-.07, 1.02, pan, transform=ax.transAxes, fontsize=9, fontweight="bold")
    axes[0].legend(frameon=False, fontsize=5.2, loc="lower center", bbox_to_anchor=(.5, 1.02), ncol=2)
    axes[1].set_xticks(x, [f"{s['site']}" for s in sites], rotation=90, fontsize=4.2)
    axes[1].set_xlabel(f"Site, ordered west ({sites[0]['longitude']:.1f}° E) to east ({sites[-1]['longitude']:.1f}° E)")
    fig.tight_layout()
    _save(fig, "v09_annual_transect")


def temperature_figure(doc: dict) -> None:
    t = doc.get("temperature") or {}
    if "hourly" not in t:
        return
    fig, axes = plt.subplots(2, 2, figsize=(180 * MM, 120 * MM), sharex=True)
    style = {"hourly": ("#196B75", "o", "hourly soil temperature"), "daily_mean": ("#D27A36", "s", "daily mean temperature")}
    panels = ((axes[0, 0], "base_h2_umol_m2", "H$_2$ uptake over 14 days ($\\mu$mol m$^{-2}$)", True, "a"),
              (axes[0, 1], "base_nstar_basal_cells_g", "$N^\\ast$ at basal power (cells g$^{-1}$)", True, "b"),
              (axes[1, 0], "h2_uptake_change_pct", "Change of H$_2$ uptake, air +4 °C (%)", False, "c"),
              (axes[1, 1], "nstar_change_pct", "Change of $N^\\ast$, air +4 °C (%)", False, "d"))
    for ax, key, lab, log, pan in panels:
        drawn = False
        for name, (col, mk, leg) in style.items():
            if name not in t:
                continue
            bins = [b for b in t[name]["bins"] if b.get(key) and b[key].get("median") is not None]
            drawn = drawn or bool(bins)
            xm = np.array([b["mean_temp_c"] for b in bins]) + (.25 if name == "daily_mean" else -.25)
            ax.fill_between(xm, [b[key]["q25"] for b in bins], [b[key]["q75"] for b in bins], color=col, alpha=.18, lw=0)
            ax.plot(xm, [b[key]["median"] for b in bins], marker=mk, ms=2.6, lw=.9, color=col, label=leg)
        if log and drawn:
            ax.set_yscale("log")
        elif not log:
            ax.axhline(0, color=INK, lw=.4)
        ax.set_ylabel(lab)
        ax.text(-.14, 1.03, pan, transform=ax.transAxes, fontsize=9, fontweight="bold")
    for ax in axes[1]:
        ax.set_xlabel("Mean soil temperature of the 14-day window (°C)")
    axes[0, 0].legend(frameon=False, fontsize=5.4, title="median and interquartile range of runs", title_fontsize=5.4)
    fig.tight_layout()
    _save(fig, "v09_weather_temperature")


def nstar_figure(doc: dict) -> None:
    b = doc["budget"].get("event_windows")
    if not b:
        return
    dry = (doc["budget"].get("dry_windows") or {}).get("all", {})
    ctx = E.registry()["measured_densities_context"]
    rho = E.registry()["reference_cell_density_cells_g"]
    order = ["all", *STRATA, "dry"]
    labels = [STRATUM_LABEL.get(s, "Dry windows") for s in order]
    fig, axes = plt.subplots(1, 2, figsize=(180 * MM, 86 * MM), sharey=True)
    for ax, tier, pan in zip(axes, E.TIERS, "ab"):
        k = f"nstar_{tier}_cells_g"
        xs = []
        for i, st in enumerate(order):
            v = b["all"][k] if st == "all" else dry.get(k) if st == "dry" else b["strata"][st].get(k)
            _range(ax, i, v, label="median" if i == 0 else None, horizontal=True)
            if v and v.get("median") is not None:
                xs += [v["q05"], v["q95"]]
        ax.plot([], [], color="#196B75", lw=3, label="interquartile range")
        ax.plot([], [], color=INK, lw=.8, label="5-95 % of runs")
        ax.axvspan(rho["low"], rho["high"], color="#72618C", alpha=.13, lw=0, label="genome copies per gram, this study (5-95 %)")
        lo, hi = min(c["low"] for c in ctx), max(c["high"] for c in ctx)
        ax.axvspan(lo, hi, facecolor="none", edgecolor="#D9A441", hatch="///", lw=0, alpha=.6, label="published hot-desert densities")
        xs += [rho["low"], rho["high"], lo, hi]
        ax.set_xscale("log")
        ax.set_xlim(min(xs) / 3, max(xs) * 3)
        ax.set_yticks(range(len(order)), labels)
        ax.axhline(len(order) - 1.5, color=INK, lw=.3)
        ax.set_xlabel("Supportable cell density $N^\\ast$ (cells g$^{-1}$ dry soil)")
        ax.set_title(TIER_LABEL[tier][0].upper() + TIER_LABEL[tier][1:], loc="left", fontsize=6.8)
        ax.text(-.06 if tier == "basal" else -.3, 1.05, pan, transform=ax.transAxes, fontsize=9, fontweight="bold")
    axes[0].invert_yaxis()
    h, l = axes[0].get_legend_handles_labels()
    fig.legend(h, l, frameon=False, fontsize=5.2, loc="lower center", ncol=3, bbox_to_anchor=(.5, 0))
    fig.tight_layout(rect=(0, .1, 1, 1))
    _save(fig, "v09_weather_nstar")


# ---------------------------------------------------------------- results memo

MEMO = ROOT / "reviews/review-2026-11-10/v09_weather_results.md"
PREV_ANSWERS = ROOT / "reviews/v09/answers_v09_d10.json"      # Saltelli answers before the derived priors (D10 state)
PREV_ENERGY = ROOT / "reviews/v09/energy_v09_d10.json"


def _sh(a: dict | None, med: bool = True, pct: bool = True) -> str:
    """'dec/inc % (median)' with the direction word when at least 95 % of runs share the sign."""
    if not a or a.get("frac_neg") is None:
        return "abstains"
    if a["direction"] == "abstains":
        return f"abstains in {100 * a['abstain_share']:.1f} % of runs"
    d = {"decrease": "decrease ", "increase": "increase ", "not determined": ""}[a["direction"]]
    t = f"{d}{100 * a['frac_neg']:.1f}/{100 * a['frac_pos']:.1f}"
    if med and a.get("median") is not None:
        t += f" ({a['median']:.3g}{' %' if pct else ''})"
    return t


def _mq(v: dict | None, scale: float = 1.) -> str:
    if not v or v.get("median") is None:
        return "-"
    return f"{v['median'] * scale:.3g} [{v['q05'] * scale:.3g}, {v['q95'] * scale:.3g}]"


def memo(doc: dict) -> str:
    J = lambda p: json.loads(p.read_text()) if p.exists() else None
    prev = {(r["slug"], r["series"], r["level"]): r for r in (J(PREV_ANSWERS) or [])}
    prev_en = J(PREV_ENERGY) or {}
    prev_en_rows = {(r["slug"], r["series"], r["level"]): r for r in prev_en.get("answers", [])}
    rr = J(ROOT / "reviews/v09/uq/run_record.json") or {}
    reg = {e["id"]: e for e in json.loads((ROOT / "data/external/twin_parameter_ranges.json").read_text())["parameters"]}
    rho = E.registry()["reference_cell_density_cells_g"]
    lib, cv, ann, bud, tp = doc["library"], doc["convergence"], doc.get("annual"), doc["budget"], doc.get("temperature") or {}
    L = ["# Real site weather, hourly temperature, derived priors: results (EQ-BioDT v0.9)", "",
         "Generated by `reproducibility/v09/weather_exhibits.py` from the gathered sweeps; every number is read from "
         "`reviews/v09/weather.json`, `reviews/v09/uq/`, the registries or the run record. Shares are shares of model runs "
         "under the sampled assumptions, written as decreasing/increasing in per cent; a direction word is given when at "
         "least 95 % of runs share the sign.", "",
         "## 1. What changed in the model", "",
         f"- Inactivation temperature T_h: triangular, H2 [{reg['high_temp_h2_c']['low']:g}, {reg['high_temp_h2_c']['value']:g}, "
         f"{reg['high_temp_h2_c']['high']:g}] C and CO [{reg['high_temp_co_c']['low']:g}, {reg['high_temp_co_c']['value']:g}, "
         f"{reg['high_temp_co_c']['high']:g}] C (5 % quantile, median, 95 % quantile of the transfer from the polar fits; status "
         f"`{reg['high_temp_h2_c']['status']}`). Before: uniform 35 to 60 C for both gases (modeller assumption).",
         f"- Cell density: loguniform {rho['low']:.3g} to {rho['high']:.3g} cells per gram, value {rho['value']:.3g} (5 to 95 % range and "
         f"median of genome copies per gram from extract DNA; status `{rho['status']}`). Before: loguniform 1e5 to 1e7 (modeller "
         "assumption). The carbon ceiling of sample F14Dr1 uses the same sampled density.",
         "- Process model: a day may carry hourly soil temperatures (`temp_profile_c`). Each of the 96 substeps uses the value of "
         "its hour for the Q10 response, the inactivation factor and the osmotic term. Without a profile every result is "
         "bit-identical to the previous code (regression test with digests of whole trajectories).",
         "- Temperature domain: 0 to 70 C when both inactivation temperatures are set, otherwise 0 to 50 C. Temperatures outside "
         "the domain are refused; nothing is clamped.",
         "- Energy budget: maintenance power per cell is the mean of the Arrhenius term over the hourly temperatures of each day; "
         "Gibbs energies use the daily mean.",
         f"- Weather library: {lib['sites']} sites, {lib['period'][0]} to {lib['period'][1]}, {lib['site_days']:,} site-days, no missing "
         f"value. {lib['event_windows']} event windows (rain at or above 2.34 mm with a complete spin-up and window; "
         f"{lib['event_days_without_complete_window']} event days at the edges of the period dropped) at {lib['event_windows_sites']} "
         f"sites; {lib['dry_windows']} dry windows; {lib['site_years']} site-years.",
         f"- Soil temperature in the library: {lib['temperature']['min_c']:g} to {lib['temperature']['max_c']:g} C; "
         f"{lib['temperature']['site_days_any_hour_below_0']} site-days with an hour below 0 C; daily maximum above 50 C on "
         f"{100 * lib['temperature']['site_days_max_above_50_share']:.1f} % of site-days and in "
         f"{100 * lib['event_windows_soil_above_50_share']:.1f} % of event windows; mean daily range "
         f"{lib['temperature']['mean_daily_range_c']:.1f} C.",
         "- Designs: `weather` (every question level as a paired comparison in the same real 14-day event window, after a "
         "14-day spin-up from the air-dry state), `weather_daily` (the warming question in the same windows and draws with the "
         "daily mean temperature only), `weather_dry` (baseline in dry windows), `annual` (site-years). Plain scrambled Sobol "
         "points; windows, process parameters, air-dry potential, pressure and energy inputs are common to all levels of a "
         "design, the constants of each chain come from a second stream per level.",
         "- The Saltelli designs (`process`, `joint12`, `joint`, `joint_nasa`) were rerun with the new priors and daily "
         "temperatures; they supply the Sobol indices and the column `Saltelli joint`.", ""]
    L += ["## 2. Directions and medians: before and after", "",
          "Old joint = Saltelli joint design before this change (uniform T_h 35 to 60 C; `reviews/v09/answers_v09_d10.json`). "
          "New joint = the same design with the new priors. Real weather = the `weather` design "
          f"(N = {min(cv['weather']['n']) if cv.get('weather') else '-'} draws per level; the salty-water levels, in which the "
          f"model abstains in most runs, were extended to {max(cv['weather']['n']) if cv.get('weather') else '-'}).", "",
          "| Question | Change | Old joint | New joint | Real weather | Abstains in real weather (%) |", "|---|---|---|---|---|---|"]
    for r in doc["answers"]:
        o = (prev.get((r["slug"], r["series"], r["level"])) or {}).get("answers", {}).get("joint")
        pct = r["output"].endswith("_pct")
        L.append(f"| {r['question']} | {r['change']} | {_sh(o, pct=pct)} | {_sh(r['saltelli'], pct=pct)} | {_sh(r['weather'], pct=pct)} | "
                 f"{100 * r.get('refusal_fraction', 0):.1f} |")
    L += ["", f"Determined in real weather: {doc['determined']} of {len(doc['answers'])} items; in every stratum: "
          f"{len(doc['determined_in_every_stratum'])}. Direction differs between real weather and the new Saltelli joint design: "
          + ("; ".join(doc["disagree_with_saltelli"]) or "none") + ".", "",
          "### Strata of the real-weather design (uptake output of each item)", "",
          "| Change | " + " | ".join(STRATUM_LABEL[s] for s in STRATA) + " |", "|---|" + "---|" * len(STRATA)]
    for r in doc["answers"]:
        L.append(f"| {r['question']}: {r['change']} | " + " | ".join(_sh(r["strata"].get(s), med=False) for s in STRATA) + " |")
    L += ["", "### Supportable cell density N* and maintenance power (change against the baseline arm)", "",
          "| Change | N*, old joint | N*, new joint | N*, real weather | Chemical power, real weather | Maintenance power, real weather |",
          "|---|---|---|---|---|---|"]
    for r in doc["answers"]:
        if not r.get("energy") or not r["output"].endswith("change_pct"):
            continue
        o = (prev_en_rows.get((r["slug"], r["series"], r["level"])) or {}).get("nstar_change_pct")
        e = r["energy"]
        L.append(f"| {r['question']}: {r['change']} | {_sh(o)} | {_sh((r.get('energy_saltelli') or {}).get('nstar_change_pct'))} | "
                 f"{_sh(e['nstar_change_pct'])} | {_sh(e['power_change_pct'])} | {_sh(e['maintenance_change_pct'])} |")
    ev, dry = (bud.get("event_windows") or {}), (bud.get("dry_windows") or {})
    pb = (prev_en.get("budget") or {})
    old_b, old_d = (pb.get("baseline_single_event") or {}).get("joint", {}), (pb.get("dry_floor_no_rain") or {}).get("joint", {})
    new_b, new_d = bud.get("saltelli_single_event") or {}, bud.get("saltelli_no_rain") or {}
    L += ["", "## 3. Energy budget: median [5 %, 95 %]", "",
          "| Quantity | Old joint, one event | New joint, one event | Real event windows | Old joint, no rain | New joint, no rain | Real dry windows |",
          "|---|---|---|---|---|---|---|"]
    for k, lab in (("power_h2_w_m2", "Chemical power from H2 (W m-2)"), ("power_co_w_m2", "Chemical power from CO (W m-2)"),
                   ("nstar_culture_cells_g", "N*, culture maintenance (cells g-1)"), ("nstar_basal_cells_g", "N*, basal power (cells g-1)"),
                   ("coverage_culture", "Coverage of carriers, culture"), ("coverage_basal", "Coverage of carriers, basal")):
        L.append(f"| {lab} | {_mq(old_b.get(k))} | {_mq(new_b.get(k))} | {_mq((ev.get('all') or {}).get(k))} | {_mq(old_d.get(k))} | "
                 f"{_mq(new_d.get(k))} | {_mq((dry.get('all') or {}).get(k))} |")
    if ev:
        L += ["", "N* at basal power in real event windows by stratum (median): "
              + "; ".join(f"{STRATUM_LABEL[s]} {ev['strata'][s]['nstar_basal_cells_g']['median']:.3g}" for s in STRATA
                          if (ev["strata"][s].get("nstar_basal_cells_g") or {}).get("median") is not None) + "."]
    cf, ocf = bud.get("carbon_fixation_F14Dr1"), pb.get("carbon_fixation_F14Dr1")
    if cf:
        L += ["", "Carbon ceiling of sample F14Dr1 (real event windows; old joint in brackets): gross bound "
              f"{_mq(cf['gross_bound_g_c_m2_yr'])} g C m-2 yr-1" + (f" ({_mq(ocf.get('gross_bound_g_c_m2_yr'))})" if ocf else "") + "; "
              + "; ".join(f"runs with maintenance above power, {t}: {100 * cf['infeasible_share'][t]:.1f} %"
                          + (f" ({100 * ocf['infeasible_share'][t]:.1f} %)" if ocf else "") for t in E.TIERS) + "; "
              + "; ".join(f"net ceiling, {t}: {_mq(cf['net_ceiling_g_c_m2_yr'][t])} g C m-2 yr-1" for t in E.TIERS) + "."]
    if ann:
        ab = ann["baseline"]
        L += ["", f"## 4. Annual budget ({ann['n']} draws over {ann['site_years']} site-years)", "",
              f"The model abstains in {100 * ann['baseline_refusal_fraction']:.1f} % of the annual runs.", "",
              "| Quantity | Median [5 %, 95 %] |", "|---|---|",
              f"| Annual H2 uptake (mmol m-2 yr-1) | {_mq(ab['h2_mmol_m2_yr'])} |",
              f"| Annual CO uptake (mmol m-2 yr-1) | {_mq(ab['co_mmol_m2_yr'])} |",
              f"| Annual mean chemical power (W m-2) | {_mq(ab['power_w_m2'])} |",
              f"| N*, culture maintenance (cells g-1) | {_mq(ab['nstar_culture_cells_g'])} |",
              f"| N*, basal power (cells g-1) | {_mq(ab['nstar_basal_cells_g'])} |",
              f"| Share of annual H2 uptake within 14 days after an event (%) | {_mq(ab['event_share_h2'], 100.)} |",
              f"| Days per year with soil maximum above T_h of H2 | {_mq(ab['days_max_above_th_h2'])} |", "",
              "| Intervention | Annual H2 uptake, change | N*, change | Abstains (%) |", "|---|---|---|---|"]
        for name in ANNUAL_LABEL:
            lv = ann["levels"][name]
            o = lv["outputs"]
            L.append(f"| {ANNUAL_LABEL[name]} | {_sh(_direction(o['h2_change_pct']))} | {_sh(_direction(o['nstar_change_pct']))} | "
                     f"{100 * lv['refusal_fraction']:.1f} |")
        sites = [s for s in ann["per_site"] if (s["nstar_basal_cells_g"] or {}).get("median") is not None]
        if sites:
            nb = sorted(sites, key=lambda s: s["nstar_basal_cells_g"]["median"])
            hu = sorted(sites, key=lambda s: s["h2_mmol_m2_yr"]["median"])
            L += ["", f"Per site ({len(sites)} sites, west to east in the transect figure): median N* at basal power from "
                  f"{nb[0]['nstar_basal_cells_g']['median']:.3g} (site {nb[0]['site']}) to {nb[-1]['nstar_basal_cells_g']['median']:.3g} "
                  f"(site {nb[-1]['site']}) cells g-1; median annual H2 uptake from {hu[0]['h2_mmol_m2_yr']['median']:.3g} "
                  f"(site {hu[0]['site']}) to {hu[-1]['h2_mmol_m2_yr']['median']:.3g} (site {hu[-1]['site']}) mmol m-2 yr-1."]
    if tp.get("hourly"):
        L += ["", "## 5. Hourly profile against daily mean temperature (air +4 C with faster drying, same windows and draws)", "",
              "| Version | H2 uptake change | N* change | Baseline H2 uptake (umol m-2, 14 d) | Baseline N*, basal (cells g-1) |", "|---|---|---|---|---|"]
        for name, lab in (("hourly", "Hourly soil temperature"), ("daily_mean", "Daily mean temperature")):
            t = tp.get(name)
            if t:
                a = t["all"]
                L.append(f"| {lab} | {_sh(_direction(a['h2_uptake_change_pct']))} | {_sh(_direction(a['nstar_change_pct']))} | "
                         f"{_mq(a['base_h2_umol_m2'])} | {_mq(a['base_nstar_basal_cells_g'])} |")
        L += ["", "By window mean soil temperature (median change of H2 uptake, hourly | daily mean): "
              + "; ".join(f"{b['temp_c'][0]:g}-{b['temp_c'][1]:g} C: {b['h2_uptake_change_pct']['median']:.3g} % | "
                          + (f"{d['h2_uptake_change_pct']['median']:.3g} %" if d else "-")
                          for b in tp["hourly"]["bins"]
                          for d in [next((x for x in (tp.get("daily_mean") or {}).get("bins", []) if x["temp_c"] == b["temp_c"]), None)]
                          if (b.get("h2_uptake_change_pct") or {}).get("median") is not None) + "."]
        for name, lab in (("hourly", "hourly"), ("daily_mean", "daily mean")):
            w = (tp.get(name) or {}).get("plus10_soil")
            if w:
                L.append(f"- Soil +10 C at fixed evaporation, {lab}: uptake {_sh(_direction(w['h2_uptake_change_pct']))}; N* "
                         f"{_sh(_direction(w['nstar_change_pct']))}; abstains in {100 * w['refusal_fraction']:.1f} % of runs.")
    L += ["", "## 6. Convergence (half-sample check)", "", cv["rule"] + ".", ""]
    for design in ("weather", "weather_daily", "weather_dry", "annual"):
        c = cv.get(design)
        if not c:
            continue
        L.append(f"- `{design}`, N = {', '.join(str(x) for x in c['n'])}: {c['outputs_checked']} outputs checked"
                 + (f" in {c['levels']} levels" if "levels" in c else "") + f"; medians flagged: {len(c['median_flagged'])}; "
                 f"5 or 95 % quantiles flagged: {len(c['outer_flagged'])}"
                 + (f" (in {c['levels_outer_flagged']} levels)" if "levels_outer_flagged" in c else "") + ".")
        if c["median_flagged"]:
            L.append("  Medians flagged: " + ", ".join(c["median_flagged"][:40]) + ("" if len(c["median_flagged"]) <= 40 else ", ...") + ".")
        if c["outer_flagged"]:
            L.append("  Outer quantiles flagged: " + ", ".join(c["outer_flagged"][:60]) + ("" if len(c["outer_flagged"]) <= 60 else ", ...") + ".")
    if rr.get("convergence"):
        c, e = rr["convergence"], rr.get("energy_convergence") or {}
        L.append(f"- Saltelli `joint` design (N = {rr['designs']['joint']['n']}): headline outputs flagged in {c['levels_flagged']} of "
                 f"{c['levels_checked']} levels ({c['outputs_flagged']} outputs)"
                 + (f"; energy outputs flagged in {e['levels_flagged']} of {e['levels_checked']} levels ({e['outputs_flagged']} outputs)" if e else "") + ".")
    L += static_sections(doc, rr)
    return "\n".join(L) + "\n"


def static_sections(doc: dict, rr: dict) -> list[str]:
    """Checks, validity of the temperature relations, deviations from the brief, open problems, files."""
    wr = rr.get("weather_run") or {}
    xm, wxm = rr.get("cross_machine") or {}, rr.get("weather_cross_machine") or {}
    ev = (doc["budget"].get("event_windows") or {})
    L = ["", "## 7. Checks", ""]
    if wr.get("tests"):
        L.append(f"- Test suite: {wr['tests']}.")
    if wxm:
        L.append(f"- Cross-machine, real-weather designs: {wxm['tasks']} tasks recomputed ({wxm.get('machines', '')}), {wxm['values']:,} "
                 f"values compared, largest relative difference {wxm['max_relative_difference']:.1e}.")
    if xm:
        L.append(f"- Cross-machine, Saltelli designs: {xm['tasks']} tasks recomputed ({xm.get('machines', '')}), {xm['values']:,} values "
                 f"compared, largest relative difference {xm['max_relative_difference']:.1e}.")
    L += ["- Results without an hourly profile are bit-identical to the code before the change (digests of two whole "
          "trajectories, `tests/test_v09_hourly_temperature.py`).",
          "- Each intervention was checked against a forcing with three rain days and an hourly temperature wave "
          "(`tests/test_v09_weather.py`): cloud seeding multiplies every rain day by 1.05 (central), 1.00 (low efficacy) and "
          "1.15 (high efficacy); warming adds the step to all 24 hourly values of every day and scales ET0; a shade net and a "
          "panel cover subtract their cooling step from every hourly value (floor at 0 C), the panel cover also lowers ET0 and "
          "adds the wash water; rain splitting redistributes the day-0 depth only and keeps later rain; irrigation, mulch, "
          "compaction, biochar and salinity act as in the scenario design.",
          f"- Abstentions in the real-weather baseline (one event, real window): {100 * ev.get('refusal_fraction', 0):.2f} % of runs."]
    if wr.get("verifier"):
        L.append(f"- Manuscript verifier: {wr['verifier']}")
    L += ["", "### Temperature-dependent relations up to 70 C", "",
          "- Q10 response of the rate coefficient: an exponential in temperature without an upper limit; the former domain "
          "ended at 50 C, so above 50 C it is extrapolated. The model uses its product with the inactivation factor, which "
          "falls steeply above T_h.",
          "- Sharpe-Schoolfield inactivation: fitted to uptake measured from 4 to 80 C in polar soils; 0 to 70 C is inside the "
          "fitted range. The desert T_h is a transfer, not a measurement.",
          "- Osmotic term (van 't Hoff, ideal dilute): linear in absolute temperature; no limit at 70 C; the ideal-dilute limit "
          "of 0.1 mol/L is unchanged.",
          "- Gas diffusivities in soil air are constants in the model (no temperature dependence); between 25 and 60 C free-air "
          "diffusivity rises by roughly a fifth, which the model does not represent at any temperature.",
          "- Atmospheric H2 and CO concentrations scale with pressure and with one temperature per run (the mean soil "
          "temperature of the window or year), not hour by hour.",
          "- Maintenance power (Arrhenius from the 10 C reference): applied to every hourly temperature up to 70 C. Whether one "
          "activation energy holds for maintenance over this whole range was not checked against the two sources; treat the "
          "upper part as extrapolated.",
          "- Gibbs energies (Gibbs-Helmholtz with constant reaction enthalpy): evaluated at the daily mean, small change over "
          "the range.",
          "", "## 8. Deviations from the brief", "",
          "- Gas concentrations use one scaling factor per run (pressure and mean soil temperature of the window or year), as "
          "in the scenario design; they are not rescaled per day or hour.",
          "- Annual runs start from the air-dry state on 1 January without a spin-up (the library has no data before 2022).",
          "- The spin-up and the initial state belong to the baseline and are shared by both arms; an intervention starts on "
          "day 0 of the window.",
          "- Windows, process parameters, air-dry potential, pressure and energy inputs come from one Sobol stream per design "
          "and are the same for every level; the constants of a chain come from a second stream per level. The brief asked "
          "for plain quasi-Monte-Carlo and did not fix this.",
          f"- There are {doc['library']['event_windows']} event windows, so N draws revisit each window several times with other "
          "parameters. Window-to-window spread is limited by this number, not by N.",
          "- Two designs were added: `weather_dry` (dry windows, baseline only) for the budget without rain, and "
          "`weather_daily` (warming question, same draws, daily mean temperature) for the comparison of the two temperature "
          "versions.",
          "- Annual cloud seeding uses the registry values of the efficacy: low 0 % (no change by construction), central 5 %, "
          "high 15 %.",
          "- The 36 mm storm of the carbon-fixation question replaces the day-0 event of the window; later rain stays.",
          "- The 0 to 70 C domain applies wherever both inactivation temperatures are set, so it also applies to the Saltelli "
          "designs: runs with soil above 50 C that were refused before are now computed.",
          "- The column `Joint, W_c = 0` of the Saltelli answers (run with the code before the falling-rate evaporation) was "
          "not rerun; it predates the inactivation model and cannot take the new prior.",
          "- `paper/tables/v09_answers.tex`, `v09_energy_answers.tex` and `v09_energy_budget.tex` now hold the real-weather "
          "analysis; the former Saltelli layouts are written to `v09_answers_saltelli.tex`, `v09_energy_answers_saltelli.tex` "
          "and `v09_energy_budget_saltelli.tex`. Figures of the Saltelli design keep their names and content type.",
          "- Per-run tables are Parquet files (zstd), one per level; they are larger than 50 MB in total and are not in git.",
          "", "## 9. Open problems", "",
          "- T_h of desert soils is still unmeasured; the prior rests on the assumption that the inactivation temperature of "
          "uptake shifts with the predicted growth optimum of the carriers.",
          "- Hourly soil temperature is a reanalysis value for 0 to 7 cm; the model layer is 10 cm and has one temperature.",
          "- Rain, ET0 and soil temperature come from one reanalysis product; the second rain product enters the Saltelli "
          "design only.",
          "- The energy magnitudes (power, N*) span orders of magnitude; their outer quantiles converge more slowly than their "
          "medians (section 6). Sobol indices of the energy outputs in the Saltelli design should be read as rankings.",
          "- The text of the paper still describes the uniform 35 to 60 C prior and the Saltelli strata; the verifier lists the "
          "sentences that no longer match (see the checks)."]
    if wr:
        L += ["", "## 10. Runs and files", ""]
        for k in ("commit", "cluster", "weather_jobs", "saltelli_jobs", "raw_storage", "runs_storage", "regeneration"):
            if wr.get(k):
                L.append(f"- {k.replace('_', ' ')}: {wr[k]}")
    return L


def write_memo() -> None:
    doc = json.loads(OUT.read_text())
    MEMO.write_text(memo(doc))


def main() -> int:
    doc = collect()
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(doc, indent=1, sort_keys=True) + "\n")
    write_tables(doc)
    directions_figure(doc)
    transect_figure(doc)
    temperature_figure(doc)
    nstar_figure(doc)
    rows = doc["answers"]
    print(f"{len(rows)} items; determined in real weather {doc['determined']}, in every stratum "
          f"{len(doc['determined_in_every_stratum'])}; differ from the Saltelli design {len(doc['disagree_with_saltelli'])}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
