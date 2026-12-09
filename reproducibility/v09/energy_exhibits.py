"""v0.9 D9 exhibits: the energy budget of trace-gas oxidation under every intervention.

Reads the gathered sweep (reviews/v09/uq/<design>/<slug>.json, level key 'energy') and writes
  reviews/v09/energy.json                       all numbers of the memo, the tables and the macros
  paper/tables/v09_energy_answers_saltelli.tex  change in uptake, chemical power and supportable cell density per intervention
  paper/tables/v09_energy_budget_saltelli.tex   baseline power, supportable density per tier, coverage, carbon ceiling
                                                (Saltelli joint design; the tables of the paper, v09_energy_answers.tex and
                                                v09_energy_budget.tex, are written by weather_exhibits.py from real weather)
  paper/figures/v09_energy_nstar.{pdf,png}      supportable density per tier and stratum against measured desert densities
  reviews/review-2026-11-10/v09_energy_results.md   results memo
Shares are shares of model runs under the sampled assumptions; 'determined' means at least 95 % of runs share a sign.
Usage: uv run python reproducibility/v09/energy_exhibits.py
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
from reproducibility.v09.uq_exhibits import ITEMS, STRATA, _direction, _doc, _lvl, _tex  # noqa: E402
from reproducibility.v09.uq_exhibits import readable_name as _rn  # noqa: E402

ENERGY_NAMES = {"maintenance_activation_energy_kj_mol": "activation energy of maintenance $E_a$",
                "reference_cell_density_cells_g": "reference cell density"}


def readable_name(k: str) -> str:
    return ENERGY_NAMES.get(k) or _rn(k)

OUT = ROOT / "reviews/v09/energy.json"
TAB, FIG = ROOT / "paper/tables", ROOT / "paper/figures"
MEMO = ROOT / "reviews/review-2026-11-10/v09_energy_results.md"
MM = 1 / 25.4
INK = "#26323A"
TIER_LABEL = {"culture": "culture maintenance", "basal": "lowest lit. maintenance"}
STRATUM_LABEL = {"joint": "all runs", "hot_fast": "hot", "mild_slow": "mild", "dry_start": "dry start", "wet_start": "wetter start",
                 "small_event": "small event", "large_event": "large event"}
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 6.4, "axes.spines.top": False, "axes.spines.right": False,
                     "pdf.fonttype": 42, "ps.fonttype": 42, "savefig.dpi": 300, "mathtext.fontset": "dejavusans",
                     "svg.hashsalt": "eq-biodt-v09-energy"})


def _e(design, slug, sid, li):
    l = _lvl(_doc(design, slug), sid, li)
    return (l or {}).get("energy"), l


def thermodynamics() -> dict:
    t10 = 283.15
    kw = dict(p_gas_bar=0.53e-6, p_o2_bar=0.2095)
    co2 = E.registry()["atmosphere"]["co2_mixing_ratio"]["value"]
    out = {"h2_dg_10c_in_situ_kj_mol": E.dg("h2", t10, **kw) / 1e3,
           "h2_dg_10c_standard_298_kj_mol": E.dg("h2", t10, temperature_corrected=False, **kw) / 1e3,
           "co_dg_10c_in_situ_kj_mol_at_100ppbv": E.dg("co", t10, p_gas_bar=1e-7, p_o2_bar=.2095, p_co2_bar=co2) / 1e3,
           "co_dg_10c_standard_298_kj_mol_at_100ppbv": E.dg("co", t10, p_gas_bar=1e-7, p_o2_bar=.2095, p_co2_bar=co2,
                                                             temperature_corrected=False) / 1e3,
           "co_ppbv_for_ji_minus_236_2_in_situ": E.co_mixing_ratio_for(-236.2e3, t10, p_o2_bar=.2095, p_co2_bar=co2) * 1e9,
           "co_ppbv_for_ji_minus_236_2_standard_298": E.co_mixing_ratio_for(-236.2e3, t10, p_o2_bar=.2095, p_co2_bar=co2,
                                                                             temperature_corrected=False) * 1e9,
           "ji_2017": {"h2_kj_mol": -200.9, "co_kj_mol": -236.2, "conditions": "10 C, ambient gas concentrations (Nernst equation)"},
           "maintenance_ratio_plus4c_from_10c": {f"ea_{int(ea)}": E.maintenance_power(14, "culture", ea) / E.maintenance_power(10, "culture", ea)
                                                 for ea in (69., 110.)},
           "maintenance_ratio_plus4c_from_25c": {f"ea_{int(ea)}": E.maintenance_power(29, "culture", ea) / E.maintenance_power(25, "culture", ea)
                                                 for ea in (69., 110.)},
           "p_culture_10c_w_cell": E.maintenance_power(10, "culture", 69.),
           "p_basal_10c_w_cell": E.maintenance_power(10, "basal", 69.)}
    return out


def answers() -> list[dict]:
    rows = []
    for q, change, slug, sid, li, key, note in ITEMS:
        en, l = _e("joint", slug, sid, li)
        rec = {"question": q, "change": change, "slug": slug, "series": sid, "level": li, "output": key, "model_property": note}
        if l:
            rec["uptake"] = _direction(l.get("joint", {}).get(key))
        if en:
            for k in ("power_change_pct", "power_h2_change_pct", "power_co_change_pct", "nstar_change_pct", "maintenance_change_pct"):
                rec[k] = _direction(en["joint"].get(k))
                rec[k + "_strata"] = {st: _direction(en["strata"][st]["outputs"].get(k)) for st in STRATA if st in en["strata"]}
            o = en["outputs"].get("nstar_change_pct") or {}
            rec["nstar_change_ST"] = {kk: v[0] for kk, v in (o.get("ST") or {}).items()}
            rec["nstar_change_convergence"] = o.get("convergence")
        u, nst = rec.get("uptake"), rec.get("nstar_change_pct")
        rec["opposite_sign"] = bool(u and nst and u["median"] is not None and nst["median"] is not None
                                    and np.sign(u["median"]) * np.sign(nst["median"]) < 0)
        rec["determined_opposite"] = bool(rec["opposite_sign"] and u["determined"] and nst["determined"])
        rows.append(rec)
    return rows


def budget() -> dict:
    out = {}
    for name, (slug, sid, li) in {"baseline_single_event": ("rain-pattern", "rain-schedule", 1),
                                  "dry_floor_no_rain": ("rain-pattern", "rain-schedule", 0)}.items():
        en, l = _e("joint", slug, sid, li)
        if not en:
            continue
        b = {"joint": {k: en["joint"][k] for k in en["joint"]}, "strata": {st: en["strata"][st]["outputs"] for st in en["strata"]},
             "share_of_runs": {st: en["strata"][st]["share_of_runs"] for st in en["strata"]},
             "ST": {k: {kk: v[0] for kk, v in (en["outputs"][k].get("ST") or {}).items()} for k in en["outputs"]
                    if k.startswith(("nstar", "coverage", "power"))},
             "convergence": {k: en["outputs"][k].get("convergence") for k in en["outputs"]}}
        ratio = 1.9e-17 / 3.0e-19
        nb = en["joint"].get("nstar_basal_cells_g") or {}
        b["basal_low_sensitivity_nstar"] = {k: nb[k] * ratio for k in ("median", "q05", "q95") if nb.get(k) is not None}
        ps = (en["joint"].get("power_w_m2") or {}), (en["joint"].get("power_fixed_yield_w_m2") or {})
        b["in_situ_over_fixed_power_median"] = (ps[0]["median"] / ps[1]["median"]) if ps[0].get("median") and ps[1].get("median") else None
        out[name] = b
        if name == "baseline_single_event":
            for d in ("process", "joint12", "joint_nasa"):
                en2, _ = _e(d, slug, sid, li)
                if en2:
                    out[f"baseline_{d}"] = {k: en2["joint"][k] for k in ("nstar_culture_cells_g", "nstar_basal_cells_g", "power_w_m2")}
                    if d == "process":
                        out["central_process"] = en2.get("central")
    en, _ = _e("joint", "carbon-fixation", "baseline-12mm", 1)
    if en:
        out["carbon_fixation_F14Dr1"] = {
            "infeasible_share": {t: (en["joint"].get(f"maintenance_exceeds_power_{t}") or {}).get("frac_pos") for t in E.TIERS},
            "net_ceiling_g_c_m2_yr": {t: en["joint"].get(f"net_ceiling_{t}_g_c_m2_yr") for t in E.TIERS},
            "nstar": {t: en["joint"].get(f"nstar_{t}_cells_g") for t in E.TIERS},
            "coverage": {t: en["joint"].get(f"coverage_{t}") for t in E.TIERS}}
        l = _lvl(_doc("joint", "carbon-fixation"), "baseline-12mm", 1)
        out["carbon_fixation_F14Dr1"]["gross_bound_g_c_m2_yr"] = l["joint"].get("c_fixed_upper_bound_g_m2_yr")
    return out


def _cell(a: dict | None, med: bool = True) -> str:
    if a and a.get("direction") == "abstains":
        return f"abst.~{100 * a['abstain_share']:.1f}"
    if not a or a.get("median") is None:
        return "--"
    if a["direction"] == "decrease":
        s = f"$\\downarrow${100 * a['frac_neg']:.0f}"
    elif a["direction"] == "increase":
        s = f"$\\uparrow${100 * a['frac_pos']:.0f}"
    else:
        s = f"{100 * a['frac_neg']:.0f}/{100 * a['frac_pos']:.0f}"
    s = f"\\textbf{{{s}}}" if a["determined"] else s
    return s + (f" ({_g(a['median'])})" if med else "")


def _g(x: float, sig: int = 3) -> str:
    if x is None:
        return "--"
    if x == 0:
        return "0"
    s = f"{x:.{sig}g}"
    if "e" in s:
        m, e = s.split("e")
        return f"${m}\\times10^{{{int(e)}}}$"
    return s.replace("-", "$-$") if s.startswith("-") else s


def write_tables(rows: list[dict], bud: dict) -> None:
    lines = [r"% Generated by reproducibility/v09/energy_exhibits.py; do not edit.",
             r"% Cells: share of runs (%) decreasing/increasing with the median change (%); bold arrow: at least 95 % share one sign.",
             r"\begin{tabular}{llllll}", r"\toprule",
             r"Question & Change & Uptake & Chemical power & Supportable cells $N^\ast$ & Maintenance power per cell \\", r"\midrule"]
    for r in rows:
        if r["output"] not in ("h2_uptake_change_pct", "co_uptake_change_pct"):
            continue
        mark = r"$^\dagger$" if r["model_property"] else ""
        lines.append(f"{_tex(r['question'])} & {_tex(r['change'])}{mark} & {_cell(r.get('uptake'))} & {_cell(r.get('power_change_pct'))}"
                     f" & {_cell(r.get('nstar_change_pct'))} & {_cell(r.get('maintenance_change_pct'))} \\\\")
    lines += [r"\bottomrule", r"\end{tabular}", ""]
    TAB.mkdir(parents=True, exist_ok=True)
    (TAB / "v09_energy_answers_saltelli.tex").write_text("\n".join(lines))

    b, f = bud.get("baseline_single_event", {}), bud.get("dry_floor_no_rain", {})

    def q(d, k, scale=1.):
        v = (d.get("joint") or {}).get(k) or {}
        if v.get("median") is None:
            return "--"
        return f"{_g(v['median'] * scale)} [{_g(v['q05'] * scale)}, {_g(v['q95'] * scale)}]"
    cf = bud.get("carbon_fixation_F14Dr1", {})
    lines = [r"% Generated by reproducibility/v09/energy_exhibits.py; do not edit.",
             r"\begin{tabular}{lll}", r"\toprule", r"Quantity & After one rain event & Dry soil, no rain \\", r"\midrule",
             f"Chemical power from H$_2$ (W m$^{{-2}}$) & {q(b, 'power_h2_w_m2')} & {q(f, 'power_h2_w_m2')} \\\\",
             f"Chemical power from CO (W m$^{{-2}}$) & {q(b, 'power_co_w_m2')} & {q(f, 'power_co_w_m2')} \\\\",
             f"$N^\\ast$, culture maintenance (cells g$^{{-1}}$) & {q(b, 'nstar_culture_cells_g')} & {q(f, 'nstar_culture_cells_g')} \\\\",
             f"$N^\\ast$, lowest lit.\\ maintenance (cells g$^{{-1}}$) & {q(b, 'nstar_basal_cells_g')} & {q(f, 'nstar_basal_cells_g')} \\\\",
             f"Coverage of carriers, culture maintenance & {q(b, 'coverage_culture')} & {q(f, 'coverage_culture')} \\\\",
             f"Coverage of carriers, lowest lit.\\ maintenance & {q(b, 'coverage_basal')} & {q(f, 'coverage_basal')} \\\\"]
    if cf:
        for t in E.TIERS:
            inf = cf["infeasible_share"][t]
            net = cf["net_ceiling_g_c_m2_yr"][t] or {}
            lines.append(f"Carbon ceiling net of {TIER_LABEL[t]}, F14Dr1: runs with maintenance above power (\\%) & "
                         f"{_g(100 * inf) if inf is not None else '--'} & \\\\")
            lines.append(f"Carbon ceiling net of {TIER_LABEL[t]}, F14Dr1 (g C m$^{{-2}}$ yr$^{{-1}}$) & "
                         f"{_g(net.get('median')) if net.get('median') is not None else '--'} [{_g(net.get('q05'))}, {_g(net.get('q95'))}] & \\\\")
    lines += [r"\bottomrule", r"\end{tabular}", ""]
    (TAB / "v09_energy_budget_saltelli.tex").write_text("\n".join(lines))


def figure(bud: dict) -> None:
    b = bud.get("baseline_single_event")
    if not b:
        return
    ctx = E.registry()["measured_densities_context"]
    fig, axes = plt.subplots(1, 2, figsize=(180 * MM, 74 * MM), sharey=True)
    order = ["joint", *STRATA]
    lo = min(c["low"] for c in ctx)
    hi = max(c["high"] for c in ctx)
    r_sens = 1.9e-17 / 3e-19
    for ax, t, lab in zip(axes, E.TIERS, "ab"):
        k = f"nstar_{t}_cells_g"
        xs = []
        for i, st in enumerate(order):
            v = b["joint"][k] if st == "joint" else (b["strata"].get(st) or {}).get(k)
            if not v or v.get("median") is None:
                continue
            ax.plot([v["q05"], v["q95"]], [i, i], color=INK, lw=1.2, label="5-95 % of runs" if i == 0 else None)
            ax.plot([v["q25"], v["q75"]], [i, i], color="#196B75", lw=3.2, solid_capstyle="butt",
                    label="interquartile range" if i == 0 else None)
            ax.plot(v["median"], i, "o", color="#D27A36", ms=3.2, zorder=3, label="median" if i == 0 else None)
            xs += [v["q05"], v["q95"]]
        ax.axvspan(lo, hi, color="#D9A441", alpha=.18, lw=0, label="measured hot-desert densities")
        xs += [lo, hi]
        for c in ctx:
            if c["low"] == c["high"]:
                ax.axvline(c["low"], color="#D9A441", lw=1.0, ls="--", label=c["label"])
        if t == "basal":
            v = b["joint"][k]
            ax.plot(v["median"] * r_sens, 0, "D", color="#72618C", ms=3, label="median at 3e-19 W per cell (basal sensitivity)")
            xs.append(v["median"] * r_sens)
        ax.set_xscale("log")
        ax.set_xlim(min(xs) / 3, max(xs) * 3)
        ax.set_yticks(range(len(order)), [STRATUM_LABEL[s][0].upper() + STRATUM_LABEL[s][1:] for s in order])
        ax.set_xlabel("Supportable cell density $N^\\ast$ (cells g$^{-1}$ dry soil)")
        ax.set_title(TIER_LABEL[t][0].upper() + TIER_LABEL[t][1:], loc="left", fontsize=6.8)
        ax.text(-.08 if t == "basal" else -.2, 1.06, lab, transform=ax.transAxes, fontsize=9, fontweight="bold")
    axes[0].invert_yaxis()
    h, l = [], []
    for ax in axes:
        for hh, ll in zip(*ax.get_legend_handles_labels()):
            if ll not in l:
                h.append(hh)
                l.append(ll)
    fig.legend(h, l, frameon=False, fontsize=5.2, loc="lower center", ncol=3, bbox_to_anchor=(.5, 0))
    fig.tight_layout(rect=(0, .14, 1, 1))
    FIG.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG / "v09_energy_nstar.pdf", metadata={"CreationDate": None, "ModDate": None, "Producer": None})
    fig.savefig(FIG / "v09_energy_nstar.png", dpi=300, metadata={"Software": None})
    plt.close(fig)


def _q(v: dict | None, scale=1., fmt="{:.3g}") -> str:
    if not v or v.get("median") is None:
        return "n/a"
    return f"{fmt.format(v['median'] * scale)} (5-95 %: {fmt.format(v['q05'] * scale)} to {fmt.format(v['q95'] * scale)})"


def _share(a: dict | None) -> str:
    if not a or a.get("median") is None:
        return "abstains"
    s = f"{100 * a['frac_neg']:.0f}% dec / {100 * a['frac_pos']:.0f}% inc, median {a['median']:+.3g} %"
    return ("**" + s + "**") if a["determined"] else s


def memo(th: dict, rows: list[dict], bud: dict) -> str:
    b, f = bud.get("baseline_single_event", {}), bud.get("dry_floor_no_rain", {})
    L = ["# EQ-BioDT v0.9 energy budget (design D9): results memo", "",
         "Generated by `reproducibility/v09/energy_exhibits.py` from the D9 sweep (reviews/v09/uq/*/<slug>.json, key `energy`). "
         "Shares are shares of model runs under the sampled assumptions; **bold** = determined (at least 95 % of runs share the sign). "
         "Primary design: joint (scenario settings and event depth sampled, two-stage evaporation).", "",
         "## 1. Gibbs energies (NIST-JANAF, Gibbs-Helmholtz)", "",
         f"- H2 + 1/2 O2 -> H2O(l) at 10 C, 0.53 ppmv H2, 20.95 % O2 (1 bar): in situ {th['h2_dg_10c_in_situ_kj_mol']:.1f} kJ/mol; "
         f"with the 298 K standard Gibbs energy (no temperature correction) {th['h2_dg_10c_standard_298_kj_mol']:.1f} kJ/mol. "
         f"Ji et al. 2017 report -200.9 kJ/mol ('Nernst equation, 10 C, ambient gas concentrations', no data source or mixing ratios given). "
         f"The model reproduces Ji's value only without the temperature correction, to 0.4 kJ/mol; the Gibbs-Helmholtz correction of the "
         f"standard term moves it by -2.4 kJ/mol (1.2 %). The unit test checks both.",
         f"- CO + 1/2 O2 -> CO2(g) at 10 C with the model's CO background (100 ppbv) and CO2 422.79 ppm: in situ "
         f"{th['co_dg_10c_in_situ_kj_mol_at_100ppbv']:.1f} kJ/mol ({th['co_dg_10c_standard_298_kj_mol_at_100ppbv']:.1f} without temperature correction). "
         f"Ji's -236.2 kJ/mol needs {th['co_ppbv_for_ji_minus_236_2_in_situ']:.0f} ppbv CO in situ, or "
         f"{th['co_ppbv_for_ji_minus_236_2_standard_298']:.0f} ppbv without the temperature correction.",
         f"- In the runs: mean in-situ chemical power over the v0.8 fixed-yield power (median, baseline) = "
         f"{b.get('in_situ_over_fixed_power_median') or float('nan'):.4f}. The fixed yields stay available (`energy.arm_energy(yields='fixed')`, "
         "output `power_fixed_yield_w_m2`) and reproduce the v0.8 chemical power exactly (test).", "",
         "## 2. Maintenance tiers", "",
         f"- Culture maintenance: {th['p_culture_10c_w_cell']:.3e} W per cell at 10 C, derived from Ji et al. 2017 (1.68 kJ per C-mol per h, 1.4e14 cells per C-mol).",
         f"- Lowest literature maintenance power: {th['p_basal_10c_w_cell']:.2e} W per cell (LaRowe & Amend 2015, citing Marschall et al. 2010); natural low-energy basal sensitivity 3e-19 W "
         "(LaRowe & Amend 2015: most U1370 values under ~300 zW). N* scales as 1/power, so the sensitivity multiplies the basal N* by 63.3.",
         f"- Arrhenius, Ea uniform on [69, 110] kJ/mol, referenced at 10 C. +4 C raises p_m by "
         f"{100 * (th['maintenance_ratio_plus4c_from_10c']['ea_69'] - 1):.0f} to {100 * (th['maintenance_ratio_plus4c_from_10c']['ea_110'] - 1):.0f} % from 10 C and by "
         f"{100 * (th['maintenance_ratio_plus4c_from_25c']['ea_69'] - 1):.0f} to {100 * (th['maintenance_ratio_plus4c_from_25c']['ea_110'] - 1):.0f} % from 25 C. "
         "The brief's 40 to 60 % holds for Ea near 69 kJ/mol; at 110 kJ/mol it is larger.", "",
         "## 3. Baseline budget (one rain event, 14 days, joint design)", ""]
    for k, lab in (("power_h2_w_m2", "chemical power from H2 (W m-2)"), ("power_co_w_m2", "chemical power from CO (W m-2)"),
                   ("nstar_culture_cells_g", "N*, culture maintenance (cells/g)"), ("nstar_basal_cells_g", "N*, lowest lit. maintenance (cells/g)"),
                   ("coverage_culture", "coverage of carriers, culture"), ("coverage_basal", "coverage of carriers, basal")):
        L.append(f"- {lab}: {_q((b.get('joint') or {}).get(k))}; dry soil without rain: {_q((f.get('joint') or {}).get(k))}")
    ls = b.get("basal_low_sensitivity_nstar") or {}
    if ls:
        L.append(f"- N* at 3e-19 W per cell: median {ls['median']:.3g} (5-95 %: {ls['q05']:.3g} to {ls['q95']:.3g}) cells/g")
    L += ["", "N* by stratum (median, 5-95 %):", "", "| stratum | share of runs | culture | basal |", "|---|---|---|---|"]
    for st in STRATA:
        o = (b.get("strata") or {}).get(st) or {}
        L.append(f"| {STRATUM_LABEL[st]} | {100 * (b.get('share_of_runs') or {}).get(st, float('nan')):.0f} % | "
                 f"{_q(o.get('nstar_culture_cells_g'))} | {_q(o.get('nstar_basal_cells_g'))} |")
    L += ["", "Measured hot-desert densities (context only, not a parameter): Qatar barchan dune sand 5.3e5 cells/g (direct counts, "
          "Abdul Majid et al. 2016); Namib C14 3.82e5 to 3.10e7 16S rRNA gene copies/g (Tribbia et al. 2026); Atacama 6.8e3 to 5.4e6 "
          "PLFA cell equivalents/g (Bartholomaeus et al. 2024).", ""]
    st_n = (b.get("ST") or {}).get("nstar_culture_cells_g") or {}
    if st_n:
        top = sorted(st_n.items(), key=lambda kv: -kv[1])[:4]
        L.append("Total-order Sobol indices of N* (culture): " + ", ".join(f"{readable_name(k)} {v:.2f}" for k, v in top))
    st_c = (b.get("ST") or {}).get("coverage_basal") or {}
    if st_c:
        top = sorted(st_c.items(), key=lambda kv: -kv[1])[:4]
        L.append("Total-order Sobol indices of the coverage ratio (basal): " + ", ".join(f"{readable_name(k)} {v:.2f}" for k, v in top))
    cf = bud.get("carbon_fixation_F14Dr1")
    if cf:
        L += ["", "## 4. Carbon ceiling net of maintenance (F14Dr1, joint design)", ""]
        for t in E.TIERS:
            inf = cf["infeasible_share"][t]
            L.append(f"- {TIER_LABEL[t]}: maintenance consumes all captured power in {100 * inf:.1f} % of runs (zero fixation); "
                     f"net ceiling {_q(cf['net_ceiling_g_c_m2_yr'][t])} g C m-2 yr-1 over all runs (zero where infeasible)")
        L.append(f"- gross stoichiometric bound (kept): {_q(cf.get('gross_bound_g_c_m2_yr'))} g C m-2 yr-1")
    L += ["", "## 5. Interventions: uptake, chemical power and N* (joint design)", "",
          "N* changes by the same factor in both tiers (the per-cell power cancels in the ratio of intervened to baseline N*), so one column "
          "serves both tiers. Maintenance power per cell changes only with soil temperature.", "",
          "| question | change | uptake | chemical power | N* (both tiers) | p_m per cell | opposite sign |", "|---|---|---|---|---|---|---|"]
    for r in rows:
        if r["output"] not in ("h2_uptake_change_pct", "co_uptake_change_pct"):
            continue
        L.append(f"| {r['question']} | {r['change']} | {_share(r.get('uptake'))} | {_share(r.get('power_change_pct'))} | "
                 f"{_share(r.get('nstar_change_pct'))} | {_share(r.get('maintenance_change_pct'))} | "
                 f"{'yes (both determined)' if r['determined_opposite'] else 'yes' if r['opposite_sign'] else ''} |")
    L += ["", "Not listed: the alfalfa yield, the CO uptake of sample V53PRr2 and the carbon bound are not interventions on the twin "
          "(baseline and intervened arms are the same run), so their power and N* changes are zero by construction; their budgets are "
          "in sections 3 and 4."]
    L += ["", "Determined in every stratum (N*): " + (", ".join(f"{r['question']} ({r['change']})" for r in rows
          if r.get("nstar_change_pct_strata") and r.get("nstar_change_pct", {}) and r["nstar_change_pct"].get("determined")
          and all(a and a["determined"] for a in r["nstar_change_pct_strata"].values())) or "none"), ""]
    opp = [r for r in rows if r["opposite_sign"]]
    L += ["## 6. Cases where uptake and N* move in opposite directions", ""]
    for r in opp:
        L.append(f"- {r['question']}, {r['change']}: uptake {_share(r.get('uptake'))}; N* {_share(r.get('nstar_change_pct'))}; "
                 f"p_m {_share(r.get('maintenance_change_pct'))}")
    if not opp:
        L.append("- none")
    rr = json.loads((ROOT / "reviews/v09/uq/run_record.json").read_text()) if (ROOT / "reviews/v09/uq/run_record.json").exists() else {}
    ec = rr.get("energy_convergence")
    if ec:
        L += ["", "## 7. Convergence of the energy outputs", "",
              f"N/2 against N (joint design, outputs {', '.join(ec['outputs'])}): {ec['levels_flagged']} of {ec['levels_checked']} levels "
              f"and {ec['outputs_flagged']} outputs move by more than 5 % of the 5-95 % interval width."]
        if ec["flagged"]:
            L.append("Flagged: " + "; ".join(ec["flagged"][:40]) + (" ..." if len(ec["flagged"]) > 40 else ""))
    L += ["", "## 8. Not verified or decided here", "",
          "- Ji et al. 2017 give no thermodynamic data source and no mixing ratios beyond 'ambient'; their -200.9 kJ/mol is reproduced "
          "to 0.4 kJ/mol only with the 298 K standard Gibbs energy (see 1).",
          "- Tijhuis et al. 1993: only the abstract was accessible (Ea 69 kJ/mol); the 1.68 kJ per C-mol per h at 10 C is taken as "
          "stated by Ji et al. 2017.",
          "- Price & Sowers 2004 give about 110 kJ/mol for growth of permafrost communities and state that maintenance points are "
          "'not inconsistent' with it; the upper end of the Ea range rests on that statement.",
          "- O2 mole fraction 0.2095 is the standard dry-air value (not from a cited source in the repository). The model's CO background "
          "(100 ppbv) and the synthesis cost (500 kJ per mol C, worked v0.5 resource query) are modeller assumptions.",
          "- The Namib densities are 16S rRNA gene copies, not cells; the Atacama values are PLFA cell equivalents.",
          "- Carrier density = reference total density x the mapped hydrogenase-carrier share of the sample (median share for levels "
          "without a sample); the carbon ceiling charges the maintenance of the hydrogen-oxidizing carbon-fixation candidates."]
    return "\n".join(L) + "\n"


PREV = ROOT / "reviews/v09/answers_v09_d8.json"          # v0.9 answers before D9/D10 (two-stage evaporation, monotone Q10)
FIT = ROOT / "reviews/v09/thermal_fit.json"


def d10() -> dict:
    """D10: warming answers, the role of T_h, changes of every answer against v0.9 (D8), N* by soil temperature."""
    out: dict = {}
    if FIT.exists():
        out["thermal_fit"] = json.loads(FIT.read_text())["summary"]
    prev = {(r["slug"], r["series"], int(r["level"])): r for r in json.loads(PREV.read_text())} if PREV.exists() else {}
    cur = json.loads((ROOT / "reviews/v09/answers.json").read_text()) if (ROOT / "reviews/v09/answers.json").exists() else []
    ch = []
    for r in cur:
        p = prev.get((r["slug"], r["series"], int(r["level"])))
        a_new, a_old = (r["answers"] or {}).get("joint"), ((p or {}).get("answers") or {}).get("joint")
        ch.append({"question": r["question"], "change": r["change"], "slug": r["slug"], "series": r["series"], "level": r["level"],
                   "new": a_new, "old": a_old,
                   "new_strata": {st: r["answers"].get(st) for st in STRATA},
                   "determined_in_every_stratum_new": r.get("determined_in_every_stratum"),
                   "determined_in_every_stratum_old": (p or {}).get("determined_in_every_stratum"),
                   "status_change": f"{'determined' if a_old and a_old['determined'] else 'not determined' if a_old else 'abstains'} -> "
                                    f"{'determined' if a_new and a_new['determined'] else 'not determined' if a_new else 'abstains'}",
                   "top_ST": sorted((r.get("ST_joint") or {}).items(), key=lambda kv: -kv[1])[:4]})
    out["answer_changes"] = ch
    for name, loc in {"plus4_air": ("hotter", "warmer-climate", 3), "plus10_soil": ("hotter", "warmer-soil-only", 4)}.items():
        l = _lvl(_doc("joint", loc[0]), loc[1], loc[2])
        if not l:
            continue
        o = l["outputs"].get("h2_uptake_change_pct") or {}
        st = {k: v[0] for k, v in (o.get("ST") or {}).items()}
        rank = sorted(st, key=lambda k: -st[k])
        out[name] = {"mode": o.get("mode"), "refusal_fraction": o.get("refusal_fraction"), "convergence": o.get("convergence"),
                     "joint": _direction(l["joint"].get("h2_uptake_change_pct")),
                     "strata": {s_: _direction(l["strata"][s_]["outputs"].get("h2_uptake_change_pct")) for s_ in l.get("strata", {})},
                     "ST": st, "rank_of_th_h2": (rank.index("high_temp_h2_c") + 1) if "high_temp_h2_c" in rank else None,
                     "ST_th_h2": st.get("high_temp_h2_c"), "ST_th_co": st.get("high_temp_co_c"), "top": rank[:5]}
    en, _ = _e("joint", "rain-pattern", "rain-schedule", 1)
    if en and en.get("by_temperature"):
        out["nstar_by_temperature"] = [{"temp_c": b["temp_c"], "runs": b["runs"],
                                        **{k: b["outputs"].get(k) for k in ("nstar_culture_cells_g", "nstar_basal_cells_g", "power_w_m2")},
                                        "h2_uptake_umol_m2": b["uptake"].get("h2_uptake_umol_m2")} for b in en["by_temperature"]]
    en, _ = _e("joint", "hotter", "warmer-climate", 3)
    if en and en.get("by_temperature"):
        out["plus4_by_temperature"] = [{"temp_c": b["temp_c"], "runs": b["runs"],
                                        "nstar_change_pct": b["outputs"].get("nstar_change_pct"),
                                        "h2_uptake_change_pct": b["uptake"].get("h2_uptake_change_pct")} for b in en["by_temperature"]]
    return out


def temperature_figure(dd: dict) -> None:
    rows = dd.get("nstar_by_temperature")
    if not rows:
        return
    fig, axes = plt.subplots(1, 3, figsize=(180 * MM, 58 * MM))
    x = [np.mean(r["temp_c"]) for r in rows]
    for ax, k, lab, pl in ((axes[0], "h2_uptake_umol_m2", "14-day H$_2$ uptake ($\\mu$mol m$^{-2}$)", "a"),
                           (axes[1], "nstar_culture_cells_g", "$N^\\ast$, culture maintenance (cells g$^{-1}$)", "b"),
                           (axes[2], "nstar_basal_cells_g", "$N^\\ast$, lowest lit. maintenance (cells g$^{-1}$)", "c")):
        med = [(r.get(k) or {}).get("median") for r in rows]
        lo = [(r.get(k) or {}).get("q25") for r in rows]
        hi = [(r.get(k) or {}).get("q75") for r in rows]
        ok = [i for i, m in enumerate(med) if m is not None]
        ax.fill_between([x[i] for i in ok], [lo[i] for i in ok], [hi[i] for i in ok], color="#196B75", alpha=.25, lw=0)
        ax.plot([x[i] for i in ok], [med[i] for i in ok], "o-", color="#196B75", ms=3)
        ax.set_yscale("log")
        ax.set_ylabel(lab)
        ax.text(-.3, 1.05, pl, transform=ax.transAxes, fontsize=9, fontweight="bold")
    fig.supxlabel("Soil temperature of the run ($^\\circ$C, bin centre)", fontsize=6.4)
    fig.tight_layout()
    fig.savefig(FIG / "v09_energy_temperature.pdf", metadata={"CreationDate": None, "ModDate": None, "Producer": None})
    fig.savefig(FIG / "v09_energy_temperature.png", dpi=300, metadata={"Software": None})
    plt.close(fig)


def d10_memo(dd: dict) -> str:
    L = ["", "## D10. High-temperature inactivation (Sharpe-Schoolfield)", ""]
    f = dd.get("thermal_fit")
    if f:
        for g in ("h2", "co"):
            s = f[g]
            L.append(f"- Fit to Hutchinson et al. 2026 ({s['dhd_kj_mol']['n']} soils, 4-80 C), {g.upper()}: dH_d median "
                     f"{s['dhd_kj_mol']['median']:.0f} kJ/mol (IQR {s['dhd_kj_mol']['q25']:.0f}-{s['dhd_kj_mol']['q75']:.0f}, the sampled range); "
                     f"fitted T_h median {s['th_c']['median']:.1f} C (IQR {s['th_c']['q25']:.1f}-{s['th_c']['q75']:.1f}); Q10 median {s['q10']['median']:.2f}; "
                     f"fitted optimum median {s['t_opt_fit_c']['median']:.1f} C; median R2 {s['r2']['median']:.2f}"
                     + (f"; fits at a bound: {s['soils_at_a_bound']}" if s.get("soils_at_a_bound") else ""))
        reg = {e["id"]: e for e in json.loads((ROOT / "data/external/twin_parameter_ranges.json").read_text())["parameters"]}
        th = {g: reg[f"high_temp_{g}_c"] for g in ("h2", "co")}
        L.append("- Desert T_h: " + "; ".join(f"{g.upper()} {th[g]['dist']} [{th[g]['low']:g}, {th[g]['value']:g}, {th[g]['high']:g}] C" for g in th)
                 + f" (status {th['h2']['status']}: polar fits shifted by the difference in genome-predicted optimal growth "
                 "temperature of the carriers, data/external/thermal_prior); Q10 sampled on [1.3, 2.4].")
    for name, lab in (("plus4_air", "+4 C air with faster drying"), ("plus10_soil", "+10 C soil at fixed evaporation")):
        w = dd.get(name)
        if not w:
            continue
        L.append(f"- {lab}: {_share(w['joint'])}. Strata: " + "; ".join(f"{STRATUM_LABEL[k]} {_share(v)}" for k, v in w["strata"].items()))
        if w.get("mode") == "refusal_indicator":
            L.append(f"  The model abstains in {100 * w['refusal_fraction']:.1f} % of runs (soil above the 50 C domain), so the Sobol "
                     "indices refer to the abstention indicator, not to the change; the shares above are over admitted runs.")
        L.append(f"  Total-order Sobol index of T_h(H2) {w['ST_th_h2'] if w['ST_th_h2'] is None else round(w['ST_th_h2'], 2)} "
                 f"(rank {w['rank_of_th_h2']}); T_h(CO) {w['ST_th_co'] if w['ST_th_co'] is None else round(w['ST_th_co'], 2)}. "
                 f"Top inputs: {', '.join(readable_name(k) for k in w['top'])}.")
    if dd.get("plus4_by_temperature"):
        L.append("- +4 C air by soil temperature of the run (median change of uptake / of N*): " + "; ".join(
            f"{b['temp_c'][0]:.0f}-{b['temp_c'][1]:.0f} C ({b['runs']} runs): "
            f"{(b['h2_uptake_change_pct'] or {}).get('median', float('nan')):+.1f} % / {(b['nstar_change_pct'] or {}).get('median', float('nan')):+.1f} %"
            for b in dd["plus4_by_temperature"]))
    if dd.get("nstar_by_temperature"):
        L += ["", "N* against soil temperature (one rain event, primary design; median):", "",
              "| soil temperature | runs | H2 uptake (umol m-2) | N* culture (cells/g) | N* basal (cells/g) |", "|---|---|---|---|---|"]
        for b in dd["nstar_by_temperature"]:
            g = lambda k: (b.get(k) or {}).get("median")
            L.append(f"| {b['temp_c'][0]:.0f}-{b['temp_c'][1]:.0f} C | {b['runs']} | {g('h2_uptake_umol_m2') or float('nan'):.3g} | "
                     f"{g('nstar_culture_cells_g') or float('nan'):.3g} | {g('nstar_basal_cells_g') or float('nan'):.3g} |")
    if dd.get("answer_changes"):
        L += ["", "## D9+D10 against the v0.9 answers before D9 and D10 (joint design)", "",
              "| question | change | before (v0.9, D8) | now (D9+D10) | status | deciding inputs now |", "|---|---|---|---|---|---|"]
        for c in dd["answer_changes"]:
            L.append(f"| {c['question']} | {c['change']} | {_share(c['old'])} | {_share(c['new'])} | {c['status_change']} | "
                     f"{', '.join(f'{readable_name(k)} {v:.2f}' for k, v in c['top_ST'][:3])} |")
        L.append("")
        L.append("Total-order indices above 1 (shade net, panel cover) are estimator noise from heavy-tailed changes: with T_h near the "
                 "run temperature the relative change has a long tail, and the Jansen estimator at N = 1024 is not converged for these "
                 "levels (see the convergence section). They rank the inputs but are not variance shares.")
        L.append("The cloud-seeding row reflects both D10 and the revised efficacy (0.05 [0, 0.15] instead of 0.10 [0, 0.20]); "
                 "the level is the central seeding intensity, i.e. +5 % rain at the central efficacy (formerly +10 %).")
    return "\n".join(L) + "\n"


def main() -> int:
    th = thermodynamics()
    rows = answers()
    bud = budget()
    doc = {"thermodynamics": th, "answers": rows, "budget": bud,
           "registry": str(E.PATH.relative_to(ROOT)), "wording": "shares of model runs under the sampled assumptions"}
    OUT.write_text(json.dumps(doc, indent=1, sort_keys=True, allow_nan=False, default=float) + "\n")
    write_tables(rows, bud)
    figure(bud)
    dd = d10()
    doc["d10"] = dd
    doc["nstar_determined_every_stratum"] = [f"{r['question']}: {r['change']}" for r in rows
                                             if r["output"] in ("h2_uptake_change_pct", "co_uptake_change_pct")
                                             and r.get("nstar_change_pct") and r["nstar_change_pct"].get("determined")
                                             and r.get("nstar_change_pct_strata")
                                             and all(a and a["determined"] for a in r["nstar_change_pct_strata"].values())]
    OUT.write_text(json.dumps(doc, indent=1, sort_keys=True, allow_nan=False, default=float) + "\n")
    temperature_figure(dd)
    MEMO.write_text(memo(th, rows, bud).replace("# EQ-BioDT v0.9 energy budget (design D9): results memo",
                                                "# EQ-BioDT v0.9 energy budget and high-temperature inactivation (designs D9 and D10): results memo")
                    + d10_memo(dd))
    print(f"wrote {OUT}, tables, figure and memo; opposite-sign items: "
          f"{[r['change'] for r in rows if r['opposite_sign']]}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
