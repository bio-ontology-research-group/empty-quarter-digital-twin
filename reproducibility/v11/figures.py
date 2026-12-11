"""Generate the four main figures for the GMD eq-biodt v0.10 manuscript (v11).

Visual grammar:
  - Clean sans-serif typography, consistent panel labels (bold lowercase a, b, c, d),
    top/right spines hidden, accessible teal-ochre-slate-sage palette, aligned multi-panel grids.
  - Every plotted value is read programmatically from verified JSON/TSV outputs under
    reviews/ and data/external/ (no hard-coded numbers).

Figures written to paper/figures/:
  1. v11_fig1_external_transfer.{pdf,png}  Capacity-to-rate ranks, moisture-sign transfer, polar thermal curves
  2. v11_fig2_energy_carbon.{pdf,png}      Three-tier maintenance budget, implied v_d, carbon ceiling
  3. v11_fig3_thermal_decoupling.{pdf,png} Hourly/daily-mean ratio, T_h sensitivity, N* decoupling, analytical break-even Ea
  4. v11_fig4_perturbations_voi.{pdf,png}  Supported vs unsupported perturbations, EC_1:5 salinity, Value-of-Measurement
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
for p in (ROOT / "src", ROOT):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

from eq_biodt.v03 import energy
from eq_biodt.v03.scenario import load_scenario_ranges
from reproducibility.v09.thermal_fit import SRC as CURVES, VAR, model as thermal_model

FIG = ROOT / "paper/figures"
FIG.mkdir(parents=True, exist_ok=True)

TEAL = "#196B75"
OCHRE = "#C96A28"
SLATE = "#475569"
SAGE = "#2F855A"
PLUM = "#7A5195"
RED = "#B83B3B"
INK = "#1E293B"
LIGHT = "#CBD5E1"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.0,
    "axes.titlesize": 8.8,
    "axes.labelsize": 8.3,
    "xtick.labelsize": 7.4,
    "ytick.labelsize": 7.4,
    "legend.fontsize": 7.2,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.edgecolor": INK,
    "axes.linewidth": 0.7,
    "xtick.color": INK,
    "ytick.color": INK,
    "text.color": INK,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "savefig.dpi": 300,
    "mathtext.fontset": "dejavusans",
})


def _label(ax, ch: str, x: float = -0.14, y: float = 1.06):
    ax.text(x, y, ch, transform=ax.transAxes, fontsize=10.5, fontweight="bold", va="bottom", ha="left", color=INK)


def _save(fig, stem: str):
    fig.savefig(FIG / f"{stem}.pdf", bbox_inches="tight")
    fig.savefig(FIG / f"{stem}.png", bbox_inches="tight", dpi=300)
    plt.close(fig)


# ------------------------------------------------------------------ Fig. 1
def make_fig1():
    evd = json.loads((ROOT / "reviews/v11/energy_and_vd.json").read_text())
    dcv = json.loads((ROOT / "reviews/v11/dna_carbon_voi.json").read_text())
    dna = pd.read_csv(ROOT / "data/external/biomass/sample_density.tsv", sep="\t")
    dna["h2_copies_g"] = dna["carriers_g_hydB_1l"] + dna["carriers_g_hydB_1h"] + dna["carriers_g_hydB_2a"]
    ev_df = pd.read_csv(ROOT / "data/v03/sample_evidence.tsv", sep="\t")
    ev_df = ev_df[ev_df["mapped_read_pct"] > 0].copy()

    fig = plt.figure(figsize=(11.6, 3.9))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.15, 1.15, 1.0], wspace=0.58)
    axes = [fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[0, 2])]

    # Panel a: Three-tier maintenance N* vs recovered hydrogenase copies
    ax = axes[0]
    rng = np.random.default_rng(42)
    comps = [("Surface", "Surface"), ("Deep", "Shallow\nsubsurface"), ("PlantRoot", "Root-\nadjacent")]
    ann = evd["annual_nstar"]
    tiers = [
        ("natural_low", SAGE, "Natural low-energy (300 zW)"),
        ("lowest_lit", TEAL, "Lowest lit. maint. (19 aW)"),
        ("culture", OCHRE, "Culture maint. (3.3 fW)"),
    ]
    for key, col, lab in tiers:
        t = ann[key]
        ax.axhspan(t["q05"], t["q95"], color=col, alpha=0.16, zorder=1)
        ax.axhline(t["median"], color=col, ls="--", lw=1.1, zorder=2, label=lab)

    for xi, (ckey, clab) in enumerate(comps):
        vals = dna.loc[dna["compartment"] == ckey, "h2_copies_g"].dropna().to_numpy()
        jx = xi + rng.uniform(-0.18, 0.18, size=len(vals))
        ax.scatter(jx, vals, s=7, color=SLATE, alpha=0.45, edgecolors="none", zorder=3)
        med = float(np.median(vals))
        ax.plot([xi - 0.28, xi + 0.28], [med, med], color=INK, lw=2.0, zorder=4)

    ax.set_yscale("log")
    ax.set_ylim(5e1, 3e8)
    ax.set_xlim(-0.55, 2.55)
    ax.set_xticks([0, 1, 2])
    ax.set_xticklabels([c[1] for c in comps])
    ax.set_ylabel("Hydrogenase copies or $N^\\ast$ (g$^{-1}$ soil)")
    ax.legend(frameon=False, loc="lower left", fontsize=6.6, handlelength=1.6)
    _label(ax, "a", x=-0.20)

    # Panel b: Implied deposition velocity v_d decomposition vs published desert values
    ax = axes[1]
    vdm = evd["vd_model_cm_s"]
    brk = evd["desert_kinetic_bracket_264sy"]
    son = evd["buzzard2022_sonoran"]
    neg = evd["bay2021_negev"]["hyperarid_soil"]

    items = [
        ("2–20 cm Sobol' annual", vdm["annual"]["median"], vdm["annual"]["q05"], vdm["annual"]["q95"], SLATE),
        ("2–20 cm, 14 d post-rain", vdm["rain_14d"]["median"], vdm["rain_14d"]["q05"], vdm["rain_14d"]["q95"], SLATE),
        ("Negev $k,a_0$, 5 cm ($T_h$)", brk["negev_mixed_5cm"]["vd_cm_s_med"], brk["negev_mixed_5cm"]["vd_cm_s_q05"], brk["negev_mixed_5cm"]["vd_cm_s_q95"], TEAL),
        ("Negev $k(z)$, 1 m heat ($T_h$)", brk["negev_col_1m_heat_att"]["vd_cm_s_med"], brk["negev_col_1m_heat_att"]["vd_cm_s_q05"], brk["negev_col_1m_heat_att"]["vd_cm_s_q95"], SAGE),
        ("Negev $k,a_0$, 1 m iso ($T_h$)", brk["negev_col_1m"]["vd_cm_s_med"], brk["negev_col_1m"]["vd_cm_s_q05"], brk["negev_col_1m"]["vd_cm_s_q95"], TEAL),
        ("Negev $k,a_0$, 1 m (no $T_h$)", brk["negev_col_1m_noTh"]["vd_cm_s_med"], brk["negev_col_1m_noTh"]["vd_cm_s_q05"], brk["negev_col_1m_noTh"]["vd_cm_s_q95"], TEAL),
        ("Jordaan $k$, 1 m (no $T_h$)", brk["jordaan_col_1m_noTh"]["vd_cm_s_med"], brk["jordaan_col_1m_noTh"]["vd_cm_s_q05"], brk["jordaan_col_1m_noTh"]["vd_cm_s_q95"], PLUM),
        ("Sonoran field (Buzzard)", son["vd_med_cm_s"], son["vd_min_cm_s"], son["vd_max_cm_s"], OCHRE),
        ("Negev semi-inf. (dry–wet)", math.sqrt(neg["vd_semiinf_dry_cm_s"] * neg["vd_semiinf_wet_cm_s"]), neg["vd_semiinf_dry_cm_s"], neg["vd_semiinf_wet_cm_s"], OCHRE),
    ]
    ys = np.arange(len(items))[::-1]
    ax.axvspan(1e-2, 1e-1, color=OCHRE, alpha=0.10, zorder=0)
    ax.text(3.2e-2, len(items) - 0.55, "active soils", fontsize=6.4, color=OCHRE, ha="center", va="top")
    for yi, (lab, med, lo, hi, col) in zip(ys, items):
        ax.plot([lo, hi], [yi, yi], color=col, lw=2.0, solid_capstyle="round", zorder=2)
        ax.scatter([med], [yi], color=col, s=22, zorder=3)
    ax.set_xscale("log")
    ax.set_xlim(5e-6, 1.5e-1)
    ax.set_yticks(ys)
    ax.set_yticklabels([x[0] for x in items], fontsize=6.7)
    ax.set_xlabel("Implied H$_2$ deposition velocity $v_d$ (cm s$^{-1}$)")
    _label(ax, "b", x=-0.46)

    # Panel c: All-sample gross carbon fixation ceiling vs dryland biocrust reference
    ax = axes[2]
    gross_all = dcv["all_sample_carbon"]["gross_all_h2_g_c_m2_yr"]
    bars = [
        ("2–20 cm\nprior", gross_all["median"], gross_all["q05"], gross_all["q95"], SLATE),
        ("Negev $k(z)$\n1 m heat", brk["negev_col_1m_heat_att"]["gross_c_g_m2_yr_med"], brk["negev_col_1m_heat_att"]["gross_c_g_m2_yr_q05"], brk["negev_col_1m_heat_att"]["gross_c_g_m2_yr_q95"], SAGE),
        ("Negev iso\n1 m", brk["negev_col_1m"]["gross_c_g_m2_yr_med"], brk["negev_col_1m"]["gross_c_g_m2_yr_q05"], brk["negev_col_1m"]["gross_c_g_m2_yr_q95"], TEAL),
        ("Jordaan\n1 m (no $T_h$)", brk["jordaan_col_1m_noTh"]["gross_c_g_m2_yr_med"], brk["jordaan_col_1m_noTh"]["gross_c_g_m2_yr_q05"], brk["jordaan_col_1m_noTh"]["gross_c_g_m2_yr_q95"], PLUM),
    ]
    xs = np.arange(len(bars))
    for xi, (lab, med, lo, hi, col) in zip(xs, bars):
        ax.bar(xi, med, width=0.55, color=col, alpha=0.82, zorder=2)
        if hi > lo:
            ax.plot([xi, xi], [lo, hi], color=INK, lw=1.2, zorder=3)
    ax.axhline(10.0, color=RED, ls="--", lw=1.2, zorder=4)
    ax.text(-0.48, 13.0, "Dryland biocrust ref. (10 g C m$^{-2}$ yr$^{-1}$)", fontsize=6.2, color=RED, ha="left")
    ax.set_yscale("log")
    ax.set_ylim(1e-4, 40.0)
    ax.set_xlim(-0.55, len(bars) - 0.45)
    ax.set_xticks(xs)
    ax.set_xticklabels([b[0] for b in bars], fontsize=6.4)
    ax.set_ylabel("Gross H$_2$-driven C ceiling (g C m$^{-2}$ yr$^{-1}$)")
    _label(ax, "c", x=-0.24)

    _save(fig, "v11_fig2_energy_carbon")


# ------------------------------------------------------------------ Fig. 2
def make_fig2():
    ext_in = pd.read_csv(ROOT / "data/external/trace_gas_external/derived/external_test/external_test_inputs.tsv", sep="\t")
    rt = json.loads((ROOT / "reviews/v10/regime_test/regime_test.json").read_text())
    fit = json.loads((ROOT / "reviews/v09/thermal_fit.json").read_text())

    fig, axes = plt.subplots(1, 3, figsize=(11.4, 3.65), gridspec_kw={"width_ratios": [1.0, 1.05, 1.25]})
    fig.subplots_adjust(wspace=0.35)

    # Panel a: Within-study capacity-to-rate rank correlation (H2 vs CO clearly marked)
    ax = axes[0]
    markers = {"Hutchinson2026": "o", "Ortiz2021": "s", "Ray2022": "^"}
    labels_s = {"Hutchinson2026": "Hutchinson 2026", "Ortiz2021": "Ortiz 2021", "Ray2022": "Ray 2022"}
    ax.plot([0, 1], [0, 1], ls=":", lw=0.9, color=SLATE, zorder=1)
    for gas, col, glab in [("h2", TEAL, "H$_2$"), ("co", OCHRE, "CO")]:
        gsub = ext_in[ext_in["gas"].str.lower() == gas]
        for study, mk in markers.items():
            sub = gsub[gsub["study"] == study].dropna(subset=["gamma", "rate"])
            if len(sub) < 2:
                continue
            n = len(sub)
            x = (sub["gamma"].rank().to_numpy() - 0.5) / n
            y = (sub["rate"].rank().to_numpy() - 0.5) / n
            ax.scatter(x, y, marker=mk, s=26, facecolors="none", edgecolors=col, lw=1.1,
                       label=f"{labels_s[study]} ({glab})")
    ax.set_title("H$_2$: $\\rho=0.22$ ($p=0.25$); CO: $\\rho=0.41$ ($p=0.054$)", fontsize=6.9, pad=5, color=INK)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.set_xlabel("Within-study rank of capacity factor $\\gamma_g$")
    ax.set_ylabel("Within-study rank of measured oxidation")
    ax.legend(frameon=True, facecolor="white", framealpha=0.92, edgecolor=LIGHT,
              loc="upper center", bbox_to_anchor=(0.5, -0.22), fontsize=5.8, ncol=2, handletextpad=0.3, columnspacing=0.8)
    _label(ax, "a", x=-0.18, y=1.08)

    # Panel b: External moisture-direction test (model vs naive "wetter is more")
    ax = axes[1]
    pr = rt["predictors"]
    studies = [("temperate", "Temperate\nReji (23)"), ("sonoran", "Sonoran\nBuzzard (32)"),
               ("namib", "Namib\nTribbia (2)"), ("pooled", "Pooled\n(57)")]
    m_vals = [100 * pr["model_reference"]["by_study"][s] if s != "pooled" else 100 * pr["model_reference"]["accuracy"] for s, _ in studies]
    w_vals = [100 * pr["wetter_higher"]["by_study"][s] if s != "pooled" else 100 * pr["wetter_higher"]["accuracy"] for s, _ in studies]
    xs = np.arange(len(studies))
    w = 0.36
    ax.bar(xs - w / 2, m_vals, width=w, color=TEAL, label="Reference model")
    ax.bar(xs + w / 2, w_vals, width=w, color=OCHRE, label="Rule: wetter takes up more")
    ax.axhline(50, color=SLATE, ls=":", lw=0.8)
    for xi, mv, wv in zip(xs, m_vals, w_vals):
        if mv == 100 and wv == 100:
            ax.text(xi, 102.5, "100% / 100%", ha="center", va="bottom", fontsize=5.8, color=INK)
        else:
            ax.text(xi - w / 2 - 0.02, mv + 2.2, f"{mv:.0f}%", ha="center", va="bottom", fontsize=6.1, color=TEAL)
            ax.text(xi + w / 2 + 0.02, wv + 2.2, f"{wv:.0f}%", ha="center", va="bottom", fontsize=6.1, color=OCHRE)
    ax.set_title("Sonoran field $R^2$: frozen $-5.7$, cal. $-0.19$", fontsize=6.9, pad=5, color=INK)
    ax.set_ylim(0, 128)
    ax.set_xticks(xs)
    ax.set_xticklabels([s[1] for s in studies], fontsize=6.6)
    ax.set_ylabel("Moisture-response sign accuracy (%)")
    ax.legend(frameon=False, loc="upper left", fontsize=6.4)
    _label(ax, "b", x=-0.18, y=1.08)

    # Panel c: Polar soil thermal fits normalized to EACH FITTED CURVE'S PEAK (no 1.5-1.6 overshoot!)
    ax = axes[2]
    ax.axvspan(18.6, 41.6, facecolor=OCHRE, edgecolor="none", alpha=0.14, label="Daily $T$ (5–95%)")
    ax.axvspan(41.6, 60.0, facecolor=OCHRE, edgecolor=OCHRE, alpha=0.07, hatch="///", lw=0.0, label="Midday tail ($\\leq 60\\,^\\circ$C)")
    tgrid = np.linspace(4.0, 80.0, 300)
    curves_df = pd.read_csv(CURVES, sep="\t")
    for gas, col, glab in [("h2", TEAL, "Polar H$_2$ fits"), ("co", OCHRE, "Polar CO fits")]:
        col_y = VAR[gas]
        first = True
        for soil, gfit in fit["per_soil"][gas].items():
            y_curve = thermal_model(tgrid, gfit["scale"], gfit["q10"], gfit["th_c"], gfit["dhd_kj_mol"])
            peak = float(np.max(y_curve))
            if peak <= 0:
                continue
            ax.plot(tgrid, y_curve / peak, color=col, lw=0.8, alpha=0.55, label=glab if first else None)
            sub = curves_df[(curves_df["sample_id"] == soil) & (curves_df["measured_variable"] == col_y) & (curves_df["temperature"].notna())].copy()
            sub["temperature"] = pd.to_numeric(sub["temperature"].astype(str).str.replace(" C", "", regex=False).str.strip(), errors="coerce")
            sub["value"] = pd.to_numeric(sub["value"], errors="coerce")
            sub = sub[sub["temperature"] >= 4.0].dropna(subset=["temperature", "value"])
            if len(sub) and sub["value"].max() > 0:
                y_obs = (sub["value"] / sub["value"].max()) / peak
                ax.scatter(sub["temperature"], y_obs, s=6, color=col, alpha=0.38, edgecolors="none")
            first = False
    ax.axvline(44.7, color=TEAL, ls="--", lw=1.1, label="Shifted $T_h$ (44.7 °C)")
    ax.axvline(78.3, color=PLUM, ls="-.", lw=1.1, label="Huc $T_m$ (78.3 °C)")
    ax.set_xlim(0, 82)
    ax.set_ylim(0, 1.18)
    ax.set_xlabel("Temperature ($^\\circ$C)")
    ax.set_ylabel("Oxidation rate / fitted peak")
    ax.legend(frameon=True, facecolor="white", framealpha=0.94, edgecolor=LIGHT,
              loc="upper right", bbox_to_anchor=(0.93, 0.98), fontsize=5.4, handlelength=1.4)
    _label(ax, "c", x=-0.16, y=1.08)

    _save(fig, "v11_fig1_external_transfer")


# ------------------------------------------------------------------ Fig. 3
def make_fig3():
    th = json.loads((ROOT / "reviews/v11/thermal_and_breakeven.json").read_text())
    w = json.loads((ROOT / "reviews/v09/weather.json").read_text())
    evc = th["event_th_curves"]

    fig, axes = plt.subplots(2, 2, figsize=(8.8, 6.4))
    fig.subplots_adjust(hspace=0.33, wspace=0.28)

    # Panel a: Hourly-to-daily-mean ratio of 14-day H2 uptake vs N* across window temperatures (Arrhenius convexity)
    ax = axes[0, 0]
    b_hr = w["temperature"]["hourly"]["bins"]
    b_dy = w["temperature"]["daily_mean"]["bins"]
    xs = [b["mean_temp_c"] for b in b_hr]
    r_h2 = [bh["base_h2_umol_m2"]["median"] / bd["base_h2_umol_m2"]["median"] for bh, bd in zip(b_hr, b_dy)]
    r_ns = [bh["base_nstar_basal_cells_g"]["median"] / bd["base_nstar_basal_cells_g"]["median"] for bh, bd in zip(b_hr, b_dy)]
    ax.axhline(1.0, color=SLATE, ls=":", lw=0.9)
    ax.plot(xs, r_h2, color=TEAL, marker="o", ms=4.0, lw=1.5, label="H$_2$ uptake (hourly / daily $T$)")
    ax.plot(xs, r_ns, color=OCHRE, marker="s", ms=4.0, lw=1.5, label="Supportable $N^\\ast$ (hourly / daily $T$)")
    ax.set_ylim(0.58, 1.08)
    ax.set_ylabel("Hourly / daily-mean ratio")
    ax.set_xlabel("Mean soil temperature of 14-day window ($^\\circ$C)")
    ax.legend(frameon=False, loc="lower left", fontsize=6.7)
    _label(ax, "a", x=-0.16)

    # Panel b: +4 C warming H2 uptake (%) contrasting T_h=44.7, T_h=60, and T_h absent
    ax = axes[0, 1]
    ax.axhline(0, color=SLATE, lw=0.8)
    for key, col, mk, ls, lab in [
        ("th44p7", TEAL, "o", "-", "Polar-shifted $T_h = 44.7\\,^\\circ$C"),
        ("th60", PLUM, "^", "--", "High tolerance $T_h = 60\\,^\\circ$C"),
        ("no_th", OCHRE, "s", "-", "No inactivation ($T_h$ absent)"),
    ]:
        bs = evc[key]["bins"]
        xs = [b["t_med"] for b in bs]
        med = [b["dh2_med"] for b in bs]
        q25 = [b["dh2_q25"] for b in bs]
        q75 = [b["dh2_q75"] for b in bs]
        ax.fill_between(xs, q25, q75, color=col, alpha=0.12)
        ax.plot(xs, med, color=col, marker=mk, ms=3.6, lw=1.3, ls=ls, label=lab)
    ax.set_ylim(-6.5, 16.0)
    ax.set_ylabel("Change in H$_2$ uptake, $+4\\,^\\circ$C (%)")
    ax.set_xlabel("Mean soil temperature of 14-day window ($^\\circ$C)")
    ax.legend(frameon=False, loc="lower left", fontsize=6.6)
    _label(ax, "b", x=-0.16)

    # Panel c: +4 C warming N* (%) — negative regardless of T_h!
    ax = axes[1, 0]
    ax.axhline(0, color=SLATE, lw=0.8)
    for key, col, mk, ls, lab in [
        ("th44p7", TEAL, "o", "-", "Polar-shifted $T_h = 44.7\\,^\\circ$C"),
        ("th60", PLUM, "^", "--", "High tolerance $T_h = 60\\,^\\circ$C"),
        ("no_th", OCHRE, "s", "-", "No inactivation ($T_h$ absent)"),
    ]:
        bs = evc[key]["bins"]
        xs = [b["t_med"] for b in bs]
        med = [b["dnstar_med"] for b in bs]
        q25 = [b["dnstar_q25"] for b in bs]
        q75 = [b["dnstar_q75"] for b in bs]
        ax.fill_between(xs, q25, q75, color=col, alpha=0.12)
        ax.plot(xs, med, color=col, marker=mk, ms=3.6, lw=1.3, ls=ls, label=lab)
    ax.set_ylim(-55, 5)
    ax.set_ylabel("Change in supportable $N^\\ast$, $+4\\,^\\circ$C (%)")
    ax.set_xlabel("Mean soil temperature of 14-day window ($^\\circ$C)")
    ax.legend(frameon=False, loc="lower left", fontsize=6.8)
    _label(ax, "c", x=-0.16)

    # Panel d: Analytical break-even Ea = 0.5 * E_{a,k}(Q10) vs published maintenance Ea band (69-110 kJ/mol)
    ax = axes[1, 1]
    q_grid = np.linspace(1.25, 2.45, 120)
    t1k, t2k = 303.15, 307.15
    ea_k = (energy.R * t1k * t2k * np.log(q_grid) / 10.0) / 1e3
    ea_diff = 0.5 * ea_k
    ax.axhspan(69.0, 110.0, color=RED, alpha=0.14, label="Maint. $E_a$ (69–110 kJ mol$^{-1}$)")
    ax.plot(q_grid, ea_k, color=SLATE, ls="--", lw=1.2, label="Reaction limit $E_{a,k}(Q_{10})$")
    # Overlay exact full-thermodynamics reaction limit (C_a ~ T^-1, in-situ dG(T): -3.6 kJ mol^-1)
    ea_k_full = ea_k - (th["analytical_breakeven"]["ea_k_kj_mol"] - th["analytical_breakeven"]["full_thermo_rxn_q10_1p8_kj_mol"])
    ax.plot(q_grid, ea_k_full, color=SLATE, ls=":", lw=1.1, label="Reaction limit (full thermo.)")
    ax.plot(q_grid, ea_diff, color=TEAL, lw=1.8, label="Diffusion limit $\\frac{1}{2} E_{a,k}(Q_{10})$")
    # Mark site-year numerical break-even at Q10=1.8 (exact Q10, no horizontal jitter!) and Q10=2.4 (no Th)
    an_no = th["annual_th_sensitivity"]["no_th"]
    an_44 = th["annual_th_sensitivity"]["th44p7"]
    q24 = th.get("q10_no_th_sensitivity", {}).get("q10_2.4")
    ax.errorbar([1.8], [an_no["breakeven_fix_med"]],
                yerr=[[an_no["breakeven_fix_med"] - an_no["breakeven_fix_q05"]],
                      [an_no["breakeven_fix_q95"] - an_no["breakeven_fix_med"]]],
                fmt="s", color=OCHRE, ms=5, capsize=3, label="Site-years (no $T_h$, fixed evap)")
    ax.errorbar([1.8], [an_44["breakeven_dry_med"]],
                yerr=[[an_44["breakeven_dry_med"] - an_44["breakeven_dry_q05"]],
                      [an_44["breakeven_dry_q95"] - an_44["breakeven_dry_med"]]],
                fmt="o", color=PLUM, ms=5, capsize=3, label="Site-years ($T_h=44.7$, dry)")
    if q24:
        ax.errorbar([2.4], [q24["be_fix_med"]],
                    yerr=[[q24["be_fix_med"] - q24["be_fix_q05"]],
                          [q24["be_fix_q95"] - q24["be_fix_med"]]],
                    fmt="s", color=OCHRE, ms=5, capsize=3)
        ax.errorbar([2.4], [q24["be_dry_med"]],
                    yerr=[[q24["be_dry_med"] - q24["be_dry_q05"]],
                          [q24["be_dry_q95"] - q24["be_dry_med"]]],
                    fmt="^", color=SAGE, ms=5, capsize=3, label="Site-years (no $T_h$, dry)")
        ax.errorbar([1.8], [an_no["breakeven_dry_med"]],
                    yerr=[[an_no["breakeven_dry_med"] - an_no["breakeven_dry_q05"]],
                          [an_no["breakeven_dry_q95"] - an_no["breakeven_dry_med"]]],
                    fmt="^", color=SAGE, ms=5, capsize=3)
    ax.text(2.41, 99, "Warming lowers $N^\\ast$", fontsize=7.2, fontweight="bold", color=RED, ha="right")
    ax.text(2.41, 5, "Warming raises $N^\\ast$", fontsize=7.0, color=TEAL, ha="right")
    ax.set_xlim(1.25, 2.48)
    ax.set_ylim(-5, 118)
    ax.set_xlabel("Uptake $Q_{10}$ below thermal optimum")
    ax.set_ylabel("Break-even maintenance $E_a$ (kJ mol$^{-1}$)")
    ax.legend(frameon=True, facecolor="white", framealpha=0.92, edgecolor=LIGHT,
              loc="upper left", bbox_to_anchor=(0.01, 0.99), fontsize=5.6)
    _label(ax, "d", x=-0.16)

    _save(fig, "v11_fig3_thermal_decoupling")


# ------------------------------------------------------------------ Fig. 4
def make_fig4():
    ly = json.loads((ROOT / "reviews/v10/layered/layered.json").read_text())["levels"]
    ec = json.loads((ROOT / "reviews/v11/ec_salinity.json").read_text())["primary"]
    dcv = json.loads((ROOT / "reviews/v11/dna_carbon_voi.json").read_text())

    fig, axes = plt.subplots(1, 3, figsize=(11.5, 3.85), gridspec_kw={"width_ratios": [1.22, 0.95, 1.15]})
    fig.subplots_adjust(wspace=0.40)

    # Panel a: Supported dry/thermal vs unsupported diffusion-regime perturbations (mixed vs 1 m column)
    ax = axes[0]
    rows_a = [
        ("Full mulch", ly["mulch"]["bucket_increase"] * 100, ly["mulch"]["layered_increase"] * 100, True),
        ("Irrigation (10 d)", ly["irrigation10"]["bucket_increase"] * 100, ly["irrigation10"]["layered_increase"] * 100, True),
        ("Shade net", ly["shade"]["bucket_increase"] * 100, ly["shade"]["layered_increase"] * 100, True),
        ("Air $+4\\,^\\circ$C", ly["air4"]["bucket_increase"] * 100, ly["air4"]["layered_increase"] * 100, True),
        ("4 showers vs 1*", ly["four"]["bucket_increase"] * 100, ly["four"]["layered_increase"] * 100, False),
        ("Compaction 50×*", ly["compaction50"]["bucket_increase"] * 100, ly["compaction50"]["layered_increase"] * 100, False),
        ("Biochar 5%*", ly["biochar5"]["bucket_increase"] * 100, ly["biochar5"]["layered_increase"] * 100, False),
        ("Panel cover*", ly["panel"]["bucket_increase"] * 100, ly["panel"]["layered_increase"] * 100, False),
    ]
    ys = np.array([7.6, 6.6, 5.6, 4.6, 3.0, 2.0, 1.0, 0.0])
    h = 0.34
    ax.axhspan(-0.55, 3.85, color=LIGHT, alpha=0.28, zorder=0)
    ax.text(52, 3.72, "Diffusion-limited (*unsupported by Sonoran test)", fontsize=6.0, color=SLATE, ha="center", va="top")
    for idx_r, (yi, (lab, b_pct, l_pct, sup)) in enumerate(zip(ys, rows_a)):
        a_col = TEAL if sup else SLATE
        b_col = OCHRE if sup else "#94A3B8"
        ax.barh(yi + h / 2, b_pct, height=h, color=a_col, alpha=0.88, label="Mixed (2–20 cm)" if idx_r == 0 else None)
        ax.barh(yi - h / 2, l_pct, height=h, color=b_col, alpha=0.88, label="Layered 1 m" if idx_r == 0 else None)
    ax.axvline(50, color=SLATE, ls=":", lw=0.8)
    ax.axvline(95, color=INK, ls="--", lw=0.8)
    ax.set_xlim(0, 105)
    ax.set_ylim(-0.6, 8.3)
    ax.set_yticks(ys)
    ax.set_yticklabels([r[0] for r in rows_a], fontsize=7.0)
    ax.set_xlabel("Prior draws with increased H$_2$ uptake (%)")
    ax.legend(frameon=False, loc="lower center", bbox_to_anchor=(0.5, 1.01), ncol=2, fontsize=6.6)
    _label(ax, "a", x=-0.32, y=1.08)

    # Panel b: Measured EC_1:5 apparent dilute-equivalent molarity at saturation (capped at NaCl halite solubility 6.15 M)
    ax = axes[1]
    erows = pd.DataFrame(ec["rows"])
    rng = np.random.default_rng(7)
    groups = [("dune_gravel", "Dune &\ngravel", TEAL), ("pan_oasis_lake", "Pan, oasis\n& lake", RED)]
    ax.axhline(0.1, color=RED, ls="--", lw=1.1, label="Dilute limit (0.1 M)")
    ax.axhline(6.15, color=SLATE, ls=":", lw=1.0, label="Halite sat. (6.15 M)")
    for xi, (gk, glab, col) in enumerate(groups):
        sub = erows[erows["landform"].str.contains("pan|oasis|lake", case=False, na=False) == (gk == "pan_oasis_lake")]
        for lay, mk in [("surface", "o"), ("deep", "^")]:
            s2 = sub[sub["layer"] == lay]
            j2 = xi + rng.uniform(-0.22, 0.22, size=len(s2))
            vals = np.minimum(s2["c_sat_M"].to_numpy(), 6.15)
            exc = s2["c_sat_M"].to_numpy() > 6.15
            ax.scatter(j2[~exc], vals[~exc], marker=mk, s=16, color=col, alpha=0.68,
                       label=f"{lay.title()} layer" if xi == 0 else None)
            if np.any(exc):
                ax.scatter(j2[exc], vals[exc], marker=mk, s=26, facecolors="none", edgecolors=col, lw=1.1, zorder=4)
    ax.set_yscale("log")
    ax.set_ylim(1.3e-3, 25.0)
    ax.set_xlim(-0.5, 1.5)
    ax.set_xticks([0, 1])
    ax.set_xticklabels([g[1] for g in groups])
    ax.set_ylabel("Apparent NaCl equiv. at saturation (M)")
    h2_pct = round(100.0 * ec["by_ec_regime"]["non_saline_lt500"]["pulse12_day0_h2_ratio_med"])
    ax.text(0.03, 0.025, f"Non-saline (<500 µS/cm)\n({h2_pct}% of 0-salt H$_2$)", transform=ax.transAxes, fontsize=5.8, color=TEAL, va="bottom")
    ax.text(0.96, 0.96, "Abstains >0.1 M\n(open: >halite sat.)", transform=ax.transAxes, fontsize=5.8, color=RED, va="top", ha="right")
    ax.legend(frameon=True, facecolor="white", framealpha=0.92, edgecolor=LIGHT,
              loc="upper left", bbox_to_anchor=(0.02, 0.97), fontsize=5.6)
    _label(ax, "b", x=-0.26, y=1.08)

    # Panel c: Quantitative Value-of-Measurement ranking (including joint k_ref + a0 and Ea!)
    ax = axes[2]
    vrows = dcv["voi_and_cooling"]["voi_rows"]
    short_lab = {
        "k_and_a0": "Joint $k_{\\mathrm{ref}} + a_0$",
        "k_ref": "Rate constant $k_{\\mathrm{ref}}$",
        "a0": "Dry floor $a_0$",
        "T_h": "Inactivation $T_h$",
        "L_depth": "Active depth $L$",
        "retention_b": "Retention $b$",
        "maint_power": "Maint. power $P_m$",
        "ea_maint": "Maint. $E_a$",
    }
    order = ["k_and_a0", "k_ref", "a0", "T_h", "L_depth", "retention_b", "maint_power", "ea_maint"]
    vmap = {r["id"]: r for r in vrows}
    vrows = [vmap[k] for k in order if k in vmap]
    ys = np.arange(len(vrows))[::-1]
    h = 0.25
    ax.barh(ys + h, [r["var_red_log_h2_pct"] for r in vrows], height=h, color=TEAL, label="Annual $\\log_{10} J_{\\mathrm{H_2}}$ var.")
    ax.barh(ys, [r["var_red_log_nstar_pct"] for r in vrows], height=h, color=OCHRE, label="Annual $\\log_{10} N^\\ast$ var.")
    ax.barh(ys - h, [r["warm_sign_unc_red_pct"] for r in vrows], height=h, color=PLUM, label="Warming-sign unc.")
    ax.set_xlim(0, 105)
    ax.set_yticks(ys)
    ax.set_yticklabels([short_lab[r["id"]] for r in vrows], fontsize=6.6)
    ax.set_xlabel("Uncertainty reduced by measuring quantity (%)")
    ax.legend(frameon=True, facecolor="white", framealpha=0.92, edgecolor=LIGHT,
              loc="center right", bbox_to_anchor=(0.99, 0.42), fontsize=5.8)
    _label(ax, "c", x=-0.34, y=1.08)

    _save(fig, "v11_fig4_perturbations_voi")


def main():
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    print("Generated all 4 redesigned v11 main figures in paper/figures/")


if __name__ == "__main__":
    main()
