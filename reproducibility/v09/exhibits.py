"""v0.9 exhibits that do not need the uncertainty sweep (designs D1-D3, D6).

Writes
  paper/figures/v09_gate_states.{pdf,png}       samples by capacity state, gas and compartment (Fig. 2a)
  paper/figures/v09_scenarios.{pdf,png}         sampled scenario distributions against the former fixed baseline (Fig. 4a)
  paper/tables/v09_scenario_ranges.tex           supplementary table of scenario ranges
  paper/figures/v09_dry_floor.{pdf,png}          dry-state 14-day uptake versus a0 with the Namib and Jordaan constraints (Fig. 7b)
  paper/figures/v09_carbon_bound.{pdf,png}       knallgas carbon bound per sample by compartment (Fig. 7a)
  paper/tables/v09_external.tex                  Sonoran transfer table with out-of-fold R2 (Table 2)
  reviews/v09/exhibits.json                      the numbers behind them (gate counts, deposition velocities, bounds)
Usage: uv run python reproducibility/v09/exhibits.py
"""
from __future__ import annotations

from dataclasses import replace
import json
from pathlib import Path
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
for p in (ROOT / "src", ROOT):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

from eq_biodt.v03 import community as comm  # noqa: E402
from eq_biodt.v03.composition import load_constants  # noqa: E402
from eq_biodt.v03.process import Parameters, State, gas_exchange, simulate  # noqa: E402
from eq_biodt.v03.scenario import KNOTS, REFERENCE, load_scenario_ranges, equilibrium_water_mm  # noqa: E402
from eq_biodt.v03.uq_inputs import load_parameter_ranges  # noqa: E402

FIG = ROOT / "paper/figures"
TAB = ROOT / "paper/tables"
OUT = ROOT / "reviews/v09/exhibits.json"
MM = 1 / 25.4
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 6.8, "axes.spines.top": False, "axes.spines.right": False,
                     "pdf.fonttype": 42, "ps.fonttype": 42, "savefig.dpi": 300, "mathtext.fontset": "dejavusans",
                     "svg.hashsalt": "eq-biodt-v09"})
INK, MUTED = "#26323A", "#5A6872"
STATE_COL = {"open": "#4F9A82", "unresolved": "#D9A441", "closed": "#26323A"}
COMP = [("Surface", "Surface"), ("Deep", "Shallow subsurface"), ("PlantRoot", "Root-adjacent")]
COMP_COL = {"Surface": "#D27A36", "Deep": "#196B75", "PlantRoot": "#72618C"}
P = Parameters(k_h2_s=.001, k_co_s=.001)


def _save(fig, stem):
    FIG.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG / f"{stem}.pdf", metadata={"CreationDate": None, "ModDate": None, "Producer": None})
    fig.savefig(FIG / f"{stem}.png", dpi=300, metadata={"Software": None})
    plt.close(fig)


def _sig(x):
    if isinstance(x, float):
        return float(f"{x:.6g}")
    if isinstance(x, dict):
        return {k: _sig(v) for k, v in x.items()}
    if isinstance(x, list):
        return [_sig(v) for v in x]
    return x


# ---------------------------------------------------------------- Fig. 2a gate states
def gate_states() -> dict:
    c = comm._load()
    table, reads, panel = c["table"], c["reads"], c["panel"].set_index("sample")
    rows = []
    for cls, gas in (("H2CarrierMAG", "H$_2$ carriers"), ("COCarrierMAG", "CO carriers"),
                     ("H2AutotrophicCandidateMAG", "H$_2$-autotroph candidates")):
        col = comm.READ_MARKER[cls]
        for s, q in table[cls].items():
            ge = reads.at[s, col]
            rows.append({"class": cls, "label": gas, "sample": s, "compartment": panel.at[s, "compartment"],
                         "state": comm.state_of(float(q), None if pd.isna(ge) else float(ge)),
                         "state_v08": comm.state_of(float(q), None, "mag_only")})
    df = pd.DataFrame(rows)
    counts = {cls: {comp: {st: int(((df["class"] == cls) & (df.compartment == comp) & (df.state == st)).sum())
                           for st in comm.STATES} for comp, _ in COMP} for cls in comm.READ_MARKER}
    totals = comm.state_counts()
    fig, axes = plt.subplots(1, 3, figsize=(180 * MM, 62 * MM), sharey=True)
    for ax, cls in zip(axes, comm.READ_MARKER):
        lab = df.loc[df["class"] == cls, "label"].iloc[0]
        x = np.arange(len(COMP))
        bottom = np.zeros(len(COMP))
        for st in ("open", "unresolved", "closed"):
            v = np.array([counts[cls][comp][st] for comp, _ in COMP])
            ax.bar(x, v, bottom=bottom, color=STATE_COL[st], width=.62, label=comm.STATE_LABELS[st] if cls == "H2CarrierMAG" else None)
            for xi, (vi, bi) in enumerate(zip(v, bottom)):
                if vi and st != "open":
                    ax.text(xi, bi + vi + 3, str(vi), ha="center", va="bottom", fontsize=6.2, color=INK)
            bottom += v
        ax.set_xticks(x, [n.replace(" ", "\n") for _, n in COMP], fontsize=6.2)
        ax.set_title(f"{lab}\n{totals[cls]['open']} open, {totals[cls]['unresolved']} unresolved, {totals[cls]['closed']} closed",
                     fontsize=6.6, loc="left")
        ax.set_ylim(0, 300)
    axes[0].set_ylabel("Samples")
    fig.legend(loc="lower center", ncol=3, frameon=False, fontsize=6.0, bbox_to_anchor=(.5, 0))
    fig.subplots_adjust(bottom=.26, wspace=.18, top=.84, left=.07, right=.98)
    _save(fig, "v09_gate_states")
    v08 = {cls: int((df.loc[df["class"] == cls, "state_v08"] == "closed").sum()) for cls in comm.READ_MARKER}
    return {"state_counts": totals, "by_compartment": counts, "closed_under_v08_rule": v08,
            "cohort_relation": {cls: comm.cohort_relation(cls) for cls in comm.READ_MARKER},
            "unresolved_samples": {cls: comm.states_by_sample(cls, "unresolved") for cls in comm.READ_MARKER}}


# ---------------------------------------------------------------- Fig. 4a scenario distributions + table
SCEN_LABEL = {"temp_c": ("Soil temperature", "°C"), "evaporation_mm": ("Evaporative demand", "mm d$^{-1}$"),
              "psi_air_dry_mpa": ("Air-dry water potential", "MPa"), "surface_pressure_hpa": ("Surface pressure", "hPa"),
              "event_mm": ("Rain event depth (primary product)", "mm"),
              "event_mm_nasapower": ("Rain event depth (second product)", "mm")}
STATUS_TEXT = {"measured_at_site_visits": "measured at site visits", "reanalysis_at_sites": "reanalysis at sites",
               "derived_from_measurement": "derived from measurement", "not_available": "not available (fixed reference value held)",
               "modeller_assumption": "modeller assumption"}
FORMER = {"temp_c": 25.0, "evaporation_mm": 1.0, "psi_air_dry_mpa": None, "surface_pressure_hpa": 996.2, "event_mm": 12.0,
          "event_mm_nasapower": 12.0}


def scenarios() -> dict:
    reg = load_scenario_ranges()
    ids = [k for k in SCEN_LABEL if k in reg]
    # the v0.8 initial water (1.8 mm) corresponds to this potential through the reference retention curve
    th = 1.8 / 100.
    psi_v08 = P.psi_entry_mpa * (th / P.porosity) ** (-P.retention_b)
    FORMER["psi_air_dry_mpa"] = psi_v08
    fig, axes = plt.subplots(2, 3, figsize=(180 * MM, 80 * MM))
    for ax, k in zip(axes.ravel(), ids):
        e = reg[k]
        q = [e["quantiles"][x] for x in KNOTS]
        u = np.linspace(0, 1, 400)
        xs = np.interp(.05 + .9 * u, (.05, .25, .5, .75, .95), q)
        if e["low"] == e["high"]:
            ax.axvline(e["low"], color=MUTED, lw=1.2)
            ax.text(.5, .5, "not sampled\n(no reanalysis entry yet)", transform=ax.transAxes, ha="center", fontsize=6)
        else:
            ax.hist(xs, bins=30, color="#4E8FA6", alpha=.75, density=True)
            ax.axvline(e["quantiles"]["p50"], color=INK, lw=.8, ls=":")
        if FORMER.get(k) is not None:
            ax.axvline(FORMER[k], color="#D2693C", lw=1.4)
        name, unit = SCEN_LABEL[k]
        ax.set_title(f"{name}\n{STATUS_TEXT[e['status']]}", fontsize=6.6, loc="left")
        ax.set_xlabel(unit)
        ax.set_yticks([])
    for ax in axes.ravel()[len(ids):]:
        ax.axis("off")
    axes.ravel()[0].plot([], [], color="#D2693C", lw=1.4, label="fixed reference scenario")
    axes.ravel()[0].plot([], [], color=INK, lw=.8, ls=":", label="median: stratum split")
    axes.ravel()[0].legend(frameon=False, fontsize=6, loc="upper left")
    fig.tight_layout()
    _save(fig, "v09_scenarios")
    rows = [r"% Generated by reproducibility/v09/exhibits.py; do not edit.", r"\begin{tabular}{llrrrrrl}", r"\toprule",
            r"Setting & Unit & p05 & p25 & p50 & p75 & p95 & Status (fixed reference value) \\", r"\midrule"]
    for k in ids:
        e = reg[k]
        name, unit = SCEN_LABEL[k]
        q = [f"{e['quantiles'][x]:.4g}" for x in KNOTS]
        ref = FORMER.get(k)
        refs = "" if ref is None else f" ({ref:.4g})"
        rows.append(f"{name} & {unit} & " + " & ".join(q) + f" & {STATUS_TEXT[e['status']]}{refs} \\\\")
    rows += [r"\bottomrule", r"\end{tabular}", ""]
    (TAB / "v09_scenario_ranges.tex").write_text("\n".join(rows))
    ev = reg["event_mm"]["occurrence"]
    evn = reg["event_mm_nasapower"]["occurrence"]
    return {"former_baseline": dict(FORMER), "v08_initial_water_potential_mpa": psi_v08,
            "event_12mm_fraction_of_site_days": {"primary": ev["fraction_of_site_days_ge_12mm"],
                                                 "second": evn["fraction_of_site_days_ge_12mm"],
                                                 "products": [ev["product"], evn["product"]]},
            "initial_water_mm_at_p05_p50_p95_reference_retention": [equilibrium_water_mm(reg["psi_air_dry_mpa"]["quantiles"][x], P)
                                                                    for x in ("p05", "p50", "p95")]}


# ---------------------------------------------------------------- Fig. 7b dry floor
def dry_floor() -> dict:
    e = load_parameter_ranges()["dry_activity_floor"]
    a0s = np.geomspace(e["low"] / 3, e["high"] * 3, 25)
    dry = [{"water_mm": 0., "evaporation_mm": 1., "temp_c": 25.} for _ in range(14)]
    up = [simulate(State(1.8), dry, replace(P, dry_activity_floor=float(a)))["summary"]["h2_uptake_mol_m2"] * 1e6 for a in a0s]
    namib = pd.read_csv(ROOT / "reviews/v05/namib_hydration_contrasts.tsv", sep="\t").dropna(subset=["fold"])
    band = (1 / namib.fold_ucl.max(), 1 / namib.fold_lcl.min())
    fig, ax = plt.subplots(figsize=(88 * MM, 60 * MM))
    ax.axvspan(*band, color="#4E8FA6", alpha=.18, label="Namib dry/wet bottle ratios (two sites, 95 % intervals)")
    ax.axvline(1 / 1031, color="#72618C", lw=1, ls="--", label="Jordaan et al. 2020: 1/1031 and 1/950")
    ax.axvline(1 / 950, color="#72618C", lw=1, ls="--")
    ax.axvspan(e["low"], e["high"], ymin=0, ymax=.04, color="#D2693C", alpha=.9, label="sampled range of $a_0$")
    ax.plot(a0s, up, color=INK, lw=1.4, label="14-day uptake without rain (reference parameters)")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("Dry-activity floor $a_0$ (dry / wet activation)")
    ax.set_ylabel("H$_2$ uptake, 14 days without rain (µmol m$^{-2}$)")
    ax.legend(frameon=False, fontsize=5.6, loc="upper left")
    fig.tight_layout()
    _save(fig, "v09_dry_floor")
    # deposition velocities: v_d = J / C_atm
    pr = load_parameter_ranges()
    out = {"a0_range": [e["low"], e["high"]], "a0_central": e["value"], "namib_band": list(band),
           "dry_uptake_umol_m2_14d": {"a0_low": float(np.interp(np.log(e["low"]), np.log(a0s), up)),
                                      "a0_central": simulate(State(1.8), dry, replace(P, dry_activity_floor=e["value"]))["summary"]["h2_uptake_mol_m2"] * 1e6,
                                      "a0_high": float(np.interp(np.log(e["high"]), np.log(a0s), up))}}
    vd = {}
    for k_name, k in (("k_low", pr["k_h2_s"]["low"]), ("k_ref", .001), ("k_high", pr["k_h2_s"]["high"])):
        p = replace(P, k_h2_s=k)
        row = {}
        for a_name, a in (("a0_low", e["low"]), ("a0_central", e["value"]), ("a0_high", e["high"])):
            g = gas_exchange(1.8 / 100, 25., replace(p, dry_activity_floor=a))
            row[f"dry_{a_name}_cm_s"] = g["h2_mol_m2_s"] / p.h2_mol_m3 * 100
        thetas = np.linspace(.01, .39, 77)
        wet = [gas_exchange(float(t), 25., p)["h2_mol_m2_s"] / p.h2_mol_m3 * 100 for t in thetas]
        row["wet_peak_cm_s"] = float(max(wet))
        row["wet_peak_theta"] = float(thetas[int(np.argmax(wet))])
        vd[k_name] = row
    out["deposition_velocity"] = vd
    out["published_ranges"] = ("The repository holds no checked published deposition-velocity range (ehhalt2009h2cycle is in "
                               "the bibliography without extracted values); values are reported without comparison.")
    out["diffusion_check"] = ("At theta -> 0 the Millington-Quirk factor is porosity^(4/3) (0.295 at porosity 0.4), so the dry "
                              "layer is reaction-limited (L sqrt(k a0 / D) << 1) and v_d = k a0 L: the floor yields a finite, "
                              "diffusion-unconstrained deposition velocity.")
    return out


# ---------------------------------------------------------------- Fig. 7a carbon bound by sample
def carbon_bound() -> dict:
    reg = load_constants()
    yld = float(reg["knallgas_co2_per_h2"]["value"])
    mc = float(reg["molar_mass_c_g_mol"]["value"])
    dpy = float(reg["days_per_year"]["value"])
    forcing = [{"water_mm": 12. if d == 0 else 0., "nacl_mol_l": 0., "evaporation_mm": 1., "temp_c": 25.} for d in range(14)]
    c = comm._load()
    table, panel = c["table"], c["panel"].set_index("sample")
    med = comm.medians()["H2CarrierMAG"]
    pa = replace(P, dry_activity_floor=float(load_parameter_ranges()["dry_activity_floor"]["value"]))
    cache = {}
    rows = []
    for s, q in table["H2CarrierMAG"].items():
        g = round(float(q) / med, 6)
        if g not in cache:
            cache[g] = simulate(State(1.8), forcing, replace(pa, gamma_h2=g))["summary"]["h2_uptake_mol_m2"]
        bound = cache[g] * yld * mc * dpy / 14.0
        cand = float(table.at[s, "H2AutotrophicCandidateMAG"])
        rows.append({"sample": s, "compartment": panel.at[s, "compartment"], "gamma_h2": g, "bound_g_m2_yr": bound,
                     "candidate_state": "open" if cand > 0 else "unresolved"})
    df = pd.DataFrame(rows)
    biocrust = float(reg["biocrust_net_c_fixation_g_c_m2_yr"]["value"])   # registry reference flux
    fig, ax = plt.subplots(figsize=(88 * MM, 62 * MM))
    rng = np.random.default_rng(1)
    for i, (code, name) in enumerate(COMP):
        d = df.loc[df.compartment == code]
        for st, mk in (("open", "o"), ("unresolved", "^")):
            dd = d.loc[d.candidate_state == st]
            ax.scatter(i + rng.uniform(-.22, .22, len(dd)), dd.bound_g_m2_yr, s=5, marker=mk, alpha=.6,
                       color=COMP_COL[code] if st == "open" else "#D9A441",
                       label=("candidate mapped" if st == "open" else "candidate unresolved: interval [0, bound]") if i == 0 else None)
        ax.hlines(d.bound_g_m2_yr.median(), i - .3, i + .3, color=INK, lw=1.2)
    ax.axhline(biocrust, color="#D2693C", lw=1, ls="--", label="biocrust reference net C fixation (registry)")
    ax.set_yscale("log")
    ax.set_xticks(range(3), [n for _, n in COMP])
    ax.set_ylabel("Knallgas carbon bound (g C m$^{-2}$ yr$^{-1}$)")
    ax.legend(frameon=False, fontsize=5.6, loc="lower right")
    fig.tight_layout()
    _save(fig, "v09_carbon_bound")
    return {"coupling": "proportional (gamma_H2 = q / median q), reference parameters, a0 central, 12 mm every 14 days",
            "median_by_compartment": {c_: float(df.loc[df.compartment == c_, "bound_g_m2_yr"].median()) for c_, _ in COMP},
            "max": float(df.bound_g_m2_yr.max()), "candidate_unresolved_samples": int((df.candidate_state == "unresolved").sum())}


# ---------------------------------------------------------------- Table 2 external tests with R2
EXTERNAL_ROWS = [("frozen_reference", "Frozen reference"), ("calibrated_kinetics", "Kinetic coefficient calibrated"),
                 ("calibrated_diffusion_only", "Diffusion-only coefficient calibrated"), ("training_mean", "Training mean"),
                 ("linear_moisture_temperature", "Linear moisture and temperature"),
                 ("calibrated_retention", "Soil-response parameters calibrated")]


def external_table() -> dict:
    d = json.loads((ROOT / "reviews/v09/sonoran_stats.json").read_text())
    m = d["loco"]["models"]
    cv = d["calibrated_vs_training_mean"]
    camp = cv["campaign_cluster_bootstrap_exact_256"]
    lo, hi = camp["rmse_diff_ci95"] if "rmse_diff_ci95" in camp else (None, None)
    rows = [r"% Generated by reproducibility/v09/exhibits.py from reviews/v09/sonoran_stats.json; do not edit."]
    for key, name in EXTERNAL_ROWS:
        r = m[key]
        extra = ""
        if key == "calibrated_retention" and lo is not None:
            extra = f" & {r['rmse'] - m['training_mean']['rmse']:.3f} [{lo:.3f}, {hi:.3f}]"
        elif key != "training_mean":
            extra = " & "
        else:
            extra = " & reference"
        rows.append(f"{name} & {r['rmse']:.3f} & {r['mae']:.3f} & {r['r2_oof']:.2f}{extra} \\\\")
    (TAB / "v09_external.tex").write_text("\n".join(rows) + "\n")
    return {"rows": {k: m[k] for k, _ in EXTERNAL_ROWS}, "campaign_cluster_rmse_diff_ci95": [lo, hi]}


def main() -> int:
    out = {"gate_states": gate_states(), "scenarios": scenarios(), "dry_floor": dry_floor(),
           "carbon_bound": carbon_bound(), "external": external_table()}
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(_sig(out), indent=1, sort_keys=True, default=str) + "\n")
    print(json.dumps(_sig({k: out["gate_states"]["state_counts"] for k in ["x"]}), indent=0))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
