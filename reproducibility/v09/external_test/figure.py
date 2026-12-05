"""Paper figure of the external test: paper/figures/v09_external_test.{pdf,png}.

(a) Measured against predicted ranks of oxidation rate per study (predicted = the model's community factor gamma, the
    predictor the model uses; ranks scaled within each study and gas as (rank - 0.5)/n).
(b) Hutchinson et al. 2026 temperature curves (bulk rate scaled by each soil's maximum, 4-80 C) with the per-soil
    Sharpe-Schoolfield fits of reviews/v09/thermal_fit.json and the 5-95 % soil-temperature range of the Rub' al-Khali
    scenarios.
Usage: uv run python reproducibility/v09/external_test/figure.py
"""
from __future__ import annotations

import json
from pathlib import Path
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

ROOT = Path(__file__).resolve().parents[3]
for p in (ROOT / "src", ROOT):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

from eq_biodt.v03.scenario import load_scenario_ranges  # noqa: E402
from reproducibility.v09.thermal_fit import SRC as CURVES, VAR, model  # noqa: E402

INPUTS = ROOT / "data/external/trace_gas_external/derived/external_test/external_test_inputs.tsv"
FIT = ROOT / "reviews/v09/thermal_fit.json"
FIG = ROOT / "paper/figures"
MM = 1 / 25.4
INK = "#26323A"
GAS_COL = {"h2": "#196B75", "co": "#D27A36"}
STUDY_MARK = {"Hutchinson2026": "o", "Ortiz2021": "s", "Ray2022": "^"}
STUDY_LABEL = {"Hutchinson2026": "Hutchinson et al. 2026", "Ortiz2021": "Ortiz et al. 2021", "Ray2022": "Ray et al. 2022"}
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 6.4, "axes.spines.top": False, "axes.spines.right": False,
                     "pdf.fonttype": 42, "ps.fonttype": 42, "savefig.dpi": 300, "mathtext.fontset": "dejavusans",
                     "svg.hashsalt": "eq-biodt-v09-external"})


def _scaled_rank(x: pd.Series) -> pd.Series:
    return (x.rank(method="average") - .5) / len(x)


def main() -> int:
    d = pd.read_csv(INPUTS, sep="\t")
    fig, (a, b) = plt.subplots(1, 2, figsize=(180 * MM, 92 * MM), gridspec_kw={"width_ratios": [1, 1.35]})
    for (study, gas), g in d.groupby(["study", "gas"]):
        g = g.dropna(subset=["gamma", "rate"])
        a.scatter(_scaled_rank(g.gamma), _scaled_rank(g.rate), s=14, marker=STUDY_MARK[study], facecolor="none",
                  edgecolor=GAS_COL[gas], lw=.9, label=f"{STUDY_LABEL[study]}, {'H$_2$' if gas == 'h2' else 'CO'}")
    a.plot([0, 1], [0, 1], color=INK, lw=.5, ls=":")
    a.set_xlim(0, 1)
    a.set_ylim(0, 1)
    a.set_xlabel("predicted rank (community factor $\\gamma$, within study)")
    a.set_ylabel("measured rank of oxidation rate (within study)")
    a.legend(frameon=False, fontsize=5.0, loc="upper center", bbox_to_anchor=(.5, -.2), ncol=2)
    a.text(-.2, 1.04, "a", transform=a.transAxes, fontsize=9, fontweight="bold")

    t = load_scenario_ranges()["temp_c"]["quantiles"]
    b.axvspan(float(t["p05"]), float(t["p95"]), color="#D9A441", alpha=.18, lw=0,
              label=f"Rub' al-Khali scenarios, soil temperature {float(t['p05']):.1f}-{float(t['p95']):.1f} $^\\circ$C (5-95 %)")
    c = pd.read_csv(CURVES, sep="\t")
    c = c[c.measured_variable.isin(VAR.values()) & c.temperature.notna()].copy()
    c["T"] = c.temperature.str.replace(" C", "", regex=False).astype(float)
    fit = json.loads(FIT.read_text())["per_soil"]
    grid = np.linspace(4, 80, 300)
    for gas, var in VAR.items():
        for soil, s in c[c.measured_variable == var].groupby("sample_id"):
            s = s[(s["T"] >= 4) & s.value.notna()].sort_values("T")
            if s.value.max() <= 0:
                continue
            b.plot(s["T"], s.value / s.value.max(), "o", ms=1.8, color=GAS_COL[gas], alpha=.55)
            f = fit[gas].get(soil)
            if f:
                b.plot(grid, model(grid, f["scale"], f["q10"], f["th_c"], f["dhd_kj_mol"]), color=GAS_COL[gas], lw=.6, alpha=.8)
        b.plot([], [], "o-", ms=2, lw=.6, color=GAS_COL[gas], label=f"{'H$_2$' if gas == 'h2' else 'CO'}: measured (points) and Sharpe-Schoolfield fit, 9 soils")
    b.set_xlim(0, 80)
    b.set_ylim(bottom=0)
    from eq_biodt.v03.weather import load_library
    soil = load_library()["soil"]
    b.axvspan(float(np.nanmin(soil)), float(np.nanmax(soil)), facecolor="none", edgecolor="#B47D20", alpha=.45, linewidth=0,
              hatch="//", label="Hourly desert soil temperature range")
    b.set_xlabel("incubation temperature ($^\\circ$C)")
    b.set_ylabel("oxidation rate / soil maximum")
    b.legend(frameon=False, fontsize=5.0, loc="upper center", bbox_to_anchor=(.5, -.2), ncol=1)
    b.text(-.12, 1.04, "b", transform=b.transAxes, fontsize=9, fontweight="bold")
    fig.tight_layout()
    FIG.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG / "v09_external_test.pdf", metadata={"CreationDate": None, "ModDate": None, "Producer": None})
    fig.savefig(FIG / "v09_external_test.png", dpi=300, metadata={"Software": None})
    plt.close(fig)
    print("wrote paper/figures/v09_external_test.{pdf,png}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
