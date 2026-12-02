#!/usr/bin/env python3
"""Figure of the retrospective replay against compartment means: one panel per endpoint, predictors on the x axis,
RMSE (percentage points) on the y axis, campaign 4 and campaign 5 as two marker series, the floor (compartment mean of
the target campaign itself) as a dashed line per campaign and the observed standard deviation as a dotted line.
Output: paper/figures/v10_state_holdout.pdf and .png (from reviews/v10/state/holdout.json)
"""
from __future__ import annotations

import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from common import ENDPOINT_LABEL, ENDPOINTS, OUT, ROOT  # noqa: E402

MM = 1 / 25.4
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 6.8, "axes.spines.top": False, "axes.spines.right": False,
                     "pdf.fonttype": 42, "ps.fonttype": 42, "svg.hashsalt": "eq-biodt-v10"})
INK, MUTED, GRID = "#26323A", "#666666", "#E3E6E8"
COL = {4: "#2a78d6", 5: "#D27A36"}
MARK = {4: "o", 5: "s"}
PRED = [("site_state", "Site state"), ("update", "Update"), ("compartment_mean_1_3", "Mean, campaigns 1-3"),
        ("compartment_mean_1_4", "Mean, campaigns 1-4"), ("latest_campaign_mean", "Mean, latest campaign")]
TITLE = {"h2cbb": "Hydrogenase and\nCBB carriers"}


def main():
    ho = json.loads((OUT / "holdout.json").read_text())
    fig, axes = plt.subplots(1, len(ENDPOINTS), figsize=(180 * MM, 72 * MM))
    x = np.arange(len(PRED))
    for ax, e in zip(axes, ENDPOINTS):
        for r in (r for r in ho["rows"] if r["endpoint"] == e):
            t, s = r["campaign"], r["scores"]
            dx = -0.12 if t == 4 else 0.12
            xs = [i + dx for i, (k, _) in enumerate(PRED) if k in s]
            ys = [s[k]["rmse"] for k, _ in PRED if k in s]
            ax.plot(xs, ys, MARK[t], color=COL[t], ms=4.2, mec="white", mew=0.6, label=f"Campaign {t}", zorder=3)
            ax.axhline(s["target_campaign_mean"]["rmse"], color=COL[t], lw=1.0, ls="--", zorder=2)
            ax.axhline(r["observed_sd"], color=COL[t], lw=0.8, ls=":", zorder=1)
        ax.set_xticks(x, [lab for _, lab in PRED], fontsize=5.6, rotation=45, ha="right", rotation_mode="anchor")
        ax.set_title(TITLE.get(e, ENDPOINT_LABEL[e]), fontsize=6.8, loc="left", color=INK)
        ax.grid(axis="y", color=GRID, lw=0.5)
        ax.tick_params(colors=MUTED, labelcolor=INK)
    axes[0].set_ylabel("RMSE (percentage points)")
    h, l = axes[0].get_legend_handles_labels()
    h += [plt.Line2D([], [], color=MUTED, ls="--", lw=1.0), plt.Line2D([], [], color=MUTED, ls=":", lw=0.8)]
    l += ["Floor: mean of target campaign", "Observed SD"]
    fig.legend(h, l, loc="lower center", ncol=4, frameon=False, fontsize=6.0, bbox_to_anchor=(.5, 0))
    fig.subplots_adjust(bottom=.36, wspace=.38, top=.88, left=.06, right=.99)
    d = ROOT / "paper/figures"
    d.mkdir(parents=True, exist_ok=True)
    fig.savefig(d / "v10_state_holdout.pdf", metadata={"CreationDate": None, "ModDate": None, "Producer": None})
    fig.savefig(d / "v10_state_holdout.png", dpi=300, metadata={"Software": None})
    print(d / "v10_state_holdout.pdf")


if __name__ == "__main__":
    main()
