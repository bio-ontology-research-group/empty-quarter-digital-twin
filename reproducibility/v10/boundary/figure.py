#!/usr/bin/env python3
"""Figure of the retention-exponent boundary: b* against reaction coefficient, layer depth, evaporation demand and event
depth (a0 at its reference, dashed at a0 = 0); maps of the change over b and layer depth for four showers and panel cover;
envelope of b* under the priors of the other inputs, with the prior of b and the published exponents of sand
(reviews/v10/boundary/published_exponents.tsv; rows with `verified` = no are drawn dashed and labelled unverified).
Writes paper/figures/v10_boundary.pdf and .png."""
from __future__ import annotations

import sys
from pathlib import Path
# numbers.py of this folder would shadow the standard library module of the same name: keep this folder off sys.path
sys.path[:] = [p for p in sys.path if Path(p or ".").resolve() != Path(__file__).resolve().parent]
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import csv
import gzip

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import TwoSlopeNorm
from matplotlib.ticker import FormatStrFormatter, NullFormatter, ScalarFormatter

from boundary.common import LABELS, REVIEWS, ROOT, tri_cdf

COL = {"four": "#D2693C", "mulch": "#4E8FA6", "panel": "#72618C", "shade": "#7A7A7A"}
INK = "#222222"
OUTDIR = ROOT / "paper/figures"


def rows(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main():
    plt.rcParams.update({"font.size": 7, "axes.linewidth": .6, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.edgecolor": INK, "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK})
    sw = rows(REVIEWS / "boundary_sweeps.tsv")
    ref = rows(REVIEWS / "boundary_reference.tsv")
    mp = rows(REVIEWS / "boundary_map.tsv")
    pub = [r for r in rows(REVIEWS / "published_exponents.tsv") if r["b"]]
    fig = plt.figure(figsize=(7.4, 6.4))
    gs = fig.add_gridspec(1, 4, wspace=.45, left=.085, right=.985, top=.95, bottom=.60)
    gb = fig.add_gridspec(1, 5, width_ratios=[1, 1, .05, .75, 2.3], wspace=.3, left=.085, right=.985, top=.45, bottom=.085)
    spec = [("k_h2_s", "reaction coefficient k (s$^{-1}$)", True), ("depth_m", "layer depth L (m)", True),
            ("evaporation_mm", "evaporation demand (mm day$^{-1}$)", False), ("event_mm", "event depth (mm)", True)]
    for j, (var, lab, logx) in enumerate(spec):
        ax = fig.add_subplot(gs[0, j])
        ax.axhspan(2, 6, color="#EEEEEE", zorder=0)
        for key in ("four", "mulch", "panel", "shade"):
            for a0, ls in (("reference", "-"), ("zero", "--")):
                pts = sorted((float(r["value"]), float(r["b_star"]) if r["b_star"] else np.nan) for r in sw
                             if r["contrast"] == key and r["a0"] == a0 and r["varied"] == var and r["init"] == "theta")
                x, y = zip(*pts)
                ax.plot(x, y, ls, color=COL[key], lw=1.2 if ls == "-" else .9, marker="o" if ls == "-" else None, ms=2.2,
                        label=LABELS[key] if a0 == "reference" and j == 0 else None)
        for p in pub:
            ax.axhline(float(p["b"]), color=INK, lw=.5, ls=":" if p["verified"] == "no" else "-", zorder=0)
        ax.set_xscale("log" if logx else "linear")
        if logx:
            ax.xaxis.set_minor_formatter(NullFormatter())
            ax.set_xticks({"k_h2_s": [1e-4, 1e-3, 1e-2], "depth_m": [.02, .05, .1, .2], "event_mm": [3, 6, 12, 24]}[var])
            ax.xaxis.set_major_formatter(ScalarFormatter())
            if var == "k_h2_s":
                ax.xaxis.set_major_formatter(FormatStrFormatter("%.0e"))
        ax.set_ylim(1.9, 6.1)
        ax.set_xlabel(lab)
        if j == 0:
            ax.set_ylabel("boundary $b^*$ (sign change)")
            ax.legend(frameon=False, fontsize=5.8, loc="upper left")
        ax.text(0, 1.04, "abcd"[j], transform=ax.transAxes, fontweight="bold")
    fig.text(.085, .525, "Top row: solid, $a_0$ at its reference; dashed, $a_0$ = 0; a gap means no sign change between $b$ = 2 and 6; "
             "dotted lines, published exponents for sand and loamy sand.", fontsize=5.8, color=INK)
    # maps
    for j, key in enumerate(("four", "panel")):
        ax = fig.add_subplot(gb[0, j])
        pts = [r for r in mp if r["contrast"] == key and r["a0"] == "reference"]
        Ls = sorted({float(r["depth_m"]) for r in pts})
        Bs = sorted({float(r["retention_b"]) for r in pts})
        Z = np.full((len(Ls), len(Bs)), np.nan)
        for r in pts:
            if r["change_pct"]:
                Z[Ls.index(float(r["depth_m"])), Bs.index(float(r["retention_b"]))] = float(r["change_pct"])
        im = ax.pcolormesh(Bs, Ls, np.clip(Z, -60, 60), cmap="RdBu_r", norm=TwoSlopeNorm(0, -60, 60), shading="nearest", rasterized=True)
        ax.contour(Bs, Ls, Z, levels=[0], colors=INK, linewidths=1.1)
        ax.set_yscale("log")
        ax.yaxis.set_minor_formatter(NullFormatter())
        ax.set_yticks([.02, .05, .1, .2])
        ax.yaxis.set_major_formatter(ScalarFormatter())
        if j == 1:
            ax.tick_params(labelleft=False)
        ax.set_xlabel("retention exponent $b$")
        ax.set_title(LABELS[key], fontsize=7, color=INK, loc="center")
        if j == 0:
            ax.set_ylabel("layer depth L (m)")
        ax.text(0, 1.1, "ef"[j], transform=ax.transAxes, fontweight="bold")
        if j == 1:
            cb = fig.colorbar(im, cax=fig.add_subplot(gb[0, 2]))
            cb.ax.set_title("change (%)", fontsize=6)
            cb.ax.tick_params(labelsize=5.5)
    # envelope
    ax = fig.add_subplot(gb[0, 4])
    bb = np.linspace(2, 6, 161)
    dens = np.gradient(tri_cdf(bb), bb)
    ax.fill_between(bb, 0, dens / dens.max(), color="#DDDDDD", step=None, label="prior of $b$ (triangular 2, 4, 6)")
    bins = np.linspace(2, 6, 41)
    for key in ("four", "mulch", "panel"):
        with gzip.open(REVIEWS / f"envelope_{key}.tsv.gz", "rt") as fh:
            d = list(csv.DictReader(fh, delimiter="\t"))
        v = np.array([float(r["b_star"]) for r in d if r["b_star"]])
        h, _ = np.histogram(v, bins=bins)
        ax.stairs(h / max(h.max(), 1), bins, color=COL[key], lw=1.2, label=f"$b^*$, {LABELS[key]} ({len(v)} of {len(d)} draws)")
        ax.axvline(np.median(v), color=COL[key], lw=.8, ls="--")
    for i, p in enumerate(pub):
        unv = p["verified"] == "no"
        ax.axvline(float(p["b"]), color=INK, lw=.9, ls=":" if unv else "-")
        ax.text(float(p["b"]) + (.03 if float(p["b"]) < 3.5 else -.03), 2.38 - .17 * i, f"{p['source'].split()[0]} {p['source'].split()[-1]}, {p['soil']}: {float(p['b']):.2f}" + (" (unverified)" if unv else ""),
                rotation=0, ha="left" if float(p["b"]) < 3.5 else "right", va="center", fontsize=5.2, color=INK)
    ax.set_ylim(0, 2.5)
    ax.set_xlim(2, 6)
    ax.set_yticks([0, .5, 1])
    ax.set_xlabel("retention exponent $b$")
    ax.set_ylabel("density, scaled to peak")
    ax.legend(frameon=False, fontsize=5.4, loc="upper right", bbox_to_anchor=(1, .84))
    ax.text(0, 1.03, "g", transform=ax.transAxes, fontweight="bold")
    OUTDIR.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(OUTDIR / f"v10_boundary.{ext}", dpi=300)
    print("figure written")


if __name__ == "__main__":
    main()
