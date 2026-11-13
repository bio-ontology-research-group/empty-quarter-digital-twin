"""Figure paper/figures/v09_biomass.pdf: share against amount per gram, and carrier density against N*.

(a) Root-adjacent over shallow subsurface soil within site visits: fold change of genome copies per gram, of the
    genome equivalents (share) of each marker and of its copies per gram, with site-bootstrap 95 % intervals.
(b) Copies per gram of the hydrogenase markers (groups 1l, 1h and 2a) in each sample by compartment, with the
    median and 5-95 % range of the supportable population N* at natural basal power and at culture maintenance.
Run: python3 -I reproducibility/v09/biomass/figure.py
"""
import csv, json, random
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[3]
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 6.8, "axes.spines.top": False, "axes.spines.right": False,
                     "pdf.fonttype": 42, "ps.fonttype": 42, "savefig.dpi": 300, "mathtext.fontset": "dejavusans"})
INK, SHARE, AMOUNT, GREY = "#26323A", "#B5651D", "#1F6F8B", "#8A949B"
B = json.loads((ROOT / "data/external/biomass/biomass_results.json").read_text())
EN = json.loads((ROOT / "reviews/v09/weather.json").read_text())["annual"]["baseline"]  # whole site-years

fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 2.9), gridspec_kw={"width_ratios": [1.15, 1]})
p = B["paired"]["root_vs_bulk"]
rows = [("group 1l", "hydB_1l"), ("group 1h", "hydB_1h"), ("group 2a", "hydB_2a"), ("form-I CoxL", "coxL_formI")]
y = len(rows) + 0.6
v = p["dna"]
a.errorbar(v["fold"], y, xerr=[[v["fold"] - v["fold_low"]], [v["fold_high"] - v["fold"]]], fmt="s", color=INK, ms=4, lw=1.2)
a.text(0.021, y, "genome copies per gram", va="center", ha="left", color=INK)
for i, (lab, m) in enumerate(rows):
    yy = len(rows) - 1 - i
    for key, col, off, mk in (("ge_", SHARE, 0.14, "o"), ("abs_", AMOUNT, -0.14, "D")):
        v = p[key + m]
        a.errorbar(v["fold"], yy + off, xerr=[[v["fold"] - v["fold_low"]], [v["fold_high"] - v["fold"]]], fmt=mk, color=col, ms=3.6, lw=1.2)
    a.text(0.021, yy, lab, va="center", ha="left", color=INK)
a.axvline(1, color=GREY, lw=0.6, ls=":")
a.set_xscale("log"); a.set_xlim(0.02, 16); a.set_ylim(-0.6, y + 0.5); a.set_yticks([])
a.spines["left"].set_visible(False)
a.set_xticks([0.1, 0.25, 0.5, 1, 2, 4, 8]); a.set_xticklabels(["0.1", "0.25", "0.5", "1", "2", "4", "8"])
a.set_xlabel("root-adjacent / shallow subsurface (fold, within site visits)")
a.plot([], [], "o", color=SHARE, ms=3.6, label="copies per genome (share)"); a.plot([], [], "D", color=AMOUNT, ms=3.6, label="copies per gram of soil")
a.legend(frameon=False, loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2, handletextpad=0.2, borderaxespad=0.1)
a.text(-0.02, 1.08, "a", transform=a.transAxes, fontweight="bold", fontsize=8)

rng = random.Random(7)
comp = [("Surface", "surface"), ("Deep", "shallow\nsubsurface"), ("PlantRoot", "root-\nadjacent")]
by = {c: [] for c, _ in comp}
for r in csv.DictReader(open(ROOT / "data/external/biomass/sample_density.tsv"), delimiter="\t"):
    try:
        h = sum(float(r["carriers_g_" + m]) for m in ("hydB_1l", "hydB_1h", "hydB_2a"))
    except ValueError:
        continue
    if h > 0:
        by[r["compartment"]].append(h)
for (lo, hi, col, lab), key in (((None, None, "#D9E6EC", "$N^*$ over a year, basal power"), "nstar_basal_cells_g"),
                                ((None, None, "#F0E2D2", "$N^*$ over a year, culture maintenance"), "nstar_culture_cells_g")):
    n = EN[key]
    b.axhspan(n["q05"], n["q95"], color=col, lw=0, label=lab + " (5-95 %)")
    b.axhline(n["median"], color=INK, lw=0.7, ls="--")
for i, (c, lab) in enumerate(comp):
    x = sorted(by[c])
    b.plot([i + rng.uniform(-0.22, 0.22) for _ in x], x, ".", color=AMOUNT, ms=2.6, alpha=0.55)
    med = x[len(x) // 2]
    b.plot([i - 0.3, i + 0.3], [med, med], color=INK, lw=1.4)
b.set_yscale("log"); b.set_xticks(range(3)); b.set_xticklabels([l for _, l in comp]); b.set_xlim(-0.6, 2.6)
b.set_ylabel("hydrogenase marker copies per gram")
b.legend(frameon=False, loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=1, fontsize=6, borderaxespad=0.1)
b.text(-0.16, 1.08, "b", transform=b.transAxes, fontweight="bold", fontsize=8)
fig.tight_layout()
for ext in ("pdf", "png"):
    fig.savefig(ROOT / f"paper/figures/v09_biomass.{ext}")
