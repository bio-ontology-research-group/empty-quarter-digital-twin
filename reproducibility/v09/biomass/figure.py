"""Figure paper/figures/v09_biomass.pdf: share against amount per gram, and carrier density against N*.

(a) Root-adjacent over shallow subsurface soil within site visits: fold change of genome copies per gram, of the
    genome equivalents (share) of each marker and of its copies per gram, with site-bootstrap 95 % intervals.
(b) Copies per gram of the hydrogenase markers (groups 1l, 1h and 2a) in each sample by compartment, with the
    median and 5-95 % range of the supportable population N* at natural basal power and at culture maintenance.
Run: python3 -I reproducibility/v09/biomass/figure.py
"""
import csv, json, random
from statistics import median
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

fig, b = plt.subplots(figsize=(5.0, 3.4))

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
    med = median(x)
    b.plot([i - 0.3, i + 0.3], [med, med], color=INK, lw=1.4)
b.set_yscale("log"); b.set_xticks(range(3)); b.set_xticklabels([l for _, l in comp]); b.set_xlim(-0.6, 2.6)
b.set_ylabel("hydrogenase marker copies per gram")
b.legend(frameon=False, loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=1, fontsize=6, borderaxespad=0.1)
fig.tight_layout()
for ext in ("pdf", "png"):
    fig.savefig(ROOT / f"paper/figures/v09_biomass.{ext}", metadata={"CreationDate": None, "ModDate": None} if ext == "pdf" else None)
