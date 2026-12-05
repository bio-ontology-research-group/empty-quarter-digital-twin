"""Macros for the biomass and thermal-prior results: paper/tables/v09_biomass_numbers.tex.

Reads data/external/biomass/biomass_results.json (analysis.py) and data/external/thermal_prior/thermal_prior.json
(thermal_prior.py). Run analysis.py first, so that the comparison with N* uses the current reviews/v09/weather.json.
Run: python3 -I reproducibility/v09/biomass/paper_numbers.py
"""
import json
from math import floor, log10
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
B = json.loads((ROOT / "data/external/biomass/biomass_results.json").read_text())
T = json.loads((ROOT / "data/external/thermal_prior/thermal_prior.json").read_text())
M = {}


def sci(x, sig=2):
    e = floor(log10(abs(x))); m = round(x / 10 ** e, sig - 1)
    if m >= 10:
        m, e = m / 10, e + 1
    return f"${m:.{sig - 1}f}\\times10^{{{e}}}$"


def f(x, d=2):
    return f"{x:.{d}f}".replace("-", "$-$")


def pct(x):
    return f"{100 * x:.0f}"


c = B["counts"]
M["BioNPositive"] = str(c["positive"] - (c["positive"] - B["density"]["all"]["genomes_g"]["n"]))
M["BioNNegative"] = str(c["negative"])
M["BioNConflicting"] = str(c["conflicting"])
M["BioNRecordedPositive"] = str(c["positive"])
M["BioNZero"] = str(c["zero"]); M["BioNAbsent"] = str(c["absent"])
for cc, tag in (("all", "All"), ("Surface", "Surface"), ("Deep", "Bulk"), ("PlantRoot", "Root")):
    d = B["density"][cc]
    M[f"BioN{tag}"] = str(d["genomes_g"]["n"])
    for k, name in (("genomes_g", "Genomes"), ("carriers_g_h2", "HtwoCopies"), ("carriers_g_hydB_1l", "OneLCopies"),
                    ("carriers_g_coxL_formI", "CoxLCopies")):
        M[f"Bio{name}{tag}"] = sci(d[k]["median"]); M[f"Bio{name}{tag}Low"] = sci(d[k]["q05"]); M[f"Bio{name}{tag}High"] = sci(d[k]["q95"])
    M[f"BioDnaNgG{tag}"] = f(d["dna_ng_g"]["median"], 1)
M["BioMeanGenomeMb"] = f(B["mean_genome_bp"]["median"] / 1e6, 1)
names = {"dna": "Dna", "ge_hydB_1l": "GeOneL", "ge_hydB_1h": "GeOneH", "ge_hydB_2a": "GeTwoA", "ge_coxL_formI": "GeCoxL",
         "abs_hydB_1l": "AbsOneL", "abs_hydB_1h": "AbsOneH", "abs_hydB_2a": "AbsTwoA", "abs_coxL_formI": "AbsCoxL"}
for key, tag in (("root_vs_bulk", "Root"), ("root_vs_bulk_same_kit", "RootSameKit"), ("surface_vs_bulk", "Surf"),
                 ("surface_vs_bulk_same_kit", "SurfSameKit")):
    p = B["paired"][key]
    M[f"Bio{tag}Visits"] = str(p["dna"]["n_visits"]); M[f"Bio{tag}Sites"] = str(p["dna"]["n_sites"])
    for k, n in names.items():
        v = p[k]
        d = 1 if v["fold"] >= 2 else 2
        M[f"Bio{tag}{n}Fold"] = f(v["fold"], d); M[f"Bio{tag}{n}Low"] = f(v["fold_low"], d); M[f"Bio{tag}{n}High"] = f(v["fold_high"], d)
    M[f"Bio{tag}GeOneLInverse"] = f(1 / p["ge_hydB_1l"]["fold"], 1)
for m, n in (("hydB_1l", "OneL"), ("hydB_1h", "OneH"), ("hydB_2a", "TwoA"), ("coxL_formI", "CoxL")):
    s = B["scaling"][m]["copies_on_biomass"]
    M[f"BioExp{n}"] = f(s["slope"]); M[f"BioExp{n}Low"] = f(s["low"]); M[f"BioExp{n}High"] = f(s["high"])
M["BioExpN"] = str(B["scaling"]["hydB_1l"]["copies_on_biomass"]["n"])
for scen, st in (("after_rain", "Rain"), ("no_rain", "Dry"), ("annual", "Year")):
    for tier, tt in (("culture", "Culture"), ("basal", "Basal")):
        for cc, ct in (("Surface", "Surface"), ("Deep", "Bulk"), ("PlantRoot", "Root")):
            v = B["nstar_comparison"][f"{scen}/{tier}/{cc}"]
            M[f"BioCov{st}{tt}{ct}Total"] = sci(v["coverage_total_median"]) if v["coverage_total_median"] < 0.01 else f(v["coverage_total_median"], 2 if v["coverage_total_median"] < 1 else 1)
            M[f"BioCov{st}{tt}{ct}Htwo"] = sci(v["coverage_h2_carriers_median"]) if v["coverage_h2_carriers_median"] < 0.01 else f(v["coverage_h2_carriers_median"], 2 if v["coverage_h2_carriers_median"] < 1 else 1)
            M[f"BioShare{st}{tt}{ct}HtwoBelowMedian"] = pct(v["share_samples_h2_carriers_below_nstar_median"])
            M[f"BioShare{st}{tt}{ct}HtwoBelowHigh"] = pct(v["share_samples_h2_carriers_below_nstar_q95"])
# thermal prior
M["OgtRmse"] = f(T["ogt_model"]["rmse_c_genus_held_out"], 1)
M["OgtPolarMedian"] = f(T["polar_reference_median"], 1); M["OgtPolarN"] = str(T["genomes"]["spire_cold_soil_polar"]["n"])
M["OgtCatalogueMedian"] = f(T["genomes"]["soil_representative"]["median"], 1)
M["OgtHotDesertMedian"] = f(T["genomes"]["spire_hot_desert_soil"]["median"], 1); M["OgtHotDesertN"] = str(T["genomes"]["spire_hot_desert_soil"]["n"])
for k, n in (("h2", "Htwo"), ("co", "CO"), ("all", "All"), ("h2_1l", "OneL")):
    s = T["sample_weighted_mean"][k]
    M[f"OgtCarrier{n}Median"] = f(s["median"], 1); M[f"OgtCarrier{n}Low"] = f(s["q05"], 1); M[f"OgtCarrier{n}High"] = f(s["q95"], 1)
for k, n in (("h2", "Htwo"), ("co", "CO")):
    p = T["th_prior"][k]
    M[f"ThShift{n}"] = f(p["shift_c"], 1); M[f"ThPrior{n}Median"] = f(p["th_median"], 1)
    M[f"ThPrior{n}Low"] = f(p["th_q05"], 1); M[f"ThPrior{n}High"] = f(p["th_q95"], 1)
    M[f"ThPrior{n}QLow"] = f(p["th_q25"], 1); M[f"ThPrior{n}QHigh"] = f(p["th_q75"], 1)
    M[f"ThPolar{n}Low"] = f(min(p["polar_th_c"]), 1); M[f"ThPolar{n}High"] = f(max(p["polar_th_c"]), 1)
if __name__ == "__main__":
    out = ROOT / "paper/tables/v09_biomass_numbers.tex"
    out.write_text("% generated by reproducibility/v09/biomass/paper_numbers.py\n" + "".join(f"\\newcommand{{\\{k}}}{{{v}}}\n" for k, v in sorted(M.items())))
    print(len(M), "macros ->", out)
