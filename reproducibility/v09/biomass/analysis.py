"""Biomass from extract DNA and its comparison with the supportable population N*.

Inputs: data/external/biomass/sample_dna.tsv (build_inputs.py), data/v03/sample_evidence.tsv (read-level
genome equivalents, GE, of each marker per genome) and reviews/v09/weather.json (N* of the real-weather designs: event windows, dry windows, site-years).
Outputs: data/external/biomass/sample_density.tsv and data/external/biomass/biomass_results.json.

Genome copies per gram of soil = c * V / m / (L * w): extract concentration c (ng/uL), elution volume
V = 50 uL, extracted soil mass m (0.9 to 1.2 g, centre 1.05 g), abundance-weighted mean genome length L of
the mapped community (completeness-corrected) and w = 650 g/mol per base pair. The value counts every
recovered genome copy, including extracellular DNA and DNA of dead cells, and omits unrecovered DNA.
Carrier copies per gram of a marker = GE * genome copies per gram.
Run: python3 -I reproducibility/v09/biomass/analysis.py
"""
import csv, json, math, random, hashlib, argparse
from collections import defaultdict
from pathlib import Path
from statistics import median

ROOT = Path(__file__).resolve().parents[3]
D = ROOT / "data" / "external" / "biomass"
V_UL, M_G, M_LOW, M_HIGH = 50.0, 1.05, 0.9, 1.2
NG_PER_BP = 650.0 / 6.02214076e23 * 1e9
MARKERS = ("hydB_1l", "hydB_1h", "hydB_2a", "coxL_formI")
EPS_GE = 0.01                       # pseudocount of the ecology study for GE ratios
NB, SEED = 4000, 20261113


def q(x, p):
    x = sorted(x); k = p * (len(x) - 1); i = int(math.floor(k)); j = min(i + 1, len(x) - 1)
    return x[i] + (x[j] - x[i]) * (k - i)


def summ(x):
    return {"n": len(x), "median": median(x), "q05": q(x, .05), "q25": q(x, .25), "q75": q(x, .75), "q95": q(x, .95),
            "min": min(x), "max": max(x)}


def load():
    ev = {r["sample"]: r for r in csv.DictReader(open(ROOT / "data/v03/sample_evidence.tsv"), delimiter="\t")}
    rows = []
    for r in csv.DictReader(open(D / "sample_dna.tsv"), delimiter="\t"):
        e = ev[r["sample"]]
        try:
            ge = {m: float(e[m]) for m in MARKERS}
            scg = float(e["scg_genes_detected"])
        except ValueError:
            ge, scg = None, 0
        r = dict(r)
        r["ge"] = ge if scg >= 10 else None
        r["visit"] = r["site"] + "|" + r["trip_num"]
        if r["dna_status"] == "positive" and r["mean_genome_bp_completeness_corrected"]:
            c, L = float(r["dna_ng_ul"]), float(r["mean_genome_bp_completeness_corrected"])
            r["dna_ng_g"] = c * V_UL / M_G
            r["genomes_g"] = r["dna_ng_g"] / (L * NG_PER_BP)
        rows.append(r)
    return rows


def paired(rows, a, b, same_kit=False):
    """Per visit, log2 ratio of replicate medians (a over b) of DNA, GE of each marker and carrier copies per gram."""
    by = defaultdict(lambda: defaultdict(list))
    for r in rows:
        if "genomes_g" in r and r["ge"] is not None:
            by[r["visit"]][r["compartment"]].append(r)
    out = []
    for v, d in by.items():
        if not d.get(a) or not d.get(b):
            continue
        if same_kit and (len({r["dna_kit"] for r in d[a] + d[b]}) != 1
                         or any(not r["dna_kit"] or "|" in r["dna_kit"] for r in d[a] + d[b])):
            continue
        rec = {"visit": v, "site": v.split("|")[0]}
        rec["dna"] = math.log2(median(r["genomes_g"] for r in d[a]) / median(r["genomes_g"] for r in d[b]))
        for m in MARKERS:
            rec["ge_" + m] = math.log2((median(r["ge"][m] for r in d[a]) + EPS_GE) / (median(r["ge"][m] for r in d[b]) + EPS_GE))
            na = median(r["ge"][m] * r["genomes_g"] for r in d[a]); nb = median(r["ge"][m] * r["genomes_g"] for r in d[b])
            rec["abs_" + m] = math.log2(na / nb) if na > 0 and nb > 0 else None
        out.append(rec)
    return out


def site_boot(recs, key, rng):
    """Mean over sites of the site means of a visit-level value, with a site bootstrap interval."""
    by = defaultdict(list)
    for r in recs:
        if r.get(key) is not None:
            by[r["site"]].append(r[key])
    means = [sum(v) / len(v) for v in by.values()]
    if len(means) < 5:
        return None
    est = sum(means) / len(means)
    bs = []
    for _ in range(NB):
        s = [means[rng.randrange(len(means))] for _ in means]
        bs.append(sum(s) / len(s))
    return {"mean_log2": est, "low": q(bs, .025), "high": q(bs, .975), "fold": 2 ** est, "fold_low": 2 ** q(bs, .025),
            "fold_high": 2 ** q(bs, .975), "n_visits": sum(len(v) for v in by.values()), "n_sites": len(means),
            "share_positive_sites": sum(1 for m in means if m > 0) / len(means)}


def slope_within(rows, m, rng, absolute):
    """Slope of log2 y on log2 genome copies per gram after centring both within visit and compartment-by-kit
    means removed; y is GE (alpha - 1) or carrier copies per gram (alpha). Site bootstrap interval."""
    pts = [(r["visit"], r["site"], r["compartment"] + "/" + r["dna_kit"], math.log2(r["genomes_g"]),
            math.log2((r["ge"][m] + EPS_GE) * (r["genomes_g"] if absolute else 1.0)))
           for r in rows if "genomes_g" in r and r["ge"] is not None]
    def centre(pts, idx):
        g = defaultdict(list)
        for p in pts:
            g[p[idx]].append(p)
        out = []
        for ps in g.values():
            mx = sum(p[3] for p in ps) / len(ps); my = sum(p[4] for p in ps) / len(ps)
            out += [(p[0], p[1], p[2], p[3] - mx, p[4] - my) for p in ps]
        return out
    for _ in range(20):                     # alternate projections: visit and compartment-by-kit fixed effects
        pts = centre(centre(pts, 0), 2)
    by = defaultdict(list)
    for p in pts:
        by[p[1]].append(p)
    def fit(ps):
        sxx = sum(p[3] ** 2 for p in ps); sxy = sum(p[3] * p[4] for p in ps)
        return sxy / sxx if sxx > 0 else float("nan")
    est = fit(pts); sites = list(by)
    bs = []
    for _ in range(1000):
        ps = [p for s in (sites[rng.randrange(len(sites))] for _ in sites) for p in by[s]]
        bs.append(fit(ps))
    bs = [b for b in bs if b == b]
    return {"slope": est, "low": q(bs, .025), "high": q(bs, .975), "n": len(pts), "n_sites": len(sites)}


def main(density_only=False):
    rng = random.Random(SEED)
    rows = load()
    pos = [r for r in rows if "genomes_g" in r]
    res = {"constants": {"elution_ul": V_UL, "soil_mass_g": M_G, "soil_mass_range_g": [M_LOW, M_HIGH],
                         "ng_per_bp": NG_PER_BP, "pseudocount_ge": EPS_GE, "bootstrap": NB, "seed": SEED,
                         "soil_mass_factor_range": [M_G / M_HIGH, M_G / M_LOW]},
           "counts": {k: sum(1 for r in rows if r["dna_status"] == k) for k in ("positive", "zero", "negative", "conflicting", "absent")},
           "counts_by_compartment": {c: {k: sum(1 for r in rows if r["dna_status"] == k and r["compartment"] == c)
                                         for k in ("positive", "zero", "negative", "conflicting", "absent")} for c in ("Surface", "Deep", "PlantRoot")},
           "mean_genome_bp": summ([float(r["mean_genome_bp_completeness_corrected"]) for r in pos])}
    res["density"] = {}
    for c in ("Surface", "Deep", "PlantRoot", "all"):
        x = [r for r in pos if c == "all" or r["compartment"] == c]
        d = {"dna_ng_g": summ([r["dna_ng_g"] for r in x]), "genomes_g": summ([r["genomes_g"] for r in x])}
        xg = [r for r in x if r["ge"] is not None]
        for m in MARKERS:
            d["carriers_g_" + m] = summ([r["ge"][m] * r["genomes_g"] for r in xg])
            d["ge_" + m] = summ([r["ge"][m] for r in xg])
        d["carriers_g_h2"] = summ([sum(r["ge"][m] for m in MARKERS[:3]) * r["genomes_g"] for r in xg])
        res["density"][c] = d
    res["paired"] = {}
    for name, a, b in (("root_vs_bulk", "PlantRoot", "Deep"), ("surface_vs_bulk", "Surface", "Deep")):
        for sk in (False, True):
            recs = paired(rows, a, b, same_kit=sk)
            keys = ["dna"] + ["ge_" + m for m in MARKERS] + ["abs_" + m for m in MARKERS]
            res["paired"][name + ("_same_kit" if sk else "")] = {k: site_boot(recs, k, rng) for k in keys}
    res["scaling"] = {m: {"ge_on_biomass": slope_within(rows, m, rng, False), "copies_on_biomass": slope_within(rows, m, rng, True)}
                      for m in MARKERS}
    density = res["density"]["all"]["genomes_g"]
    (D / "density_range.json").write_text(json.dumps({"density": density, "counts": res["counts"],
        "sample_dna_sha256": hashlib.sha256((D / "sample_dna.tsv").read_bytes()).hexdigest()}, indent=2) + "\n")
    if density_only:
        return res
    res["source_sha256"] = {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest() for p in
        (D / "sample_dna.tsv", ROOT / "data/v03/sample_evidence.tsv", ROOT / "reviews/v09/weather.json")}
    # comparison with N* of the primary analysis (median and 5-95 % range across runs)
    wx = json.loads((ROOT / "reviews/v09/weather.json").read_text())
    en = {"after_rain": wx["budget"]["event_windows"]["all"], "no_rain": wx["budget"]["dry_windows"]["all"],
          "annual": wx["annual"]["baseline"]}
    comp = {}
    for scen in ("after_rain", "no_rain", "annual"):
        for tier in ("culture", "basal"):
            n = en[scen][f"nstar_{tier}_cells_g"]
            for c in ("Surface", "Deep", "PlantRoot"):
                x = [r for r in pos if r["compartment"] == c and r["ge"] is not None]
                tot = [r["genomes_g"] for r in x]
                h2 = [sum(r["ge"][m] for m in MARKERS[:3]) * r["genomes_g"] for r in x]
                l1 = [r["ge"]["hydB_1l"] * r["genomes_g"] for r in x]
                comp[f"{scen}/{tier}/{c}"] = {
                    "nstar_median": n["median"], "nstar_q05": n["q05"], "nstar_q95": n["q95"],
                    "share_samples_total_below_nstar_median": sum(1 for v in tot if v <= n["median"]) / len(tot),
                    "share_samples_h2_carriers_below_nstar_median": sum(1 for v in h2 if v <= n["median"]) / len(h2),
                    "share_samples_h2_carriers_below_nstar_q95": sum(1 for v in h2 if v <= n["q95"]) / len(h2),
                    "coverage_total_median": n["median"] / median(tot),
                    "coverage_h2_carriers_median": n["median"] / median(h2),
                    "coverage_1l_carriers_median": n["median"] / median(l1), "n": len(x)}
    res["nstar_comparison"] = comp
    (D / "biomass_results.json").write_text(json.dumps(res, indent=1))
    with open(D / "sample_density.tsv", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["sample", "site", "compartment", "trip_num", "dna_kit", "dna_ng_g", "genomes_g"] + ["carriers_g_" + m for m in MARKERS])
        for r in pos:
            w.writerow([r["sample"], r["site"], r["compartment"], r["trip_num"], r["dna_kit"], f"{r['dna_ng_g']:.6g}", f"{r['genomes_g']:.6g}"]
                       + [f"{r['ge'][m] * r['genomes_g']:.6g}" if r["ge"] else "" for m in MARKERS])
    return res


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--density-only", action="store_true")
    args = ap.parse_args()
    r = main(density_only=args.density_only)
    if args.density_only:
        raise SystemExit(0)
    for c, d in r["density"].items():
        print(c, "n", d["genomes_g"]["n"], "genomes/g med %.3g [%.3g, %.3g]" % (d["genomes_g"]["median"], d["genomes_g"]["q05"], d["genomes_g"]["q95"]),
              "H2 carriers/g %.3g" % d["carriers_g_h2"]["median"], "1l/g %.3g" % d["carriers_g_hydB_1l"]["median"])
    for k, d in r["paired"].items():
        print(k)
        for kk, v in d.items():
            if v: print("   %-16s fold %.2f [%.2f, %.2f] visits %d sites %d pos %.2f" % (kk, v["fold"], v["fold_low"], v["fold_high"], v["n_visits"], v["n_sites"], v["share_positive_sites"]))
    for m, d in r["scaling"].items():
        print(m, "GE slope %.2f [%.2f, %.2f]" % tuple(d["ge_on_biomass"][k] for k in ("slope", "low", "high")),
              "copies slope %.2f [%.2f, %.2f]" % tuple(d["copies_on_biomass"][k] for k in ("slope", "low", "high")), d["ge_on_biomass"]["n"])
    for k, v in r["nstar_comparison"].items():
        print(k, "N* %.3g" % v["nstar_median"], "cov total %.3g H2 %.3g 1l %.3g; share samples H2 carriers<=N*med %.2f, <=q95 %.2f" % (
            v["coverage_total_median"], v["coverage_h2_carriers_median"], v["coverage_1l_carriers_median"],
            v["share_samples_h2_carriers_below_nstar_median"], v["share_samples_h2_carriers_below_nstar_q95"]))
