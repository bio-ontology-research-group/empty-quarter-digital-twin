"""Inactivation temperature T_h of uptake in Rub' al-Khali soils, transferred from the polar fits by the
difference in genome-predicted optimal growth temperature (OGT).

T_h(desert) = T_h(polar soil, fitted to measured uptake) + [OGT(Rub' al-Khali carriers) - OGT(polar soil genomes)] + e

- T_h(polar): the nine per-soil Sharpe-Schoolfield fits to Hutchinson et al. (reviews/v09/thermal_fit.json).
- OGT: predictions of the thermal companion study (model M3, held out by genus: RMSE 4.08 C) for the 5,438
  species representatives and for 889 polar soil genomes of the SPIRE catalogue.
- Carrier OGT of a sample: mapped-read-weighted mean over the genomes the reasoner classes as H2 or CO carriers.
- e: normal with the genus-held-out RMSE of the OGT model as standard deviation, a conservative allowance for a
  systematic error of the difference between the two groups of genomes.
The transfer assumes that the inactivation temperature of uptake shifts with the growth optimum of the carriers
by the same number of degrees. No uptake measurement in a desert soil tests this assumption.

Run: PYTHONPATH=src python3 reproducibility/v09/thermal_prior.py [thermal results/q8_ogt/predicted_ogt.tsv]
Writes data/external/thermal_prior/{predicted_ogt.tsv,sample_carrier_ogt.tsv,thermal_prior.json}.
"""
import csv, json, sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from eq_biodt.v03 import community as comm  # noqa: E402

OUT = ROOT / "data" / "external" / "thermal_prior"
RMSE_C, N_DRAW, SEED = 4.078, 200000, 20261113


def import_ogt(src: Path) -> None:
    keep = ("soil_representative", "spire_cold_soil_polar", "spire_hot_desert_soil", "spire_other_soil")
    with open(src) as f, open(OUT / "predicted_ogt.tsv", "w", newline="") as g:
        w = csv.writer(g, delimiter="\t", lineterminator="\n")
        w.writerow(["genome_id", "universe", "predicted_ogt_c"])
        for r in csv.DictReader(f, delimiter="\t"):
            if r["universe"] in keep:
                w.writerow([r["genome_id"], r["universe"], f"{float(r['predicted_ogt_C']):.3f}"])


def wq(v, w, p):
    o = np.argsort(v); v, w = v[o], w[o]; c = np.cumsum(w) / w.sum()
    return float(v[np.searchsorted(c, p)])


def main() -> dict:
    if len(sys.argv) > 1:
        OUT.mkdir(parents=True, exist_ok=True); import_ogt(Path(sys.argv[1]))
    ogt, uni = {}, {}
    for r in csv.DictReader(open(OUT / "predicted_ogt.tsv"), delimiter="\t"):
        ogt[r["genome_id"]] = float(r["predicted_ogt_c"]); uni.setdefault(r["universe"], []).append(float(r["predicted_ogt_c"]))
    c = comm._load()
    import pandas as pd
    sources = comm.source_directory()
    entry = json.loads((sources / "manifest.json").read_text())["sources"]["read_mapping"]
    cover = pd.read_csv(sources / entry["file"], sep="\t", names=["sample", "rep", "pct"])
    cover = cover.loc[cover["sample"].isin(c["table"].index) & cover.rep.ne("unmapped") & (cover.pct > 0)]
    cover["ogt"] = cover.rep.map(ogt)
    missing = float(cover.loc[cover.ogt.isna(), "pct"].sum() / cover.pct.sum())
    cover = cover.dropna(subset=["ogt"])
    classes = c["classes"]
    sets = {"all": None, "h2": {m for m, v in classes.items() if "H2CarrierMAG" in v},
            "co": {m for m, v in classes.items() if "COCarrierMAG" in v},
            "h2_1l": {m for m, v in classes.items() if "H2Group1lCarrierMAG" in v}}
    comp = c["panel"].set_index("sample")["compartment"].to_dict()
    rows = []
    for s, d in cover.groupby("sample"):
        rec = {"sample": s, "compartment": comp.get(s, "")}
        for k, members in sets.items():
            x = d if members is None else d.loc[d.rep.isin(members)]
            if len(x) == 0:
                rec.update({f"ogt_mean_{k}": "", f"ogt_q10_{k}": "", f"ogt_q90_{k}": ""}); continue
            v, w = x.ogt.to_numpy(), x.pct.to_numpy()
            rec.update({f"ogt_mean_{k}": round(float(np.average(v, weights=w)), 3), f"ogt_q10_{k}": round(wq(v, w, .1), 3),
                        f"ogt_q90_{k}": round(wq(v, w, .9), 3)})
        rows.append(rec)
    with open(OUT / "sample_carrier_ogt.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)
    def col(k, compartment=None):
        return np.array([r[k] for r in rows if r[k] != "" and (compartment is None or r["compartment"] == compartment)], float)
    def s(x):
        return {"n": int(len(x)), "median": float(np.median(x)), "q05": float(np.quantile(x, .05)), "q25": float(np.quantile(x, .25)),
                "q75": float(np.quantile(x, .75)), "q95": float(np.quantile(x, .95)), "min": float(x.min()), "max": float(x.max())}
    fit = json.loads((ROOT / "reviews/v09/thermal_fit.json").read_text())
    polar = np.array(uni["spire_cold_soil_polar"])
    res = {"ogt_model": {"name": "M3 network, ProtT5 genome embedding (thermal companion)", "rmse_c_genus_held_out": RMSE_C},
           "mapped_weight_without_ogt": missing,
           "genomes": {k: s(np.array(v)) for k, v in uni.items()},
           "catalogue_carriers": {k: s(np.array([ogt[m] for m in ms if m in ogt])) for k, ms in sets.items() if ms},
           "sample_weighted_mean": {k: s(col(f"ogt_mean_{k}")) for k in sets},
           "sample_weighted_q90": {k: s(col(f"ogt_q90_{k}")) for k in sets},
           "by_compartment": {cc: {k: s(col(f"ogt_mean_{k}", cc)) for k in sets} for cc in ("Surface", "Deep", "PlantRoot")},
           "polar_reference_median": float(np.median(polar))}
    rng = np.random.default_rng(SEED)
    prior = {}
    for gas in ("h2", "co"):
        th = np.array([p["th_c"] for p in fit["per_soil"][gas].values()], float)
        carr = col(f"ogt_mean_{gas}")
        pol = np.array([np.median(rng.choice(polar, len(polar))) for _ in range(2000)])
        draw = rng.choice(th, N_DRAW) + rng.choice(carr, N_DRAW) - rng.choice(pol, N_DRAW) + rng.normal(0, RMSE_C, N_DRAW)
        shift = float(np.median(carr) - np.median(polar))
        prior[gas] = {"polar_th_c": sorted(th.tolist()), "polar_th_median": float(np.median(th)), "shift_c": shift,
                      "th_median": float(np.median(draw)), "th_q05": float(np.quantile(draw, .05)), "th_q25": float(np.quantile(draw, .25)),
                      "th_q75": float(np.quantile(draw, .75)), "th_q95": float(np.quantile(draw, .95)),
                      "share_above_50": float((draw > 50).mean()), "share_below_35": float((draw < 35).mean())}
    res["th_prior"] = prior
    (OUT / "thermal_prior.json").write_text(json.dumps(res, indent=1))
    return res


if __name__ == "__main__":
    r = main()
    print("missing weight", r["mapped_weight_without_ogt"])
    for k in ("genomes", "catalogue_carriers", "sample_weighted_mean", "sample_weighted_q90"):
        for kk, v in r[k].items():
            print(k, kk, v["n"], "med %.1f [%.1f, %.1f] max %.1f" % (v["median"], v["q05"], v["q95"], v["max"]))
    for cc, d in r["by_compartment"].items():
        print(cc, {k: round(v["median"], 1) for k, v in d.items()})
    print(json.dumps(r["th_prior"], indent=0))
