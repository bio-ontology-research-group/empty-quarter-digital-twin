"""Build the biomass inputs of the twin from the ecology companion's analysis inputs.

Reads (read-only) the sample ledger with extract DNA concentrations, the genome sizes of the species
representatives and the per-sample representative abundances of the life-on-air analysis, and writes one row
per twin sample to data/external/biomass/sample_dna.tsv. The selection rule for a DNA value is the rule of
the ecology study (h123_v2.R): a sample is used when all its finite recorded concentrations agree to six
decimals and the value is positive. Samples whose only record is zero are kept as censored (dna_status
'zero'). Run: python3 -I reproducibility/v09/biomass/build_inputs.py <life-on-air results/inputs dir>
"""
import csv, gzip, hashlib, json, math, sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
OUT = ROOT / "data" / "external" / "biomass"


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def main(src):
    src = Path(src)
    ev = list(csv.DictReader(open(ROOT / "data" / "v03" / "sample_evidence.tsv"), delimiter="\t"))
    twin = {r["sample"] for r in ev}
    led = defaultdict(list)
    for r in csv.DictReader(open(src / "sample_ledger_dna.tsv"), delimiter="\t"):
        try:
            v = float(r["dna_concentration"])
        except ValueError:
            continue
        if math.isfinite(v):
            led[r["sample_id"]].append((round(v, 6), v, r["dna_kit"]))
    size = {}
    for r in csv.DictReader(open(src / "rep_genome_size.tsv"), delimiter="\t"):
        c = float(r["completeness"])
        size[r["genome_id"]] = (float(r["length_bp"]), c)
    num, num_raw, den = defaultdict(float), defaultdict(float), defaultdict(float)
    with gzip.open(src / "coverm_rep_abundance_long.tsv.gz", "rt") as f:
        for line in f:
            s, g, a = line.rstrip("\n").split("\t")
            if s not in twin or g == "unmapped" or g not in size:
                continue
            a = float(a)
            if not (math.isfinite(a) and a > 0):
                continue
            L, c = size[g]
            num[s] += a * L / (c / 100.0)
            num_raw[s] += a * L
            den[s] += a
    rows = []
    for r in ev:
        s = r["sample"]
        v = led.get(s, [])
        distinct = {a for a, _, _ in v}
        if not v:
            status, conc, kit = "absent", "", ""
        elif len(distinct) > 1:
            status, conc, kit = "conflicting", "", v[0][2]
        elif v[0][1] > 0:
            status, conc, kit = "positive", repr(v[0][1]), v[0][2]
        else:
            status, conc, kit = "zero", "0", v[0][2]
        rows.append({"sample": s, "site": r["site"], "compartment": r["compartment"], "trip_num": r["trip_num"],
                     "dna_ng_ul": conc, "dna_status": status, "dna_kit": kit,
                     "mean_genome_bp_completeness_corrected": f"{num[s] / den[s]:.0f}" if den[s] else "",
                     "mean_genome_bp_assembled": f"{num_raw[s] / den[s]:.0f}" if den[s] else ""})
    OUT.mkdir(parents=True, exist_ok=True)
    with open(OUT / "sample_dna.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader(); w.writerows(rows)
    prov = {"source_directory": "life-on-air analysis of the ecology companion, results/inputs",
            "files": {n: sha(src / n) for n in ("sample_ledger_dna.tsv", "rep_genome_size.tsv", "coverm_rep_abundance_long.tsv.gz")},
            "rule": "single distinct finite value per sample (six decimals); positive values used, zeros censored",
            "counts": {k: sum(1 for r in rows if r["dna_status"] == k) for k in ("positive", "zero", "conflicting", "absent")}}
    json.dump(prov, open(OUT / "sample_dna.provenance.json", "w"), indent=1)
    print(prov["counts"])


if __name__ == "__main__":
    main(sys.argv[1])
