"""Rebuild DNA and genome-size inputs from the bundled complete specimen ledger.

Usage: python reproducibility/v09/biomass/build_inputs.py
All five campaigns use the data descriptor's specimen ledger. Replicate ledger
rows must agree to six decimal places. Negative concentrations remain explicitly
invalid; zero is retained as censored. Probable laboratory contaminants are
excluded from the mapped community used for genome length.
"""
import csv
import gzip
import hashlib
import json
import math
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
SRC = ROOT / "data/sources"
OUT = ROOT / "data/external/biomass"


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
    ev = list(csv.DictReader(open(ROOT / "data/v03/sample_evidence.tsv"), delimiter="\t"))
    twin = {r["sample"] for r in ev}
    led = defaultdict(list)
    for r in csv.DictReader(open(SRC / "specimen_dna_complete.tsv"), delimiter="\t"):
        if r["selected"] != "1":
            continue
        try:
            v = float(r["dna_concentration"])
        except ValueError:
            continue
        if math.isfinite(v):
            led[r["sample_id"]].append((round(v, 6), v, r["dna_kit"]))
    excluded = {r["mag"] for r in csv.DictReader(open(SRC / "genome_quality_flags.tsv"), delimiter="\t")
                if r["probable_laboratory_contaminant"] == "1"}
    size = {}
    for r in csv.DictReader(open(SRC / "canonical_representatives.tsv"), delimiter="\t"):
        size[r["mag"]] = (float(r["Genome_Size"]), float(r["Completeness"]))
    num, raw, den = defaultdict(float), defaultdict(float), defaultdict(float)
    with gzip.open(SRC / "coverm_rep_abundance_long.tsv.gz", "rt") as f:
        for line in f:
            sample, genome, abundance = line.rstrip("\n").split("\t")
            if sample not in twin or genome == "unmapped" or genome in excluded:
                continue
            if genome not in size:
                raise ValueError(f"Mapped genome absent from quality catalogue: {genome}")
            a = float(abundance)
            if not math.isfinite(a):
                continue  # entirely unmapped libraries remain in the output with empty length
            if a < 0:
                raise ValueError("Negative mapped abundance")
            length, completeness = size[genome]
            if completeness <= 0:
                raise ValueError("Genome completeness must be positive")
            num[sample] += a * length / (completeness / 100.)
            raw[sample] += a * length
            den[sample] += a
    rows = []
    for r in ev:
        sample = r["sample"]
        values = led.get(sample, [])
        distinct = {x[0] for x in values}
        kits = sorted({x[2] for x in values if x[2]})
        kit = "|".join(kits)
        if not values:
            status, concentration = "absent", ""
        elif len(distinct) > 1:
            status, concentration = "conflicting", ""
        else:
            v = values[0][1]
            status = "positive" if v > 0 else "zero" if v == 0 else "negative"
            concentration = repr(v)
        rows.append({"sample": sample, "site": r["site"], "compartment": r["compartment"], "trip_num": r["trip_num"],
                     "dna_ng_ul": concentration, "dna_status": status, "dna_kit": kit,
                     "mean_genome_bp_completeness_corrected": f"{num[sample] / den[sample]:.0f}" if den[sample] else "",
                     "mean_genome_bp_assembled": f"{raw[sample] / den[sample]:.0f}" if den[sample] else ""})
    OUT.mkdir(parents=True, exist_ok=True)
    with open(OUT / "sample_dna.tsv", "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    states = ("positive", "zero", "negative", "conflicting", "absent")
    provenance = {"source": "data descriptor specimen ledger and canonical genome metadata",
                  "files": {n: sha(SRC / n) for n in ("specimen_dna_complete.tsv", "canonical_representatives.tsv",
                            "genome_quality_flags.tsv", "coverm_rep_abundance_long.tsv.gz")},
                  "excluded_genomes": sorted(excluded),
                  "rule": "single distinct finite concentration per specimen (six decimals); positive used, zero censored, negative invalid",
                  "counts": {k: sum(r["dna_status"] == k for r in rows) for k in states},
                  "counts_by_campaign": {str(t): {k: sum(r["dna_status"] == k and r["trip_num"] == str(t) for r in rows)
                                                  for k in states} for t in range(1, 6)}}
    assert sum(provenance["counts"].values()) == len(ev)
    (OUT / "sample_dna.provenance.json").write_text(json.dumps(provenance, indent=2) + "\n")
    print(provenance["counts"])


if __name__ == "__main__":
    main()
