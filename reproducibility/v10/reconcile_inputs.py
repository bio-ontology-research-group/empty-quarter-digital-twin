"""Prepare soil-only abundances and canonical taxonomy from immutable source tables.

The catalogue retains every genome. Soil abundances move the flagged laboratory
contaminant's read fraction into the excluded/unmapped remainder. Thus fractions
still sum to 100 and every downstream consumer shares the same exclusion.
"""
import gzip
import hashlib
import json
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "data/sources"


def main():
    flags = pd.read_csv(SRC / "genome_quality_flags.tsv", sep="\t")
    excluded = set(flags.loc[flags.probable_laboratory_contaminant.eq(1), "mag"])
    original = SRC / "coverm_rep_abundance_catalogue.tsv.gz"
    target = SRC / "coverm_rep_abundance_long.tsv.gz"
    if not original.exists():
        raise ValueError("Immutable catalogue abundance input is required")
    cover = pd.read_csv(original, sep="\t", names=["sample", "rep", "pct"])
    remove = cover.rep.isin(excluded)
    removed = cover[remove].groupby("sample").pct.sum()
    clean = cover[~remove].copy()
    unmapped = clean.rep.eq("unmapped")
    clean.loc[unmapped, "pct"] += clean.loc[unmapped, "sample"].map(removed).fillna(0).to_numpy()
    clean.to_csv(target, sep="\t", index=False, header=False, na_rep="NaN", compression={"method": "gzip", "mtime": 0})
    q = pd.read_csv(SRC / "refined_mag_manifest_catalogue.tsv.gz", sep="\t")
    canonical = pd.read_csv(SRC / "canonical_representatives.tsv", sep="\t").set_index("mag")
    if not set(canonical.index).issubset(set(q.mag_id)):
        raise ValueError("Taxonomy catalogue identifiers differ")
    old = q.gtdb_classification.copy()
    selected = q.mag_id.isin(canonical.index)
    q.loc[selected, "gtdb_classification"] = q.loc[selected, "mag_id"].map(canonical.gtdb_r232_classification)
    q.to_csv(SRC / "refined_mag_manifest.tsv.gz", sep="\t", index=False, compression={"method": "gzip", "mtime": 0})
    manifest_path = SRC / "manifest.json"
    manifest = json.loads(manifest_path.read_text())
    for key in ("read_mapping", "MAG_quality"):
        item = manifest["sources"][key]
        item["sha256"] = hashlib.sha256((SRC / item["file"]).read_bytes()).hexdigest()
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")
    out = ROOT / "reviews/v10/input_reconciliation.json"
    out.write_text(json.dumps({"excluded_genomes": sorted(excluded), "excluded_read_percentage": removed.to_dict(),
                              "taxonomy_changed_rows": int((old.fillna("") != q.gtdb_classification.fillna("")).sum()),
                              "gunc_status_counts": flags.gunc_status.value_counts().to_dict(),
                              "source_sha256": {n: hashlib.sha256((SRC/n).read_bytes()).hexdigest() for n in
                                                (original.name, "canonical_representatives.tsv", "genome_quality_flags.tsv")}}, indent=2) + "\n")


if __name__ == "__main__":
    main()
