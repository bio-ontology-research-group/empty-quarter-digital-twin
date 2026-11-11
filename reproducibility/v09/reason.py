"""Run only the reasoner stage (ontology build, km classification, observation table, justifications) and export the
classification artefacts into data/v03 and data/ontology. The full chain (reproducibility/v06/reproduce.py) runs the
same stage; this entry point regenerates it alone after a TBox change.

Environment: EQ_BIODT_REASONER_WORKDIR (fast scratch), EQ_BIODT_KM_CACHE (content-addressed justification cache),
EQ_BIODT_KM_WORKERS (threads for km explain).
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from eq_biodt.v03.ontology import evaluate_ontology_reasoning, export_classification  # noqa: E402


def main() -> int:
    t0 = time.time()
    data = ROOT / "data/v03"
    panel = pd.read_csv(data / "sample_evidence.tsv", sep="\t")
    mag = pd.read_csv(data / "mag_evidence.tsv", sep="\t", keep_default_na=False)
    ont = evaluate_ontology_reasoning(mag, panel, ROOT / "data/ontology/eq_biodt_v03.ofn")
    export_classification(ont, data)
    out = ROOT / "reviews/v03/ontology_reasoning.json"
    out.write_text(json.dumps(ont, indent=2, default=str) + "\n")
    print(f"reasoner stage: {time.time() - t0:.0f}s; entailed {ont['entailed_class_counts']}; "
          f"justifications {ont.get('justification_summary')}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
