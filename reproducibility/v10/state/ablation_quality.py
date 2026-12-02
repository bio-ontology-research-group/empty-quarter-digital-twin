#!/usr/bin/env python3
"""Genome-evidence ablation and quality-screen summary with libraries without a composition reported separately
(worklist item 12).

1. Runs reproducibility/revision_20261124/genomic_ablation.py (fixed: the library without mapped reads is excluded
   explicitly, no longer enters as NaN and is no longer counted as a sign change) with output in reviews/v10/state/.
2. Writes the cohort of the quality-screen summary (reviews/revision-20261124/quality_sensitivity.json, whose
   'samples' count of 551 includes that library with an undefined composition) as libraries with a composition plus
   the excluded list, after checking that the excluded library cannot change any gate count (its shares are NaN).
Outputs: reviews/v10/state/genomic_ablation.json, reviews/v10/state/quality_summary.json
"""
from __future__ import annotations

import json
import runpy
import sys

from common import OUT, ROOT, primary_shares, write_json


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    argv = sys.argv
    sys.argv = ["genomic_ablation.py", str(OUT)]
    runpy.run_path(str(ROOT / "reproducibility/revision_20261124/genomic_ablation.py"), run_name="__main__")
    sys.argv = argv
    q, excluded = primary_shares()
    qs = json.loads((ROOT / "reviews/revision-20261124/quality_sensitivity.json").read_text())
    gates = {}
    for k, g in qs["gates"].items():
        gates[k] = {"libraries_with_composition": int(len(q)) if k == "all" else None, "rows_in_source": g["samples"],
                    **{c: g[c] for c in ("co_closed", "h2_closed", "h2cbb_zero")}}
    ga = json.loads((OUT / "genomic_ablation.json").read_text())
    write_json("quality_summary.json", {
        "definition": __doc__.split("Outputs:")[0].strip(),
        "libraries_with_composition": int(len(q)), "libraries_without_composition": excluded,
        "co_closed_recomputed": int((q.co == 0).sum()), "h2_closed_recomputed": int((q.h2 == 0).sum()),
        "h2cbb_zero_recomputed": int((q.h2cbb == 0).sum()), "quality_gates": gates,
        "ablation_samples": ga["samples"], "ablation_without_composition": ga["samples_without_composition"],
        "ablation_sign_changes": ga["proportional_sign_changes"]})
    print(OUT / "quality_summary.json")


if __name__ == "__main__":
    main()
