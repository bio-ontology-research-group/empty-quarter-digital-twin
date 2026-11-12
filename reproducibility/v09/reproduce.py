"""Reproduce the v0.9 outputs (registries, analyses, question files, tables, figures) and record digests.

The reasoner stage and the earlier chains run through reproducibility/v06/reproduce.py (which runs v05 and v03); the
uncertainty sweep runs on a cluster (reproducibility/v09/slurm/uq_array.sbatch, reproducibility/v09/uq.py) and is
gathered here from --raw. Without --raw the stored summaries in reviews/v09/uq are used.

Usage:
  uv run python reproducibility/v09/reproduce.py [--raw DIR] [--skip-analyses]
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parents[2]
for p in (ROOT / "src", ROOT):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--raw", type=Path, default=None)
    ap.add_argument("--skip-analyses", action="store_true", help="reuse candidate, hydrogenase and Sonoran outputs")
    args = ap.parse_args(argv)
    t0 = time.time()
    timings = {}

    def step(name, fn):
        t = time.time()
        fn()
        timings[name] = round(time.time() - t, 1)
        print(f"[v09] {name}: {timings[name]} s", flush=True)

    from reproducibility.v09 import scenario_registry
    step("scenario_registry", scenario_registry.main)
    if not args.skip_analyses:
        from reproducibility.v09 import candidate_gates, hydrogenase_groups, sonoran_stats
        step("candidate_gates", candidate_gates.main)
        step("hydrogenase_groups", hydrogenase_groups.main)
        step("sonoran_stats", sonoran_stats.main)
        from reproducibility.v09 import thermal_fit
        step("thermal_fit", thermal_fit.main)
    from reproducibility.v09 import exhibits, figures as v09_figures
    step("exhibits", exhibits.main)
    step("parameters_table", v09_figures.parameters_table)
    if args.raw is not None:
        from reproducibility.v09.uq import gather
        step("gather", lambda: gather(args.raw, jobs=int(__import__("os").environ.get("SLURM_CPUS_PER_TASK", "1"))))
    from reproducibility.v09 import floor_share
    step("floor_share", lambda: floor_share.main(["--jobs", __import__("os").environ.get("SLURM_CPUS_PER_TASK", "1")]))
    from reproducibility.v09 import run_checks
    step("convergence", lambda: run_checks.main([]))
    from reproducibility.v09.questions import build_questions
    step("questions", build_questions)
    from reproducibility.v09.paper_numbers import write_numbers_tex
    step("numbers", lambda: write_numbers_tex(ROOT / "reviews/v09/questions"))
    from reproducibility.v09 import uq_exhibits
    step("uq_exhibits", uq_exhibits.main)
    from reproducibility.v09 import energy_exhibits          # D9/D10: reads answers.json of uq_exhibits
    step("energy_exhibits", energy_exhibits.main)
    step("numbers_energy", lambda: write_numbers_tex(ROOT / "reviews/v09/questions"))

    inputs = sorted([ROOT / "data/external/twin_parameter_ranges.json", ROOT / "data/external/twin_scenario_ranges.json",
                     ROOT / "data/external/scenario_ranges.json", ROOT / "data/external/composition_constants.json",
                     ROOT / "data/external/energy_parameters.json",
                     ROOT / "data/ontology/eq_biodt_v03.ofn", ROOT / "data/v03/entailed_memberships.json",
                     *(ROOT / "src/eq_biodt/v03").glob("*.py"), *(ROOT / "reproducibility/v09").glob("*.py")])
    outputs = sorted([*(ROOT / "reviews/v09").rglob("*.json"), *(ROOT / "paper/tables").glob("v09_*.tex"),
                      *(ROOT / "paper/figures").glob("v09_*.pdf")])
    manifest = {"release": "0.9.0", "timings_s": timings, "wall_s": round(time.time() - t0, 1),
                "inputs": {str(p.relative_to(ROOT)): digest(p) for p in inputs if p.exists()},
                "outputs": {str(p.relative_to(ROOT)): digest(p) for p in outputs
                            if p.name != "reproducibility.json"}}
    (ROOT / "reviews/v09/reproducibility.json").write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
    print(f"v0.9 reproduction complete in {manifest['wall_s']} s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
