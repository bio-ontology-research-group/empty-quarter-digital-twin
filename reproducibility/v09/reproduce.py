"""Reproduce the v0.9 outputs (registries, analyses, question files, tables, figures) and record digests.

The reasoner stage and the earlier chains run through reproducibility/v06/reproduce.py (which runs v05 and v03); the
uncertainty sweeps run on a cluster (reproducibility/v09/slurm/; Saltelli designs: reproducibility/v09/uq.py, real-weather
designs: reproducibility/v09/weather_sweep.py) and are gathered here from --raw and --raw-weather. Without them the
stored summaries in reviews/v09/uq are used.

Usage:
  uv run python reproducibility/v09/reproduce.py [--raw DIR] [--raw-weather DIR] [--runs DIR] [--skip-analyses]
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


def refresh_manifest():
    """Refresh recorded hashes after all dependent number-generation steps finish."""
    path = ROOT / "reviews/v09/reproducibility.json"
    manifest = json.loads(path.read_text())
    # This auxiliary figure is deliberately excluded from the manuscript package.
    manifest["outputs"].pop("paper/figures/v09_scenarios.pdf", None)
    for kind in ("inputs", "outputs"):
        for name in manifest[kind]:
            manifest[kind][name] = digest(ROOT / name)
    path.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--raw", type=Path, default=None, help="raw files of the Saltelli designs (reproducibility/v09/uq.py)")
    ap.add_argument("--raw-weather", type=Path, default=None,
                    help="raw files of the real-weather designs (reproducibility/v09/weather_sweep.py)")
    ap.add_argument("--runs", type=Path, default=None, help="directory for the per-run tables (default: not written)")
    ap.add_argument("--skip-analyses", action="store_true", help="reuse candidate, hydrogenase and Sonoran outputs")
    ap.add_argument("--manifest-only", action="store_true")
    args = ap.parse_args(argv)
    if args.manifest_only:
        refresh_manifest()
        return 0
    t0 = time.time()
    timings = {}

    def step(name, fn):
        t = time.time()
        fn()
        timings[name] = round(time.time() - t, 1)
        print(f"[v09] {name}: {timings[name]} s", flush=True)

    jobs = int(__import__("os").environ.get("SLURM_CPUS_PER_TASK", "1"))
    from reproducibility.v09 import derived_priors, scenario_registry, weather_library
    step("derived_priors", derived_priors.main)              # T_h and cell density from the committed analyses
    step("scenario_registry", scenario_registry.main)
    step("weather_library", weather_library.main)
    if not args.skip_analyses:
        from reproducibility.v09 import candidate_gates, hydrogenase_groups, sonoran_stats
        step("candidate_gates", candidate_gates.main)
        step("hydrogenase_groups", hydrogenase_groups.main)
        step("sonoran_stats", sonoran_stats.main)
        from reproducibility.v09 import thermal_fit
        step("thermal_fit", thermal_fit.main)
    if args.skip_analyses:
        from reproducibility.v09 import sonoran_stats
        step("sonoran_numbers", lambda: sonoran_stats.OUT_TEX.write_text(
            sonoran_stats.render_tex(json.loads(sonoran_stats.OUT_JSON.read_text()))))
    from reproducibility.v08.paper_figures import build_figure_composition_main
    step("composition_figure", build_figure_composition_main)
    from reproducibility.v09 import exhibits, figures as v09_figures
    step("exhibits", exhibits.main)
    step("parameters_table", v09_figures.parameters_table)
    if args.raw is not None:
        from reproducibility.v09.uq import gather
        step("gather", lambda: gather(args.raw, jobs=int(__import__("os").environ.get("SLURM_CPUS_PER_TASK", "1"))))
    if args.raw_weather is not None:
        from reproducibility.v09 import weather_sweep
        step("gather_weather", lambda: weather_sweep.gather(args.raw_weather, jobs=jobs))
        if args.runs is not None:
            step("run_tables", lambda: weather_sweep.tables(args.raw_weather, args.runs, jobs=jobs))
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
    from reproducibility.v09 import weather_exhibits         # real-weather designs: primary answers, budget, annual
    step("weather_exhibits", weather_exhibits.main)
    step("numbers_energy", lambda: write_numbers_tex(ROOT / "reviews/v09/questions"))
    step("weather_memo", weather_exhibits.write_memo)
    from reproducibility.v09 import input_numbers, refusal_sobol   # v0.10: new inputs, overflow, conditional Sobol indices
    step("input_numbers", lambda: input_numbers.main([]))
    step("refusal_conditional", lambda: refusal_sobol.main([]))

    inputs = sorted([ROOT / "data/external/twin_parameter_ranges.json", ROOT / "data/external/twin_scenario_ranges.json",
                     ROOT / "data/external/scenario_ranges.json", ROOT / "data/external/composition_constants.json",
                     ROOT / "data/external/energy_parameters.json",
                     ROOT / "data/external/thermal_prior/thermal_prior.json", ROOT / "data/external/biomass/biomass_results.json",
                     ROOT / "data/external/weather_library/weather_library.npz",
                     ROOT / "data/external/weather_library/weather_library.provenance.json",
                     ROOT / "data/ontology/eq_biodt_v03.ofn", ROOT / "data/v03/entailed_memberships.json",
                     *(ROOT / "src/eq_biodt/v03").glob("*.py"), *(ROOT / "reproducibility/v09").glob("*.py")])
    outputs = sorted([*(ROOT / "reviews/v09").rglob("*.json"), *(ROOT / "paper/tables").glob("v09_*.tex"),
                      *(ROOT / "paper/figures").glob("v09_*.pdf")])
    manifest = {"release": "0.10.0", "timings_s": timings, "wall_s": round(time.time() - t0, 1),
                "inputs": {str(p.relative_to(ROOT)): digest(p) for p in inputs if p.exists()},
                "outputs": {str(p.relative_to(ROOT)): digest(p) for p in outputs
                            if p.name not in {"reproducibility.json", "v09_scenarios.pdf"}}}
    (ROOT / "reviews/v09/reproducibility.json").write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
    print(f"v0.9 reproduction complete in {manifest['wall_s']} s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
