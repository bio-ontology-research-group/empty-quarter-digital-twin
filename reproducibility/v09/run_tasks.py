"""Run the tasks of one sweep shard on a whole node with a process pool (v0.10, Shaheen III).

Shard s of S takes the tasks s, s + S, s + 2S, ... of the task list (reproducibility/v09/uq.py or weather_sweep.py
`tasks`), skips tasks whose output exists (resumable) and runs the rest W at a time in worker processes that import the
package once. Each task writes the same file as `<script> run --task-index i`.

Usage:
  python reproducibility/v09/run_tasks.py --script weather|saltelli --tasks TASKS.json --out RAW
         [--shard S --shards N] [--workers W] [--timing FILE]
"""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import sys
import time

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
ROOT = Path(__file__).resolve().parents[2]
for p in (ROOT / "src", ROOT):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

_TASKS: list = []
_SCRIPT = ""


def _init(tasks_path: str, script: str) -> None:
    global _TASKS, _SCRIPT
    _TASKS = json.loads(Path(tasks_path).read_text())
    _SCRIPT = script


def _run(item) -> tuple[int, float, str]:
    i, out = item
    t = time.time()
    if _SCRIPT == "weather":
        from reproducibility.v09.weather_sweep import run_task
    else:
        from reproducibility.v09.uq import run_task
    try:
        run_task(_TASKS, i, Path(out))
        err = ""
    except Exception as exc:          # a failed task is reported and rerun by the next submission
        err = f"{type(exc).__name__}: {exc}"
    return i, time.time() - t, err


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--script", choices=("weather", "saltelli"), required=True)
    ap.add_argument("--tasks", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--shard", type=int, default=0)
    ap.add_argument("--shards", type=int, default=1)
    ap.add_argument("--workers", type=int, default=os.cpu_count() or 1)
    ap.add_argument("--timing", type=Path, default=None, help="append one JSON line per task (index, seconds, rows)")
    args = ap.parse_args(argv)
    tasks = json.loads(args.tasks.read_text())
    args.out.mkdir(parents=True, exist_ok=True)
    todo = [i for i in range(args.shard, len(tasks), args.shards)
            if not (args.out / (tasks[i]["key"].replace("|", "__") + ".json")).exists()]
    # longest first: tasks with more rows first (rows are draws or design rows)
    todo.sort(key=lambda i: -(tasks[i]["rows"][1] - tasks[i]["rows"][0]))
    print(f"shard {args.shard}/{args.shards}: {len(todo)} tasks to run, {args.workers} workers", flush=True)
    from concurrent.futures import ProcessPoolExecutor
    import multiprocessing as mp
    t0 = time.time()
    failed = 0
    log = open(args.timing, "a") if args.timing else None
    with ProcessPoolExecutor(max_workers=args.workers, mp_context=mp.get_context("fork"),
                             initializer=_init, initargs=(str(args.tasks), args.script)) as pool:
        for i, sec, err in pool.map(_run, [(i, str(args.out)) for i in todo], chunksize=1):
            rows = tasks[i]["rows"][1] - tasks[i]["rows"][0]
            if err:
                failed += 1
                print(f"task {i} {tasks[i]['key']} FAILED: {err}", flush=True)
            if log:
                log.write(json.dumps({"i": i, "key": tasks[i]["key"], "s": round(sec, 2), "rows": rows,
                                      "error": err}) + "\n")
                log.flush()
    print(f"done {len(todo) - failed} tasks, {failed} failed, {time.time() - t0:.0f} s", flush=True)
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
