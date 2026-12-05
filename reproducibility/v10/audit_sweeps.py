"""Fail on missing, extra, mismatched or truncated raw tasks; record counts and hashes.

Run on a compute node before gathering. The retained manifest identifies every raw
file; raw arrays remain in the documented cluster storage.
"""
from __future__ import annotations
import argparse
from concurrent.futures import ProcessPoolExecutor
import hashlib
import json
from pathlib import Path
import sys
ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / 'src'), str(ROOT)]


def audit_one(item):
    folder, task, expected = item
    name = task['key'].replace('|', '__') + '.json'
    data = (Path(folder) / name).read_bytes()
    doc = json.loads(data)
    for key, value in task.items():
        if doc.get(key) != value:
            raise ValueError(f'{name}: task metadata mismatch: {key}')
    for key, value in expected.items():
        if doc.get(key) != value:
            raise ValueError(f'{name}: input hash mismatch: {key}')
    n = task['rows'][1] - task['rows'][0]
    if len(doc['outputs']) != n:
        raise ValueError(f'{name}: {len(doc["outputs"])} rows, expected {n}')
    return name, n, hashlib.sha256(data).hexdigest()


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--tasks', type=Path, required=True)
    ap.add_argument('--raw', type=Path, required=True)
    ap.add_argument('--weather-tasks', type=Path, required=True)
    ap.add_argument('--raw-weather', type=Path, required=True)
    ap.add_argument('--workers', type=int, default=16)
    args = ap.parse_args()
    from eq_biodt.v03.composition import constants_sha256
    from eq_biodt.v03.uq_inputs import parameter_ranges_sha256
    from eq_biodt.v03.scenario import scenario_ranges_sha256
    from eq_biodt.v03.weather import library_sha256
    hashes = dict(constants_sha256=constants_sha256(), parameter_ranges_sha256=parameter_ranges_sha256(),
                  scenario_ranges_sha256=scenario_ranges_sha256())
    record = {'cluster': 'Shaheen III', 'input_hashes': hashes, 'designs': {}}
    out = ROOT / 'reviews/v10/raw_audit'
    out.mkdir(parents=True, exist_ok=True)
    for kind, taskpath, raw in [('saltelli', args.tasks, args.raw), ('weather', args.weather_tasks, args.raw_weather)]:
        tasks = json.loads(taskpath.read_text())
        names = {t['key'].replace('|', '__') + '.json' for t in tasks}
        actual = {p.name for p in raw.glob('*.json')}
        if names != actual or len(names) != len(tasks):
            raise ValueError(f'{kind}: missing={names-actual}; extra={actual-names}; duplicate={len(tasks)-len(names)}')
        expected = hashes | ({'weather_library_sha256': library_sha256()} if kind == 'weather' else {})
        with ProcessPoolExecutor(args.workers) as pool:
            rows = sorted(pool.map(audit_one, [(str(raw), t, expected) for t in tasks]))
        manifest = 'file\trows\tsha256\n' + ''.join(f'{name}\t{n}\t{sha}\n' for name,n,sha in rows)
        (out / f'{kind}_manifest.tsv').write_text(manifest)
        record[kind] = {'tasks':len(tasks), 'evaluations':sum(r[1] for r in rows), 'raw_storage':str(raw),
                        'tasks_sha256':hashlib.sha256(taskpath.read_bytes()).hexdigest(),
                        'manifest_sha256':hashlib.sha256(manifest.encode()).hexdigest()}
        for task in tasks:
            d = record['designs'].setdefault(task['design'], {'tasks':0,'evaluations':0})
            d['tasks'] += 1
            d['evaluations'] += task['rows'][1] - task['rows'][0]
        print(kind, record[kind], flush=True)
    (out / 'summary.json').write_text(json.dumps(record, indent=2)+'\n')
    path = ROOT / 'reviews/v09/uq/run_record.json'
    old = json.loads(path.read_text())
    history = out / 'historical_run_record.json'
    if not history.exists():
        history.write_text(json.dumps(old, indent=2)+'\n')
    rr = {'evaluations':record['saltelli']['evaluations'], 'tasks':record['saltelli']['tasks'],
          'designs':old['designs'], 'full_run':record,
          'note_evaluations':'Rows audited against all task files, with exact input hashes and row counts. Interval endpoints are separate simulator evaluations within a row.'}
    path.write_text(json.dumps(rr,indent=2)+'\n')

if __name__ == '__main__':
    main()
