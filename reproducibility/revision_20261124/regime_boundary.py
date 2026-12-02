#!/usr/bin/env python3
"""Where do the rain-timing and cover contrasts change sign? Continuous sweep of the residual dry-activity floor f
(activation f + (1-f) A(psi)) jointly with the retention exponent b, and sweep of the H2 rate constant at the
reference activation (does the paired percentage change depend on k?). Scenario replay with the released question
definitions; no fit. Outputs: reviews/revision-20261124/regime_boundary.tsv, k_dependence.tsv, regime_summary.json"""
from pathlib import Path
import csv, json, sys
import numpy as np
ROOT = Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT/'src'))
from eq_biodt.v03 import process
from eq_biodt.v03.questions import QUESTIONS, evaluate
OUT = ROOT/'reviews/revision-20261124'; OUT.mkdir(parents=True, exist_ok=True)
SEL = [('rain-pattern', 'rain-schedule', 'four'), ('rain-pattern', 'rain-schedule', 'daily'), ('mulch-shade', 'mulch-only', 1.),
       ('solar-park', 'panel-cover', 1.), ('mulch-shade', 'shade-only', 1.), ('hotter', 'warmer-soil-only', 4.), ('hotter', 'warmer-climate', 4.),
       ('drip-or-flood', 'irrigation-interval', 1.), ('drip-or-flood', 'irrigation-interval', 10.), ('biochar', 'biochar-dose', 5.),
       ('compaction', 'offroad-passes', 50.), ('cloud-seeding', None, None)]
def spec_of(slug, series, x):
    q = QUESTIONS[slug]
    if series is None: return q.headline if hasattr(q, 'headline') else None
    return next(l for s in q.series if s.id == series for l in s.levels if l.x == x)
def pct(spec, params):
    d = evaluate(spec, params=params); u = d['h2_uptake_umol_m2']; delta = d['h2_uptake_contrast_umol_m2']
    if u is None or delta is None or not (u - delta): return None
    return 100 * delta / (u - delta)
orig = process.activation
floors = [0.] + list(np.round(np.logspace(-4, 0, 41), 6)); bs = [2., 3., 4., 5., 6.]
rows = []
try:
    for f in floors:
        process.activation = lambda psi, p, f=f: f + (1 - f) * orig(psi, p)
        for b in bs:
            for slug, series, x in SEL[:4]:
                rows.append(dict(question=slug, series=series, level=x, floor=f, retention_b=b, change_pct=pct(spec_of(slug, series, x), {'retention_b': b})))
finally:
    process.activation = orig
with (OUT/'regime_boundary.tsv').open('w') as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter='\t'); w.writeheader(); w.writerows(rows)
summary = {'boundary_floor': {}, 'k_dependence': {}}
for slug, series, x in SEL[:4]:
    for b in bs:
        r = [(v['floor'], v['change_pct']) for v in rows if (v['question'], v['series'], v['level'], v['retention_b']) == (slug, series, x, b) and v['change_pct'] is not None]
        s0 = np.sign(r[0][1]); cross = None
        for (f1, c1), (f2, c2) in zip(r, r[1:]):
            if np.sign(c2) != s0 and c2 != 0:
                cross = float(f1 + (f2 - f1) * (0 - c1) / (c2 - c1)) if c2 != c1 else float(f2); break
        summary['boundary_floor'][f'{slug}|{series}|{x}|b={b:g}'] = dict(sign_at_zero_floor=float(s0), change_at_zero_floor=r[0][1], change_at_full_floor=r[-1][1], floor_at_sign_change=cross)
krows = []
for k in np.logspace(-4, -2, 9):
    for slug, series, x in SEL[:11]:
        krows.append(dict(question=slug, series=series, level=x, k_h2_s=float(k), change_pct=pct(spec_of(slug, series, x), {'k_h2_s': float(k)})))
with (OUT/'k_dependence.tsv').open('w') as fh:
    w = csv.DictWriter(fh, fieldnames=list(krows[0]), delimiter='\t'); w.writeheader(); w.writerows(krows)
for slug, series, x in SEL[:11]:
    v = [r['change_pct'] for r in krows if (r['question'], r['series'], r['level']) == (slug, series, x) and r['change_pct'] is not None]
    summary['k_dependence'][f'{slug}|{series}|{x}'] = dict(min=min(v), max=max(v), at_low_k=v[0], at_high_k=v[-1], sign_constant=bool(min(v) * max(v) > 0))
(OUT/'regime_summary.json').write_text(json.dumps(summary, indent=1) + '\n'); print(json.dumps(summary, indent=1))
