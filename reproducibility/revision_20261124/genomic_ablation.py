#!/usr/bin/env python3
"""What the genome evidence changes in the scenario outputs. For every mapped sample: 14-day H2 and CO uptake on the
baseline and the percentage change for two headline contrasts (rain in four events; full mulch) under the three
community couplings (reference gamma = 1; deductive gate; proportional to carrier share).
Output: reviews/revision-20261124/genomic_ablation.json"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT/'src'))
from eq_biodt.v03.questions import QUESTIONS, evaluate
OUT = ROOT/'reviews/revision-20261124'
S = pd.read_csv(ROOT/'data/v03/sample_evidence.tsv', sep='\t').set_index('sample'); mag = pd.read_csv(ROOT/'data/v03/mag_evidence.tsv', sep='\t').set_index('rep')
L = pd.read_csv(ROOT/'data/sources/coverm_rep_abundance_long.tsv.gz', sep='\t', names=['sample', 'rep', 'pct']); L = L[L.rep.isin(mag.index) & L['sample'].isin(S.index)]
tot = L.groupby('sample').pct.sum(); q = pd.DataFrame({g: L[L.rep.map(mag[c].astype(bool))].groupby('sample').pct.sum().reindex(tot.index).fillna(0) / tot for g, c in (('h2', 'h2_carrier_union'), ('co', 'co_form1'))})
def spec(slug, series, x): return next(l for s in QUESTIONS[slug].series if s.id == series for l in s.levels if l.x == x)
SP = {'rain_four': spec('rain-pattern', 'rain-schedule', 'four'), 'mulch_full': spec('mulch-shade', 'mulch-only', 1.)}
def run(gh, gc):
    out = {}
    for n, sp in SP.items():
        d = evaluate(sp, params={'k_h2_s': 0.001 * gh, 'k_co_s': 0.001 * gc}); u, dl = d['h2_uptake_umol_m2'], d['h2_uptake_contrast_umol_m2']
        base = u - dl; out[n + '_pct'] = 100 * dl / base if base else np.nan; out['base_h2'] = base
    return out
ref = run(1., 1.); rows = []
grid = np.unique(np.round(np.concatenate([[1e-3], np.logspace(-2, 1, 61)]), 4)); table = {g: run(g, 1.) for g in grid}   # interpolate in gamma
gam = (q.h2 / q.h2.median()).clip(lower=grid[0], upper=grid[-1])
def interp(key): return np.interp(np.log(gam.values), np.log(grid), [table[g][key] for g in grid])
P = pd.DataFrame({k: interp(k) for k in ('base_h2', 'rain_four_pct', 'mulch_full_pct')}, index=q.index).join(S[['compartment']])
res = {'samples': int(len(q)), 'reference': ref, 'gate': dict(h2_closed=int((q.h2 == 0).sum()), co_closed=int((q.co == 0).sum()), h2_outputs_identical_to_reference=bool((q.h2 > 0).all())),
       'proportional': {k: dict(min=float(P[k].min()), p5=float(P[k].quantile(.05)), median=float(P[k].median()), p95=float(P[k].quantile(.95)), max=float(P[k].max())) for k in ('base_h2', 'rain_four_pct', 'mulch_full_pct')},
       'proportional_sign_changes': {k: int((np.sign(P[k]) != np.sign(ref[k])).sum()) for k in ('rain_four_pct', 'mulch_full_pct')},
       'proportional_by_compartment_median_base_h2': P.groupby('compartment').base_h2.median().to_dict(), 'gamma_h2_range': [float(gam.min()), float(gam.max())]}
(OUT/'genomic_ablation.json').write_text(json.dumps(res, indent=1) + '\n'); print(json.dumps(res, indent=1))
