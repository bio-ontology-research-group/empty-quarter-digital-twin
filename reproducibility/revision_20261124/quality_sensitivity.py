#!/usr/bin/env python3
"""Carry the chimerism screen of the data descriptor (GUNC pass / flagged / unscored; probable laboratory contaminant)
through the capacity candidates and the community shares. Output: reviews/revision-20261124/quality_sensitivity.json"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[2]; HERE = Path(__file__).resolve().parent; OUT = ROOT/'reviews/revision-20261124'; OUT.mkdir(parents=True, exist_ok=True)
mag = pd.read_csv(ROOT/'data/v03/mag_evidence.tsv', sep='\t').set_index('rep'); fl = pd.read_csv(HERE/'inputs/genome_quality_flags.tsv', sep='\t').set_index('mag')
mag = mag.join(fl[['gunc_status', 'probable_laboratory_contaminant']]); assert mag.gunc_status.notna().all()
S = pd.read_csv(ROOT/'data/v03/sample_evidence.tsv', sep='\t').set_index('sample'); S['site'] = S.site.astype(str)
L = pd.read_csv(ROOT/'data/sources/coverm_rep_abundance_long.tsv.gz', sep='\t', names=['sample', 'rep', 'pct']); L = L[L.rep.isin(mag.index) & L['sample'].isin(S.index)]
CL = {'cbb': 'cbb_all_steps_detected', 'h2': 'h2_carrier_union', 'h2cbb': 'h2_cbb_all_steps', 'h2cbb_hq': 'h2_cbb_quality_90_5', 'co': 'co_form1', 'dual': 'dual_h2_co_cbb_all_steps'}
res = {'status_counts': mag.gunc_status.value_counts().to_dict(), 'candidates': {}, 'shares': {}, 'contrast': {}, 'gates': {}}
for n, c in CL.items():
    m = mag[mag[c].astype(bool)]; res['candidates'][n] = dict(all=int(len(m)), **{k: int(v) for k, v in m.gunc_status.value_counts().items()}, probable_contaminant=int(m.probable_laboratory_contaminant.sum()))
def shares(keep):
    d = L[L.rep.isin(keep)]; tot = d.groupby('sample').pct.sum(); out = pd.DataFrame({'mapped': tot})
    for n in ('cbb', 'h2', 'h2cbb', 'co'): out[n] = 100 * d[d.rep.map(mag[CL[n]].astype(bool))].groupby('sample').pct.sum().reindex(tot.index).fillna(0) / tot
    return out.join(S[['site', 'compartment', 'trip_num']])
def contrast(E, col, a='Deep', b='PlantRoot'):
    v = E.groupby(['site', 'trip_num', 'compartment'])[col].mean().unstack(); d = (v[a] - v[b]).dropna(); rng = np.random.default_rng(3); sites = d.index.get_level_values(0).unique()
    bs = [np.mean(np.concatenate([d.xs(s, level=0).values for s in rng.choice(sites, len(sites))])) for _ in range(5000)]
    return dict(n=int(len(d)), estimate=float(d.mean()), lo=float(np.percentile(bs, 2.5)), hi=float(np.percentile(bs, 97.5)))
sets = {'all': set(mag.index), 'pass_only': set(mag.index[mag.gunc_status == 'pass']), 'pass_or_unscored': set(mag.index[mag.gunc_status != 'flagged']),
        'no_probable_contaminant': set(mag.index[mag.probable_laboratory_contaminant == 0])}
E = {k: shares(v) for k, v in sets.items()}
for k in sets:
    res['shares'][k] = dict(genomes=len(sets[k]), **{f'{c}_median': float(E[k][c].median()) for c in ('mapped', 'cbb', 'h2', 'h2cbb', 'co')})
    res['contrast'][k] = {f'deep_minus_root_{c}': contrast(E[k], c) for c in ('cbb', 'h2', 'h2cbb')} | {'deep_minus_surface_cbb': contrast(E[k], 'cbb', 'Deep', 'Surface')}
    res['gates'][k] = dict(samples=int(len(E[k])), co_closed=int((E[k].co == 0).sum()), h2_closed=int((E[k].h2 == 0).sum()), h2cbb_zero=int((E[k].h2cbb == 0).sum()))
j = E['all'].index.intersection(E['pass_only'].index)
res['agreement_all_vs_pass'] = {c: float(E['all'].loc[j, c].corr(E['pass_only'].loc[j, c], method='spearman')) for c in ('cbb', 'h2', 'h2cbb', 'co')}
(OUT/'quality_sensitivity.json').write_text(json.dumps(res, indent=1) + '\n'); print(json.dumps(res, indent=1))
