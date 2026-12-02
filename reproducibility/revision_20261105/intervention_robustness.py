#!/usr/bin/env python3
"""Structural stress test of existing intervention scenarios, using frozen external fits.
No fit is estimated here. Dry-activity floors are sensitivity assumptions, not calibrated
values; diffusion-only is a limiting competing mechanism. These cases have no weights.
"""
from pathlib import Path
import csv,json,sys,hashlib
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT/'src'))
from eq_biodt.v03 import process
from eq_biodt.v03.questions import QUESTIONS,evaluate
OUT=ROOT/'reviews/revision-20261105';OUT.mkdir(parents=True,exist_ok=True)
fits=json.loads((ROOT/'reviews/v05/external_transfer.json').read_text())['sonoran']['fits']
paramsets={'reference':{}}
for f in fits:
 t=f['tuned'];paramsets['Sonoran_'+f['heldout_campaign']]={'k_h2_s':t['k'],'porosity':t['phi'],'retention_b':t['b'],'psi_entry_mpa':t['entry'],'q10':t['q10']}
selected=[('rain-pattern','rain-schedule','four'),('rain-pattern','rain-schedule','daily'),('mulch-shade','mulch-only',1.),('mulch-shade','shade-only',1.),('mulch-shade','mulch-and-shade',1.),('hotter','warmer-soil-only',4.),('hotter','warmer-climate',4.),('drip-or-flood','irrigation-interval',1.),('drip-or-flood','irrigation-interval',10.),('biochar','biochar-dose',5.),('compaction','offroad-passes',50.),('solar-park','panel-cover',1.)]
original=process.activation;rows=[]
try:
 for mode,floor in [('threshold',0.),('dry_floor_1pct',.01),('dry_floor_5pct',.05),('diffusion_only',1.)]:
  process.activation=lambda psi,p,floor=floor:floor+(1-floor)*original(psi,p)
  for fit,params in paramsets.items():
   for slug,series,x in selected:
    spec=next(l for s in QUESTIONS[slug].series if s.id==series for l in s.levels if l.x==x)
    d=evaluate(spec,params=params);u=d['h2_uptake_umol_m2'];delta=d['h2_uptake_contrast_umol_m2'];base=None if u is None or delta is None else u-delta
    pct=None if not base else 100*delta/base
    rows.append(dict(question=slug,series=series,level=x,activation=mode,parameter_set=fit,baseline_umol_m2=base,intervened_umol_m2=u,change_pct=pct,refusal=d['__refused__']))
finally:process.activation=original
with (OUT/'intervention-structural-sensitivity.tsv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
summary=[]
for slug,series,x in selected:
 r=[v for v in rows if (v['question'],v['series'],v['level'])==(slug,series,x)]
 vals=[v['change_pct'] for v in r if v['change_pct'] is not None]
 summary.append(dict(question=slug,series=series,level=x,cases=len(vals),minimum=min(vals),maximum=max(vals),positive=sum(v>1e-8 for v in vals),negative=sum(v< -1e-8 for v in vals),zero=sum(abs(v)<=1e-8 for v in vals)))
(OUT/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
manifest={'scope':'20 unweighted structural/parameter cases per intervention; scenario replay, not additional external validation','activation_floors':[0,.01,.05,1],'parameter_sets':paramsets,'source_sha256':{n:hashlib.sha256((ROOT/n).read_bytes()).hexdigest() for n in ['reviews/v05/external_transfer.json','src/eq_biodt/v03/process.py','src/eq_biodt/v03/questions.py']}}
(OUT/'provenance.json').write_text(json.dumps(manifest,indent=2)+'\n');print(json.dumps(summary,indent=2))
