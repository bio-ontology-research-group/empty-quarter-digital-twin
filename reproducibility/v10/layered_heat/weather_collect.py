"""Collect completed batches; synoptic episode/decade holdouts, never site-day pseudo-replicates."""
from common import *
import pandas as pd,gzip
from scipy.stats import spearmanr
out=BASE/'results/weather';annual=[];events=[];errors=[];refusals=[]
for p in sorted(out.glob('batch-*.jsonl.gz')):
 for line in gzip.open(p,'rt'):
  r=json.loads(line)
  if 'error' in r:errors.append(r);continue
  if 'refused' in r:refusals.append(r);continue
  if r['kind']=='annual':annual.append({k:v for k,v in r.items() if k!='task'})
  for v in r.get('rows',[]):events.append(dict(site=r['site'],year=r['year'],**v))
a=pd.DataFrame(annual);e=pd.DataFrame(events);rep=dict(completed_batches=len(list(out.glob('batch-*.summary.json'))),errors=len(errors),scientific_refusals=len(refusals))
if len(a):
 a.to_csv(out/'annual_depth.tsv.gz',sep='\t',index=False)
 for heat,g in a.groupby('heat'):
  rep['heat_'+str(heat)]=dict(n=len(g),refuge_ratio_5_50_95=interval(g.refuge_ratio),surface_uptake_share_5_50_95=interval(g.surface_uptake_fraction),fraction_refuge_above_one=float((g.refuge_ratio>1).mean()))
if len(e):
 e.to_csv(out/'interventions.tsv.gz',sep='\t',index=False)
 valid=e.dropna(subset=['uptake_ratio']).copy();valid['date']=pd.to_datetime(valid.date)
 # Merge close dates across sites into a single conservative synoptic event.
 dates=sorted(valid.date.unique());mapping={};group=-1;previous=None
 for date in dates:
  if previous is None or (pd.Timestamp(date)-pd.Timestamp(previous)).days>14:group+=1
  mapping[date]=group;previous=date
 valid['episode']=valid.date.map(mapping);valid['decade']=(valid.year//10)*10
 cv=[]
 # Fixed training-only decision stump. Majority across scenario draws defines a
 # conditional simulated sign; it does not become an observed response label.
 for name,g in valid[valid.structure=='mixed'].groupby('action'):
  g=g.groupby(['episode','decade','date'],as_index=False).agg(ratio=('uptake_ratio','median'),rain=('rain14_mm','median'),temp=('mean_temp_c','median'))
  g['y']=g.ratio>1
  for exclude in [False,True]:
   z=g[~(((g.date.dt.year==2022)&(g.date.dt.month==7))|((g.date.dt.year==2018)&(g.date.dt.month==5)))] if exclude else g
   for scheme in ['episode4','decade']:
    labels=z.episode%4 if scheme=='episode4' else z.decade
    for fold in sorted(labels.unique()):
     tr=z[labels!=fold];te=z[labels==fold]
     if len(tr)<10 or len(te)<3:continue
     maj=tr.y.mean()>=.5;best=(float((tr.y==maj).mean()),None,0,False)
     for feature in ['rain','temp']:
      for cut in np.quantile(tr[feature],np.linspace(.1,.9,9)):
       for sign in [False,True]:
        pred=(tr[feature]>cut)==sign;acc=float((pred==tr.y).mean())
        if acc>best[0]:best=(acc,feature,float(cut),sign)
     pred=np.repeat(maj,len(te)) if best[1] is None else (te[best[1]]>best[2])==best[3]
     cv.append(dict(action=name,scheme=scheme,fold=int(fold),exclude_extremes=exclude,n_training=len(tr),n_test=len(te),accuracy=float(np.mean(pred==te.y)),majority_accuracy=float(np.mean(te.y==maj)),feature=best[1],cut=best[2]))
 pd.DataFrame(cv).to_csv(out/'episode_decade_cv.tsv',sep='\t',index=False)
 rep.update(episodes=int(valid.episode.nunique()),years=int(valid.year.nunique()),cv_folds=len(cv))
write_json(out/'summary.json',rep);write_json(out/'errors.json',errors);write_json(out/'refusals.json',refusals)
(out/'README.md').write_text('# Thermal refuge and long-record interventions\n\nQuestion: does depth-resolved heat create a refuge, and do intervention directions transfer across rain episodes/decades? Data: explicit ERA5-Land soil temperatures with separate ERA5 rain/ET0. All 11 canonical actions are tested on up to three separated events per site-year in 2022–2025; six rain/management actions use every separated 14-day event in 1985–2025.\n\nMethod: exact gas-layer loss, Crank–Nicolson heat and hourly maintenance. Thermal assumptions are scenario brackets, not fitted quartz measurements. Conditional simulated sign labels use training-only decision stumps and whole synoptic-event/decade holdouts; no independent uptake validation is claimed. July 2022 and May 2018 exclusion is reported separately.\n\nCurrent results (5/50/95% values are scenario envelopes, not confidence intervals): '+json.dumps(rep)+'\n\nHypothesis support remains provisional until all expected batches finish. A refuge ratio above 1 supports the conditional energetic refuge; uptake share above 0.8 in the top 5 cm challenges a broad subsurface uptake explanation. No regional absolute sink is inferred from sampled-site forcing. Errors/refusals remain explicit.\n')
