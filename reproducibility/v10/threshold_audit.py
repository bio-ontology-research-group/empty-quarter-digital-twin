"""Independent checks of the review against raw rows; run only in a batch allocation."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from eq_biodt.v03.weather import load_library
from eq_biodt.v03.validation import storm_date_split, episode_cv_splits
import argparse
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--runs', type=Path, required=True)
args=parser.parse_args()
R=Path(__file__).resolve().parents[2]
raw=args.runs / 'weather'
lib=load_library()
dates=lib['dates'][lib['event'][:,1]]
unique=sorted(set(dates))
group={}; g=0; prev=None
for day in unique:
    if prev is not None and (day-prev).astype(int)>14:g+=1
    group[day]=g;prev=day
rowgroups=np.array([group[d] for d in dates])
temps=np.array([lib['soil'][s,t:t+14].mean() for s,t in lib['event']])
rain=np.array([np.rint(lib['rain'][s,t:t+14]*100).astype(int).sum()/100 for s,t in lib['event']])
means={int(g):float(temps[rowgroups==g].mean()) for g in np.unique(rowgroups)}
cool=sorted(means,key=means.get)[:3]

def fit_margin(x,y):
    # Directly score every unique threshold via sorted cumulative class counts.
    values,inverse=np.unique(x,return_inverse=True)
    pos=np.bincount(inverse,weights=y,minlength=len(values)); total=np.bincount(inverse,minlength=len(values))
    above=np.cumsum(total-pos)+(pos.sum()-np.cumsum(pos))
    below=len(y)-above
    best=max(above.max(),below.max())
    i=np.flatnonzero(above==best)
    if len(i):return float(values[i[0]]),float(best/len(y)), 'above'
    return float(values[np.flatnonzero(below==best)[0]]),float(best/len(y)), 'below'

out={'episode_mean_temperatures':means,'cool_episodes':cool,'windows':len(dates),'wet_windows_gt_32_8':int((rain>32.8).sum()),'july_wet_windows_gt_32_8':int(((rain>32.8)&(rowgroups==1)).sum()),'near_rain_threshold':[(int(i),float(rain[i])) for i in np.flatnonzero(abs(rain-32.8)<.001)], 'thermal':{}}
summary=json.loads((R/'reviews/v09/conditions.json').read_text())
for key,stem,level in [('WarmAir','hotter__warmer-climate',3),('WarmSoil','hotter__warmer-soil-only',4)]:
    d=pd.read_parquet(raw/f'{stem}__{level}.parquet');d=d[~d.refused]
    y=(d.h2_uptake_change_pct.to_numpy()>0);x=(d.in_high_temp_h2_c-d.window_mean_soil_temp_c).to_numpy()
    groups=rowgroups[d.window_index.to_numpy(dtype=int)]
    tr,split=storm_date_split(d.window_index.to_numpy())
    fits={}
    for tag,mask in [('primary',tr),('primary_plus_cool',tr|np.isin(groups,cool)),('all_episodes',np.ones(len(y),bool))]:
        fits[tag]=fit_margin(x[mask],y[mask])
    fits['primary_plus_each_test_episode'] = {str(g):fit_margin(x[tr | (groups==g)],y[tr | (groups==g)]) for g in split['test_episodes']}
    candidates=[fits['primary'][0],fits['all_episodes'][0]]
    fits['candidate_accuracies_by_episode'] = {str(g):{'n':int((groups==g).sum()), 'primary_threshold_accuracy':float(np.mean((x[groups==g]>candidates[0])==y[groups==g])), 'pooled_threshold_accuracy':float(np.mean((x[groups==g]>candidates[1])==y[groups==g]))} for g in np.unique(groups)}
    cv=[]
    for (fit,hold,test),stored in zip(episode_cv_splits(d.window_index.to_numpy()),summary['questions'][key]['episode_cv']):
        threshold,acc,side=fit_margin(x[fit],y[fit]);pred=x[hold]>threshold if side=='above' else x[hold]<=threshold
        baseline=float(np.mean(y[hold]==(y[fit].mean()>=.5)))
        assert abs(threshold-stored['threshold'])<1e-10
        assert abs(baseline-stored['majority_accuracy_test'])<1e-12
        cv.append({'threshold':threshold,'accuracy':float(np.mean(pred==y[hold])),'baseline':baseline,'test_episodes':test})
    assert abs(fits['primary'][0]-summary['questions'][key]['first']['threshold'])<1e-10
    out['thermal'][key]={'fits':fits,'folds':cv,'training_episodes':split['training_episodes']}
(R/'reviews/v10/threshold_audit.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
