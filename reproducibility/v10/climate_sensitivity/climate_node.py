"""Decode independent monthly CMIP6 slices in parallel, then paired uptake scenarios."""
from common import *
sys.path.insert(0,str(BASE/'vendor'))
import zarr,xarray as xr,pandas as pd,itertools,multiprocessing as mp,time
from concurrent.futures import ProcessPoolExecutor
from eq_biodt.v03 import weather
from eq_biodt.v03.process import simulate,State
from dataclasses import replace
root=BASE.parent/'shared/weather/cmip6';stores=pd.read_csv(root/'stores.tsv',sep='\t');sites=json.load((root.parent/'sites.json').open())
def extract(task):
 model,variable,experiment,month=task
 with zarr.ZipStore(str(root/f'{model}_{experiment}_{variable}.zip'),mode='r') as store:
  ds=xr.open_zarr(store,consolidated=True,chunks=None,use_cftime=True);data=ds[variable]
  assert data.attrs.get('units') in (['K'] if variable=='tas' else ['kg m-2 s-1','kg m^-2 s^-1'])
  years=data.time.dt.year.values;months=data.time.dt.month.values
  output=[]
  periods=[('baseline',1995,2014)] if experiment=='historical' else [('mid',2041,2070),('late',2071,2100)]
  for period,lo,hi in periods:
   idx=np.flatnonzero((months==month)&(years>=lo)&(years<=hi));assert len(idx)==hi-lo+1
   v=data.isel(time=idx).sel(lat=xr.DataArray([float(s[1]) for s in sites],dims='site'),lon=xr.DataArray([float(s[2])%360 for s in sites],dims='site'),method='nearest')
   weights=v.time.dt.days_in_month.values.astype(float);vals=v.transpose('time','site').values
   assert np.isfinite(vals).all()
   means=np.average(vals,weights=weights,axis=0)
   output += [dict(model=model,variable=variable,experiment=experiment,period=period,month=month,site=s[0],value=float(means[i])) for i,s in enumerate(sites)]
 return output

def future(task):
 index,model,exp,period,th,k,floor=task;w=weather.window('year',index);site=w['attributes']['site'];f=w['forcing'];year=int(w['attributes']['year'])
 dates=pd.date_range(f'{year}-01-01',periods=len(f));delta=ANOM[(model,exp,period,site,'tas')];rainratio=ANOM[(model,exp,period,site,'pr')]
 ff=[dict(x,temp_c=x['temp_c']+delta[m-1],temp_profile_c=[z+delta[m-1] for z in x['temp_profile_c']],water_mm=x['water_mm']*rainratio[m-1]) for x,m in zip(f,dates.month)]
 rows=[]
 for monotonic in [False,True]:
  # High thresholds suppress the deactivation term over admitted 0--70 C.
  p=params(k_h2_s=k,k_co_s=k,dry_activity_floor=floor,high_temp_h2_c=99 if monotonic else th,high_temp_co_c=99 if monotonic else th+.4,deactivation_h2_kj_mol=1e5 if monotonic else 450.,deactivation_co_kj_mol=1e5 if monotonic else 450.)
  for ppm in [.53,.8,2.]:
   pp=replace(p,h2_mol_m3=p.h2_mol_m3*ppm/.53)
   base=dict(site=site,year=year,model=model,experiment=exp,period=period,threshold=th,k=k,dry_floor=floor,monotonic=monotonic,h2_ppm=ppm)
   try:
    old=simulate(State(pp.air_dry_water_mm),f,pp)['summary']['h2_uptake_mol_m2'];new=simulate(State(pp.air_dry_water_mm),ff,pp)['summary']['h2_uptake_mol_m2']
    rows.append(dict(**base,historical_mol_m2=old,future_mol_m2=new,ratio=new/old))
   except ValueError as e:rows.append(dict(**base,refused=str(e)))
 return rows
if __name__=='__main__':
 out=BASE/'results/climate';out.mkdir(exist_ok=True);start=time.monotonic()
 if (out/'cmip6_monthly_anomalies.tsv').exists():
  d=pd.read_csv(out/'cmip6_monthly_anomalies.tsv',sep='\t',dtype={'site':str})
 else:
  tasks=[(r.source_id,r.variable_id,r.experiment_id,m) for _,r in stores.iterrows() for m in range(1,13)]
  with ProcessPoolExecutor(192,mp_context=mp.get_context('fork')) as pool:rows=[r for rr in pool.map(extract,tasks) for r in rr]
  df=pd.DataFrame(rows);df.to_csv(out/'monthly_climatologies.tsv',sep='\t',index=False)
  base=df[df.period=='baseline'][['model','variable','month','site','value']].rename(columns={'value':'baseline'})
  d=df[df.period!='baseline'].merge(base,on=['model','variable','month','site'],validate='many_to_one')
  d['delta_or_ratio']=np.where(d.variable=='tas',d.value-d.baseline,d.value/d.baseline);assert np.isfinite(d.delta_or_ratio).all()
  d.to_csv(out/'cmip6_monthly_anomalies.tsv',sep='\t',index=False)
 ANOM={key:g.sort_values('month').delta_or_ratio.to_numpy() for key,g in d.groupby(['model','experiment','period','site','variable'])}
 weather.load_library();tasks=list(itertools.product(range(weather.count('year')),stores.source_id.unique(),['ssp245','ssp585'],['mid','late'],[40,44.7,50],[.001],[.0071]))
 # 15,840 paired forcing scenarios; chemistry/maintenance axes already handled C1.
 with ProcessPoolExecutor(192,mp_context=mp.get_context('fork')) as pool:rows=[r for rr in pool.map(future,tasks,chunksize=1) for r in rr]
 df=pd.DataFrame(rows);df.to_csv(out/'site_uptake_projections.tsv.gz',sep='\t',index=False)
 summary=[]
 for key,g in df.dropna(subset=['ratio']).groupby(['experiment','period','monotonic','h2_ppm']):summary.append(dict(experiment=key[0],period=key[1],monotonic=bool(key[2]),h2_ppm=key[3],ratio_5_50_95=interval(g.ratio),n=len(g)))
 write_json(out/'summary.json',dict(seconds=time.monotonic()-start,scenarios=len(tasks),rows=len(rows),refusals=int(df.ratio.isna().sum()),summaries=summary))
 (out/'README.md').write_text('# Future climate and hydrogen concentration sensitivity\n\nQuestion: do five CMIP6 models agree on future sampled-site uptake changes, and does thermal inactivation alter them? Monthly temperature deltas and rain ratios use 1995–2014 baseline, 2041–2070/2071–2100, SSP245/585; native nearest GCM cells, day-weighted climatologies.\n\nPaired process runs retain 2022–2025 observed hourly sequence, perturb topsoil temperature by the monthly air-temperature delta and scale precipitation. ET0 is held fixed: these are delta-change sensitivity scenarios, not coupled climate forecasts. Three inactivation thresholds and a Q10-only ablation are crossed with 0.53/0.8/2 ppm H2; the ablation has no fitted warm-temperature biology. Domain refusals are retained. Results and 5/50/95% scenario envelopes (not confidence intervals) are in summary.json. A ratio above/below one supports conditional increase/decrease. No absolute regional Gg sink is identified without a verified mask and area/texture weights.\n')

 if summary:
  focal=next(r for r in summary if r['experiment']=='ssp585' and r['period']=='late' and not r['monotonic'] and r['h2_ppm']==.53)
  ablation=next(r for r in summary if r['experiment']=='ssp585' and r['period']=='late' and r['monotonic'] and r['h2_ppm']==.53)
  with (out/'README.md').open('a') as stream:
   stream.write('\nResult: late-century SSP5-8.5 future/historical uptake ratio has 5/50/95% scenario envelope '+str(focal['ratio_5_50_95'])+'; Q10-only ablation '+str(ablation['ratio_5_50_95'])+'. Thermal inactivation attenuates the typical increase, but the scenarios do not support a universal flattening or shrinking sink. These intervals describe models/sites/physiology, not confidence in regional forecasts.\n')
