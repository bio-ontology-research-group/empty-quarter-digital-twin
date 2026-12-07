from common import *
from dynamic_biomass import run
from weather_analysis import load
from scipy.stats import qmc
from concurrent.futures import ProcessPoolExecutor
import multiprocessing as mp,itertools,pandas as pd
label=sys.argv[1];years=list(range(2022,2026) if label=='fouryear' else range(1985,2026));root=BASE.parent/'shared/weather'
if label=='fouryear':
 from eq_biodt.v03 import weather
 lib=weather.load_library();forcing={s:{} for s in ['1','30','60']}
 for idx in range(weather.count('year')):
  w=weather.window('year',idx);site=str(w['attributes']['site'])
  if site in forcing:forcing[site][int(w['attributes']['year'])]=w['forcing']
else:forcing={s:{y:load(root/f'site_{s}_{y}.json.gz')[1] for y in years} for s in ['1','30','60']}
u=qmc.Sobol(4,scramble=True,seed=20261205).random_base2(6)
scenarios=[(10**(-3+3*x[0]),10**(-6+4*x[1]),110*x[2],10**(-3+2.7*x[3])) for x in u]
def one(task):
 site,idx=task;rate,decay,ea,active=scenarios[idx];rows=[]
 for arm,dynamic in itertools.product(['natural','distributed','warm4'],[False,True]):
  state=None
  for year in years:
   f=forcing[site][year];rain=sum(x['water_mm'] for x in f)
   ff=[{k:v for k,v in x.items() if k!='bottom_temp_profile_c'} for x in f]
   if arm=='distributed':ff=[dict(x,water_mm=rain/len(f)) for x in ff]
   if arm=='warm4':ff=[dict(x,temp_c=x['temp_c']+4,temp_profile_c=[z+4 for z in x['temp_profile_c']]) for x in ff]
   try:r=run(ff,params(),rate,decay,ea,active,dynamic,initial=state)
   except ValueError as e:
    rows.append(dict(site=site,scenario=idx,year=year,arm=arm,dynamic=dynamic,refused=str(e)));break
   state=r.pop('final_state');rows.append(dict(site=site,scenario=idx,year=year,arm=arm,dynamic=dynamic,**r))
 return rows
with ProcessPoolExecutor(192,mp_context=mp.get_context('fork')) as pool:rows=[r for rr in pool.map(one,itertools.product(forcing,range(64))) for r in rr]
out=BASE/'results/dynamic';pd.DataFrame(rows).to_csv(out/f'continuous_{label}.tsv.gz',sep='\t',index=False)
write_json(out/f'continuous_{label}.json',dict(years=years,sites=list(forcing),scenarios=64,rows=len(rows),refusals=sum('refused' in r for r in rows),scenario_parameters=scenarios,interpretation='Sobol space filling sensitivity; not a posterior; carry water and both biomass pools across year boundaries'))

if label=="fouryear":
 write_json(out/"continuous_fouryear_source.json",dict(source="Existing archived package weather 2022–2025; preserves comparability with completed annual scenarios; not explicit new ERA5/ERA5-Land pairing"))
