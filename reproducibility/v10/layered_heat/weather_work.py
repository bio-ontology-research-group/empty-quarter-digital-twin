"""Independent thermal arms/events and long-record event blocks; bounded node batches."""
from common import *
from weather_analysis import load,ledger
from dataclasses import replace
from eq_biodt.v03 import layered as original,uq_weather as UW
from eq_biodt.v03.scenario import EVAPORATION_FACTOR,scale_evaporation
from reproducibility.v10.layered.sweep import LEVELS,spec_of,seed_of
import layered_heat as LH
import time

def one(task):
 start=time.monotonic();kind,path,arg=task;doc,f,arrays=load(Path(path));site=doc['site'];year=int(doc['response']['daily']['time'][0][:4]);p=params()
 base=dict(kind=kind,site=site,year=year,task=task)
 if kind in ['annual','pilot']:
  th,heat,shift=arg[:3];fine,scale=arg[3:] if len(arg)>3 else (.01,1.);pp=replace(p,high_temp_h2_c=th,high_temp_co_c=th+.4)
  if kind=='pilot':f=f[:14]
  temperatures=[z+shift for x in f for z in x['temp_profile_c']]
  if min(temperatures)<0 or max(temperatures)>70:return dict(**base,refused='Temperature outside 0–70 C process domain',seconds=time.monotonic()-start)
  ff=[dict(x,temp_c=x['temp_c']+shift,temp_profile_c=[v+shift for v in x['temp_profile_c']],bottom_temp_profile_c=[v+shift for v in x['bottom_temp_profile_c']]) for x in f]
  if kind=='pilot':
   a=LH.simulate(.02,f[:2],p,depth_heat=False);b=original.simulate(.02,f[:2],p)
   assert abs(a['summary']['h2_uptake_mol_m2']/b['summary']['h2_uptake_mol_m2']-1)<1e-10
  spin=LH.simulate(pp.air_dry_water_mm/(1000*pp.depth_m),ff[-30:],pp,depth_heat=heat,dz=LH.grid(fine_m=fine),conductivity_scale=scale)
  sim=LH.simulate(spin['final_theta'],ff,pp,depth_heat=heat,initial_heat=spin['final_heat'],dz=spin['dz_m'],conductivity_scale=scale)
  return dict(**base,threshold=th,heat=heat,warming=shift,fine_m=fine,conductivity_scale=scale,seconds=time.monotonic()-start,**ledger(sim,pp))
 rain=np.array([v['water_mm'] for v in f]);ix=np.flatnonzero(rain>=2.34);ix=[int(i) for i in ix if 14<=i and i+14<=len(f)]
 separated=[]
 for i in ix:
  if not separated or i-separated[-1]>=14:separated.append(i)
 if kind=='event':
  event,name,di=arg
  if event>=len(separated[:3]):return dict(**base,rows=[],seconds=time.monotonic()-start)
  pairs=[(separated[event],name,di)]
 else:pairs=[(i,name,di) for i in separated for name in ['four','drizzle','seeding','compaction50','biochar5','air4'] for di in range(8)]
 rows=[]
 for i,name,di in pairs:
  clean=lambda seq:[{k:v for k,v in x.items() if k!='bottom_temp_profile_c'} for x in seq]
  win=dict(kind='event',id=f'{site}:{year}:{i}',forcing=clean(f[i:i+14]),spinup=clean(f[i-14:i]),attributes=dict(site=site,year=year,start_date=doc['response']['daily']['time'][i]))
  spec=spec_of(name);draw=UW.draws('weather',di,di+1,UW.constant_inputs(spec),seed_of(name))[0]
  r=UW.evaluate_draw(spec,draw,win,keep_twin_result=True);result=r.get('__result__')
  rr=dict(date=win['attributes']['start_date'],action=name,draw=di,event_mm=rain[i],rain14_mm=rain[i:i+14].sum(),mean_temp_c=np.mean([v['temp_c'] for v in f[i:i+14]]))
  if r.get('refused') or result is None:
   rows.append(dict(**rr,refused=str(r.get('refused')),structure='mixed'));continue
  b,v=result['baseline'],result['intervened'];rows.append(dict(**rr,structure='mixed',uptake_ratio=v['summary']['h2_uptake_mol_m2']/b['summary']['h2_uptake_mol_m2']))
  if kind=='event':
   pb=type(p)(**b['parameters']);pv=type(p)(**v['parameters'])
   for heat in [False,True]:
    def ff(arm):
     return [dict(x,bottom_temp_profile_c=[z+(4 if name=='air4' and arm is v else 0) for z in f[i+j]['bottom_temp_profile_c']]) for j,x in enumerate(arm['forcing'])]
    spinf=scale_evaporation([dict(x) for x in win['spinup']],float(draw['params'].get(EVAPORATION_FACTOR,1.)))
    spinf=[dict(x,bottom_temp_profile_c=f[i-14+j]['bottom_temp_profile_c']) for j,x in enumerate(spinf)]
    spin=LH.simulate(pb.air_dry_water_mm/(1000*pb.depth_m),spinf,pb,depth_heat=heat)
    lb=LH.simulate(spin['final_theta'],ff(b),pb,dz=spin['dz_m'],initial_heat=spin['final_heat'],depth_heat=heat)
    lv=LH.simulate(spin['final_theta'],ff(v),pv,dz=spin['dz_m'],initial_heat=spin['final_heat'],depth_heat=heat)
    rows.append(dict(**rr,structure='heat' if heat else 'uniform',uptake_ratio=lv['summary']['h2_uptake_mol_m2']/lb['summary']['h2_uptake_mol_m2']))
 return dict(**base,rows=rows,seconds=time.monotonic()-start)
