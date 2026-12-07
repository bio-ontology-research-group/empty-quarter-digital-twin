"""A1/A2 per-site-year consumer; no network on compute nodes.
Annual heat ledgers plus all eleven canonical interventions on real rain windows.
Long-record decisions use the canonical mixed model and retain refused runs.
"""
import argparse,gzip,time
from dataclasses import replace
from common import *
import pandas as pd
import layered_heat as LH
from eq_biodt.v03 import layered as original
from eq_biodt.v03 import uq_weather as UW
from reproducibility.v10.layered.sweep import LEVELS,spec_of,seed_of

def load(path):
    doc=json.load(gzip.open(path));r=doc['response'];h=r['hourly']
    atm=json.load(gzip.open(path.with_name(path.name.replace('.json.gz','.atmosphere.json.gz'))))['response']
    d=atm['daily'];n=len(d['time']);assert r['daily']['time']==d['time']
    doc['response']['daily']=d
    assert len(h['time'])==24*n
    keys=['soil_temperature_0_to_7cm','soil_temperature_7_to_28cm','soil_temperature_100_to_255cm']
    arrays={k:np.asarray(h[k],float).reshape(n,24) for k in keys}
    assert all(np.isfinite(v).all() for v in arrays.values())
    f=[dict(water_mm=float(d['precipitation_sum'][i]),evaporation_mm=float(d['et0_fao_evapotranspiration'][i]),
            temp_c=float(arrays[keys[0]][i].mean()),temp_profile_c=arrays[keys[0]][i].tolist(),
            bottom_temp_profile_c=arrays[keys[2]][i].tolist()) for i in range(n)]
    return doc,f,arrays

def ledger(sim,p):
    dz=np.asarray(sim['dz_m']);z=np.cumsum(dz)-dz/2
    ee=np.array(sim['layer_captured_energy_j_m2']);mm=np.array(sim['layer_maintenance_j_cell']);h2=np.array(sim['layer_h2_mol_m2'])
    nstar=ee/mm;mass=(1-p.porosity)*2.65e6*dz
    surface=z<.05;sub=(z>=.05)&(z<.15);deep=z>=.15
    ns=nstar[surface].sum()/mass[surface].sum();nb=nstar[sub].sum()/mass[sub].sum()
    return dict(h2_mol_m2=h2.sum(),surface_uptake_fraction=h2[surface].sum()/h2.sum(),surface_nstar_cells_g=ns,
                subsurface_nstar_cells_g=nb,deep_nstar_cells_g=nstar[deep].sum()/mass[deep].sum(),refuge_ratio=nb/ns,depth_midpoints_m=z.tolist(),depth_nstar_cells_g=(nstar/mass).tolist())

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--file',required=True,type=Path);ap.add_argument('--pilot',action='store_true');a=ap.parse_args()
    start=time.monotonic();doc,f,arrays=load(a.file);site=str(doc['site']);year=int(doc['response']['daily']['time'][0][:4])
    key=f'{site}_{year}';out=BASE/'results/weather';out.mkdir(parents=True,exist_ok=True)
    assert json.load((BASE/'results/heat/gate.json').open())['pass_gate']
    rows=[];annual=[];refusals=[];p=params()
    # Numerical invariance: heat-disabled extension must equal the original.
    check=LH.simulate(.02,f[:2],p,depth_heat=False);ref=original.simulate(.02,f[:2],p)
    err=abs(check['summary']['h2_uptake_mol_m2']/ref['summary']['h2_uptake_mol_m2']-1)
    assert err<1e-10
    if year>=2022:
        thresholds=[44.7] if a.pilot else [40,44.7,50]
        for th in thresholds:
            pp=replace(p,high_temp_h2_c=th,high_temp_co_c=th+.4)
            for heat in [False,True]:
                for shift in [0,4]:
                    ff=[dict(x,temp_c=x['temp_c']+shift,temp_profile_c=[v+shift for v in x['temp_profile_c']],
                             bottom_temp_profile_c=[v+shift for v in x['bottom_temp_profile_c']]) for x in f]
                    spin=LH.simulate(pp.air_dry_water_mm/(1000*pp.depth_m),ff[-30:],pp,depth_heat=heat)
                    sim=LH.simulate(spin['final_theta'],ff,pp,depth_heat=heat,initial_heat=spin['final_heat'])
                    annual.append(dict(site=site,year=year,th=th,depth_heat=heat,warming_c=shift,**ledger(sim,pp)))
    rain=np.array([v['water_mm'] for v in f]);candidates=np.flatnonzero(rain>=2.34)
    candidates=candidates[(candidates>=14)&(candidates+14<=len(f))]
    # All available episodes retained for mixed-model long-record tests. A1
    # layered intervention pilot uses at most three separated episode starts/year.
    heat_events=[]
    for i in candidates:
        if not heat_events or i-heat_events[-1]>=14:heat_events.append(int(i))
    heat_events=heat_events[:1 if a.pilot else 3]
    if a.pilot:candidates=candidates[:1]
    for i in candidates:
        win=dict(kind='event',id=f'{site}:{doc["response"]["daily"]["time"][i]}',forcing=f[i:i+14],spinup=f[i-14:i],
                 attributes=dict(site=site,year=year,start_date=doc['response']['daily']['time'][i]))
        for name in LEVELS:
            if year<2022 and name not in ['four','drizzle','seeding','compaction50','biochar5','air4']:continue
            spec=spec_of(name)
            for draw in UW.draws('weather',0,1 if a.pilot else 8,UW.constant_inputs(spec),seed_of(name)):
                # Inject the new weather; retain canonical parameter/constant streams.
                r=UW.evaluate_draw(spec,draw,win,keep_twin_result=True)
                base=dict(site=site,year=year,date=win['attributes']['start_date'],action=name,draw=draw['draw'],
                          event_mm=rain[i],rain14_mm=rain[i:i+14].sum(),mean_temp_c=np.mean([v['temp_c'] for v in f[i:i+14]]))
                result=r.get('__result__')
                if r.get('refused') or result is None:
                    refusals.append(dict(**base,reason=str(r.get('refused'))));continue
                b,v=result['baseline'],result['intervened']
                row=dict(**base,structure='mixed',uptake_ratio=v['summary']['h2_uptake_mol_m2']/b['summary']['h2_uptake_mol_m2'])
                rows.append(row)
                if year>=2022 and int(i) in heat_events and draw['draw']<2:
                    for heat in [False,True]:
                        pb=type(p)(**b['parameters']);pv=type(p)(**v['parameters'])
                        def forcing(arm):
                            ff=[]
                            for j,x in enumerate(arm['forcing']):
                                # Direct surface modifications do not instantly alter the deep boundary.
                                y=dict(x,bottom_temp_profile_c=f[i+j]['bottom_temp_profile_c'])
                                if name=='air4' and arm is v:y['bottom_temp_profile_c']=[z+4 for z in y['bottom_temp_profile_c']]
                                ff.append(y)
                            return ff
                        spin=LH.simulate(pb.air_dry_water_mm/(1000*pb.depth_m),win['spinup'],pb,depth_heat=heat)
                        lb=LH.simulate(spin['final_theta'],forcing(b),pb,dz=spin['dz_m'],initial_heat=spin['final_heat'],depth_heat=heat)
                        lv=LH.simulate(spin['final_theta'],forcing(v),pv,dz=spin['dz_m'],initial_heat=spin['final_heat'],depth_heat=heat)
                        rows.append(dict(**base,structure='layered_heat' if heat else 'layered_uniform',
                                         uptake_ratio=lv['summary']['h2_uptake_mol_m2']/lb['summary']['h2_uptake_mol_m2']))
    label='pilot' if a.pilot else key
    pd.DataFrame(annual).to_csv(out/f'{label}_annual.tsv',sep='\t',index=False)
    pd.DataFrame(rows).to_csv(out/f'{label}_events.tsv.gz',sep='\t',index=False)
    seconds=time.monotonic()-start
    write_json(out/f'{label}.json',dict(site=site,year=year,seconds=seconds,pass_gate=err<1e-10,
             uniform_reproduction_relative_error=err,refusals=refusals,n_events=len(candidates),n_rows=len(rows),
             estimated_full_siteyear_seconds=seconds*6 if a.pilot else seconds))

if __name__=='__main__':main()
