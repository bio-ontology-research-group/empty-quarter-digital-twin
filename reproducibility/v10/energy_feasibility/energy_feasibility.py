"""C1: identified feasible sets, with hourly maintenance integration, not draw probabilities.
Reuse the canonical process equations, constants and archived weather. New axes:
maintenance activation energy, active/dormant mix, capture efficiency, DNA purity,
extraction recovery and genomes/cell. Physiological axes are never bootstrapped.
"""
import argparse, itertools, time, resource
from dataclasses import replace
from common import *
import pandas as pd
from scipy.optimize import brentq
from eq_biodt.v03 import weather, energy
from eq_biodt.v03.process import State, simulate

def run_year(index,scenario):
    w=weather.window('year',index); f=w['forcing']
    k,floor,th=scenario
    p=params(k_h2_s=k,k_co_s=k,dry_activity_floor=floor,high_temp_h2_c=th,high_temp_co_c=th+.4)
    t=np.array([v['temp_profile_c'] for v in f])+273.15
    warm=[dict(v,temp_c=v['temp_c']+4,temp_profile_c=[x+4 for x in v['temp_profile_c']]) for v in f]
    if np.min(t)<273.15 or np.max(t+4)>343.15:
        return [],dict(site=w['attributes']['site'],year=w['attributes']['year'],status='temperature_domain_refusal')
    sims=[simulate(State(p.air_dry_water_mm),ff,p) for ff in [f,warm]]
    es=[energy.arm_energy(s,ea_kj_mol=0) for s in sims]
    power=np.array([e['power_w_m2'] for e in es]);mass=es[0]['layer_mass_g_m2']
    def maint(ea,temp): return np.mean(np.exp(ea*1000/energy.R*(1/283.15-1/temp)))
    def balance(ea):return np.log(power[1]/power[0])-np.log(maint(ea,t+4)/maint(ea,t))
    root=brentq(balance,-200,300) if balance(-200)*balance(300)<0 else None
    rows=[]
    for ea,active,dormant,capture in itertools.product([0,20,40,69,90,110],[0,.01,.1,1],[.001,.01,.1],[.1,.25,1]):
        # Natural basal reference at 10 C, with dormant cells having a separate,
        # temperature-insensitive lower maintenance scenario.
        mb=1.9e-17*(active*maint(ea,t)+(1-active)*dormant)
        mw=1.9e-17*(active*maint(ea,t+4)+(1-active)*dormant)
        rows.append(dict(site=w['attributes']['site'],year=w['attributes']['year'],k=k,dry_floor=floor,th=th,
                         ea_kj_mol=ea,active_fraction=active,dormant_basal_ratio=dormant,capture_fraction=capture,
                         power_w_m2=power[0],supportable_cells_g=capture*power[0]/mb/mass,
                         warming_support_ratio=power[1]/power[0]*mb/mw,break_even_ea_kj_mol=root))
    return rows,dict(site=w['attributes']['site'],year=w['attributes']['year'],k=k,dry_floor=floor,th=th,
                      power_ratio=power[1]/power[0],break_even_ea_kj_mol=root,
                      max_water_residual_mm=max(abs(r['water_balance_residual_mm']) for s in sims for r in s['trajectory']))

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--pilot',action='store_true');ap.add_argument('--chunk',type=int,default=0);ap.add_argument('--chunks',type=int,default=16);a=ap.parse_args()
    out=BASE/'results/energy';out.mkdir(parents=True,exist_ok=True);start=time.monotonic()
    # Freeze deterministic envelope, no probability attached to its 27 points.
    scenarios=list(itertools.product([.0001,.001,.01],[.001,.0071,.05],[40,44.7,50]))
    indices=range(weather.count('year'))
    if a.pilot: indices=[0];scenarios=[scenarios[13]]
    else: indices=[i for i in indices if i%a.chunks==a.chunk]
    rows=[];audits=[]
    for index in indices:
        for sc in scenarios:
            rr,au=run_year(index,sc);rows.extend(rr);audits.append(au)
            print(index,sc,len(rows),resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,flush=True)
    name='pilot' if a.pilot else f'chunk_{a.chunk:02}'
    pd.DataFrame(rows).to_csv(out/f'{name}.tsv.gz',sep='\t',index=False)
    sec=time.monotonic()-start
    write_json(out/f'{name}.json',dict(seconds=sec,n_runs=len(audits),audit=audits,
        projected_core_hours=sec/max(1,len(audits))*weather.count('year')*27/3600,
        pass_gate=all(r.get('max_water_residual_mm',0)<1e-8 for r in audits)))

if __name__=='__main__':main()
