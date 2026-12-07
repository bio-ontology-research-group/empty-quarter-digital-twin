"""A4 trace-gas-only active/dormant sensitivity, NOT a reimplementation of Olaitan.
That model consumes organic carbon pools unmeasured in these soils. Here both
growth energy and H2 electron-donor ceilings are enforced; no carbon pool invented.
Daily operator splitting; exact positive two-state switching; daily rate <0.1.
"""
import argparse,itertools,time
from dataclasses import replace
from common import *
import pandas as pd
from eq_biodt.v03 import weather,energy
from eq_biodt.v03.process import State,simulate,activation,water_potential

def run(forcing,p,rate,decay,ea,active0,dynamic,initial=None):
    mass=energy.layer_mass_g_m2(p.porosity,p.depth_m);n0=1e6*mass
    ba=n0*active0;bd=n0-ba;state=State(p.air_dry_water_mm)
    if initial is not None:ba,bd,water=initial;state=State(water)
    nstart=ba+bd;total=0;growth=death=0;max_change=0
    cell_c=1/1.4e14;synthesis=energy.registry()['synthesis_cost_j_mol_c']['value']*cell_c
    for f in forcing:
        pp=replace(p,gamma_h2=ba/n0,gamma_co=ba/n0)
        s=simulate(state,[f],pp);r=s['trajectory'][0];state=State(r['water_mm'])
        e=energy.arm_energy(s,ea_kj_mol=ea);h2=s['summary']['h2_uptake_mol_m2'];total+=h2
        if not dynamic:continue
        available=e['power_w_m2']*.25*86400
        demand=ba*e['mean_maintenance_w_cell']['basal']*86400+bd*1.9e-19*86400
        born=min(max(0,available-demand)/synthesis,h2/4/cell_c)
        # Maintenance shortfall triggers decay; it is not interpreted as measured mortality.
        starvation=max(0,1-available/max(demand,1e-300))
        da=ba*(1-np.exp(-decay*(1+starvation)));dd=bd*(1-np.exp(-decay*.1))
        before=ba+bd;ba+=born-da;bd-=dd;growth+=born;death+=da+dd
        a=activation(water_potential(min(p.porosity,state.water_mm/(1000*p.depth_m)),p),p)
        wake=rate*a;sleep=rate*(1-a);tot=ba+bd
        target=tot*wake/(wake+sleep)
        ba=target+(ba-target)*np.exp(-(wake+sleep));bd=tot-ba
        assert min(ba,bd)>=-1e-6
        max_change=max(max_change,abs((ba+bd-before)/before))
    assert abs((ba+bd)-(nstart+growth-death))<max(1,n0*1e-10)
    return dict(final_state=[float(ba),float(bd),float(state.water_mm)],h2_mol_m2=total,final_cells_g=(ba+bd)/mass,active_cells_g=ba/mass,
                births_cells_g=growth/mass,deaths_cells_g=death/mass,max_daily_fractional_change=max_change)

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--pilot',action='store_true');ap.add_argument('--site',default='1');a=ap.parse_args()
    out=BASE/'results/dynamic';out.mkdir(parents=True,exist_ok=True);start=time.monotonic()
    lib=weather.load_library();ids=[i for i,(s,y) in enumerate(lib['years']) if lib['sites'][int(s)]==a.site]
    scenarios=list(itertools.product([.01,.1],[.00001,.001],[0,69],[.01,.1]))
    if a.pilot:ids=ids[:1];scenarios=scenarios[:1]
    rows=[]
    for idx in ids:
        w=weather.window('year',idx);base=w['forcing'];rain=sum(f['water_mm'] for f in base)
        arms={'natural':base,'distributed':[dict(f,water_mm=rain/len(base)) for f in base],
              'warm4':[dict(f,temp_c=f['temp_c']+4,temp_profile_c=[x+4 for x in f['temp_profile_c']]) for f in base]}
        for rate,decay,ea,active in scenarios:
            for name,forcing in arms.items():
                for dynamic in [False,True]:
                    result=run(forcing,params(),rate,decay,ea,active,dynamic)
                    rows.append(dict(site=a.site,year=w['attributes']['year'],switch_rate_day=rate,decay_day=decay,
                                     ea_kj_mol=ea,initial_active_fraction=active,arm=name,dynamic=dynamic,**result))
    label='pilot' if a.pilot else 'site_'+a.site
    pd.DataFrame(rows).to_csv(out/f'{label}.tsv',sep='\t',index=False)
    seconds=time.monotonic()-start
    write_json(out/f'{label}.json',dict(seconds=seconds,pass_gate=max(r['max_daily_fractional_change'] for r in rows)<.2,
        maximum_daily_fractional_change=max(r['max_daily_fractional_change'] for r in rows),
        projected_core_hours_three_sites=seconds/max(1,len(rows))*3*4*16*3*2/3600,
        scope='3 sentinel sites, all 4 archived years; no fitted dynamics or probabilities'))

if __name__=='__main__':main()
