from common import *
import pandas as pd
label=sys.argv[1];out=BASE/'results/dynamic';df=pd.read_csv(out/f'continuous_{label}.tsv.gz',sep='\t');expected=4 if label=='fouryear' else 41
valid=df.dropna(subset=['h2_mol_m2']);g=valid.groupby(['site','scenario','arm','dynamic']).agg(h2=('h2_mol_m2','sum'),years=('year','nunique'));g=g[g.years==expected]
p=g.h2.unstack('arm').dropna();p['warm_ratio']=p.warm4/p.natural;p['distributed_ratio']=p.distributed/p.natural
p.reset_index().to_csv(out/f'continuous_{label}_effects.tsv',sep='\t',index=False)
rep={str(d):{c:interval(v[c]) for c in ['warm_ratio','distributed_ratio']} for d,v in p.reset_index().groupby('dynamic')}
write_json(out/f'continuous_{label}_summary.json',dict(complete_trajectories=len(p),years=expected,scenario_envelopes=rep))
(out/f'README_continuous_{label}.md').write_text('# Continuous active/dormant trajectories\n\nQuestion: does carrying both biomass pools and soil water between years change management directions? '+str(expected)+' years at three sentinel sites, 64 Sobol space-filling physiological scenarios. The four-year experiment reuses archived package forcing; the long experiment uses new explicit ERA5/ERA5-Land forcing. Static controls share initial active biomass.\n\nRatios of total uptake over complete trajectories; 1 is no change; 5/50/95% values describe the scenario set, not a posterior or confidence interval:\n\n'+json.dumps(rep)+'\n\nA distributed/natural ratio below 1 supports a conditional pulsed-rain advantage; warming ratios above/below 1 support conditional benefit/penalty. Domain-refused incomplete trajectories are excluded from ratios and remain in the raw table. These uncalibrated dynamics are not measured turnover or a replication of the Olaitan organic-carbon model.\n')
