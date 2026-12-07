from common import *
import pandas as pd
out=BASE/'results/energy'
paths=sorted(out.glob('year_*.tsv.gz'))
assert len(paths)==264, 'incomplete site-year set'
df=pd.concat([pd.read_csv(p,sep='\t',dtype={'site':str}) for p in paths],ignore_index=True)
keys=['site','ea_kj_mol','active_fraction','dormant_basal_ratio','capture_fraction']
bounds=df.groupby(keys).agg(support_min=('supportable_cells_g','min'),support_max=('supportable_cells_g','max'),
                           warming_min=('warming_support_ratio','min'),warming_max=('warming_support_ratio','max')).reset_index()
bounds.to_csv(out/'physiology_envelopes.tsv.gz',sep='\t',index=False)
dna=pd.read_csv(PKG/'data/external/biomass/sample_density.tsv',sep='\t',dtype={'site':str})
joined=dna.merge(bounds,on='site',validate='many_to_many')
for purity in [.1,.5,1.]:
 for recovery in [.1,.5,1.]:
  for copies in [1,4]:
   # living fraction maximum before truncation at 1; retain >1 to expose margin.
   lo=joined.support_min*recovery*copies/(joined.genomes_g*purity)
   hi=joined.support_max*recovery*copies/(joined.genomes_g*purity)
   if purity==1 and recovery==1 and copies==1:
    joined['max_living_fraction_lower_envelope']=lo
    joined['max_living_fraction_upper_envelope']=hi
joined.to_csv(out/'specimen_feasibility_reference.tsv.gz',sep='\t',index=False)
# Arbitrary axes are explicit: multiply these limits by recovery*copies/purity.
by_site=df.groupby('site').warming_support_ratio.agg(['min','max'])
roots=df[['site','year','k','dry_floor','th','break_even_ea_kj_mol']].drop_duplicates()
roots.to_csv(out/'warming_break_even.tsv',sep='\t',index=False)
reference=roots[(roots.k==.001)&(roots.dry_floor==.0071)&(roots.th==44.7)].groupby('site').break_even_ea_kj_mol.median().dropna()
rng=np.random.default_rng(20261205)
ci=np.quantile(np.median(rng.choice(reference.to_numpy(),(4000,len(reference)),replace=True),axis=1),[.025,.975])
rep=dict(n_specimens=len(dna),n_sites=len(by_site),n_site_year_process_runs=len(roots),
         sites_with_both_warming_signs=int(((by_site['min']<1)&(by_site['max']>1)).sum()),
         reference_break_even_ea_median_kj_mol=float(reference.median()),reference_break_even_site_bootstrap_ci95_kj_mol=ci.tolist(),
         scenario_break_even_range_kj_mol=[float(roots.break_even_ea_kj_mol.min()),float(roots.break_even_ea_kj_mol.max())],
         inference='No finite living abundance is identified without bounds on recovery, DNA purity, genome copies/cell and living fraction. Scenario frequencies are not probabilities.',
         reference='Basal 1.9e-17 W/cell at 10 C; chemical power multiplied by explicit capture fraction; mean 4-year forcing, fixed community. No in-situ flux validation.')
write_json(out/'summary.json',rep)
(out/'README.md').write_text('# Energy-feasibility boundaries\n\nQuestion: do trace gases necessarily fail to support the DNA-associated population, and does warming necessarily reduce support?\n\nData: 436 positive-DNA mapped specimens and existing 66-site, 2022–2025 hourly weather; original process and Gibbs-energy equations reused. Method: 27 uptake scenarios, +4 C paired forcing; hourly Arrhenius integrals and active/dormant mixtures. DNA axes are kept separate from site uncertainty.\n\n'+
 f'Result: reference break-even maintenance activation energy {reference.median():.2f} kJ/mol (95% site-bootstrap interval {ci[0]:.2f}–{ci[1]:.2f}); {rep["sites_with_both_warming_signs"]} of {len(by_site)} sites admit both warming signs across the stated scenario set.\n\n'+
 'This refutes a universal warming penalty across these admissible physiological alternatives; it does not refute the narrower 69–110 kJ/mol maintenance scenario. A universal living-population shortfall remains unidentified because living fraction can approach zero. Feasible limits are in specimen_feasibility_reference.tsv.gz; multiply both bounds by extraction_recovery × genome_copies_per_cell / microbial_DNA_fraction. The reference table assumes all three equal one. No parameter-draw proportions are probabilities.\n')
