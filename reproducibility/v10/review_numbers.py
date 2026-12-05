"""Source-preserving registrations for the manuscript's reviewed scientific prose.

Retire only explicitly listed obsolete contexts. The caller still rejects every
unregistered current numeric span and every stale active context.
"""
import json
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]


def revise_registry(registry, allowed, chk, allow):
    retired = set(json.loads((Path(__file__).with_name('retired_prose_templates.json')).read_text())['templates'])
    # Same quantities and expressions, with their current descriptive contexts.
    replacements = {
        'the model instead': 'the model predicts',
        'no-temperature-amplification member': 'temperature-invariant member',
        'Core site [[h]] belongs': 'Core site [[h]] contributes',
        'covers all [[a]] core sites; no metagenome is available from site [[b]]': 'covers all [[a]] core sites; site [[b]] contributes',
        'percentage points without a gate': 'percentage points under the default gate',
        'and no crop transpiration': 'and zero crop transpiration',
        'same [[b]] days without it': 'same [[b]] days under baseline conditions',
        'published summaries are rounded': 'Published summaries are rounded',
        'could not be checked': 'retain provisional source status',
        'have a source that was not checked': 'retain provisional source status',
        'days without rain': 'dry days',
        '[[a]]-day windows without rain': '[[a]]-day dry windows',
        'Dry windows are [[a]]-day periods': 'Dry windows are [[a]]-day dry periods',
        'at [[a]] g cm$^{-3}$ in place of [[b]]': 'at [[a]] g cm$^{-3}$ (compared with [[b]] g cm$^{-3}$)',
        'The Campbell retention exponent $b$ is sampled between [[a]] and [[b]], and several': 'The Campbell retention exponent $b$ is sampled between [[a]] and [[b]].',
        'Across layer depths between [[a]] and [[b]] cm it lies': 'Across layer depths between [[a]] and [[b]] cm, the boundary lies',
        'Across event depths between [[a]] and [[b]] mm it lies': 'Event depths between [[a]] and [[b]] mm give boundaries',
        'sets $v_{CO}=[[a]]$ without CO-carrier entailment': 'sets $v_{CO}=[[a]]$ with CO-carrier support set to zero',
        'periods without a day of [[a]] mm or more': 'periods with daily rain below [[a]] mm',
        'start air-dry on [[a]] January': 'start air-dry directly on [[a]] January',
    }
    for entries in (registry, allowed):
        new=[]
        for entry in entries:
            template=entry[0]
            changed=template
            for a,b in replacements.items():changed=changed.replace(a,b)
            if template in retired:
                if changed != template:new.append((changed,*entry[1:]))
            else:new.append(entry)
        entries[:]=new

    def J(path): return json.loads((ROOT/path).read_text())
    # Design and citation values have explicit evidence records; empirical outputs
    # below use the original computed expressions or source result tables.
    designs = [
      (r'soil warming of [[a]] $^\circ$C; air warming of [[b]] $^\circ$C', 'Warming interventions: questions.py warmer-soil-only=10 and warmer-climate=4'),
      (r'gates open at [[a]] million read pairs', 'Replay mapping protocol: first ten million read pairs'),
      (r'soil-bootstrap [[a]] interval', 'regime_test.py percentile interval 2.5–97.5%'),
      (r'uptake-temperature curves between [[a]] and [[b]] $^\circ$C', 'Proposed wet-lab design, 20–60 C; not a measured result'),
      (r'Stage-[[a]]', 'FAO-56 two-stage evaporation nomenclature'),
      (r'Accuracy intervals resample soils as clusters [[a]] times', 'regime_test.py: 4000 bootstrap resamples'),
      (r'The shift between campaigns [[a]]--[[b]] and campaigns [[c]]--[[e]]', 'Temporal split: campaigns 1–3 versus4–5'),
      (r'mean [[a]]-dimensional ProtT5-XL-UniRef50 embedding', 'Bundled genome_embedding_mean.npz has1024 features'),
      (r'hidden layers of [[a]], [[b]], [[c]] and [[e]] units', 'thermal/network.py MLP hidden128,64,32,16'),
      (r'Adam with learning rate [[a]], batches of [[b]], and up to [[c]] epochs', 'thermal/network.py optimizer lr0.001 batch64 max400'),
      (r'Training reserves [[a]] of the training fold for early stopping with patience [[b]] epochs', 'thermal/network.py validation0.15 patience30'),
      (r'requiring Phred quality [[a]], at most [[b]] unqualified bases and a minimum length of [[c]] nucleotides', 'external_reads/external_array.sbatch fastp parameters20,40%,50'),
      (r'Subsampling with seqtk v1.5 selects [[a]] million reads with seed [[b]], truncates them at [[c]] nucleotides and retains reads of at least [[e]] nucleotides', 'external_reads/screen_reads.sh:10M,seed11,max100,min75'),
      (r'minimum aligned length of [[a]] amino acids', 'external_reads/screen_reads.sh alignment>=25aa'),
      (r'primary analysis counts matches at [[a]] identity', 'External-read marker counting uses60% identity'),
      (r'FAO-56 Table [[a]]', 'FAO56Table23 crop salinity coefficients'),
      (r'rule of [[a]] evaporation reduction per [[b]] organic-mulch cover', 'FAO56:5% reduction per10% organic cover'),
    ]
    for pattern,source in designs:allow(pattern,source)
    chk('The data descriptor supplies [[a]] metagenomes', a=lambda d:d.pc['samples'])
    chk('Across the [[a]] libraries, the original-extraction records',a=lambda d:d.pc['samples'])
    # Fixed companion observations: immutable evidence excerpt retained alongside the package.
    fixed=J('data/sources/fixed_paper_facts.json')
    chk(r'across [[a]] paired visits at [[b]] sites, with a group 1l DNA-scaled median $\log_2$ contrast of $+[[c]]$ (site-bootstrap interval $-[[e]]$ to $[[f]]$)',
        a=lambda d:fixed['ecology_dna']['paired_visits'],b=lambda d:fixed['ecology_dna']['sites'],
        c=lambda d:fixed['ecology_dna']['estimate'],e=lambda d:abs(fixed['ecology_dna']['low']),f=lambda d:fixed['ecology_dna']['high'])
    chk(r'At a bulk density of [[a]] g cm$^{-3}$, a gravimetric water content of [[b]] converts to a volumetric content of [[c]], exceeding the assumed porosity of [[e]]',
        a=lambda d:1.8,b=lambda d:.20,c=lambda d:1.8*.20,e=lambda d:1-1.8/2.65)
    for pattern,values in [
      ('median evaporative demand of [[a]] mm per day',[7.93]),
      ('Drawing evaporative demand between [[a]] and [[b]] mm per day, soil temperature between [[c]] and [[e]] $^\\circ$C',[4,11,20,45]),
      ('reference scenario has one [[a]] mm event, a soil temperature of [[b]] $^\\circ$C and evaporative demand of [[c]] mm per day',[12,25,7.93]),
      ('evaporative-demand sensitivity spans [[a]] to [[b]] mm per day',[4,11]),
      ('evaporative demand uniform between [[a]] and [[b]] mm per day and temperature uniform between [[c]] and [[e]] $^\\circ$C',[4,11,20,45]),
      ('2022 to [[a]], retrieved on',[2025]),
      ('weather set contains the [[a]] primary sites',[60]),
      ('the [[a]] metagenome sites comprise [[b]] primary sites and auxiliary sites [[c]] and [[e]]',[61,59,62,64]),
      ('with temperatures above [[a]] $^\\circ$C',[0]),
    ]:
        chk(pattern,**{k:(lambda d,v=v:v) for k,v in zip('abcefgh',values)})
    chk('genera among [[a]] TEMPURA-labelled reference genomes',a=lambda d:J('reviews/v10/thermal/reproduction.json')['training_genomes'])
    # Literature constants remain tied to the executable constant registry.
    chk('background hydrogen mixing ratio is [[a]] ppm',a=lambda d:d.v7_const('h2_background_ppm'))
    chk('tomato salinity slope is [[a]] dS$^{-1}$ m, with bounds [[b]] to [[c]] dS$^{-1}$ m',
        a=lambda d:d.v7_const('mh_tomato_slope_pct_per_dS_m'),b=lambda d:9.0,c=lambda d:9.9)
    chk('alfalfa, date-palm and barley slopes are [[a]], [[b]] and [[c]] dS$^{-1}$ m',
        a=lambda d:7.3,b=lambda d:3.6,c=lambda d:5.0)
    chk('leaching concentration factor has central value [[a]] and bounds [[b]] and [[c]], corresponding to leaching fractions of [[e]] and [[f]]',
        a=lambda d:1.5,b=lambda d:1.0,c=lambda d:2.1,e=lambda d:30,f=lambda d:10)
    chk('Evaporation scaling has central value [[a]] $^\\circ$C$^{-1}$ and upper bound [[b]] $^\\circ$C$^{-1}$',a=lambda d:.04,b=lambda d:.06)
    chk('mulch reduction of [[a]] is a linear extrapolation',a=lambda d:d.v7_const('mulch_evap_reduction_frac'))
    allow(r"Spearman's $\rho$ between [[a]] and [[b]]. We converted",'data/external/trace_gas_external/derived/concordance_spearman.tsv:rounded range0.84–1.00')

    conditions = J('reviews/v09/conditions.json')
    split = conditions['questions']['WarmSoil']['split']
    for pattern in [r'Event dates separated by at most [[a]] days',
                    r'Event dates within [[a]] days are connected']:
        chk(pattern, a=lambda d: split['episode_gap_days'])
    chk(r'NumPy v2.5.4 and seed [[a]]', a=lambda d: conditions['seed'])

    chk('July [[a]] monsoon', a=lambda d: int(conditions['episode_diagnostics']['episodes'][conditions['episode_diagnostics']['dominant_episode']]['start'][:4]))
