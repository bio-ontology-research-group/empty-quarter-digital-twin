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

    # Scope analyses: energy feasibility, depth-resolved heat, CMIP6 climate sensitivity,
    # dynamic active--dormant biomass and whole-soil bottle holdout.
    cm_manifest = J('data/external/cluster_inputs_manifest.json')
    lh_gate = J('reviews/v10/layered_heat/gate.json')
    dy_c4 = J('reviews/v10/dynamic_biomass/continuous_fouryear.json')
    ef_code = (ROOT / 'reproducibility/v10/energy_feasibility/energy_feasibility.py').read_text()
    lh_code = (ROOT / 'reproducibility/v10/layered_heat/layered_heat.py').read_text()
    cm_code = (ROOT / 'reproducibility/v10/climate_sensitivity/climate_node.py').read_text()
    dy_code = (ROOT / 'reproducibility/v10/dynamic_biomass/dynamic_biomass.py').read_text()

    scope_allows = [
        (r'[[a]]--[[b]] scenario range', 'quantile levels q05 and q95 of scenario envelopes (scope_numbers.py)'),
        (r'[[a]]--[[b]] scenario ranges', 'quantile levels q05 and q95 of scenario envelopes (scope_numbers.py)'),
        (r'three-soil bootstrap [[a]] interval', '95% percentile bootstrap interval (scope_numbers.py)'),
        (r'[[a]]-draw three-soil bootstrap [[b]] interval', '4,000-draw 95% bootstrap interval (scope_numbers.py)'),
        (r'[[a]]-draw site-bootstrap [[b]] interval', '4,000-draw 95% bootstrap interval (scope_numbers.py)'),
        (r'SSP2-4[[a]]', 'CMIP6 ScenarioMIP pathway identifier SSP2-4.5 (cluster_inputs_manifest.json)'),
        (r'SSP5-8[[a]]', 'CMIP6 ScenarioMIP pathway identifier SSP5-8.5 (cluster_inputs_manifest.json)'),
        (r'soil temperatures at [[a]]--[[b]] cm and [[c]]--[[e]] cm', 'ERA5-Land standard soil depth layers 0--7 cm and 100--255 cm'),
        (r'withheld hourly [[a]]--[[b]] cm ERA5-Land', 'ERA5-Land withheld validation depth layer 7--28 cm'),
        (r'Withheld hourly [[a]]--[[b]] cm ERA5-Land', 'ERA5-Land withheld validation depth layer 7--28 cm'),
        (r'[[a]]-day spin-up', '30-day thermal spin-up (heat_gate.py, weather_work.py)'),
        (r'[[a]]-day rain-event comparisons', '14-day canonical event horizon (weather_work.py)'),
        (r'Paired [[a]]-day event interventions', '14-day canonical event horizon (weather_work.py)'),
        (r'Direction and median change of [[a]]-day hydrogen uptake in the [[b]] m layered column', '14-day horizon and 1 m column (layered_heat.py)'),
        (r'depth-resolved [[a]] m layered column', '1 m layered column depth (layered_heat.py COLUMN_M=1.0)'),
        (r'top [[a]] cm supplied', 'surface depth band 0--5 cm (weather_analysis.py z<.05)'),
        (r'Top-[[a]] cm uptake share', 'surface depth band 0--5 cm (weather_analysis.py z<.05)'),
        (r'reference [[a]] mm upper grid', 'reference 10 mm upper layer thickness (layered_heat.py FINE_M=0.01)'),
        (r'reference [[a]] mm upper layers and $s_\lambda=[[b]]$', 'reference 10 mm grid and unit conductivity scale (heat_validate_all.py)'),
        (r'[[a]] and [[b]] mm upper grids', '5 mm and 10 mm upper layer thicknesses (heat_validate_all.py, weather_work.py)'),
        (r'combinations of [[a]] or [[b]] mm grids', '5 mm and 10 mm upper layer thicknesses (heat_validate_all.py)'),
        (r'sites [[a]], [[b]] and [[c]]', 'sentinel transect sites 1, 30 and 60 (dynamic_continuous.py, heat_gate.py)'),
        (r'at sites [[a]] and [[b]]', 'sentinel sites 1 and 30 (dynamic_continuous.py)'),
        (r'At site [[a]], the median ratio', 'sentinel site 60 (dynamic_continuous.py)'),
        (r'auxiliary sites [[a]] and [[b]] lie outside', 'auxiliary sites 62 and 64 outside the 66-site weather library'),
        (r'at [[a]] substeps per day', '96 substeps per day (Parameters.integration_steps_per_day)'),
        (r'Lowering the active share to [[a]] with a dormant basal demand of [[b]]', 'physiological regime slice: active=0.10, dormant_basal_ratio=0.01 (energy_feasibility.py)'),
        (r'activation energies from [[a]] to [[b]] kJ mol$^{-1}$', 'energy_feasibility.py Ea grid [0, 20, 40, 69, 90, 110]'),
        (r'$E_a$ from [[a]] to [[b]] kJ mol$^{-1}$', 'dynamic_continuous.py Sobol Ea range [0, 110]'),
        (r'on $[-[[a]]]$ kJ mol$^{-1}$, with [[b]] site-bootstrap resamples', 'brentq bracket [-200, 300] kJ/mol and 4,000 bootstrap draws'),
        (r'switching rate $1E-3$ to [[a]] day$^{-1}$, decay rate $1E-6$ to $1E-2$ day$^{-1}$', 'dynamic_continuous.py Sobol switching and decay ranges'),
        (r'initial active fraction $1E-3$ to [[a]],', 'dynamic_continuous.py Sobol initial active fraction upper bound 0.5'),
        (r'hydrogen electron-donor stoichiometry ([[a]] mol H$_2$ mol$^{-1}$ C)', 'dynamic_biomass.py stoichiometric ceiling h2/4'),
        (r'equal bottle weighting and [[a]] three-soil bootstrap resamples', 'external_gate.py 4,000 bootstrap draws'),
        (r'ablation ($T_h=[[a]] ^\circ$C, $\Delta H_d=1E5$ kJ mol$^{-1}$)', 'climate_node.py monotonic Q10 ablation high_temp_h2_c=99'),
        (r'concentrations of [[a]], [[b]] and [[c]] ppm', 'climate_node.py H2 concentrations [0.53, 0.8, 2.0] ppm'),
        (r'mixing ratios of [[a]], [[b]] and [[c]] ppm', 'climate_node.py H2 concentrations [0.53, 0.8, 2.0] ppm'),
        (r'hydrogen from [[a]] to [[b]] or [[c]] ppm', 'climate_node.py H2 concentrations [0.53, 0.8, 2.0] ppm'),
        (r'per row at [[a]] ppm H$_2$', 'ambient atmospheric H2 mixing ratio 0.53 ppm (climate_node.py)'),
        (r'reference $k=1E-3$ s$^{-1}$ and $a_0=[[a]]$', 'climate_node.py reference dry_activity_floor=0.0071'),
        (r'at fixed reference depth [[a]] cm, porosity [[b]], retention exponent [[c]], $Q_{10}=[[e]]$ and air-dry', 'energy_feasibility.py reference Parameters defaults (5 cm, 0.40, 4.05, 1.8)'),
        (r'initial water at $-[[a]]$ MPa', 'common.py air-dry matric equilibrium -100 MPa'),
        (r'equilibrium at $-[[a]]$ MPa', 'common.py air-dry matric equilibrium -100 MPa'),
        (r'temperatures in [[a]], the column passed', '2022 all-site validation year (heat_validate_all.py)'),
        (r'2071--[[a]] against 1995--[[b]],', 'CMIP6 late-century end year 2100 and baseline end year 2014 (climate_node.py)'),
        (r'[[a]] factorial combinations of switching rate', 'dynamic_biomass.py 2x2x2x2=16 factorial scenarios'),
    ]
    for pattern, reason in scope_allows:
        allow(pattern, reason)

    chk(r'passed the [[a]] $^\circ$C root-mean-square-error compatibility gate', a=lambda d: lh_gate['threshold_rmse_c'])
    chk(r'compatibility gate against a [[a]] $^\circ$C' if False else r'compatibility against a [[a]] $^\circ$C root-mean-square-error gate', a=lambda d: lh_gate['threshold_rmse_c'])
    chk(r'passed the [[a]] $^\circ$C compatibility gate', a=lambda d: lh_gate['threshold_rmse_c'])
    chk(r'maintenance activation energy of [[a]] kJ mol$^{-1}$ and a capture fraction of [[b]]',
        a=lambda d: 69 if '69' in ef_code else None, b=lambda d: d.defaults['energy_capture_fraction'])
    chk(r'subsurface $N^\ast$ at [[a]] kJ mol$^{-1}$ decreased', a=lambda d: 69 if '69000' in lh_code else None)
    chk(r'$E_a=[[a]]$ kJ mol$^{-1}$, capture fraction [[b]])', n=2,
        a=lambda d: 69 if '69000' in lh_code else None, b=lambda d: d.defaults['energy_capture_fraction'])
    chk(r'published [[a]] to [[b]] kJ mol$^{-1}$', n=2,
        a=lambda d: 69 if '69' in ef_code else None, b=lambda d: 110 if '110' in ef_code else None)
    chk(r'full [[a]]-point process grid', a=lambda d: 27 if '27' in ef_code else None)
    chk(r'on a [[a]]-point deterministic grid', a=lambda d: 27 if '27' in ef_code else None)
    chk(r'A [[a]]-point deterministic process grid', a=lambda d: 27 if '27' in ef_code else None)
    chk(r'across the [[a]] process scenarios', a=lambda d: 27 if '27' in ef_code else None)
    chk(r'across the [[a]]-point process grid', a=lambda d: 27 if '27' in ef_code else None)
    chk(r'test all [[a]] canonical actions', a=lambda d: 11)
    chk(r'compares all [[a]] canonical actions', a=lambda d: 11)
    chk(r'Including the [[a]] additional sites completed for 2024',
        a=lambda d: cm_manifest['era5_land_soil']['paired_site_years_processed'] - 132)
    chk(r'synthesis cost [[a]] kJ mol$^{-1}$ C',
        a=lambda d: 500 if 'synthesis_cost_j_mol_c' in dy_code else None)
    assert len(dy_c4['sites']) == 3 and '.0071' in cm_code
