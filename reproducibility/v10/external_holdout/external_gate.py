"""C2/A4/A5 feasibility audit and new Reji whole-soil-held-out curve comparison.
Concentrations are scored in ppmv with the same depletion observation equation.
This is study-specific development, NOT independent threshold validation.
"""
import time,zipfile
from common import *
import pandas as pd
from scipy.optimize import least_squares
from eq_biodt.v03.process import activation

def bottles():
    raw=pd.read_csv(PKG/'data/sources/reji-bottles.txt',sep='\t');groups=[]
    for key,g in raw.groupby(['soil_type','sample_id','replicate']):
        g=g.sort_values('time_min');r=g.iloc[0];tt=g.time_min.to_numpy(float);tt-=tt[0]
        yy=g.h2_ppmv_dil_corr.to_numpy(float);theta=float(r.volumetric_moisture_perDrySoil_rhoW);phi=float(r.porosity)
        geom=float(r.bulk_vol_soil_ml/r.vol_HS_ml)
        groups.append(dict(soil=key[0],sample=str(key[1]),replicate=key[2],t=tt[1:],y=yy[1:],c0=yy[0],
                           x=np.log1p(max(theta,0)),geometry=geom,
                           mechanism=max(0,phi-theta)**(10/3)/phi**2*activation(float(r.WP),params())))
    return groups

def compare():
    gs=bottles();rows=[]
    for soil in sorted({g['soil'] for g in gs}):
        train=[g for g in gs if g['soil']!=soil];test=[g for g in gs if g['soil']==soil]
        center=np.mean([g['x'] for g in train]);scale=np.std([g['x'] for g in train])
        for model in ['constant','empirical_quadratic','activation_diffusion']:
            def pred(g,b):
                x=(g['x']-center)/scale
                if model=='empirical_quadratic':k=np.exp(np.clip(b[0]+b[1]*x+b[2]*x*x,-30,10))*g['geometry']
                elif model=='activation_diffusion':k=np.exp(b[0])*g['geometry']*g['mechanism']
                else:k=np.exp(b[0])*g['geometry']
                return g['c0']*np.exp(-k*g['t'])
            def residual(b):return np.concatenate([(pred(g,b)-g['y'])/np.sqrt(len(g['y'])) for g in train])
            fit=least_squares(residual,[-4,0,0] if model=='empirical_quadratic' else [-4],bounds=(-20,20),max_nfev=1000)
            assert fit.success
            for g in test:
                err=pred(g,fit.x)-g['y'];rows.append(dict(soil=soil,sample=g['sample'],replicate=g['replicate'],model=model,
                    mse_ppmv2=float(np.mean(err**2)),mae_ppmv=float(np.mean(abs(err))),n_timepoints=len(err)))
    return pd.DataFrame(rows)

def main():
    out=BASE/'results/external';out.mkdir(parents=True,exist_ok=True);start=time.monotonic()
    df=compare();df.to_csv(out/'reji_soil_holdout.tsv',sep='\t',index=False)
    agg=df.groupby(['soil','model']).mse_ppmv2.mean().unstack();diff=np.sqrt(agg.activation_diffusion)-np.sqrt(agg.empirical_quadratic)
    rng=np.random.default_rng(20261205);ci=np.quantile(rng.choice(diff.to_numpy(),(4000,len(diff)),replace=True).mean(axis=1),[.025,.975])
    son=pd.read_csv(PKG/'data/external/buzzard2022/peerj-10-12966-s008.csv')
    hf=pd.read_csv(BASE/'inputs/external/hf288-01-h2.csv')
    hfdates=pd.to_datetime(hf.datetime)
    archive=BASE/'inputs/external/olaitan-Dynamics-of-HOB-main.zip'
    with zipfile.ZipFile(archive) as z:
        names=z.namelist();code='\n'.join(''.join(c.get('source',[])) for n in names if n.endswith('.ipynb') for c in json.loads(z.read(n))['cells'] if c['cell_type']=='code')
    gate=dict(compatible_study_specific_panels=2,fully_initialized_three_structure_panels=0,
        no_ensemble_weights=True,full_olaitan_comparison=False,
        olaitan_reason='Published implementation downloaded and inspected; requires Cs organic substrate, carbon decomposer Bc, HOB Bh and litter ADD. These are not measured in Empty Quarter or harmonized bottle panels. Archive omits Means.csv, sds.csv and dry+rewet.csv used by notebooks. Do not initialize from marker counts.',
        code_archive_members=names,sonoran_campaigns=int(pd.to_datetime(son.Date).nunique()),
        harvard_first=str(hfdates.min()),harvard_last=str(hfdates.max()),
        harvard_smap_flux_overlap=False,sonoran_smap_flux_overlap=True,smap_start='2015-03-31',
        assimilation_decision='Harvard flux ends before SMAP. Sonoran 2018 DOES overlap SMAP and supplies 16 plot-campaign flux means; its four campaigns alone are not a temporal exclusion. However, exact private-residence plot coordinates, time-resolved managed-water inputs and a continuous independent state stream were not verified in the inspected source files. A joint satellite EnKF benchmark is therefore not initialized. The existing measured-state Sonoran benchmark is reused. No null assimilation effect is inferred.',
        regional_gate='Arabian grid JSON is counts/bbox only, not a defensible Rub al-Khali mask; no area-weighted absolute regional sink can be computed without selecting/justifying that boundary and texture inputs.',
        metadata_correction='Jordaan 2020 PRJNA647683 is a South Australian desert hydration/desiccation experiment, not the four-desert field panel claimed in AGY.',
        prior_overlap='Reji constrains activation threshold; Namib constrains dry floor; Hutchinson constrains thermal curve. None is independent validation of its own prior.')
    write_json(out/'gate.json',gate)
    rep=dict(seconds=time.monotonic()-start,heldout_soils=len(agg),bottles=int(len(df)/3),
        activation_minus_empirical_rmse_ppmv=float(diff.mean()),soil_bootstrap_ci95_ppmv=ci.tolist(),
        scope='Whole-soil holdout within one study, equal bottle weighting; not independent-study evidence or model averaging.')
    write_json(out/'summary.json',rep)
    (out/'README.md').write_text('# External process-model gate and bottle test\n\nQuestion: does added process structure outperform an empirical curve on held-out units?\n\nData: Reji corrected concentration time courses, actual bulk/headspace volumes; Sonoran source files; recovered Olaitan notebooks; Harvard Forest HF288. Method: whole-soil holdout, homogeneous-headspace exponential depletion with shared nonnegative kinetic scale; empirical quadratic moisture response versus fixed activation/diffusion proxy. The same geometry and bottle-weighted ppmv residuals are used for every model.\n\n'+
      f'Result: activation–diffusion minus empirical RMSE = {diff.mean():.5g} ppmv (95% soil-bootstrap interval {ci[0]:.5g} to {ci[1]:.5g}); negative favours the mechanistic model. This is a within-study development comparison with only {len(agg)} soils; it cannot establish transport across independent studies.\n\n'+
      'The full three-structure ensemble gate does not pass: organic pools cannot be initialized fairly and fewer than three compatible independent panels survive prior/observation-model exclusions. Existing Sonoran prediction and polar marker benchmarks are reused, not rerun. Read gate.json for source corrections and separate assimilation feasibility.\n')
    ass=BASE/'results/assimilation';ass.mkdir(exist_ok=True)
    (ass/'README.md').write_text('# Physical-state assimilation feasibility\n\nQuestion: can the proposed MODIS+SMAP update be tested against independent continuous field H2 flux?\n\n'+gate['assimilation_decision']+'\n\nThis is a failed feasibility gate, not evidence that assimilation has zero effect. No effect size or interval is estimable from the proposed matched benchmarks. No surrogate assimilation result is presented as a biological finding.\n\nSources: HF288 DOI 10.6073/pasta/132513a992c9f3e554ae4012175e5b0a; SMAP record begins 2015-03-31 (https://nsidc.org/data/smap/data).\n')

if __name__=='__main__':main()
