"""A1 feasibility gate: implicit conservative finite-volume Crank–Nicolson heat.
ERA5-Land temperatures are depth averages, NOT independent measurements. The
7–28 cm series is exclusively a target; no tuning on that target is allowed.
"""
import gzip, time
from common import *
import pandas as pd
from scipy.linalg import solve_banded

def solve(top,bottom,theta,dz,conductivity_scale=1.,dt=3600.):
    dz=np.asarray(dz);z=np.cumsum(dz)-dz/2;n=len(dz)
    t=np.linspace(top[0],bottom[0],n);out=np.empty((len(top),n))
    for h in range(len(top)):
        th=np.broadcast_to(np.asarray(theta[h]),(n,))
        # Explicit sand-property bracket, not a calibrated Lu model.
        lam=conductivity_scale*(.25+1.75*np.clip(th/.4,0,1)**.5)
        cap=(1.3e6+4.18e6*th)*dz
        g=1/(dz[:-1]/(2*lam[:-1])+dz[1:]/(2*lam[1:]))
        gt=2*lam[0]/dz[0];gb=2*lam[-1]/dz[-1]
        diag=np.r_[gt,g]+np.r_[g,gb]
        rhs=(cap/dt-diag/2)*t
        rhs[1:]+=g/2*t[:-1];rhs[:-1]+=g/2*t[1:]
        rhs[0]+=gt*(top[max(0,h-1)]+top[h])/2
        rhs[-1]+=gb*(bottom[max(0,h-1)]+bottom[h])/2
        ab=np.zeros((3,n));ab[1]=cap/dt+diag/2;ab[0,1:]=-g/2;ab[2,:-1]=-g/2
        t=solve_banded((1,1),ab,rhs,check_finite=False);out[h]=t
    return out

def tests():
    dz=np.repeat(.025,40);hh=np.arange(24*20);top=25+10*np.sin(2*np.pi*hh/24)
    const=solve(np.full(240,25.),np.full(240,25.),np.full(240,.02),dz)
    assert np.max(abs(const-25))<1e-10
    zz=np.cumsum(dz)-dz/2;th=.02;alpha=(.25+1.75*(th/.4)**.5)/(1.3e6+4.18e6*th)
    damping=np.sqrt(2*alpha/(2*np.pi/86400))
    sol=solve(top,np.full(len(hh),25.),np.full(len(hh),th),dz)
    expected=25+10*np.exp(-zz/damping)*np.sin(2*np.pi*hh[:,None]/24-zz/damping)
    error=float(np.sqrt(np.mean((sol[-240:,:12]-expected[-240:,:12])**2)))
    assert error<1.0,(error,'analytic heat-wave mismatch')
    return dict(constant_error=float(np.max(abs(const-25))),analytic_heatwave_rmse_c=error)

def main():
    start=time.monotonic();out=BASE/'results/heat';out.mkdir(parents=True,exist_ok=True)
    numerical=tests();rows=[]
    for site in ['1','30','60']:
        path=BASE.parent/'shared/weather'/f'site_{site}_2023.json.gz'
        d=json.load(gzip.open(path))['response']['hourly']
        top=np.asarray(d['soil_temperature_0_to_7cm'],float)
        bottom=np.asarray(d['soil_temperature_100_to_255cm'],float)
        target=np.asarray(d['soil_temperature_7_to_28cm'],float)
        theta=np.asarray(d['soil_moisture_0_to_7cm'],float)
        assert np.isfinite(np.array([top,bottom,target,theta])).all()
        for fine in [.01,.005]:
            dz=np.r_[np.repeat(fine,round(.3/fine)),np.repeat(.05,14)]
            tops=np.r_[0,np.cumsum(dz)[:-1]]
            weights=np.maximum(0,np.minimum(tops+dz,.28)-np.maximum(tops,.07));weights/=weights.sum()
            for scale in [.7,1.,1.3]:
                sol=solve(top,bottom,theta,dz,scale)
                pred=sol@weights;err=pred[24*30:]-target[24*30:]
                rows.append(dict(site=site,fine_m=fine,conductivity_scale=scale,rmse_c=np.sqrt(np.mean(err**2)),
                                 bias_c=err.mean(),hours=len(err),uniform_rmse_c=np.sqrt(np.mean((top[720:]-target[720:])**2))))
    df=pd.DataFrame(rows);df.to_csv(out/'validation.tsv',sep='\t',index=False)
    reference=df[(df.fine_m==.01)&(df.conductivity_scale==1)]
    passed=bool((reference.rmse_c<1.5).all())
    report=dict(pass_gate=passed,threshold_rmse_c=1.5,numerical=numerical,seconds=time.monotonic()-start,
                site_rmse=reference[['site','rmse_c']].to_dict('records'),
                interpretation='ERA5 depth-average compatibility only; not independent field validation')
    write_json(out/'gate.json',report)
    (out/'README.md').write_text('# Depth-resolved heat gate\n\nQuestion: does an untuned sand heat column reproduce withheld 7–28 cm ERA5-Land temperature?\n\nData: sites 1, 30 and 60, 2023; explicit ERA5-Land; first 30 days excluded as spin-up. Method: Crank–Nicolson, 0–7 cm and 100–255 cm boundary surrogates, water-dependent properties, 5/10 mm grids and 0.7–1.3 conductivity bracket.\n\n'+
        'Result: '+str(report)+'\n\nNo biological refuge inference follows from this gate. RMSE is a descriptive effect in C; interval not estimated from three deliberately selected sites. Full refuge/intervention simulations are withheld unless every reference site passes 1.5 C.\n')

if __name__=='__main__':main()
