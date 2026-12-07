from common import *
from heat_gate import solve
from concurrent.futures import ProcessPoolExecutor
import gzip,pandas as pd,itertools,multiprocessing as mp
root=BASE.parent/'shared/weather'
def one(task):
 site,scale,fine=task
 d=json.load(gzip.open(root/f'site_{site}_2022.json.gz'))['response']['hourly']
 top=np.array(d['soil_temperature_0_to_7cm']);bottom=np.array(d['soil_temperature_100_to_255cm']);target=np.array(d['soil_temperature_7_to_28cm']);theta=np.array(d['soil_moisture_0_to_7cm'])
 dz=np.r_[np.repeat(fine,round(.3/fine)),np.repeat(.05,14)];tops=np.r_[0,np.cumsum(dz)[:-1]]
 weights=np.maximum(0,np.minimum(tops+dz,.28)-np.maximum(tops,.07));weights/=weights.sum()
 pred=solve(top,bottom,theta,dz,scale)@weights;err=pred[720:]-target[720:]
 return dict(site=site,year=2022,scale=scale,fine_m=fine,rmse_c=np.sqrt(np.mean(err**2)),bias_c=err.mean())
if __name__=='__main__':
 sites=[s[0] for s in json.load((root/'sites.json').open())];assert all((root/f'site_{s}_2022.json.gz').exists() for s in sites)
 with ProcessPoolExecutor(192,mp_context=mp.get_context('fork')) as pool:rows=list(pool.map(one,itertools.product(sites,[.7,1.,1.3],[.005,.01])))
 df=pd.DataFrame(rows);df.to_csv(BASE/'results/heat/all_site_validation.tsv',sep='\t',index=False)
 ref=df[(df.scale==1)&(df.fine_m==.01)];bad=ref[ref.rmse_c>=1.5]
 write_json(BASE/'results/heat/all_site_gate.json',dict(pass_gate=len(bad)==0,n_sites=len(ref),failed_sites=bad.to_dict('records'),max_rmse_c=float(ref.rmse_c.max()),median_rmse_c=float(ref.rmse_c.median())))
