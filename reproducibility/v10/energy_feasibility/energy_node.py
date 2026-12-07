"""One exclusive, fully populated node: 192 workers, 264 independent site-years.
Shared-node runs received unexplained SIGKILL despite ~130 MB RSS; this bounded
alternative does not request or affect any other user's/project's allocations.
"""
import multiprocessing as mp,time,itertools
from concurrent.futures import ProcessPoolExecutor
from common import *
import pandas as pd
from eq_biodt.v03 import weather
from energy_feasibility import run_year

def one(index):
    out=BASE/'results/energy';path=out/f'year_{index:03}.tsv.gz'
    if path.exists():return index
    rows=[];audits=[];t=time.monotonic()
    for sc in itertools.product([.0001,.001,.01],[.001,.0071,.05],[40,44.7,50]):
        rr,au=run_year(index,sc);rows.extend(rr);audits.append(au)
    part=path.with_name(path.name+'.partial')
    pd.DataFrame(rows).to_csv(part,sep='\t',index=False,compression='gzip');part.replace(path)
    write_json(out/f'year_{index:03}.json',dict(index=index,seconds=time.monotonic()-t,audit=audits))
    return index

if __name__=='__main__':
    lib=weather.load_library();n=weather.count('year');start=time.monotonic()
    with ProcessPoolExecutor(max_workers=192,mp_context=mp.get_context('fork')) as pool:
        for i in pool.map(one,range(n),chunksize=1):print('DONE',i,flush=True)
    write_json(BASE/'results/energy/node_run.json',dict(seconds=time.monotonic()-start,site_years=n,workers=192))
