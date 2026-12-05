"""Rebuild the OGT model from bundled genome embeddings and TEMPURA labels.

Run on a compute node: python reproducibility/v10/thermal/train.py --workers 18.
Each outer fold keeps complete genera together; three seeds are averaged. Inputs
and row counts are checked explicitly. The source embedding archive is retained
with its genome IDs; sequences and ProtT5 embedding inference belong upstream.
"""
import argparse
import hashlib
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
import pandas as pd
from network import MLP, standardise, genus_folds

ROOT=Path(__file__).resolve().parents[3]
D=ROOT/'data/external/thermal_prior'
O=ROOT/'reviews/v10/thermal'

def inputs():
    z=np.load(D/'genome_embedding_mean.npz',allow_pickle=True)
    e=pd.DataFrame(z['embedding'],index=[str(x) for x in z['genome_id']])
    assert e.index.is_unique
    m=pd.read_csv(D/'training_metadata.tsv',sep='\t')
    r=m.loc[m.universe.eq('ref_tempura') & m.growth_temp_C.notna()].copy()
    assert r.genome_id.is_unique and len(r)==4895
    X=e.reindex(r.genome_id).to_numpy(dtype=float)
    y=r.growth_temp_C.to_numpy(float)
    assert np.isfinite(X).all() and np.isfinite(y).all()
    t=pd.read_csv(D/'predicted_ogt.tsv',sep='\t')
    assert t.genome_id.is_unique
    T=e.reindex(t.genome_id).to_numpy(float)
    assert np.isfinite(T).all()
    return X,y,r,t,T

def fit_one(task):
    f,seed=task
    X,y,r,t,T=inputs()
    folds=genus_folds(r.genus.fillna('unknown').replace('','unknown').to_numpy())
    if f<5:
        tr,te=folds!=f,folds==f
        assert not set(r.genus[tr]) & set(r.genus[te])
        A,mu,sd=standardise(X[tr]); B=standardise(X[te],mu,sd)[0]; yy=y[tr]
    else:
        A,mu,sd=standardise(X); B=standardise(T,mu,sd)[0]; yy=y
    net=MLP(A.shape[1],seed=seed).fit(A,yy,seed=seed)
    if f==5:
        np.savez_compressed(O/f'weights_seed{seed}.npz',mu=mu,sd=sd,
                            **{f'W{i}':v for i,v in enumerate(net.W)}, **{f'b{i}':v for i,v in enumerate(net.b)})
    return f,seed,net.predict(B)

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--workers',type=int,default=1);a=ap.parse_args()
    O.mkdir(parents=True,exist_ok=True)
    X,y,r,t,T=inputs()
    folds=genus_folds(r.genus.fillna('unknown').replace('','unknown').to_numpy())
    results={}
    with ProcessPoolExecutor(a.workers) as pool:
        for f,s,p in pool.map(fit_one,[(f,s) for f in range(6) for s in range(3)]):
            results[f,s]=p
            print(f'completed fold {f} seed {s}',flush=True)
    pred=np.empty(len(y))
    for f in range(5): pred[folds==f]=np.mean([results[f,s] for s in range(3)],axis=0)
    out=r[['genome_id','genus','growth_temp_C']].copy();out['fold']=folds;out['predicted_ogt_c']=pred
    out.to_csv(O/'out_of_fold_predictions.tsv',sep='\t',index=False)
    q=np.mean([results[5,s] for s in range(3)],axis=0)
    delta=float(np.max(np.abs(q-t.predicted_ogt_c.to_numpy())))
    t['predicted_ogt_c']=q;t.to_csv(O/'predicted_ogt.tsv',sep='\t',index=False)
    result={'training_genomes':len(y),'genera':r.genus.fillna('unknown').nunique(),'folds':5,'seeds':[0,1,2],
            'rmse_c':float(np.sqrt(np.mean((pred-y)**2))),'mae_c':float(np.mean(np.abs(pred-y))),
            'target_genomes':len(t),'maximum_difference_from_stored_c':delta,
            'source_sha256':{n:hashlib.sha256((D/n).read_bytes()).hexdigest() for n in
                             ('genome_embedding_mean.npz','training_metadata.tsv','predicted_ogt.tsv')}}
    (O/'reproduction.json').write_text(json.dumps(result,indent=2)+'\n');print(result)

if __name__=='__main__':main()
