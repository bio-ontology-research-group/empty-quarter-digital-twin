"""Freeze five fully paired GCMs before viewing climate responses."""
from common import *
import pandas as pd
df=pd.read_csv(BASE/'inputs/external/cmip6-catalog.csv',dtype=str)
df=df[(df.table_id=='Amon')&df.variable_id.isin(['tas','pr'])&df.experiment_id.isin(['historical','ssp245','ssp585'])]
df=df[df.member_id=='r1i1p1f1'].sort_values('version').drop_duplicates(['source_id','experiment_id','variable_id','grid_label'],keep='last')
preferred=['ACCESS-CM2','CanESM5','IPSL-CM6A-LR','MPI-ESM1-2-HR','MRI-ESM2-0']
selected=[]
for model in preferred+sorted(set(df.source_id)-set(preferred)):
    d=df[df.source_id==model]
    grids=[g for g,v in d.groupby('grid_label') if len(v)==6]
    if not grids:continue
    selected.append(d[d.grid_label==sorted(grids)[0]])
    if len(selected)==5:break
assert len(selected)==5,'Fewer than five fully paired models'
out=BASE.parent/'shared/weather/cmip6';out.mkdir(exist_ok=True)
pd.concat(selected).to_csv(out/'stores.tsv',sep='\t',index=False)
write_json(out/'selection.json',dict(models=[d.source_id.iloc[0] for d in selected],member='r1i1p1f1',
           variables=['tas','pr'],frequency='Amon',scenarios=['historical','ssp245','ssp585'],
           rule='Prespecified preferred list then lexical fallback, complete six-store same-grid pairing; not selected on results.'))
