"""Login-only retrieval of immutable Zarr stores into one ZIP/store (no fan-out files).
Downloads complete global monthly chunks; subsetting/decoding is on Slurm only.
"""
import csv,itertools,json,urllib.request,zipfile,hashlib,subprocess,os
from pathlib import Path
B=Path('/scratch/project/k10018/work/extensions-20261205/digital-twin');O=B.parent/'shared/weather/cmip6'
def get(url):
 with urllib.request.urlopen(url,timeout=240) as r:return r.read()
rows=list(csv.DictReader((O/'stores.tsv').open(),delimiter='\t'))
for i,r in enumerate(rows):
 name='_'.join([r['source_id'],r['experiment_id'],r['variable_id']]);p=O/(name+'.zip')
 if p.exists():continue
 root=r['zstore'].replace('gs://','https://storage.googleapis.com/').rstrip('/')
 try:
  raw=get(root+'/.zmetadata');meta=json.loads(raw)['metadata']
  part=p.with_suffix('.partial.zip')
  with zipfile.ZipFile(part,'w',compression=zipfile.ZIP_STORED,allowZip64=True) as z:
   z.writestr('.zmetadata',raw)
   for key,val in meta.items():z.writestr(key,json.dumps(val))
   size=0;chunks=0
   for key,arr in meta.items():
    if not key.endswith('/.zarray'):continue
    prefix=key[:-len('.zarray')];counts=[(s+c-1)//c for s,c in zip(arr['shape'],arr['chunks'])]
    sep=arr.get('dimension_separator','.')
    for index in itertools.product(*(range(n) for n in counts)):
     ckey=prefix+sep.join(map(str,index))
     try:blob=get(root+'/'+ckey)
     except urllib.error.HTTPError as e:
      if e.code==404:continue # Zarr missing chunks represent declared fill values.
      raise
     size+=len(blob);chunks+=1
     if size>8*1024**3:raise RuntimeError('8 GiB per-store gate exceeded')
     z.writestr(ckey,blob)
  os.replace(part,p)
  record=dict(file=str(p),source=root,sha256=hashlib.sha256(p.read_bytes()).hexdigest(),bytes=p.stat().st_size,chunks=chunks)
  with (O/'manifest.jsonl').open('a') as f:f.write(json.dumps(record)+'\n')
  print('DONE',name,record['bytes'],flush=True)
 except Exception as e:
  print('FAILED',name,str(e),flush=True)
  with (O/'errors.jsonl').open('a') as f:f.write(json.dumps(dict(store=name,error=str(e)))+'\n')
  raise
(O/'complete.ready').write_text('complete\n')
job=subprocess.check_output(['sbatch','--parsable',str(B/'code/cmip_analysis.sbatch')],universal_newlines=True).strip()
(O/'analysis.job').write_text(job+'\n')
