"""Extract the concentration records from the primary laboratory workbooks.

Run on a compute node with --master, --trip5 and --labbook paths. Only specimen
IDs, measurements, kit names and source-row references are exported. The detailed
Trip 5 record supplies the concentration of the original extraction; starred
repeat extractions are explicitly recorded as unused. The bundled specimen
ledger supplies all other sample identities. Workbook hashes trace the extraction.
"""
import argparse
import csv
import hashlib
import json
import re
from pathlib import Path
import pandas as pd

ROOT=Path(__file__).resolve().parents[3]
SRC=ROOT/'data/sources'
PAT=re.compile(r'^(T|F|S|V)?\d+(?:PR|S|D)r\d$')
KITS={'PowerSoil':'DNeasy PowerSoil (PowerLyzer)','Pro':'DNeasy PowerSoil Pro',
      'PowerSoil MoBio':'PowerSoil (MO BIO)','QIACube':'DNeasy PowerSoil Pro on QIAcube',
      'PowerLyzer PowerSoil':'DNeasy PowerSoil (PowerLyzer)','PowerSoil Pro':'DNeasy PowerSoil Pro'}
def text(v):return '' if pd.isna(v) else str(v).strip()
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--master',type=Path,required=True);ap.add_argument('--trip5',type=Path,required=True);ap.add_argument('--labbook',type=Path,required=True);a=ap.parse_args()
    rows=[];methods={}
    for sheet,d in pd.read_excel(a.labbook,sheet_name=None).items():
        if sheet not in ('Trip1','Trip2','Trip3'):continue
        for _,r in d.iterrows():
            sid=text(r.get('Sample'));kit=text(r.get('Method'))
            if PAT.fullmatch(sid):methods[sid]=KITS.get(kit,kit)
    sheets=pd.read_excel(a.master,sheet_name=None)
    for sheet in ('Trip1','Trip2','Trip3','Sheet12','Trip 5'):
        for i,r in sheets[sheet].iterrows():
            sid=text(r.get('Name'))
            if sheet=='Sheet12' and not sid.startswith('S'):sid='S'+sid
            if not PAT.fullmatch(sid):continue
            v=text(r.get('DNA Conc.'));kit=text(r.get('DNA Kit'))
            if not v:continue
            rows.append(dict(sample_id=sid,dna_concentration=v,dna_kit=KITS.get(kit,kit) or methods.get(sid,''),
                             source='master',sheet=sheet,row=int(i)+2,selected=1,disposition='original extraction'))
    for i,r in pd.read_excel(a.trip5,sheet_name='All Samples').iterrows():
        raw=text(r.get('Sample'));sid=raw.rstrip('*');v=text(r.get('DNA Conc.'));kit=text(r.get('DNA Kit'))
        if not PAT.fullmatch(sid) or not v:continue
        repeat=raw.endswith('*')
        if not repeat:
            for previous in rows:
                if previous['sample_id']==sid and previous['source']=='master':
                    previous['selected']=0;previous['disposition']='detailed original-extraction record takes precedence'
        rows.append(dict(sample_id=sid,dna_concentration=v,dna_kit=KITS.get(kit,kit),source='trip5_detail',
                         sheet='All Samples',row=int(i)+2,selected=int(not repeat),
                         disposition='repeat extraction' if repeat else 'original extraction'))
    with open(SRC/'specimen_dna_complete.tsv','w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
    (SRC/'specimen_dna_complete.provenance.json').write_text(json.dumps({
        'workbooks':{k:{'name':getattr(a,k).name,'sha256':hashlib.sha256(getattr(a,k).read_bytes()).hexdigest()} for k in ('master','trip5','labbook')},
        'rows':len(rows),'selected_rows':sum(r['selected'] for r in rows),
        'selection':'Master records for Trips1–4; detailed original-extraction record takes precedence for Trip5; starred repeat extractions retained as unused.'},indent=2)+'\n')

if __name__=='__main__':main()
