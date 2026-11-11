"""Rebuild the twin evidence table from data/sources with the twin's own builder, compare to data/v03/mag_evidence.tsv,
and write the four MAG id lists. Usage: python 01_reproduce_sets.py OUTDIR"""
import sys, pathlib, pandas as pd
repo = pathlib.Path('/home/leechuck/Public/software/empty-quarter-digital-twin')
sys.path.insert(0, str(repo/'src'))
from eq_biodt.v03.evidence import build_bundled_evidence
out = pathlib.Path(sys.argv[1]); out.mkdir(parents=True, exist_ok=True)
m = build_bundled_evidence(out)
new = pd.read_csv(out/'mag_evidence.tsv', sep='\t'); old = pd.read_csv(repo/'data/v03/mag_evidence.tsv', sep='\t')
print('rebuilt==shipped:', new.equals(old))
sets = {'232': new.cbb_all_steps_detected, '136': new.h2_cbb_all_steps, '100': new.h2_cbb_quality_90_5, '34': new.dual_h2_co_cbb_all_steps}
for k, s in sets.items():
    print(k, int(s.sum())); new.loc[s, 'rep'].to_csv(out/f'set_{k}.txt', index=False, header=False)
