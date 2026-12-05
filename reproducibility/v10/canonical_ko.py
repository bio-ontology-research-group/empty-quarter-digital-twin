"""Reconcile canonical Bakta/eggNOG KO evidence and record per-genome changes.

Input long table is extracted from the data descriptor's checksum-pinned archive.
The legacy input remains immutable for the sensitivity comparison.
"""
import csv
import gzip
import hashlib
import json
from pathlib import Path
from eq_biodt.v03.evidence import CBB_STEPS

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / 'data/sources'

def main():
    with gzip.open(SRC/'rep_ko_legacy.tsv.gz', 'rt') as f:
        legacy = {r[0]: set(r[1].split(',')) if r[1] else set() for r in csv.reader(f, delimiter='\t')}
    canonical = {m: set() for m in legacy}
    source = SRC/'canonical_genome_ko_long.tsv.gz'
    with gzip.open(source, 'rt') as f:
        for r in csv.DictReader(f, delimiter='\t'):
            if r['genome'] not in canonical:
                raise ValueError(f"Unknown genome: {r['genome']}")
            if float(r['count']) > 0:
                canonical[r['genome']].add(r['ko'].removeprefix('ko:'))
    def complete(k):
        return all(k & set(v) for v in CBB_STEPS.values())
    changes = {m: {'added': sorted(canonical[m]-legacy[m]), 'removed': sorted(legacy[m]-canonical[m]),
                   'legacy_complete_cbb': complete(legacy[m]), 'canonical_complete_cbb': complete(canonical[m])}
               for m in legacy if canonical[m] != legacy[m]}
    target = SRC/'rep_ko_v2.tsv.gz'
    with open(target, 'wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw, mtime=0) as f:
            for m, k in canonical.items():
                f.write((m+'\t'+','.join(sorted(k))+'\n').encode())
    manifest_path=SRC/'manifest.json'
    manifest=json.loads(manifest_path.read_text())
    entry=manifest['sources']['corrected_full_MAG_KOs']
    entry['sha256']=hashlib.sha256(target.read_bytes()).hexdigest()
    entry['provenance']='Canonical Bakta/eggNOG annotations of the data descriptor'
    entry['archive_sha256']='6eaeefcd31a44101fbb8629c2d7232e01160fe5257fd606f9cb09ac2afee1518'
    manifest_path.write_text(json.dumps(manifest, indent=2)+'\n')
    out={'genomes': len(canonical), 'changed_genomes': len(changes),
         'legacy_distinct_kos':len(set.union(*legacy.values())),
         'canonical_distinct_kos':len(set.union(*canonical.values())),
         'legacy_cbb':sum(map(complete,legacy.values())), 'canonical_cbb':sum(map(complete,canonical.values())),
         'cbb_changed_genomes':[m for m,v in changes.items() if v['legacy_complete_cbb']!=v['canonical_complete_cbb']],
         'changes': changes, 'input_sha256':hashlib.sha256(source.read_bytes()).hexdigest()}
    (ROOT/'reviews/v10/canonical_ko_sensitivity.json').write_text(json.dumps(out,indent=2)+'\n')
    print({k:v for k,v in out.items() if k!='changes'})

if __name__=='__main__':
    main()
