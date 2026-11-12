#!/usr/bin/env python3
"""Spearman per gene: our read-level capacity vs published abundances (tidy tables). Writes concordance tables.
   python3 compare_published.py DERIVED_DIR TIDY_DIR OUT_TSV"""
import sys
import pandas as pd
from scipy.stats import spearmanr
DER, TID, OUT = sys.argv[1:4]
Z = lambda d, cols: d[cols].sum(axis=1)
MAP = {
 "ortiz2021": {"CoxL abundance": {"coxL_formI": ["coxL_formI"], "coxL_all": ["coxL_formI", "coxL_other"]},
               "NiFe abundance (all NiFe hydrogenases pooled; 1h/1l not split in available table)": {"NiFe_all": ["hydB_1h", "hydB_1l", "hydB_2a", "hydB_other_nife"], "1h+1l": ["hydB_1h", "hydB_1l"]},
               "RbcL abundance": {"EXT_rbcL_formI+II": ["EXT_rbc_formI", "EXT_rbc_formII"]}},
 "hutchinson2026": {"NiFe Group 1h abundance": {"hydB_1h": ["hydB_1h"]}, "NiFe Group 1l abundance": {"hydB_1l": ["hydB_1l"]},
               "NiFe Group 1 (total) abundance": {"1h+1l": ["hydB_1h", "hydB_1l"]},
               "CoxL abundance": {"coxL_formI": ["coxL_formI"], "coxL_all": ["coxL_formI", "coxL_other"]},
               "RbcL abundance": {"EXT_rbcL_formI+II": ["EXT_rbc_formI", "EXT_rbc_formII"]}},
 "ray2022": {"hylL normalised copy number (Group 1l-[NiFe]-hydrogenase large subunit)": {"hydB_1l": ["hydB_1l"]},
             "hhyL normalised copy number (Group 1h-[NiFe]-hydrogenase large subunit)": {"hydB_1h": ["hydB_1h"]},
             "hucL normalised copy number (Group 2a-[NiFe]-hydrogenase large subunit)": {"hydB_2a": ["hydB_2a"]},
             "hhmL normalised copy number (Group 1m-[NiFe]-hydrogenase large subunit)": {"hydB_other_nife(proxy: 1m is in the other-NiFe control)": ["hydB_other_nife"]},
             "coxL normalised copy number (Aerobic carbon-monoxide dehydrogenase large subunit)": {"coxL_formI": ["coxL_formI"], "coxL_all": ["coxL_formI", "coxL_other"]}},
}
for f, cols in (("rbcL1A", ["EXT_rbc_formI"]),):
    pass
rows = []
for study, m in MAP.items():
    der = pd.read_csv(f"{DER}/{study}_gene_capacity.tsv", sep="\t")
    tid = pd.read_csv(f"{TID}/{study}_tidy.tsv", sep="\t")
    tid = tid[tid.sample_id.notna()]
    if study == "ray2022":   # RbcL forms: sum of published 1A-1E (form I), 2, 3, 4
        for lab, pubs, ours in (("rbcL_formI(1A-1E)", [f"rbcL1{x}" for x in "ABCDE"], ["EXT_rbc_formI"]), ("rbcL_formII", ["rbcL2"], ["EXT_rbc_formII"]),
                                ("rbcL_formIII", ["rbcL3"], ["EXT_rbc_formIII"]), ("rbcL_formIV", ["rbcL4"], ["EXT_rbc_formIV"])):
            m[lab + "#"] = (pubs, ours)
    for floor in (50, 60, 70):
        d = der[der.id_floor == floor].set_index("paper_sample")
        for pub, targets in m.items():
            if pub.endswith("#"):
                continue
        for pub, targets in list(m.items()):
            if pub.endswith("#"):
                lab, (pubs, ours) = pub[:-1], targets
                t = tid[tid.measured_variable.str.split(" ").str[0].isin(pubs) & ~tid.sample_id.str.startswith("SITE")]
                v = t.groupby("sample_id").value.sum()
                x = d[ours].sum(axis=1)
                j = pd.concat([v.rename("pub"), x.rename("ours")], axis=1).dropna()
                r = spearmanr(j.pub, j.ours)
                rows.append(dict(study=study, gene=lab + " [EXT]", id_floor=floor, n=len(j), spearman=r[0], p=r[1])); continue
            t = tid[tid.measured_variable == pub & True if False else tid.measured_variable == pub]
            t = t[~t.sample_id.astype(str).str.startswith("SITE")]
            v = t.groupby("sample_id").value.mean()
            for lab, cols in targets.items():
                x = d[cols].sum(axis=1)
                j = pd.concat([v.rename("pub"), x.rename("ours")], axis=1).dropna()
                r = spearmanr(j.pub, j.ours)
                rows.append(dict(study=study, gene=lab + (" [EXT]" if lab.startswith("EXT") else ""), published_variable=pub.split(" (")[0].split(" normalised")[0],
                                 id_floor=floor, n=len(j), spearman=r[0], p=r[1]))
pd.DataFrame(rows).to_csv(OUT, sep="\t", index=False, float_format="%.4g")
print(pd.DataFrame(rows).to_string())
