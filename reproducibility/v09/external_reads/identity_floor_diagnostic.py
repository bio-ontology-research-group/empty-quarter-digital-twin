#!/usr/bin/env python3
"""Fraction of marker reads surviving the 60 and 70 % identity floors relative to the 50 % floor, external vs
Rub' al-Khali validation samples.  python3 identity_floor_diagnostic.py DERIVED_DIR RAK_AGG_TSV OUT_TSV"""
import sys, glob, pandas as pd
DER, RAK, OUT = sys.argv[1:4]
ext = pd.concat([pd.read_csv(f, sep="\t") for f in glob.glob(f"{DER}/*_gene_capacity.tsv")])
ext["group"] = ext.study
rak = pd.read_csv(RAK, sep="\t"); rak["group"] = "RubAlKhali(n=3 validation)"
rak["paper_sample"] = rak["sample"]
groups = {"hydB_all": ["reads_hydB_1l", "reads_hydB_1h", "reads_hydB_2a", "reads_hydB_other_nife"],
          "hydB_1l+1h": ["reads_hydB_1l", "reads_hydB_1h"], "coxL_all": ["reads_coxL_formI", "reads_coxL_other"],
          "coxL_formI": ["reads_coxL_formI"], "scg": ["reads_scg"]}
rows = []
for df in (ext, rak):
    for g, d in df.groupby("group"):
        for name, cols in groups.items():
            p = d.assign(v=d[cols].sum(axis=1)).pivot(index="paper_sample", columns="id_floor", values="v")
            rows.append(dict(group=g, marker=name, n=len(p), frac60_of_50=(p[60] / p[50]).median(), frac70_of_50=(p[70] / p[50]).median(),
                             min60=(p[60] / p[50]).min(), max60=(p[60] / p[50]).max()))
r = pd.DataFrame(rows); r.to_csv(OUT, sep="\t", index=False, float_format="%.3f"); print(r.to_string())
