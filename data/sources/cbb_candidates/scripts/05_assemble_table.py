#!/usr/bin/env python3
"""Assemble candidates/cbb_candidate_evidence.tsv and candidates/gate_counts.json from:
  - the four reproduced sets (01_reproduce_sets.py output, SETDIR)
  - data/v03/mag_evidence.tsv (completeness, contamination; identical to the rebuild, checked in step 01)
  - GUNC table pulled from IBEX (gunc_per_mag.tsv: per_mag_current_cellularity.tsv columns)
  - data/sources/atmo_classification_v2.tsv.gz (hydrogenase groups, pident, qcov per protein)
  - IBEX extract/candidate_genes.tsv, rubisco/rubisco_calls.tsv (pulled to FROMIBEX)
Usage: 05_assemble_table.py SETDIR GUNC_TSV FROMIBEX OUTDIR
"""
import sys, json, pandas as pd, numpy as np
setdir, gunc_tsv, ib, out = sys.argv[1:5]
REPO = "/home/leechuck/Public/software/empty-quarter-digital-twin"
ev = pd.read_csv(f"{REPO}/data/v03/mag_evidence.tsv", sep="\t")
sets = {k: set(open(f"{setdir}/set_{k}.txt").read().split()) for k in ("232", "136", "100", "34")}
gu = pd.read_csv(gunc_tsv, sep="\t").set_index("mag_id")
atmo = pd.read_csv(f"{REPO}/data/sources/atmo_classification_v2.tsv.gz", sep="\t")
TW = ["[NiFe]_Group_1h", "[NiFe]_Group_1l", "[NiFe]_Group_2a"]
hy = atmo[(atmo.marker == "hydB") & atmo.assignment.isin(TW)]
hy_all = atmo[atmo.marker == "hydB"]
genes = pd.read_csv(f"{ib}/candidate_genes.tsv", sep="\t")
status = pd.read_csv(f"{ib}/resolve_status.tsv", sep="\t").set_index("rep")
rub = pd.read_csv(f"{ib}/rubisco_calls.tsv", sep="\t")
BONA = {"formI", "formII"}          # formIII is archaeal/non-CBB; reported separately, not counted as bona fide here

rows = []
for rep in sorted(sets["232"]):
    e = ev.set_index("rep").loc[rep]
    r = {"mag_id": rep}
    for k in ("232", "136", "100", "34"):
        r[f"in_{k}"] = rep in sets[k]
    r["completeness"], r["contamination"] = e.completeness, e.contamination
    r["gunc_status"] = gu.loc[rep, "gunc_status"]
    r["gunc_css"] = gu.loc[rep, "gunc_clade_separation_score"]
    r["resolve_status"] = status.loc[rep, "status"] if rep in status.index else "NOT_RUN"
    g = genes[genes.rep == rep]
    rb = rub[rub.rep == rep]
    kg = g[g.marker == "rbcL"]
    r["rubisco_K01601_n"] = len(kg["locus_tag"].unique())
    # per-protein forms: locus:final_form(best-hit pident;active-site complete)
    r["rubisco_forms"] = ";".join(f"{x.locus}:{x.final_form}({x.best_pident:.0f}%;{'AS+' if x.active_site_complete else 'AS-'})" if pd.notna(x.best_pident) else f"{x.locus}:{x.final_form}(nohit;{'AS+' if x.active_site_complete else 'AS-'})" for x in rb.itertuples())
    bona = rb[rb.final_form.isin(BONA)]
    r["has_bona_fide_rubisco"] = bool(len(bona))
    r["has_bona_fide_rubisco_active_site"] = bool(len(bona[bona.active_site_complete]))
    r["has_formIII_only"] = bool(len(rb[rb.final_form == "formIII"]) and not len(bona))
    r["n_formIV_proteins"] = int((rb.final_form == "formIV_RLP").sum())
    r["n_unresolved_proteins"] = int((rb.final_form == "unresolved").sum())
    pk = g[g.marker == "prk"]
    r["has_prk"] = bool(len(pk))
    r["prk_KOs"] = ",".join(sorted(pk.KO.unique()))
    # hydrogenase (twin groups) from the twin's own classification table
    h = hy[hy.rep_id == rep].sort_values("pident", ascending=False)
    r["hydrogenase_groups"] = ",".join(sorted({a.replace("[NiFe]_Group_", "") for a in h.assignment}))
    r["hydrogenase_best_identity"] = h.pident.iloc[0] if len(h) else np.nan
    r["hydrogenase_best_coverage"] = h.qcov.iloc[0] if len(h) else np.nan
    r["hydrogenase_n_proteins"] = len(h)
    r["hydrogenase_floor30_50_any"] = bool(((h.pident >= 30) & (h.qcov >= 50)).any()) if len(h) else False
    r["hydrogenase_floor30_50_all"] = bool(((h.pident >= 30) & (h.qcov >= 50)).all()) if len(h) else False
    r["hydrogenase_proteins"] = ";".join(f"{x.protein_id}:{x.assignment.replace('[NiFe]_Group_','')}({x.pident}%/{x.qcov}%)" for x in h.itertuples())
    r["other_hydB_groups"] = ",".join(sorted({a.replace("[NiFe]_Group_", "") for a in hy_all[(hy_all.rep_id == rep) & ~hy_all.assignment.isin(TW)].assignment}))
    # same-contig test between typed hydrogenase proteins and K01601 / bona fide / PRK genes
    gl = g.set_index("locus_tag")
    hc = {l: gl.loc[l, "contig"] for l in h.protein_id if l in gl.index} if len(h) else {}
    hc = {k: (v if isinstance(v, str) else v.iloc[0]) for k, v in hc.items()}
    r["h2ase_contigs"] = ",".join(sorted(set(hc.values())))
    r["rbcL_contigs"] = ",".join(sorted(set(kg.contig)))
    bl = set(bona.locus)
    bc = set(kg[kg.locus_tag.isin(bl)].contig)
    r["bona_fide_rbcL_contigs"] = ",".join(sorted(bc))
    r["prk_contigs"] = ",".join(sorted(set(pk.contig)))
    if not r["in_136"]:
        r["same_contig_h2ase_rubisco"] = "NA_no_typed_h2ase"
        r["same_contig_h2ase_bona_fide_rubisco"] = "NA_no_typed_h2ase"
    elif r["resolve_status"] != "OK" or not hc or not len(kg):
        r["same_contig_h2ase_rubisco"] = "unknown"
        r["same_contig_h2ase_bona_fide_rubisco"] = "unknown"
    else:
        r["same_contig_h2ase_rubisco"] = str(bool(set(hc.values()) & set(kg.contig))).lower()
        r["same_contig_h2ase_bona_fide_rubisco"] = str(bool(set(hc.values()) & bc)).lower() if bc else "no_bona_fide_rubisco"
    # contig context for the nearest pair: contig length, GC difference vs genome, depth ratio
    r["n_contigs_in_rep"] = int(g.n_contigs_rep.iloc[0]) if len(g) else np.nan
    if len(g):
        ctx = g[(g.marker.isin(["rbcL", "hydB"]))].drop_duplicates(["locus_tag", "marker"])
        hl = set(h.protein_id) if len(h) else set()
        sub = ctx[((ctx.marker == "hydB") & ctx.locus_tag.isin(hl)) | (ctx.marker == "rbcL")]
        r["h2ase_contig_len_min"] = sub[sub.marker == "hydB"].contig_len.min() if (sub.marker == "hydB").any() else np.nan
        r["rbcL_contig_len_min"] = sub[sub.marker == "rbcL"].contig_len.min() if (sub.marker == "rbcL").any() else np.nan
        r["max_abs_gc_dev_from_genome"] = (sub.contig_gc - sub.genome_gc).abs().max() if len(sub) else np.nan
        d = pd.to_numeric(sub.contig_depth, errors="coerce"); gd = pd.to_numeric(sub.genome_depth_lenweighted, errors="coerce")
        ratio = (d / gd).dropna()
        r["depth_ratio_range_vs_genome"] = f"{ratio.min():.2f}-{ratio.max():.2f}" if len(ratio) else "NA"
    r["source_files"] = ("data/sources/rep_ko_v2.tsv.gz;data/sources/atmo_classification_v2.tsv.gz;data/sources/refined_mag_manifest.tsv.gz;"
                         "IBEX:rob/metagenomics/rebuild_20260729/defensome_v2/current_cellularity_r232/summary/per_mag_current_cellularity.tsv;"
                         "IBEX:hohndor/eq_biodt_cbb_review_20261111/{extract/candidate_genes.tsv,rubisco/rubisco_calls.tsv}")
    rows.append(r)
T = pd.DataFrame(rows)
T.to_csv(f"{out}/cbb_candidate_evidence.tsv", sep="\t", index=False)

# ---- gate counts
def cnt(mask):
    return {k: int((T[f"in_{k}"] & mask).sum()) for k in ("232", "136", "100", "34")}
G = {}
G["ungated"] = cnt(pd.Series(True, index=T.index))
G["gunc_pass"] = cnt(T.gunc_status.eq("pass"))
G["gunc_not_fail (pass or unscored)"] = cnt(~T.gunc_status.eq("fail"))
G["gunc_fail"] = cnt(T.gunc_status.eq("fail"))
G["gunc_unscored"] = cnt(T.gunc_status.str.startswith("unscored"))
G["bona_fide_rubisco(I/II)"] = cnt(T.has_bona_fide_rubisco)
G["bona_fide_rubisco(I/II)+active_site_complete"] = cnt(T.has_bona_fide_rubisco_active_site)
G["bona_fide_rubisco+PRK"] = cnt(T.has_bona_fide_rubisco & T.has_prk)
G["bona_fide_active_site+PRK"] = cnt(T.has_bona_fide_rubisco_active_site & T.has_prk)
G["gunc_pass+bona_fide+PRK"] = cnt(T.gunc_status.eq("pass") & T.has_bona_fide_rubisco & T.has_prk)
G["gunc_pass+bona_fide_active_site+PRK"] = cnt(T.gunc_status.eq("pass") & T.has_bona_fide_rubisco_active_site & T.has_prk)
G["h2ase_id>=30_cov>=50 (any typed protein)"] = cnt(T.hydrogenase_floor30_50_any)
G["h2ase_id>=30_cov>=50 (all typed proteins)"] = cnt(T.hydrogenase_floor30_50_all)
G["all gates: gunc_pass+bona_fide_active_site+PRK+h2ase_floor(any)"] = cnt(T.gunc_status.eq("pass") & T.has_bona_fide_rubisco_active_site & T.has_prk & T.hydrogenase_floor30_50_any)
G["same_contig_h2ase_rubisco==true (136/100/34 only)"] = cnt(T.same_contig_h2ase_rubisco.eq("true"))
G["same_contig_h2ase_rubisco==unknown"] = cnt(T.same_contig_h2ase_rubisco.eq("unknown"))
G["same_contig_h2ase_bona_fide==true"] = cnt(T.same_contig_h2ase_bona_fide_rubisco.eq("true"))
json.dump(G, open(f"{out}/gate_counts.json", "w"), indent=1)
for k, v in G.items():
    print(f"{k:70s} {v}")
