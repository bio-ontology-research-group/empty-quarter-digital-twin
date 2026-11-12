#!/usr/bin/env python3
"""Pool runs per paper sample, aggregate with the programme's r3_aggregate.py (unchanged), add the
RuBisCO extension and write one TSV per study (per sample and per run).  Standard library only.
    python3 finalize.py WORKSPACE OUTDIR
Run through Slurm (finalize.sbatch)."""
import csv, json, re, subprocess, sys
from collections import defaultdict
from pathlib import Path

W, OUT = Path(sys.argv[1]), Path(sys.argv[2])
OUT.mkdir(parents=True, exist_ok=True)
runs = list(csv.DictReader(open(W / "code/runs.tsv"), delimiter="\t"))
safe = lambda s: re.sub(r"[^A-Za-z0-9_.-]", "_", s)

def readcounts(p):
    d = {}
    if p.exists():
        for l in open(p):
            f = l.rstrip("\n").split("\t"); d[f[0]] = [int(x) for x in f[1:4]]
    return d

per = {}   # run -> info
for r in runs:
    rd = W / "runs" / r["run_accession"]
    if not (rd / "DONE_RUN").exists():
        print("MISSING", r["run_accession"]); continue
    fj = json.load(open(rd / "fastp.json"))["summary"]
    meta = next(csv.DictReader(open(rd / "screen/meta.tsv"), delimiter="\t"))
    per[r["run_accession"]] = dict(r, total_reads=fj["before_filtering"]["total_reads"],
        qc_reads=fj["after_filtering"]["total_reads"], reads_screened=int(meta["reads_screened"]),
        counts=readcounts(rd / "screen/subject_counts.tsv"), rbc=readcounts(rd / "screen/rubisco_counts.tsv"))

def build(root, groups):
    """groups: {sample_id: [run,...]} -> root/per_sample/<id>/{subject_counts,meta}; counts pooled over runs"""
    for sid, rl in groups.items():
        d = root / "per_sample" / safe(sid); d.mkdir(parents=True, exist_ok=True)
        pool = defaultdict(lambda: [0, 0, 0])
        for run in rl:
            for s, c in per[run]["counts"].items():
                for i in range(3): pool[s][i] += c[i]
        with open(d / "subject_counts.tsv", "w") as o:
            for s in sorted(pool): o.write("\t".join([s] + [str(x) for x in pool[s]]) + "\n")
        n = sum(per[x]["reads_screened"] for x in rl)
        open(d / "meta.tsv", "w").write(f"sample\treads_screened\n{sid}\t{n}\n")

by_sample = defaultdict(list)
for run, p in per.items(): by_sample[(p["study"], p["paper_sample"])].append(run)
sid_of = {k: f"{k[0]}|{k[1]}" for k in by_sample}
for name, groups in (("run", {run: [run] for run in per}), ("sample", {sid_of[k]: v for k, v in by_sample.items()})):
    root = W / f"agg_{name}"; (root / "db").mkdir(parents=True, exist_ok=True)
    for f in ("subject_lengths.tsv", "marker_labels_v2.tsv"):
        t = root / "db" / f
        if not t.exists(): t.symlink_to(W / "db" / f)
    build(root, groups)
    subprocess.check_call([sys.executable, str(W / "code/r3_aggregate_verbatim.py"), str(root), str(W / "db/mag_exclusion_union.txt"),
                           "guild_genome_equivalents_v2_r3noflagged.tsv", "db/marker_labels_v2.tsv"])

# RuBisCO extension (separate database, same reads, same thresholds; normalised by the same SCG median RPK)
rlen, n, L = {}, None, 0
for l in open(W / "db/rubisco_refs.faa"):
    if l.startswith(">"):
        if n: rlen[n] = L
        n, L = l[1:].split()[0], 0
    else: L += len(l.strip())
rlen[n] = L
def rbc_cols(counts_list, med, k):
    rpk, reads = defaultdict(float), defaultdict(int)
    for cts in counts_list:
        for s, c in cts.items():
            form = s.split("|")[0]; rpk[form] += c[k] / (3 * rlen[s] / 1000); reads[form] += c[k]
    out = {}
    for f in ("formI", "formII", "formIII", "formIV"):
        out["EXT_rbc_" + f] = f"{rpk[f] / med:.5f}" if med > 0 else "nan"
        out["EXT_reads_rbc_" + f] = reads[f]
    return out

def load(root):
    return list(csv.DictReader(open(root / "guild_genome_equivalents_v2_r3noflagged.tsv"), delimiter="\t"))
sums = {k: dict(total_reads=sum(per[r]["total_reads"] for r in v), qc_reads=sum(per[r]["qc_reads"] for r in v),
                runs=",".join(sorted(v))) for k, v in by_sample.items()}
fields_extra = ["EXT_rbc_formI", "EXT_rbc_formII", "EXT_rbc_formIII", "EXT_rbc_formIV",
                "EXT_reads_rbc_formI", "EXT_reads_rbc_formII", "EXT_reads_rbc_formIII", "EXT_reads_rbc_formIV"]
for level in ("sample", "run"):
    rows = load(W / f"agg_{level}")
    for study in sorted({p["study"] for p in per.values()}):
        outrows = []
        for g in rows:
            if level == "sample":
                st, ps = g["sample"].split("|", 1)
                if st != study: continue
                rl = by_sample[(st, ps)]; info = sums[(st, ps)]; extra = dict(paper_sample=ps)
            else:
                if per[g["sample"]]["study"] != study: continue
                rl = [g["sample"]]; p = per[rl[0]]
                info = dict(runs=rl[0], total_reads=p["total_reads"], qc_reads=p["qc_reads"]); extra = dict(paper_sample=p["paper_sample"])
            k = {50: 0, 60: 1, 70: 2}[int(g["id_floor"])]
            med = float(g["scg_median_rpk"]) if g["scg_median_rpk"] != "nan" else float("nan")
            rb = rbc_cols([per[r]["rbc"] for r in rl], med, k)
            row = dict(study=study, **extra, runs=info["runs"], id_floor=g["id_floor"], total_reads=info["total_reads"],
                       qc_reads_R1=info["qc_reads"], reads_screened=g["reads_screened"], reads_scg=g["reads_scg"],
                       scg_genes_detected=g["scg_genes_detected"], scg_median_rpk=g["scg_median_rpk"])
            for c in ("hydB_1h", "hydB_1l", "hydB_2a", "hydB_other_nife", "coxL_formI", "coxL_other", "hydB_ha",
                      "reads_hydB_1h", "reads_hydB_1l", "reads_hydB_2a", "reads_hydB_other_nife", "reads_coxL_formI", "reads_coxL_other"):
                row[c] = g[c]
            row.update(rb); outrows.append(row)
        if not outrows: continue
        fn = OUT / f"{study.lower()}_gene_capacity{'' if level == 'sample' else '_per_run'}.tsv"
        with open(fn, "w") as o:
            w = csv.DictWriter(o, fieldnames=list(outrows[0]), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(outrows)
        print("wrote", fn, len(outrows))
