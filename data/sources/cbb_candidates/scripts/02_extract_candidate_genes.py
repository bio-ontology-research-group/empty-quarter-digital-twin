#!/usr/bin/env python3
"""Run on IBEX (via sbatch 02_extract.sbatch). For each of the 232 CBB candidate reps, resolve the per-bin
Bakta/eggNOG annotation, restrict genes to the contigs the representative actually contains (needed for _sub
reps), and write one row per gene carrying K01601, K00855/K28462, K01602, K06281 or K03520, with contig,
coordinates, contig length, GC and SemiBin mean depth. Also writes protein FASTA files.
Resolution logic copied from repko_2_submap.py / lifeonair_2_type_guild.sh (empty-quarter-proteome).
Usage: 02_extract_candidate_genes.py REPLIST OUTDIR
"""
import csv, os, sys, gzip, glob

M = "/ibex/scratch/projects/c2014/rob/metagenomics"
T = "/ibex/scratch/projects/c2014/EmptyQuarter_Data/processed/sequencing-results/sites"
D = f"{M}/05_refine/_drep/out/dereplicated_genomes"
KOS = {"K01601": "rbcL", "K00855": "prk", "K28462": "prk", "K01602": "rbcS", "K06281": "hydB", "K03520": "coxL"}
meta = {r["sample"]: r for r in csv.DictReader(open(f"{M}/metadata/sample_metadata.tsv"), delimiter="\t")}


def seqs(path, gz=False):
    """[(name, length, gc_count)] in file order."""
    op = gzip.open if gz else open
    out, name, n, gc = [], None, 0, 0
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    out.append((name, n, gc))
                name, n, gc = line[1:].split()[0], 0, 0
            else:
                s = line.strip().upper(); n += len(s); gc += s.count("G") + s.count("C")
    if name is not None:
        out.append((name, n, gc))
    return out


def read_faa(path):
    name, seq = None, []
    for line in open(path):
        if line.startswith(">"):
            if name is not None:
                yield name, "".join(seq)
            name = line[1:].split()[0]; seq = []
        else:
            seq.append(line.strip())
    if name is not None:
        yield name, "".join(seq)


def emapper_hits(path):
    hits, hdr = {}, None
    fh = gzip.open(path, "rt") if path.endswith(".gz") else open(path)
    for line in fh:
        if line.startswith("#query"):
            hdr = line.lstrip("#").rstrip("\n").split("\t"); continue
        if line.startswith("#") or not hdr:
            continue
        row = dict(zip(hdr, line.rstrip("\n").split("\t")))
        ko = row.get("KEGG_ko", "-")
        if ko in ("-", ""):
            continue
        ks = [k.replace("ko:", "") for k in ko.split(",")]
        hit = [k for k in ks if k in KOS]
        if hit:
            hits[row["query"]] = (hit, row.get("evalue", ""), row.get("score", ""), row.get("max_annot_lvl", ""), row.get("Description", ""))
    return hits


def depth_table(base_bin):
    """contig -> mean depth from SemiBin *_data_cov.csv (first column set), if present."""
    for p in glob.glob(f"{base_bin}/*data_cov.csv"):
        d = {}
        for i, line in enumerate(open(p)):
            if i == 0:
                continue
            c = line.rstrip("\n").split(",")
            try:
                d[c[0]] = float(c[1])
            except (ValueError, IndexError):
                pass
        return d, os.path.basename(p)
    return {}, ""


reps = [l.strip() for l in open(sys.argv[1]) if l.strip()]
out = sys.argv[2]; os.makedirs(out, exist_ok=True)
G = open(f"{out}/candidate_genes.tsv", "w")
G.write("rep\tlocus_tag\tmarker\tKO\tcontig\tbakta_contig\tstart\tstop\tstrand\taa_len\tcontig_len\tcontig_gc\tgenome_gc\tcontig_depth\tgenome_depth_lenweighted\tn_contigs_rep\tevalue\tscore\tmax_annot_lvl\tproduct\tbakta_product\n")
S = open(f"{out}/resolve_status.tsv", "w"); S.write("rep\tstatus\tdetail\tannotation_dir\tdepth_file\n")
fa = {k: open(f"{out}/{k}.faa", "w") for k in ("rbcL", "prk", "hydB", "rbcS", "coxL")}

for rep in reps:
    s = rep.split("__")[0]; rest = rep.split("__", 1)[1] if "__" in rep else ""
    m = meta.get(s)
    if rest.startswith("single_"): mode, local = "single_sample", rest[7:]
    elif rest.startswith("self_"): mode, local = "self_supervised", rest[5:]
    else: mode, local = "self_supervised", rest          # 48PRr1 naming exception (documented in PIPELINE_GUIDE s11)
    if not m:
        S.write(f"{rep}\tNO_METADATA\t\t\t\n"); continue
    base = f"{T}/{m['trip']}/site{m['site']}/{s}/wgs"
    is_sub = local.endswith("_sub"); parent = local[:-4] if is_sub else local
    adir = f"{base}/annotation/{mode}"
    cand = [parent] + ([local] if is_sub else [])
    ann = None
    for lc in cand:
        p = f"{adir}/eggnog/{lc}/{lc}.emapper.annotations"
        if os.path.exists(p) or os.path.exists(p + ".gz"):
            ann = lc; break
    if ann is None and mode == "self_supervised" and not rest.startswith("self_"):
        # try both modes for the naming exception
        for md in ("single_sample", "self_supervised"):
            p = f"{base}/annotation/{md}/eggnog/{parent}/{parent}.emapper.annotations"
            if os.path.exists(p) or os.path.exists(p + ".gz"):
                mode, adir, ann = md, f"{base}/annotation/{md}", parent; break
    if ann is None:
        S.write(f"{rep}\tNO_ANNOTATION\t\t{adir}\t\n"); continue
    emap = f"{adir}/eggnog/{ann}/{ann}.emapper.annotations"
    if not os.path.exists(emap):
        emap += ".gz"
    btsv = f"{adir}/bakta/{ann}/{ann}.tsv"; bfna = f"{adir}/bakta/{ann}/{ann}.fna"; bfaa = f"{adir}/bakta/{ann}/{ann}.faa"
    if not all(os.path.exists(x) for x in (btsv, bfna, bfaa)):
        S.write(f"{rep}\tBAKTA_MISSING\t\t{adir}\t\n"); continue
    repc = seqs(f"{D}/{rep}.fa")                              # contigs of the representative (original names)
    K = seqs(bfna)                                            # Bakta contigs, in input order
    raw = f"{base}/binning/{mode}/output_bins/{parent}.fa.gz"
    if os.path.exists(raw):
        R = seqs(raw, True)
    else:
        R = repc if not is_sub else None
    if R is None or len(R) != len(K) or any(R[i][1] != K[i][1] for i in range(len(R))):
        S.write(f"{rep}\tCONTIG_ORDER_MISMATCH\tn_raw={None if R is None else len(R)} n_bakta={len(K)}\t{adir}\t\n"); continue
    name_of = {K[i][0]: R[i][0] for i in range(len(R))}
    repnames = {n for n, _, _ in repc}
    keep = {c for c, o in name_of.items() if o in repnames}
    clen = {n: (l, g) for n, l, g in repc}
    tot_len = sum(l for _, l, _ in repc); gen_gc = sum(g for _, _, g in repc) / tot_len if tot_len else float("nan")
    dep, depfile = depth_table(f"{base}/binning/{mode}")
    gdep = (sum(dep.get(n, 0) * l for n, l, _ in repc) / tot_len) if dep and tot_len else float("nan")
    hits = emapper_hits(emap)
    coords = {}
    for line in open(btsv):
        if line.startswith("#"): continue
        c = line.rstrip("\n").split("\t")
        if len(c) >= 6 and c[5] in hits:
            coords[c[5]] = c
    prot = dict(read_faa(bfaa))
    nrows = 0
    for locus, (hit, ev, sc, lvl, desc) in hits.items():
        c = coords.get(locus)
        if c is None or c[0] not in keep:
            continue
        orig = name_of[c[0]]
        L, g = clen[orig]
        for ko in hit:
            mk = KOS[ko]
            G.write("\t".join(map(str, [rep, locus, mk, ko, orig, c[0], c[2], c[3], c[4], len(prot.get(locus, "")), L,
                                         f"{g/L:.4f}", f"{gen_gc:.4f}", f"{dep[orig]:.3f}" if orig in dep else "NA",
                                         f"{gdep:.3f}" if dep else "NA", len(repc), ev, sc, lvl, desc,
                                         (c[7] if len(c) > 7 else "")])) + "\n")
            if locus in prot:
                fa[mk].write(f">{rep}|{locus}|{ko}\n{prot[locus]}\n")
            nrows += 1
    S.write(f"{rep}\tOK\tgene_rows={nrows};is_sub={is_sub}\t{adir}/{{eggnog,bakta}}/{ann}\t{depfile}\n")
for f in list(fa.values()) + [G, S]:
    f.close()
