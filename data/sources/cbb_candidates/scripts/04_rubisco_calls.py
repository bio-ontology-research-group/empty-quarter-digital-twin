#!/usr/bin/env python3
"""Combine DIAMOND best hits, FastTree nearest reference neighbours and active-site residues into one call per
K01601 protein. Run inside the rubisco work dir on IBEX (python with Biopython). Usage: 04_rubisco_calls.py DIR
Thresholds (stated, not tuned): confident best hit = pident >= 40 and qcovhsp >= 70; active-site set = spinach
(P00875, UniProt numbering, checked against the sequence) K175 K177 K201 D203 E204 H294 R295 H327 K334."""
import sys, os, csv, collections
from Bio import AlignIO, Phylo

d = sys.argv[1]
SITES = {175: "K", 177: "K", 201: "K", 203: "D", 204: "E", 294: "H", 295: "R", 327: "H", 334: "K"}
REFQ = "formI|P00875"

# --- DIAMOND hits (top 5 per query)
hits = collections.defaultdict(list)
for r in csv.reader(open(f"{d}/rbcL_vs_panel.tsv"), delimiter="\t"):
    hits[r[0]].append(r)

# --- active-site residues from the alignment
aln = AlignIO.read(f"{d}/all.aln", "fasta")
rows = {rec.id: str(rec.seq).upper() for rec in aln}
ref = rows[REFQ]
col_of, k = {}, 0
for c, ch in enumerate(ref):
    if ch != "-":
        k += 1
        if k in SITES:
            col_of[k] = c
assert all(ref[col_of[p]] == a for p, a in SITES.items()), "reference residues do not match expected set"

# --- tree: k nearest references by patristic distance
tree = Phylo.read(f"{d}/all.nwk", "newick")
parent, depth = {}, {}
def walk(cl, dep):
    depth[cl] = dep
    for ch in cl.clades:
        parent[ch] = cl
        walk(ch, dep + (ch.branch_length or 0.0))
sys.setrecursionlimit(100000)
walk(tree.root, 0.0)
leaves = {l.name: l for l in tree.get_terminals()}
# candidate names look like rep|locus|K01601 (two bars); references have exactly one bar and a form prefix
cands = [n for n in leaves if n.count("|") == 2]
refs = [n for n in leaves if n.count("|") == 1]
def dist(a, b):
    anc = {}
    x = a
    while True:
        anc[x] = True
        if x in parent: x = parent[x]
        else: break
    y = b
    while y not in anc:
        y = parent[y]
    return depth[a] + depth[b] - 2 * depth[y]

out = open(f"{d}/rubisco_calls.tsv", "w")
out.write("protein\trep\tlocus\tlength\tbest_hit\tbest_hit_form\tbest_pident\tbest_qcov\tbest_scov\tbest_evalue\thit_forms_top5\t"
          "tree_nn_forms_k5\ttree_nn_best\ttree_nn_dist\tactive_site\tactive_site_complete\tdiamond_call\ttree_call\tfinal_form\tconfidence\n")
for n in sorted(cands):
    rep, locus, ko = n.split("|")
    seq = rows[n]
    res = "".join(seq[col_of[p]] for p in sorted(SITES))
    complete = all(seq[col_of[p]] == a for p, a in SITES.items())
    hs = hits.get(n, [])
    if hs:
        b = hs[0]; bform = b[1].split("|")[0]
        top5 = ",".join(h[1].split("|")[0] for h in hs)
        diam = bform if (float(b[2]) >= 40 and float(b[6]) >= 70) else f"{bform}_lowconf"
        row = [b[1], bform, b[2], b[6], b[7], b[8]]
    else:
        diam = "no_hit"; top5 = ""; row = ["", "", "", "", "", ""]
    ds = sorted((dist(leaves[n], leaves[r]), r) for r in refs)[:5]
    nnf = [r.split("|")[0] for _, r in ds]
    cnt = collections.Counter(nnf)
    tcall = cnt.most_common(1)[0][0] if cnt.most_common(1)[0][1] >= 4 else "mixed"
    # final call. PRIMARY criterion: catalytic residues (carboxylase vs RuBisCO-like/form IV).
    # SECONDARY: tree + best hit, used only to split I / II / III (and to confirm IV). Disagreement -> unresolved.
    base = diam.replace("_lowconf", "")
    place = base if (base == tcall and not diam.endswith("lowconf")) else None   # placement agrees between best hit and tree
    if place is None:
        final, conf = "unresolved", "placement_discordant_or_lowconf"
    elif complete and place in ("formI", "formII", "formIII"):
        final, conf = place, "residues+placement_agree"
    elif (not complete) and place == "formIV":
        final, conf = "formIV_RLP", "residues+placement_agree"
    else:
        final, conf = "unresolved", "residues_vs_placement_disagree"
    out.write("\t".join(map(str, [n, rep, locus, len(seq.replace("-", "")), row[0], row[1], row[2], row[3], row[4], row[5],
                                  top5, ",".join(nnf), ds[0][1], f"{ds[0][0]:.3f}", res, complete, diam, tcall, final, conf])) + "\n")
out.close()
print("calls written", len(cands))
