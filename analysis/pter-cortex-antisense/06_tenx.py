"""Single-nucleus reads from human brain (10x Genomics multiome "Frozen human healthy brain tissue (3k)"):
which cells carry the minus-strand (C1QL3-direction) RNA over PTER's last exon, and does 10x counting assign it to PTER?

Nuclei are typed from the filtered gene matrix by mean log-normalised marker expression (neurons RBFOX3, SNAP25, SYT1,
GAD1, GAD2, SLC17A7; astrocytes GFAP, AQP4, SLC1A2, GJA1, ALDH1L1; microglia P2RY12, CX3CR1, CSF1R, C3, PTPRC;
oligodendrocytes MBP, PLP1, MOG, MOBP, ST18; OPCs PDGFRA, VCAN, CSPG4; endothelial CLDN5, FLT1); a nucleus whose best
score is 0 or within 0.05 of the second best is unassigned. In this 3' chemistry the read aligns in the sense of the
RNA, so a minus-strand read is C1QL3-direction. Unique UMIs (cell barcode + UMI) with MAPQ 255 are counted per window.
Outputs: results/tenx_umis.tsv (window x strand x cell class), results/tenx_notes.tsv (gene tags and 3' end positions).
"""
import collections
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import pysam
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

A = Path(__file__).resolve().parent
D = DATA / "pter-cortex-antisense" / "tenx"
RES = A / "results"
RES.mkdir(exist_ok=True)

f = h5py.File(D / "human_brain_3k_filtered_feature_bc_matrix.h5", "r")["matrix"]
bc = [b.decode() for b in f["barcodes"][:]]
names = [x.decode() for x in f["features"]["name"][:]]
ftype = [x.decode() for x in f["features"]["feature_type"][:]]
M = sp.csc_matrix((f["data"][:], f["indices"][:], f["indptr"][:]), shape=tuple(f["shape"][:]))
gex = np.array([t == "Gene Expression" for t in ftype])
Mg = M[gex].tocsr()
gnames = [n for n, k in zip(names, gex) if k]
gi = {n: i for i, n in enumerate(gnames)}
tot = np.asarray(Mg.sum(0)).ravel()
markers = dict(neuron=["RBFOX3", "SNAP25", "SYT1", "GAD1", "GAD2", "SLC17A7"],
               astrocyte=["GFAP", "AQP4", "SLC1A2", "GJA1", "ALDH1L1"],
               microglia=["P2RY12", "CX3CR1", "CSF1R", "C3", "PTPRC"],
               oligodendrocyte=["MBP", "PLP1", "MOG", "MOBP", "ST18"],
               OPC=["PDGFRA", "VCAN", "CSPG4"], endothelial=["CLDN5", "FLT1"])
scale = 1e4 / np.maximum(tot, 1)
S = np.vstack([np.log1p(Mg[[gi[g] for g in gs if g in gi]].toarray() * scale).mean(0) for gs in markers.values()])
ks = list(markers)
srt = np.sort(S, 0)
cls = np.array([ks[b] for b in S.argmax(0)], dtype=object)
cls[(srt[-1] <= 0) | (srt[-1] - srt[-2] < 0.05)] = "unassigned"
cell_cls = dict(zip(bc, cls))
classes = sorted(set(cls))

WIN = {"W": (16510763, 16515220), "I": (16511046, 16513733), "pter_upstream": (16436940, 16511045)}
bam = pysam.AlignmentFile(str(D / "human_brain_3k_gex_chr10_pter.bam"))
umis = collections.defaultdict(set)
first = {}   # first record seen per (cell, UMI, strand): 3' end, gene tag
for r in bam.fetch("chr10", 16436000, 16522000):
    if r.is_secondary or r.is_supplementary or r.is_unmapped or r.mapping_quality < 255:
        continue
    if not (r.has_tag("CB") and r.has_tag("UB")):
        continue
    cb = r.get_tag("CB")
    if cb not in cell_cls:
        continue
    strand = "-" if r.is_reverse else "+"
    key = (cb, r.get_tag("UB"), r.is_reverse)
    if key not in first:
        first[key] = (r.reference_start + 1 if r.is_reverse else r.reference_end, r.get_tag("GN") if r.has_tag("GN") else "")
    blocks = r.get_blocks()
    for w, (lo, hi) in WIN.items():
        if any(min(b, hi) - max(a, lo - 1) > 0 for a, b in blocks):
            umis[(w, strand, cell_cls[cb])].add((cb, r.get_tag("UB")))
rows = []
for w in WIN:
    for s in "+-":
        for c in classes:
            rows.append(dict(window=w, strand=s, cell_class=c, umis=len(umis[(w, s, c)])))
for c in classes:
    rows.append(dict(window="nuclei", strand="", cell_class=c, umis=int((cls == c).sum())))
    for g in ("PTER", "C1QL3"):
        v = np.asarray(Mg[gi[g]].todense()).ravel()
        rows.append(dict(window=f"matrix_{g}", strand="", cell_class=c, umis=int(v[cls == c].sum())))
pd.DataFrame(rows).to_csv(RES / "tenx_umis.tsv", sep="\t", index=False)

notes = []
neu_minus = [(e, gn) for (cb, ub, rev), (e, gn) in first.items() if rev and cell_cls[cb] == "neuron"]
notes.append(dict(item="neuron_minus_umis_locus", value=len(neu_minus)))
notes.append(dict(item="neuron_minus_umis_tagged_PTER", value=sum("PTER" in gn.split(";") for e, gn in neu_minus)))
mg_plus = [e for (cb, ub, rev), (e, gn) in first.items() if not rev and cell_cls[cb] == "microglia"]
notes.append(dict(item="microglia_plus_umis_locus", value=len(mg_plus)))
notes.append(dict(item="microglia_plus_umis_end_in_PTER_exon1_to_intron2",
                  value=sum(16436940 <= e <= 16484336 for e in mg_plus)))
pd.DataFrame(notes).to_csv(RES / "tenx_notes.tsv", sep="\t", index=False)
t = pd.DataFrame(rows)
print(t.pivot_table(index=["window", "strand"], columns="cell_class", values="umis", aggfunc="sum").to_string())
print(pd.DataFrame(notes).to_string())
