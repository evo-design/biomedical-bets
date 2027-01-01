#!/usr/bin/env python3
"""Reciprocal best hits and best-isoform identity for gap and control pairs.

Proteomes: one protein per protein-coding gene on the primary assembly (patches and alternative haplotypes removed),
the protein Compara 116 uses or else the longest; the exact proteins of the identity test are used for the query
pairs (RefSeq proteins added to the mouse proteome where Ensembl has none). MMseqs2 easy-search both ways
(sensitivity 7.5, up to 500 hits, E-value 1e-3). A pair is a reciprocal best hit if each protein's top-scoring hit
(ties allowed) is the other. Best-isoform identity: the identity of the human protein to the best of all Ensembl 116
translations of the mouse partner gene.

Needs MMSEQS (environment variable; default: on PATH). Writes results/rbh.tsv.
"""
import gzip
import os
import subprocess
import numpy as np
import pandas as pd
from Bio import SeqIO
from Bio.Align import PairwiseAligner, substitution_matrices
from common import DATA, WORK, RES, PEP_HUMAN, PEP_MOUSE, COMPARA_HUMAN, COMPARA_MOUSE

MM = os.environ.get("MMSEQS", "mmseqs")
THREADS = os.environ.get("THREADS", "16")
W = WORK / "mmseqs"; W.mkdir(parents=True, exist_ok=True)

def load(fn):
    seqs, g2p = {}, {}
    with gzip.open(fn, "rt") as f:
        for rec in SeqIO.parse(f, "fasta"):
            pid = rec.id.split(".")[0]
            h = dict(kv.split(":", 1) for kv in rec.description.split()[1:] if ":" in kv)
            if h.get("gene_biotype") != "protein_coding":
                continue
            loc = rec.description.split()[2]
            if loc.startswith("scaffold:") and loc.split(":")[2][:2] not in ("KI", "GL", "JH", "MU"):
                continue
            seqs[pid] = str(rec.seq).rstrip("*").replace("*", "X")
            g2p.setdefault(h["gene"].split(".")[0], []).append(pid)
    return seqs, g2p
hs, hg2p = load(PEP_HUMAN); ms, mg2p = load(PEP_MOUSE)
def compara_map(path):
    m = {}
    for ch in pd.read_csv(path, sep="\t", chunksize=3_000_000, usecols=["gene_stable_id", "protein_stable_id"], dtype=str):
        ch = ch.drop_duplicates(); m.update(dict(zip(ch.gene_stable_id, ch.protein_stable_id)))
    return m
hcm, mcm = compara_map(COMPARA_HUMAN), compara_map(COMPARA_MOUSE)
def canon(g2p, seqs, cm):
    out = {}
    for g, ps in g2p.items():
        p = cm.get(g)
        out[g] = p if p in seqs else max(ps, key=lambda x: len(seqs[x]))
    return out
hcan, mcan = canon(hg2p, hs, hcm), canon(mg2p, ms, mcm)
idt = pd.read_csv(RES / "identity.tsv", sep="\t", dtype={"persistent": str})
refseq = {r.id.split(".")[0]: str(r.seq) for r in SeqIO.parse(DATA / "refseq/refseq_fallback.faa", "fasta")}
mouse_extra = {}
for r in idt.itertuples():
    if r.msrc == "refseq":
        mouse_extra[f"REFSEQ_{r.mgi_symbol}"] = refseq[r.mprot]
    elif r.msrc == "rest_canonical" and r.mprot in ms:
        mcan[r.mouse_ensg] = r.mprot
with open(W / "human.faa", "w") as f:
    for g, p in hcan.items():
        f.write(f">{g}\n{hs[p]}\n")
with open(W / "mouse.faa", "w") as f:
    for g, p in mcan.items():
        f.write(f">{g}\n{ms[p]}\n")
    for k, s in mouse_extra.items():
        f.write(f">{k}\n{s}\n")
sel = idt[idt.group.isin(["gap", "control"])].copy()
sel["mkey"] = [f"REFSEQ_{a}" if s == "refseq" else b for a, b, s in zip(sel.mgi_symbol, sel.mouse_ensg, sel.msrc)]
with open(W / "q_human.faa", "w") as f:
    for g in sel.ensg.unique():
        p = sel.loc[sel.ensg == g, "hprot"].iloc[0]
        f.write(f">{g}\n{hs.get(p) or hs[hcan[g]]}\n")
mseqs_all = {**{g: ms[p] for g, p in mcan.items()}, **mouse_extra}
with open(W / "q_mouse.faa", "w") as f:
    for k in sel.mkey.unique():
        f.write(f">{k}\n{mseqs_all[k]}\n")
fmt = "query,target,pident,alnlen,qlen,tlen,evalue,bits"
for q, t, o in [("q_human", "mouse", "h2m"), ("q_mouse", "human", "m2h")]:
    subprocess.run([MM, "easy-search", str(W / f"{q}.faa"), str(W / f"{t}.faa"), str(W / f"{o}.m8"), str(W / f"tmp_{o}"),
                    "-s", "7.5", "--max-seqs", "500", "-e", "1e-3", "--threads", THREADS, "--format-output", fmt],
                   check=True, stdout=subprocess.DEVNULL)
cols = fmt.split(",")
h2m = pd.read_csv(W / "h2m.m8", sep="\t", names=cols); m2h = pd.read_csv(W / "m2h.m8", sep="\t", names=cols)
if h2m.empty or m2h.empty:
    raise SystemExit("MMseqs2 returned no hits")
h2m = h2m.groupby(["query", "target"]).bits.max().reset_index()
m2h = m2h.groupby(["query", "target"]).bits.max().reset_index()
hbest = {q: g for q, g in h2m.groupby("query")}; mbest = {q: g for q, g in m2h.groupby("query")}

al = PairwiseAligner(mode="global", substitution_matrix=substitution_matrices.load("BLOSUM62"), open_gap_score=-10, extend_gap_score=-0.5)
al.end_gap_score = 0.0
def clean(s):
    return "".join(c if c in "ACDEFGHIKLMNPQRSTVWYX" else "X" for c in s.upper())
def idh(a, b):
    a, b = clean(a), clean(b); aln = next(iter(al.align(a, b)))
    return 100 * sum(sum(x == y for x, y in zip(a[ts:te], b[qs:qe])) for (ts, te), (qs, qe) in zip(*aln.aligned)) / len(a)

rows = []
for r in sel.itertuples():
    a = hbest.get(r.ensg); b = mbest.get(r.mkey)
    top_m = set(a.target[a.bits == a.bits.max()]) if a is not None else set()
    top_h = set(b.target[b.bits == b.bits.max()]) if b is not None else set()
    hseq = hs.get(r.hprot) or hs[hcan[r.ensg]]
    isos = mg2p.get(r.mouse_ensg, []) if isinstance(r.mouse_ensg, str) else []
    vals = [idh(hseq, ms[p]) for p in isos]
    if r.msrc == "refseq":
        vals.append(idh(hseq, refseq[r.mprot]))
    rows.append(dict(group=r.group, ensg=r.ensg, symbol=r.symbol, mkey=r.mkey, id_human=r.id_human,
                     rbh=(r.mkey in top_m) and (r.ensg in top_h), fwd_top=";".join(sorted(top_m))[:80],
                     rev_top=";".join(sorted(top_h))[:80], id_best_isoform=max(vals) if vals else np.nan))
out = pd.DataFrame(rows)
out.to_csv(RES / "rbh.tsv", sep="\t", index=False, float_format="%.6g")
for g in ["gap", "control"]:
    s = out[out.group == g]
    print(g, len(s), "RBH", int(s.rbh.sum()))
