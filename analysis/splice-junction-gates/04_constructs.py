#!/usr/bin/env python3
"""Build the sequences scored by SpliceAI and Pangolin (written to DATA/<slug>/model/constructs.json).

All sequences are in transcript orientation (minus-strand loci reverse-complemented). Site convention: a donor is
the last exonic base before an intron, an acceptor the first exonic base after it; 05_score.py checks the
convention on annotated sites before any score is read. Every construct insert is placed between 5,500-nt backbone
flanks so that each scored base has at least 5,000 nt of context (Pangolin scores only the central positions).

Families
  native     each candidate gene (MANE span +/- 6 kb) in its own genomic context; the calibration set (MANE donors and
             acceptors as positives, unannotated GT/AG positions in the gene as negatives)
  nj         neojunction minigene: 150 nt ending at the neojunction donor + the neojunction intron (full, or
             compacted to L = 300/500/800 nt keeping the first round(L*f) and last L - round(L*f) nt, f = 0.5/0.33) +
             150 nt starting at the neojunction acceptor
  cassette   compact RAC1 cassette in native exon order: last 150 nt of intron 2, exon 3, intron 3, exon 3b,
             intron 3b, exon 4, intron 4, exon 5, intron 5 (288 nt, kept whole), first 150 nt of exon 6; introns
             3, 3b and 4 kept whole or compacted to L = 300/500/800 nt (half from each end)
  mut        negative controls: the neojunction donor GT->CA and acceptor AG->CT in nj L=500 f=0.5 and cassette L=500
Backbones: B1 uniform random (seed 20261224), B2 AT-rich random (seed 20261225; A and T 0.3 each), G13 an hg38 gene
desert (chr13:82,222,641-82,233,640; the script checks that no GENCODE v44 gene overlaps it)."""
import gzip
import json
import re

import numpy as np
from pyfaidx import Fasta
from sjg import OWN, PUBLIC

OUT = OWN / "model"
OUT.mkdir(parents=True, exist_ok=True)
FLANK = 5500
PAD = 6000
fa = Fasta(str(PUBLIC / "hg38" / "hg38.fa"), as_raw=True, sequence_always_upper=True)
COMP = str.maketrans("ACGTN", "TGCAN")


def rc(s):
    return s.translate(COMP)[::-1]


def g(chrom, a, b):
    return fa[chrom][a - 1:b]


# neojunctions (Snaptron intron coordinates) and their genes
NJ = {"RAC1": ("chr7", 6398678, 6402002, "+"), "TPM1": ("chr15", 63048987, 63056984, "+"),
      "SEPTIN9": ("chr17", 77492717, 77494135, "+"), "ACTN1": ("chr14", 68885576, 68885964, "-"),
      "FAP": ("chr2", 162183469, 162184583, "-")}

# ---------------------------------------------------------------- annotation (GENCODE v44)
tx = {}
genes_span = []
with gzip.open(PUBLIC / "raw" / "gencode_v44_annotation.gtf.gz", "rt") as f:
    for ln in f:
        if ln.startswith("#"):
            continue
        p = ln.rstrip("\n").split("\t")
        if p[2] == "gene" and p[0] == "chr13":
            genes_span.append((int(p[3]), int(p[4])))
        if p[2] != "exon":
            continue
        gname = re.search(r'gene_name "([^"]+)"', p[8]).group(1)
        if gname not in NJ:
            continue
        t = re.search(r'transcript_id "([^"]+)"', p[8]).group(1)
        d = tx.setdefault(gname, {}).setdefault(t, {"mane": "MANE_Select" in p[8], "ex": []})
        d["ex"].append((int(p[3]), int(p[4])))
G13 = ("chr13", 82222641, 82222640 + 2 * FLANK)
assert not any(a <= G13[2] and b >= G13[1] for a, b in genes_span), "gene overlaps the G13 backbone"
r1 = np.random.default_rng(20261224)
r2 = np.random.default_rng(20261225)
BB = {"B1": "".join(r1.choice(list("ACGT"), size=2 * FLANK)),
      "B2": "".join(r2.choice(list("ACGT"), size=2 * FLANK, p=[0.3, 0.2, 0.2, 0.3])),
      "G13": g(*G13)}
assert "N" not in BB["G13"]

records = []


def add(rid, gene, family, bb, insert, sites, meta):
    """sites: label -> (index in insert, 'donor'|'acceptor')."""
    if bb == "genomic":
        seq, off = insert, 0
    else:
        seq, off = BB[bb][:FLANK] + insert + BB[bb][FLANK:], FLANK
    for lab, (i, kind) in sites.items():
        dn = insert[i + 1:i + 3] if kind == "donor" else insert[i - 2:i]
        assert dn in ("GT", "GC", "AG", "CA", "CT"), (rid, lab, dn)
    if "joints" in meta:   # first base after each joint between the two kept ends of a shortened intron
        meta = dict(meta, joints=[j + off for j in meta["joints"]])
    records.append(dict(id=rid, gene=gene, family=family, backbone=bb, seq=seq, insert=[off, off + len(insert)],
                        sites={k: [v[0] + off, v[1]] for k, v in sites.items()}, **meta))


def compact(s, L, f):
    if L is None or len(s) <= L:
        return s
    a = int(round(L * f))
    return s[:a] + s[-(L - a):]


def joint(s, L, f):
    """index, within the shortened intron, of the first base after the joint (None if the intron is not shortened)"""
    return None if (L is None or len(s) <= L) else int(round(L * f))


# ---------------------------------------------------------------- native genes (calibration)
calib = {}
for gene, (chrom, s, e, strand) in NJ.items():
    mane = [t for t in tx[gene].values() if t["mane"]]
    assert len(mane) == 1, gene
    ex = sorted(mane[0]["ex"])
    lo, hi = ex[0][0] - PAD, ex[-1][1] + PAD
    seq = g(chrom, lo, hi) if strand == "+" else rc(g(chrom, lo, hi))
    idx = (lambda p: p - lo) if strand == "+" else (lambda p: hi - p)
    order = ex if strand == "+" else ex[::-1]
    donors = [idx(b if strand == "+" else a) for a, b in order[:-1]]
    accs = [idx(a if strand == "+" else b) for a, b in order[1:]]
    allb = {idx(x) for t in tx[gene].values() for a, b in t["ex"] for x in (a, b)}
    nd, na = (s - 1, e + 1) if strand == "+" else (e + 1, s - 1)
    excl = {i + k for i in allb | {idx(nd), idx(na)} for k in range(-3, 4)}
    g0, g1 = sorted((idx(ex[0][0]), idx(ex[-1][1])))
    neg_d = [i for i in range(g0, g1 - 2) if seq[i + 1:i + 3] == "GT" and i not in excl]
    neg_a = [i for i in range(g0 + 2, g1) if seq[i - 2:i] == "AG" and i not in excl]
    for i in donors:
        assert seq[i + 1:i + 3] in ("GT", "GC"), (gene, "donor", i)
    for i in accs:
        assert seq[i - 2:i] == "AG", (gene, "acceptor", i)
    calib[gene] = dict(pos_d=donors, pos_a=accs, neg_d=neg_d, neg_a=neg_a)
    sites = {"neo_donor": (idx(nd), "donor"), "neo_acceptor": (idx(na), "acceptor")}
    if gene == "RAC1":
        for lab, p, kind in [("ex3b_acceptor", 6398662, "acceptor"), ("ex3b_donor", 6398718, "donor"),
                             ("ex4_acceptor", 6400126, "acceptor"), ("ex4_donor", 6400188, "donor"),
                             ("ex5_acceptor", 6401868, "acceptor"), ("ex5_donor", 6402027, "donor"),
                             ("ex3_donor", 6392041, "donor")]:
            sites[lab] = (idx(p), kind)
    add(f"{gene}|native", gene, "native", "genomic", seq, sites, dict(window=[chrom, lo, hi, strand]))

# ---------------------------------------------------------------- neojunction minigenes
for gene, (chrom, s, e, strand) in NJ.items():
    nd, na = (s - 1, e + 1) if strand == "+" else (e + 1, s - 1)
    if strand == "+":
        up, intr, dn = g(chrom, nd - 149, nd), g(chrom, s, e), g(chrom, na, na + 149)
    else:
        up, intr, dn = rc(g(chrom, nd, nd + 149)), rc(g(chrom, s, e)), rc(g(chrom, na - 149, na))
    assert intr[:2] in ("GT", "GC") and intr[-2:] == "AG", gene
    for bb in BB:
        for L in (None, 300, 500, 800):
            for fr in ((0.5,) if L is None else (0.5, 0.33)):
                ci = compact(intr, L, fr)
                jn = joint(intr, L, fr)
                ins = up + ci + dn
                sites = {"neo_donor": (149, "donor"), "neo_acceptor": (150 + len(ci), "acceptor")}
                if gene == "RAC1":   # canonical competitors kept inside the minigene
                    sites["ex3b_acceptor"] = (149 - 15, "acceptor")             # exon 3b starts 16 nt before
                    a5 = int(round(L * fr)) if L else len(ci)
                    if a5 >= 42:
                        sites["ex3b_donor"] = (149 + 41, "donor")                # exon 3b ends 41 nt after
                    if (len(ci) - (a5 if L else 0) >= 136) or L is None:
                        sites["ex5_acceptor"] = (150 + len(ci) - 135, "acceptor")
                    sites["ex5_donor"] = (150 + len(ci) + 24, "donor")
                tag = "full" if L is None else f"L{L}_f{fr}"
                add(f"{gene}|nj_{tag}|{bb}", gene, "nj", bb, ins, sites,
                    dict(L=L or len(ci), frac=fr, intron_len=len(ci), joints=[] if jn is None else [150 + jn]))
                if L == 500 and fr == 0.5:
                    m = list(ins)
                    d, a = sites["neo_donor"][0], sites["neo_acceptor"][0]
                    m[d + 1:d + 3] = list("CA")
                    m[a - 2:a] = list("CT")
                    add(f"{gene}|nj_{tag}_mut|{bb}", gene, "mut", bb, "".join(m), sites,
                        dict(L=500, frac=0.5, intron_len=len(ci)))

# ---------------------------------------------------------------- compact RAC1 cassette
EX = {"e3": (6391924, 6392041), "e3b": (6398662, 6398718), "e4": (6400126, 6400188),
      "e5": (6401868, 6402027), "e6": (6402316, 6402465)}       # e6: first 150 nt
for bb in BB:
    for L in (None, 300, 500, 800):
        parts, pos = [], 0
        sites, joints = {}, []

        def put(s_):
            global pos
            parts.append(s_)
            pos += len(s_)

        put(g("chr7", EX["e3"][0] - 150, EX["e3"][0] - 1))
        order = ["e3", "e3b", "e4", "e5", "e6"]
        for k, name in enumerate(order):
            a, b = EX[name]
            start = pos
            put(g("chr7", a, b))
            sites[f"{name}_acceptor"] = (start, "acceptor")
            if name != "e6":
                sites[f"{name}_donor"] = (pos - 1, "donor")
            if name == "e3b":
                sites["neo_donor"] = (start + 15, "donor")
            if name == "e5":
                sites["neo_acceptor"] = (start + 135, "acceptor")
            if name != "e6":
                nxt = EX[order[k + 1]]
                intr = g("chr7", b + 1, nxt[0] - 1)
                if name != "e5" and joint(intr, L, 0.5) is not None:
                    joints.append(pos + joint(intr, L, 0.5))
                put(intr if name == "e5" else compact(intr, L, 0.5))
        ins = "".join(parts)
        tag = "full" if L is None else f"L{L}"
        add(f"RAC1|cassette_{tag}|{bb}", "RAC1", "cassette", bb, ins, sites, dict(L=L or 0, frac=0.5, joints=joints))
        if L == 500:
            m = list(ins)
            d, a = sites["neo_donor"][0], sites["neo_acceptor"][0]
            m[d + 1:d + 3] = list("CA")
            m[a - 2:a] = list("CT")
            add(f"RAC1|cassette_{tag}_mut|{bb}", "RAC1", "mut", bb, "".join(m), sites, dict(L=500, frac=0.5))

records.sort(key=lambda r: r["id"])
with open(OUT / "constructs.json", "w") as fh:
    json.dump(records, fh)
with open(OUT / "calibration_sets.json", "w") as fh:
    json.dump(calib, fh, sort_keys=True)
print(len(records), "sequences,", sum(len(r["seq"]) for r in records), "nt")
