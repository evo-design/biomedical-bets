"""Shared helpers: hg38 access, MANE TSSs and PAM-proximal seed matching for CRISPRi spacers.

Conventions (used throughout this analysis)
  - A site is a 20-nt protospacer followed by an NGG or NAG PAM on either strand.
  - Seed length = number of contiguous exact matches between spacer and protospacer counted from the PAM-proximal
    (3') end. Mismatches are counted over all 20 positions.
  - PAM position = genomic coordinate of the N of NGG; rel = PAM position minus the TSS, in the gene's direction.
"""
import gzip
import re

import numpy as np
import pandas as pd

COMP = str.maketrans("ACGTN", "TGCAN")


def rc(s):
    return s.translate(COMP)[::-1]


def seed_len(proto, spc):
    k = 0
    while k < 20 and proto[19 - k] == spc[19 - k]:
        k += 1
    return k


def mismatches(proto, spc):
    return sum(a != b for a, b in zip(proto, spc))


def mane_select(path):
    """MANE Select transcripts on the primary chromosomes: symbol, Ensembl gene, chrom, strand, TSS (1-based)."""
    m = pd.read_csv(path, sep="\t", compression="gzip", dtype=str)
    m.columns = [c.lstrip("#") for c in m.columns]
    m = m[(m.MANE_status == "MANE Select") & m.GRCh38_chr.str.match(r"NC_0+\d+\.")].copy()

    def chrom(a):
        n = int(re.match(r"NC_0+(\d+)", a).group(1))
        return "chr" + {23: "X", 24: "Y"}.get(n, str(n))

    m["chrom"] = m.GRCh38_chr.map(chrom)
    m["ens"] = m.Ensembl_Gene.str.split(".").str[0]
    m["tss"] = np.where(m.chr_strand == "+", m.chr_start.astype(int), m.chr_end.astype(int))
    return m[["symbol", "ens", "chrom", "chr_strand", "tss"]].rename(columns={"chr_strand": "strand"}).reset_index(drop=True)


def sites(fa, chrom, start1, end1, gene_strand, tss, pams=("GG", "AG")):
    """All protospacer sites in [start1, end1] (1-based, inclusive) on both strands.
    Returns a list of (protospacer, PAM, site_strand, pam_pos, rel)."""
    seq = fa[chrom][start1 - 1:end1]
    out = []
    for sstr, S in (("+", seq), ("-", rc(seq))):
        for i in range(len(S) - 22):
            proto, pam = S[i:i + 20], S[i + 20:i + 23]
            if pam[1:] not in pams or "N" in proto:
                continue
            pam_pos = start1 + i + 20 if sstr == "+" else end1 - i - 20
            rel = (pam_pos - tss) if gene_strand == "+" else (tss - pam_pos)
            out.append((proto, pam, sstr, pam_pos, rel))
    return out


def best_site(site_list, spc):
    """Best site for one spacer: longest seed, then fewest mismatches, then nearest the TSS."""
    spc = spc.upper()[-20:]
    best = None
    for proto, pam, sstr, pam_pos, rel in site_list:
        k = seed_len(proto, spc)
        key = (-k, mismatches(proto, spc), abs(rel))
        if best is None or key < best[0]:
            best = (key, dict(protospacer=proto, PAM=pam, site_strand=sstr, pam_pos=pam_pos, rel=rel, seed_len=k,
                              mm_20=mismatches(proto, spc)))
    return best[1]


def seed_hits(site_list, spacers, min_seed):
    """All (spacer, site) pairs with a seed of at least min_seed. spacers: list of (id, sequence)."""
    idx = {}
    for proto, pam, sstr, pam_pos, rel in site_list:
        idx.setdefault(proto[-min_seed:], []).append((proto, pam, sstr, pam_pos, rel))
    out = []
    for sid, spc in spacers:
        spc = spc.upper()[-20:]
        for proto, pam, sstr, pam_pos, rel in idx.get(spc[-min_seed:], []):
            out.append(dict(spacer_id=sid, spacer=spc, protospacer=proto, PAM=pam, site_strand=sstr, pam_pos=pam_pos,
                            rel=rel, seed_len=seed_len(proto, spc), mm_20=mismatches(proto, spc)))
    return out


def read_gz_lines(path):
    with gzip.open(path, "rt") as f:
        yield from f
