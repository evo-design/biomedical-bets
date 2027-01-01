"""Where the GMIP, PDLIM2 and MRPS33 guides of the K562 genome-wide library match the MRPS33 promoter (hg38).

For each guide, every 20-nt protospacer with an NGG PAM within 600 bp of the MRPS33 MANE Select start site (both
strands) is compared with the guide; the site with the longest contiguous PAM-proximal identity (the seed), then the
fewest mismatches over all 20 positions, is reported. The same search is run at the ARL2 and ELF3 start sites for
GMIP guide A, and at the GMIP start site as a sanity check (guide A should match perfectly).

Output: results/seed_sites.tsv
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyfaidx

A = Path(__file__).resolve().parent
sys.path.insert(0, str(A.parents[1] / "shared"))
from paths import DATA, PUBLIC  # noqa: E402

DL = DATA / "gmip-guide-mrps33" / "dl"
R = A / "results"
R.mkdir(exist_ok=True)
HALF = 600

lib = pd.read_csv(DL / "lib" / "sgrna_replogle.csv")
lib = lib.rename(columns={"unique sgRNA pair ID": "pair", "targeting sequence A": "seqA", "targeting sequence B": "seqB"})
m = pd.read_csv(DL / "mane" / "MANE.GRCh38.v1.5.summary.txt.gz", sep="\t")
m = m[(m.MANE_status == "MANE Select") & m.GRCh38_chr.str.startswith("NC_")].copy()
m["chr"] = m.GRCh38_chr.map(lambda x: "chr" + str(int(x.split("_")[1].split(".")[0])))
m["tss"] = np.where(m.chr_strand == "+", m.chr_start, m.chr_end).astype(int)
fa = pyfaidx.Fasta(str(PUBLIC / "hg38" / "hg38.fa"), as_raw=True, sequence_always_upper=True)
comp = str.maketrans("ACGTN", "TGCAN")


def rc(s):
    return s.translate(comp)[::-1]


def best_site(guide, gene):
    r = m[m.symbol == gene].iloc[0]
    s0 = r.tss - 1 - HALF
    seq = fa[r.chr][s0: r.tss + HALF]
    best = None
    for strand, sq in (("+", seq), ("-", rc(seq))):
        for i in range(len(sq) - 22):
            site, pam = sq[i:i + 20], sq[i + 20:i + 23]
            if pam[1:] != "GG":
                continue
            L = 0
            for j in range(19, -1, -1):
                if site[j] != guide[j]:
                    break
                L += 1
            mm = sum(a != b for a, b in zip(site, guide))
            # 0-based genomic coordinate of the PAM-proximal protospacer base, then position relative to the TSS
            g = s0 + i + 19 if strand == "+" else s0 + (len(sq) - 1 - (i + 19))
            rel = (g - (r.tss - 1)) if r.chr_strand == "+" else ((r.tss - 1) - g)
            key = (L, -mm)
            if best is None or key > best[0]:
                best = (key, dict(seed_len=L, mismatches=mm, site=site, pam=pam, site_strand=strand, rel_tss=int(rel),
                                  chrom=r.chr, pam_proximal_pos1=int(g + 1)))
    return best[1]


rows = []
for gene, pairs in [("GMIP", None), ("PDLIM2", None), ("MRPS33", None)]:
    for r in lib[lib.gene == gene].sort_values("pair").itertuples():
        for ab, sp in (("A", r.seqA), ("B", r.seqB)):
            d = best_site(sp.upper(), "MRPS33")
            rows.append(dict(pair=r.pair, gene=gene, guide=ab, spacer=sp.upper(), locus="MRPS33", **d))
guideA = lib.loc[lib.gene == "GMIP", "seqA"].iloc[0].upper()
for locus in ["ARL2", "ELF3", "GMIP"]:
    d = best_site(guideA, locus)
    rows.append(dict(pair=lib.loc[lib.gene == "GMIP", "pair"].iloc[0], gene="GMIP", guide="A", spacer=guideA, locus=locus, **d))
mr33 = lib.loc[lib.gene == "MRPS33"].sort_values("pair")
for r in mr33.itertuples():
    for ab, sp in (("A", r.seqA), ("B", r.seqB)):
        d = best_site(sp.upper(), "ARL2")
        rows.append(dict(pair=r.pair, gene="MRPS33", guide=ab, spacer=sp.upper(), locus="ARL2", **d))
out = pd.DataFrame(rows)
out.to_csv(R / "seed_sites.tsv", sep="\t", index=False)
print(out.to_string())
