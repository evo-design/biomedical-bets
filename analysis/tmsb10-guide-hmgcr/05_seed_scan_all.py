"""Genome-wide promoter seed scan. For every MANE Select gene, scan TSS -3,020..+3,020 bp (hg38, both strands) for NGG
or NAG PAM sites whose PAM-proximal 10 nt or more exactly match the 3' end of a library spacer. Libraries: the K562
genome-wide dual-guide library (Replogle et al. 2022; also used by the HCT116 X-Atlas/Orion screen, whose own pair
table is scanned separately so that its perturbation names are kept).

Output: DATA/tmsb10-guide-hmgcr/work/seed_hits_all.tsv.gz (one row per spacer and site; about 4 million rows) and
results/seed_scan_counts.tsv (row counts by library and seed length).
"""
import gzip
import re
import sys
from collections import defaultdict
from pathlib import Path

import pandas as pd
from pyfaidx import Fasta

A = Path(__file__).resolve().parent
sys.path.insert(0, str(A.parents[1] / "shared"))
sys.path.insert(0, str(A))
from paths import DATA, PUBLIC  # noqa: E402
import seedlib as sl  # noqa: E402

DL = DATA / "tmsb10-guide-hmgcr" / "dl"
WORK = DATA / "tmsb10-guide-hmgcr" / "work"
WORK.mkdir(parents=True, exist_ok=True)
W, MINSEED = 3020, 10
fa = Fasta(str(PUBLIC / "hg38" / "hg38.fa"), as_raw=True, sequence_always_upper=True)
mane = sl.mane_select(DL / "mane" / "MANE.GRCh38.v1.5.summary.txt.gz")
mane = mane[mane.chrom.isin(set(fa.keys()))].reset_index(drop=True)
print(len(mane), "MANE Select genes", file=sys.stderr, flush=True)

sp = []  # (library, perturbation, guide, spacer)
rep = pd.read_csv(DL / "lib" / "sgrna_replogle.csv")
for r in rep.itertuples(index=False):
    sp.append(("K562", r[0], "A", str(r[5]).upper()[-20:]))
    sp.append(("K562", r[0], "B", str(r[7]).upper()[-20:]))
xl = pd.read_csv(DL / "lib" / "xaira_guide_library.csv")
for r in xl.itertuples(index=False):
    sp.append(("HCT116", r.id_ab, "A", str(r.sequence_a).upper()[-20:]))
    sp.append(("HCT116", r.id_ab, "B", str(r.sequence_b).upper()[-20:]))
sp = [s for s in sp if re.fullmatch(r"[ACGT]{20}", s[3])]
idx = defaultdict(list)
for i, s in enumerate(sp):
    idx[s[3][-MINSEED:]].append(i)
print(len(sp), "spacers;", len(idx), "distinct 10-nt seeds", file=sys.stderr, flush=True)

pam_re = re.compile(r"(?=[ACGT]{20}[ACGT][AG]G)")
counts = defaultdict(int)
n = 0
with gzip.open(WORK / "seed_hits_all.tsv.gz", "wt", compresslevel=3) as o:
    o.write("library\tpert\tguide\tspacer\tgene\tens\tchrom\tgene_strand\ttss\tsite_strand\tpam_pos\trel\tprotospacer\tPAM\t"
            "seed_len\tmm_20\tmm_2to20\n")
    for gi, g in enumerate(mane.itertuples(index=False)):
        L = len(fa[g.chrom])
        s1, e1 = max(1, g.tss - W), min(L, g.tss + W)
        seq = fa[g.chrom][s1 - 1:e1]
        for sstr, S in (("+", seq), ("-", sl.rc(seq))):
            for m in pam_re.finditer(S):
                i = m.start()
                proto, pam = S[i:i + 20], S[i + 20:i + 23]
                cands = idx.get(proto[-MINSEED:])
                if not cands:
                    continue
                pam_pos = s1 + i + 20 if sstr == "+" else e1 - i - 20
                rel = (pam_pos - g.tss) if g.strand == "+" else (g.tss - pam_pos)
                if abs(rel) > 3000:
                    continue
                for ci in cands:
                    lib, pert, guide, spc = sp[ci]
                    k = sl.seed_len(proto, spc)
                    mm = sl.mismatches(proto, spc)
                    mm2 = sl.mismatches(proto[1:], spc[1:])
                    o.write(f"{lib}\t{pert}\t{guide}\t{spc}\t{g.symbol}\t{g.ens}\t{g.chrom}\t{g.strand}\t{g.tss}\t{sstr}\t"
                            f"{pam_pos}\t{rel}\t{proto}\t{pam}\t{k}\t{mm}\t{mm2}\n")
                    counts[(lib, min(k, 20))] += 1
                    n += 1
        if gi % 2000 == 0:
            print(gi, g.symbol, n, file=sys.stderr, flush=True)
print("hits", n, file=sys.stderr)
c = pd.DataFrame([dict(library=k[0], seed_len=k[1], n_sites=v) for k, v in counts.items()]).sort_values(["library", "seed_len"])
c.to_csv(A / "results" / "seed_scan_counts.tsv", sep="\t", index=False)
