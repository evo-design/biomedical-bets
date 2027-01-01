"""Two checks on the peak-set contrast.

1. How often Alu elements themselves carry the TAATCC hexamer (either strand), the core of the TPRX1/TPRX2 motif
   that the 2PN-only peaks are enriched for: 20,000 sampled hg19 Alu elements of at least 250 bp against 20,000
   random 300-bp windows without N (fixed seed).
2. Sequencing depth and read length of the 8-cell 2PN and 3PN libraries, from the SRA run table joined to the GEO
   sample titles (both replicates of each embryo type; their reads were pooled for the peak calls).

Writes results/motif_in_alu.tsv and results/depth_8cell.tsv.
"""
import re

import numpy as np
import pandas as pd
import pyfaidx

from common import CHROMS, DL, RES, load_rmsk, need, series_titles

rng = np.random.default_rng(171)
fa = pyfaidx.Fasta(str(need(DL / "hg19.fa")), as_raw=True, sequence_always_upper=True)
rm = load_rmsk()
alu = rm[(rm.repFamily == "Alu") & ((rm.end - rm.start) >= 250)].sample(20000, random_state=171)
TPRX = re.compile(r"TAATCC|GGATTA")
aseq = [fa[c][s:e] for c, s, e in zip(alu.chrom, alu.start, alu.end)]
lens = {c: len(fa[c]) for c in CHROMS}
w = np.array([lens[c] for c in CHROMS], float)
w /= w.sum()
rs = []
while len(rs) < 20000:
    c = CHROMS[rng.choice(len(CHROMS), p=w)]
    p = int(rng.integers(0, lens[c] - 300))
    s = fa[c][p:p + 300]
    if "N" not in s:
        rs.append(s)
out = pd.DataFrame([
    dict(set="alu_elements", n=len(aseq), median_length=int(np.median([len(s) for s in aseq])),
         frac_taatcc=float(np.mean([bool(TPRX.search(s)) for s in aseq]))),
    dict(set="random_300bp", n=len(rs), median_length=300, frac_taatcc=float(np.mean([bool(TPRX.search(s)) for s in rs]))),
])
print(out.to_string(index=False), flush=True)
out.to_csv(RES / "motif_in_alu.tsv", sep="\t", index=False, float_format="%.6g")

# --- depth of the 8-cell libraries
titles = series_titles()
ri = pd.read_csv(need(DL / "sra_runinfo_SRP112718.csv"))
ri = ri[ri.Run.astype(str).str.startswith("SRR")].copy()
ri["title"] = ri.SampleName.map(titles)
groups = {"8cell_2pn": r"^Human_8-cell_ATAC-Seq_re\d$", "8cell_3pn": r"^Human_8-cell_3PN_ATAC-Seq_re\d$"}
rows = []
for g, pat in groups.items():
    sub = ri[ri.title.fillna("").str.match(pat)]
    if len(sub) == 0:
        raise RuntimeError(f"no SRA runs matched {g}")
    rows.append(dict(group=g, n_libraries=sub.title.nunique(), n_runs=len(sub), read_pairs=int(sub.spots.sum()),
                     read_lengths=";".join(str(x) for x in sorted(set((sub.avgLength // 2).astype(int)))),
                     layout=";".join(sorted(set(sub.LibraryLayout)))))
dep = pd.DataFrame(rows)
print(dep.to_string(index=False), flush=True)
dep.to_csv(RES / "depth_8cell.tsv", sep="\t", index=False)
