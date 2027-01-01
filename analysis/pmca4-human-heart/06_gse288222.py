"""PMCA4 share in long-read single-nucleus RNA of human left ventricle (GEO GSE288222; isoform-by-nucleus matrix).

Long-read isoform counts are spliced molecules assigned to an annotated isoform, so intronic reads do not count. The
libraries were built from 10x 3' cDNA. Cardiomyocyte-like nuclei: at least 3 reads from isoforms of TTN, RYR2, MYH6,
MYH7, and TNNT2 combined and no read from DCN, COL1A2, PECAM1, or VWF. Share = pooled ATP2B4 / (ATP2B4 + ATP2B1)
isoform reads; per sample, only samples with at least 20 pooled reads.
Writes results/gse288222_summary.tsv.
"""
import gzip
import re
import statistics as st
from collections import Counter

import pandas as pd

from common import D, RES

GD = D / "gse288222"
GENES = {"ATP2B1", "ATP2B4", "TTN", "RYR2", "MYH6", "MYH7", "TNNT2", "DCN", "COL1A2", "PECAM1", "VWF"}
ENSG = {"ENSG00000070961": "ATP2B1", "ENSG00000058668": "ATP2B4"}
tx2g = {}
with gzip.open(GD / "GSE288222_gtf_isoform_all_Samples.gtf.gz", "rt") as fh:
    for line in fh:
        if line.startswith("#"):
            continue
        p = line.split("\t")
        if len(p) < 9:
            continue
        a = p[8]
        gn = re.search(r'gene_name "([^"]+)"', a)
        gi = re.search(r'gene_id "([^"]+)"', a)
        ti = re.search(r'transcript_id "([^"]+)"', a)
        if not ti:
            continue
        g = gn.group(1) if gn else None
        if g not in GENES and gi:
            g = ENSG.get(gi.group(1).split(".")[0], g if g in GENES else None)
        if g in GENES:
            tx2g[ti.group(1)] = g
print("transcripts mapped", len(tx2g), sorted(Counter(tx2g.values()).items()), flush=True)
if not tx2g:
    raise SystemExit("no transcripts mapped")
with gzip.open(GD / "GSE288222_matrix_isoform_all_Samples.tsv.gz", "rt") as fh:
    cells = fh.readline().rstrip("\n").split("\t")[1:]
    nc = len(cells)
    agg = {g: [0.0] * nc for g in GENES}
    hit = 0
    for line in fh:
        fid, rest = line.split("\t", 1)
        g = tx2g.get(fid)
        if g is None:
            continue
        hit += 1
        a = agg[g]
        for i, x in enumerate(rest.rstrip("\n").split("\t")):
            if x != "0":
                a[i] += float(x)
print("matrix rows matched", hit, "nuclei", nc, flush=True)
if hit == 0:
    raise SystemExit("no matrix rows matched")
samp = [c.split("_")[0] for c in cells]
cm = [(agg["TTN"][i] + agg["RYR2"][i] + agg["MYH6"][i] + agg["MYH7"][i] + agg["TNNT2"][i]) >= 3 and
      (agg["DCN"][i] + agg["COL1A2"][i] + agg["PECAM1"][i] + agg["VWF"][i]) == 0 for i in range(nc)]


def pooled(idx):
    b1 = sum(agg["ATP2B1"][i] for i in idx)
    b4 = sum(agg["ATP2B4"][i] for i in idx)
    return b1, b4, (b4 / (b1 + b4) if b1 + b4 else float("nan"))


out = []
for name, sel in [("all_nuclei", [True] * nc), ("cardiomyocyte_like", cm), ("other", [not c for c in cm])]:
    idx = [i for i in range(nc) if sel[i]]
    b1, b4, s = pooled(idx)
    ps = []
    for sm in sorted(set(samp)):
        j = [i for i in idx if samp[i] == sm]
        x1, x4, xs = pooled(j)
        if x1 + x4 >= 20:
            ps.append(xs)
    out.append(dict(set=name, n_nuclei=len(idx), n_samples=len(set(samp[i] for i in idx)), ATP2B1_reads=b1,
                    ATP2B4_reads=b4, share=s, n_samples_ge20=len(ps),
                    per_sample_min=min(ps) if ps else float("nan"), per_sample_max=max(ps) if ps else float("nan")))
S = pd.DataFrame(out)
S.to_csv(RES / "gse288222_summary.tsv", sep="\t", index=False, float_format="%.6g")
print(S.round(3).to_string(index=False))
