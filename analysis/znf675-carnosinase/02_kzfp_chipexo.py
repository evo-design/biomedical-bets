"""Step 2: KRAB zinc-finger protein (KZFP) ChIP-exo peaks at CNDP1 (GEO GSE78099, Imbeault et al. 2017; hg19).

For every KZFP peak file (one file per KZFP, the replicate with the most peaks; the KAP1 control is skipped) count peak
midpoints in the CNDP1 gene body +-50 kb, flag peaks in the top 10% of that file's peak scores (and give each peak's score percentile), and compute the
file's gene-level base rate: the fraction of MANE Select genes with >=1 and >=2 peaks in their own gene body +-50 kb.
Gene coordinates are lifted from GRCh38 to hg19 with the UCSC chain. Peaks in the CNDP1 window are annotated with
RepeatMasker (hg38) at their midpoint.

Writes results/kzfp_cndp1_counts.tsv (one row per KZFP), results/kzfp_cndp1_sites.tsv (one row per peak), and
results/cndp1_exons.tsv (CNDP1 exons relative to the transcription start, for the figure).
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import bisect
import collections
import gzip
import json
import re

import numpy as np
import pandas as pd

from common import DL, RES, write_tsv

WIN = 50000
BEDS = DL / "geo" / "beds"


def load_chain(fn):
    ch = collections.defaultdict(list)
    with gzip.open(fn, "rt") as f:
        cur = None
        for line in f:
            if line.startswith("chain"):
                p = line.split()
                cur = [int(p[1]), p[2], int(p[5]), p[7], p[9], int(p[8]), int(p[10])]
            elif line.strip():
                p = line.split()
                size = int(p[0])
                score, tname, t, qname, qstrand, qsize, q = cur
                ch[tname].append((t, t + size, qname, q, qstrand, qsize, score))
                if len(p) == 3:
                    cur[2] = t + size + int(p[1])
                    cur[6] = q + size + int(p[2])
    for k in ch:
        ch[k].sort()
    return ch


chain = load_chain(DL / "ucsc" / "hg38ToHg19.over.chain.gz")
starts = {k: [x[0] for x in v] for k, v in chain.items()}


def lift(cname, pos0):
    """0-based GRCh38 position to (hg19 chromosome, 0-based position), taking the highest-scoring chain."""
    if cname not in chain:
        return None
    i = bisect.bisect_right(starts[cname], pos0) - 1
    best = None
    for j in range(max(0, i - 50), i + 1):
        t0, t1, qn, q0, qs, qsz, sc = chain[cname][j]
        if t0 <= pos0 < t1 and (best is None or sc > best[2]):
            qp = q0 + (pos0 - t0)
            qp = qsz - qp - 1 if qs == "-" else qp
            best = (qn, qp, sc)
    return best


m = pd.read_csv(DL / "ncbi" / "MANE.GRCh38.v1.5.summary.txt.gz", sep="\t")
m = m[m.MANE_status == "MANE Select"].copy()
chrn = {"NC_%06d" % i: "chr%d" % i for i in range(1, 23)}
chrn.update({"NC_000023": "chrX", "NC_000024": "chrY"})
m["chr"] = m.GRCh38_chr.str.split(".").str[0].map(chrn)
m = m[m.chr.notna()].copy()
ls_ = [lift(a, b - 1) for a, b in zip(m.chr, m.chr_start)]
le_ = [lift(a, b - 1) for a, b in zip(m.chr, m.chr_end)]
m["c19"] = [x[0] if x else None for x in ls_]
m["c19e"] = [x[0] if x else None for x in le_]
m["s19"] = [x[1] if x else np.nan for x in ls_]
m["e19"] = [x[1] if x else np.nan for x in le_]
m = m[m.c19.notna() & (m.c19 == m.c19e)].copy()
m["lo"] = m[["s19", "e19"]].min(axis=1).astype(int)
m["hi"] = m[["s19", "e19"]].max(axis=1).astype(int)
print(f"MANE Select genes lifted to hg19: {len(m)}")
cn = m[m["symbol"] == "CNDP1"].iloc[0]
off = int(cn.chr_start - 1 - cn.s19)   # constant local offset, hg38 = hg19 + off around CNDP1
print(f"CNDP1 hg19 {cn.c19}:{cn.lo}-{cn.hi} (GRCh38 {cn.chr_start}-{cn.chr_end}; offset {off})")
W0, W1 = cn.lo - WIN, cn.hi + WIN
gl = m[["c19", "lo", "hi"]].values

rm = json.loads((DL / "ucsc" / "rmsk_hg38_chr18_74470000_74660000.json").read_text())["rmsk"]


def te(pos1):
    hits = [r for r in rm if r["genoStart"] < pos1 <= r["genoEnd"]]
    return ";".join(f"{r['repName']}/{r['repFamily']}" for r in hits) or "-"


rows, sites = [], []
for fn in sorted(BEDS.glob("*.bed.gz")):
    name = re.sub(r"_peaks.*", "", re.sub(r"^GSM\d+_", "", fn.name))
    if name.startswith("KAP1"):
        continue
    pk = pd.read_csv(fn, sep="\t", header=None, usecols=[0, 1, 2, 4], names=["c", "s", "e", "score"], comment="#")
    if pk.empty:
        raise RuntimeError(f"no peaks in {fn.name}")
    pk["mid"] = (pk.s + pk.e) // 2
    thr90 = pk.score.quantile(0.9)
    sub = pk[(pk.c == cn.c19) & (pk.mid >= W0) & (pk.mid <= W1)]
    mids = {c: np.sort(g.mid.values) for c, g in pk.groupby("c")}
    cnt = np.array([(bisect.bisect_right(mids[a], b + WIN) - bisect.bisect_left(mids[a], lo - WIN)) if a in mids else 0
                    for a, lo, b in gl])
    rows.append(dict(file=name, kzfp=re.sub(r"-rep\d+$", "", name), n_genes=len(gl), n_peaks=len(pk), cndp1_peaks=len(sub),
                     cndp1_top10=int((sub.score >= thr90).sum()), score_p90=thr90,
                     gene_rate_ge1=(cnt >= 1).mean(), gene_rate_ge2=(cnt >= 2).mean()))
    for r in sub.itertuples():
        sites.append(dict(file=name, kzfp=re.sub(r"-rep\d+$", "", name), hg19_mid=r.mid, hg38_mid=r.mid + off + 1,
                          rel_tss=r.mid - cn.lo, score=r.score, top10=bool(r.score >= thr90),
                          score_pct=100 * float((pk.score < r.score).mean()),
                          repeat=te(r.mid + off + 1)))
# CNDP1 exons (MANE Select, GRCh38) relative to the transcription start, for the figure
ex = []
with gzip.open(DL / "ncbi" / "MANE.GRCh38.v1.5.ensembl_genomic.gtf.gz", "rt") as f:
    for line in f:
        if 'gene_name "CNDP1"' in line:
            p = line.split("\t")
            if p[2] in ("exon", "CDS"):
                ex.append(dict(feature=p[2], start_rel=int(p[3]) - int(cn.chr_start), end_rel=int(p[4]) - int(cn.chr_start)))
if not ex:
    raise SystemExit("no CNDP1 exons in the MANE GTF")
write_tsv(pd.DataFrame(ex).sort_values(["feature", "start_rel"]).reset_index(drop=True), RES / "cndp1_exons.tsv")

R = pd.DataFrame(rows)
R["used"] = False
keep = R.sort_values(["n_peaks", "file"], ascending=[False, True]).drop_duplicates("kzfp").index
R.loc[keep, "used"] = True
R = R.sort_values(["kzfp", "file"]).reset_index(drop=True)
write_tsv(R, RES / "kzfp_cndp1_counts.tsv")
S = pd.DataFrame(sites)
S = S[S.file.isin(R[R.used].file)].sort_values(["kzfp", "hg19_mid"]).reset_index(drop=True)
write_tsv(S, RES / "kzfp_cndp1_sites.tsv")
U = R[R.used]
print(f"KZFPs: {len(U)}; >=1 CNDP1 peak {(U.cndp1_peaks >= 1).sum()}; >=2 {(U.cndp1_peaks >= 2).sum()}")
print(S.to_string(index=False))
