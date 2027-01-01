#!/usr/bin/env python3
"""Is a 5% skip share unusual? Genome-wide base rate of single-exon skipping in GTEx heart and aorta.

For every internal exon of every MANE Select protein-coding transcript (GENCODE v44), the pooled skip share is
skip / (skip + mean of the two inclusion junctions), summed over all GTEx atrial-appendage, left-ventricle or aorta
samples in the GTEx portal junction table (05_gtex_portal.py). Exons need >= 200 pooled inclusion reads.
Comparison sets: all such exons; in-frame exons of 30-66 nt (ERBB2 exon 16 is 48 nt); exons with inclusion depth within
two-fold of ERBB2 exon 16; exons whose skipping is annotated in any GENCODE v44 transcript.
Outputs: results/exon_skip_genome.tsv.gz, results/n06.json
"""
import json
from common import *

pooled = pd.read_csv(GTEXP / "pooled_heart_aorta.tsv.gz", sep="\t", index_col=0)
pool = {g: pooled[g].to_dict() for g in pooled.columns}

ex_by_tx, info, introns_all = {}, {}, set()
cur, cur_ex = None, []


def flush(tid, exs):
    exs.sort()
    for a, b in zip(exs[:-1], exs[1:]):
        introns_all.add((info[tid][1], a[1] + 1, b[0] - 1))


with gzip.open(GTF, "rt") as f:
    for ln in f:
        if ln.startswith("#"):
            continue
        p = ln.split("\t")
        if p[2] != "exon":
            continue
        tid = re.search(r'transcript_id "([^"]+)"', p[8]).group(1)
        if tid != cur:
            if cur is not None:
                flush(cur, cur_ex)
            cur, cur_ex = tid, []
        if tid not in info:
            info[tid] = (re.search(r'gene_name "([^"]+)"', p[8]).group(1), p[0], p[6],
                         "MANE_Select" in p[8] and 'transcript_type "protein_coding"' in p[8])
        cur_ex.append((int(p[3]), int(p[4])))
        if info[tid][3]:
            ex_by_tx.setdefault(tid, []).append((int(p[3]), int(p[4])))
    flush(cur, cur_ex)

rows = []
for tid, exs in ex_by_tx.items():
    gene, chrom, strand, _ = info[tid]
    exs = sorted(exs)
    n = len(exs)
    for i in range(1, n - 1):
        (a0, b0), (a1, b1), (a2, b2) = exs[i - 1], exs[i], exs[i + 1]
        sk, i1, i2 = (b0 + 1, a2 - 1), (b0 + 1, a1 - 1), (b1 + 1, a2 - 1)
        k = lambda j: f"{chrom}_{j[0]}_{j[1]}"
        r = {"gene": gene, "transcript": tid, "chrom": chrom, "exon_start": a1, "exon_end": b1,
             "exon_len": b1 - a1 + 1, "exon_number": (i + 1) if strand == "+" else (n - i),
             "skip_annotated": (chrom, sk[0], sk[1]) in introns_all}
        for g in pool:
            s = pool[g].get(k(sk), 0)
            inc = (pool[g].get(k(i1), 0) + pool[g].get(k(i2), 0)) / 2
            r[f"{g}_skip"], r[f"{g}_inc"] = int(s), float(inc)
            r[f"{g}_share"] = s / (s + inc) if s + inc > 0 else np.nan
        rows.append(r)
X = pd.DataFrame(rows).sort_values(["chrom", "exon_start"]).reset_index(drop=True)
X.to_csv(RES / "exon_skip_genome.tsv.gz", sep="\t", index=False, compression=GZ, float_format="%.6g")

e16 = X[(X.gene == "ERBB2") & (X.exon_number == 16)].iloc[0]
assert e16.exon_len == 48
N = {"n_mane_internal_exons": int(len(X))}
for g in pool:
    ok = X[X[f"{g}_inc"] >= 200]
    s16, inc16 = float(e16[f"{g}_share"]), float(e16[f"{g}_inc"])
    sets = {
        "all": ok,
        "inframe_30_66": ok[(ok.exon_len % 3 == 0) & ok.exon_len.between(30, 66)],
        "depth_matched": ok[ok[f"{g}_inc"].between(inc16 / 2, inc16 * 2)],
        "skip_annotated": ok[ok.skip_annotated],
    }
    N[g] = {"erbb2_exon16_share": s16, "erbb2_exon16_inc": inc16}
    for name, d in sets.items():
        sh = d[f"{g}_share"]
        N[g][name] = {"n": int(len(d)), "percentile_of_exon16": float((sh < s16).mean()),
                      "frac_ge_exon16": float((sh >= s16).mean()), "frac_ge_0.05": float((sh >= 0.05).mean()),
                      "median_share": float(sh.median()), "p90_share": float(sh.quantile(0.9))}
json.dump(N, open(RES / "n06.json", "w"), indent=1, sort_keys=True, default=float)
print(json.dumps(N, indent=1, default=float))
