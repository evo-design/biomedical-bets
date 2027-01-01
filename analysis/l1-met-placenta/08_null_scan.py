#!/usr/bin/env python3
"""Random matched junctions (negative-control null) and the TE class test.

1. Genome-wide Snaptron scan, one query per chromosome and compilation, returning only coordinates and counts:
   tcgav2 junctions whose sample count (>= 1 read) lies within about 0.25 to 4 times that of J1, and gtexv2 junctions
   with at least max(2 x J1's GTEx sample count, 20) samples. Matched junctions = the TCGA set minus the GTEx set.
   Snaptron's rfilter operators >: and <: are inclusive, so the queries below cover ceil(0.25 n) - 1 to floor(4 n) + 1
   TCGA samples (472 to 7,565 for J1's 1,891) and leave matched junctions with fewer than max(2 n_GTEx, 20) (306) GTEx
   samples.
   Primary null: Snaptron-unannotated matched junctions. Sensitivity: matched junctions of any
   annotation status (J1 itself is in Snaptron's union annotation).
2. Every matched junction is classified by the RepeatMasker element at its donor (last exonic base of the 5' exon in
   transcript orientation): L1 antisense 5' UTR (an L1 on the opposite strand with the donor at consensus position
   <= 1000), other L1, LTR/ERV, other TE, or no TE.
3. Placental counts for every matched junction on chromosomes 1, 2 and 10 to 20 (the batches for the
   other chromosomes did not complete on the public server; see README):
   exact-coordinate Snaptron queries on srav3h restricted to the normal placental tissue runs (sids), in batches.
   Placental prevalence = share of the tissue runs with >= 2 reads.
4. A seeded random sample of 300 primary-null junctions also gets full TCGA and GTEx sample lists, so that tumour
   prevalence at >= 2 reads and GTEx positives outside the K562 cell line can be reported.
Outputs: results/null_matched_junctions.tsv, results/null_sample300.tsv, results/numbers_null.json.
Responses are cached under DATA/<slug>/snaptron/null/."""
import bisect
import gzip
import json
import numpy as np
import pandas as pd
from scipy import stats
from common import (SNAP, BIG, RES, BASE, PUBLIC, SEED, MIN_READS, J1, cached, parse_snaptron)

OUT = SNAP / "null"
OUT.mkdir(parents=True, exist_ok=True)
CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
fai = pd.read_csv(PUBLIC / "hg38" / "hg38.fa.fai", sep="\t", header=None, usecols=[0, 1], names=["c", "len"])
LEN = dict(zip(fai.c, fai.len))

# J1 sample counts (>= 1 read) from the cached MET locus responses
def j1_count(comp):
    with gzip.open(SNAP / "junctions" / f"MET_locus_{comp}.tsv.gz", "rt") as f:
        d = parse_snaptron(f.read())
    x = d[(d.start == J1[1]) & (d.end == J1[2])]
    return len(x.iloc[0].samples)


n_t, n_g = j1_count("tcgav2"), j1_count("gtexv2")
lo_t, hi_t = int(np.ceil(0.25 * n_t)), int(np.floor(4 * n_t))
g_max = max(2 * n_g, 20)
N = {"J1_tcga_samples_any_read": n_t, "J1_gtex_samples_any_read": n_g, "tcga_range": [lo_t, hi_t],
     "gtex_max_samples": g_max}
print(N, flush=True)

F = "fields=chromosome,start,end,strand,annotated,samples_count"
tc, gx = [], []
for c in CHROMS:
    reg = f"{c}:1-{LEN[c]}"
    t = cached(OUT / f"tcga_{c}.tsv.gz", f"{BASE}/tcgav2/snaptron?regions={reg}&rfilter=samples_count>:{lo_t - 1}"
               f"&rfilter=samples_count<:{hi_t + 1}&{F}")
    g = cached(OUT / f"gtex_{c}.tsv.gz", f"{BASE}/gtexv2/snaptron?regions={reg}&rfilter=samples_count>:{g_max}&{F}")
    for txt, lst in [(t, tc), (g, gx)]:
        rows = [ln.split("\t") for ln in txt.rstrip("\n").split("\n")[1:] if ln]
        lst.extend(rows)
    print(c, "TCGA", len(tc), "GTEx", len(gx), flush=True)
cols = ["src", "chrom", "start", "end", "strand", "annotated", "samples_count"]
tc = pd.DataFrame(tc, columns=cols)
gx = pd.DataFrame(gx, columns=cols)
for d in (tc, gx):
    for k in ["start", "end", "annotated", "samples_count"]:
        d[k] = d[k].astype(int)
gkey = set(zip(gx.chrom, gx.start, gx.end))
tc["in_gtex_common"] = [(a, b, e) in gkey for a, b, e in zip(tc.chrom, tc.start, tc.end)]
m = tc[~tc.in_gtex_common & tc.strand.isin(["+", "-"])].copy()
m = m[~((m.chrom == J1[0]) & (m.start == J1[1]) & (m.end == J1[2]))].reset_index(drop=True)
N["tcga_in_range"] = int(len(tc))
N["matched_any_annotation"] = int(len(m))
N["matched_unannotated"] = int((m.annotated == 0).sum())
# Placental counts only for the chromosomes whose batches completed (Snaptron slowed to about
# 2 min per batch). The prefix of the sorted chromosome list keeps every batch identical to the cached responses.
NULL_CHROMS = ["chr1", "chr10", "chr11", "chr12", "chr13", "chr14", "chr15", "chr16", "chr17", "chr18", "chr19",
               "chr2", "chr20"]
m = m[m.chrom.isin(NULL_CHROMS)].reset_index(drop=True)
N["null_chromosomes"] = NULL_CHROMS
N["scored_any_annotation"] = int(len(m))
N["scored_unannotated"] = int((m.annotated == 0).sum())
print(N, flush=True)

# RepeatMasker class at the donor
rm = pd.read_csv(PUBLIC / "hg38" / "rmsk.txt.gz", sep="\t", header=None,
                 usecols=[5, 6, 7, 9, 10, 11, 12, 13, 14, 15],
                 names=["chrom", "g_start", "g_end", "rstrand", "rep", "cls", "fam", "rep_start", "rep_end", "rep_left"])
rm = rm[rm.cls.isin(["LINE", "SINE", "LTR", "DNA", "Retroposon", "RC"])]
idx = {}
for c, x in rm.groupby("chrom"):
    x = x.sort_values("g_start")
    idx[c] = (x["g_start"].values, x["g_end"].values, x.reset_index(drop=True))


def te_at(c, pos):
    """RepeatMasker record covering 1-based position pos (first match), or None."""
    if c not in idx:
        return None
    gs, ge, x = idx[c]
    i = bisect.bisect_right(gs, pos - 1)
    for k in range(i - 1, max(-1, i - 60), -1):
        if gs[k] < pos <= ge[k]:
            return x.iloc[k]
    return None


def classify(c, start, end, strand):
    donor = start - 1 if strand == "+" else end + 1
    r = te_at(c, donor)
    if r is None:
        return "no TE", "", np.nan
    if r.cls == "LINE" and r.fam == "L1":
        if r.rstrand == "+":
            cons = r["rep_start"] + (donor - (r["g_start"] + 1))
        else:
            cons = r["rep_left"] + (r["g_end"] - donor)
        anti = r.rstrand != strand
        return ("L1 antisense 5' UTR" if anti and cons <= 1000 else "other L1"), r["rep"], cons
    if r.cls == "LTR":
        return "LTR/ERV", r["rep"], np.nan
    return "other TE", r["rep"], np.nan


cl = [classify(a, b, e, s) for a, b, e, s in zip(m.chrom, m.start, m.end, m.strand)]
m["te_class"] = [x[0] for x in cl]
m["te_name"] = [x[1] for x in cl]
m["l1_consensus_pos"] = [x[2] for x in cl]
N["J1_class"] = list(classify(*J1))[:2]

# placental counts for every matched junction (normal placental tissue runs only)
pr = pd.read_csv(RES / "placenta_runs.tsv", sep="\t")
ti = pr[pr.group == "tissue"]
sids = ",".join(map(str, sorted(ti.rail_id)))
n_plac = len(ti)
m = m.sort_values(["chrom", "start", "end"]).reset_index(drop=True)
plac = {}
B = 25
for i in range(0, len(m), B):
    chunk = m.iloc[i:i + B]
    regs = ",".join(f"{a}:{b}-{e}" for a, b, e in zip(chunk.chrom, chunk.start, chunk.end))
    txt = cached(OUT / f"plac_{i // B:05d}.tsv.gz", f"{BASE}/srav3h/snaptron?regions={regs}&exact=1&sids={sids}")
    lines = txt.rstrip("\n").split("\n")
    if len(lines) > 1:
        d = parse_snaptron(txt)
        for _, r in d.iterrows():
            plac[(r.chrom, r.start, r.end)] = r.samples
    if i // B % 40 == 0:
        print("placenta batch", i // B, "of", (len(m) + B - 1) // B, flush=True)
m["plac_runs_any"] = [len(plac.get((a, b, e), {})) for a, b, e in zip(m.chrom, m.start, m.end)]
m["plac_runs_pos"] = [sum(v >= MIN_READS for v in plac.get((a, b, e), {}).values())
                      for a, b, e in zip(m.chrom, m.start, m.end)]
m["plac_prev"] = m.plac_runs_pos / n_plac
m.to_csv(RES / "null_matched_junctions.tsv", sep="\t", index=False, float_format="%.6g")

# J1 on the same scale
ms = pd.read_csv(BIG / "met_samples.tsv.gz", sep="\t")
j1p = ms[(ms.comp == "srav3h") & ms.rail_id.isin(ti.rail_id)]
j1_prev = float((j1p.J1 >= MIN_READS).sum() / n_plac)
N["n_placenta_tissue_runs"] = n_plac
N["J1_plac_prev_pct"] = round(100 * j1_prev, 1)
for lab, sub in [("unannotated", m[m.annotated == 0]), ("any", m)]:
    pctile = float(stats.percentileofscore(sub.plac_prev, j1_prev, kind="strict"))
    N[f"null_{lab}"] = {"n": int(len(sub)), "J1_percentile": round(pctile, 2),
                        "n_ge_J1": int((sub.plac_prev >= j1_prev).sum()),
                        "median_prev_pct": round(100 * float(sub.plac_prev.median()), 2),
                        "frac_present_5pct": round(float((sub.plac_prev >= 0.05).mean()), 4),
                        "n_present_5pct": int((sub.plac_prev >= 0.05).sum())}
    # class test: share present in >= 5% of placental tissue runs, by donor TE class
    rows = {}
    for k, x in sub.groupby("te_class"):
        rows[k] = {"n": int(len(x)), "n_present": int((x.plac_prev >= 0.05).sum()),
                   "frac_present": round(float((x.plac_prev >= 0.05).mean()), 4),
                   "median_prev_pct": round(100 * float(x.plac_prev.median()), 2),
                   "mean_prev_pct": round(100 * float(x.plac_prev.mean()), 2)}
    N[f"class_{lab}"] = rows
    te = sub[sub.te_class != "no TE"]
    non = sub[sub.te_class == "no TE"]
    for grp_lab, grp in [("L1_antisense", sub[sub.te_class == "L1 antisense 5' UTR"]), ("any_TE", te),
                         ("LTR", sub[sub.te_class == "LTR/ERV"])]:
        a, b = int((grp.plac_prev >= 0.05).sum()), int((grp.plac_prev < 0.05).sum())
        c_, d_ = int((non.plac_prev >= 0.05).sum()), int((non.plac_prev < 0.05).sum())
        if len(grp) and len(non):
            orr, p = stats.fisher_exact([[a, b], [c_, d_]])
            u = stats.mannwhitneyu(grp.plac_prev, non.plac_prev, alternative="two-sided")
            N[f"test_{lab}_{grp_lab}_vs_noTE"] = {"odds_ratio": None if not np.isfinite(orr) else round(float(orr), 2),
                                                  "fisher_p": float(f"{p:.3g}"),
                                                  "mannwhitney_p": float(f"{u.pvalue:.3g}")}

# seeded random sample of 300 primary-null junctions with full TCGA and GTEx lists
rng = np.random.default_rng(SEED)
un = m[m.annotated == 0].reset_index(drop=True)
samp = un.iloc[np.sort(rng.choice(len(un), size=min(300, len(un)), replace=False))].reset_index(drop=True)
mt = pd.read_csv(BIG / "meta_tcga.tsv.gz", sep="\t")
mg = pd.read_csv(BIG / "meta_gtex.tsv.gz", sep="\t")
tum = set(mt[mt.tissue_class == "tumour"].rail_id)
k562 = set(mg[mg.tissue == "Cells - Leukemia cell line (CML)"].rail_id)
full = {}
for comp in ["tcgav2", "gtexv2"]:
    for i in range(0, len(samp), B):
        chunk = samp.iloc[i:i + B]
        regs = ",".join(f"{a}:{b}-{e}" for a, b, e in zip(chunk.chrom, chunk.start, chunk.end))
        txt = cached(OUT / f"s300_{comp}_{i // B:03d}.tsv.gz", f"{BASE}/{comp}/snaptron?regions={regs}&exact=1")
        if len(txt.rstrip("\n").split("\n")) > 1:
            d = parse_snaptron(txt)
            for _, r in d.iterrows():
                full[(comp, r.chrom, r.start, r.end)] = r.samples
samp["tcga_tumour_prev2"] = [sum(1 for k, v in full.get(("tcgav2", a, b, e), {}).items() if k in tum and v >= 2)
                             / len(tum) for a, b, e in zip(samp.chrom, samp.start, samp.end)]
samp["gtex_pos2_nonK562"] = [sum(1 for k, v in full.get(("gtexv2", a, b, e), {}).items()
                                 if k not in k562 and v >= 2) for a, b, e in zip(samp.chrom, samp.start, samp.end)]
samp.to_csv(RES / "null_sample300.tsv", sep="\t", index=False, float_format="%.6g")
N["s300"] = {"n": int(len(samp)), "median_tcga_prev2_pct": round(100 * float(samp.tcga_tumour_prev2.median()), 2),
             "median_gtex_pos2_nonK562": float(samp.gtex_pos2_nonK562.median()),
             "J1_percentile_plac": round(float(stats.percentileofscore(samp.plac_prev, j1_prev, kind="strict")), 2),
             "n_ge_J1": int((samp.plac_prev >= j1_prev).sum()),
             "n_present_5pct": int((samp.plac_prev >= 0.05).sum())}
strict = samp[samp.gtex_pos2_nonK562 <= 5]
N["s300_strict_gtex_le5"] = {"n": int(len(strict)), "n_present_5pct": int((strict.plac_prev >= 0.05).sum()),
                             "n_ge_J1": int((strict.plac_prev >= j1_prev).sum())}
json.dump(N, open(RES / "numbers_null.json", "w"), indent=1)
print(json.dumps(N, indent=1), flush=True)
