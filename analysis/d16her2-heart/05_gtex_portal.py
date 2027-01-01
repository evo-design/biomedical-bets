#!/usr/bin/env python3
"""Independent alignment check and genome-wide pooled junction counts from the GTEx portal v8 junction table
(the consortium's own STAR 2-pass alignment; 357,746 junctions x 17,382 samples; intron coordinates, 1-based).

1. ERBB2: every junction row in the ERBB2 span is extracted for all samples; the d16HER2 share is recomputed per sample
   with the same rules as 03_shares.py and compared with recount3 (Snaptron) per sample and per tissue.
2. Pooled junction read sums over GTEx heart atrial appendage, left ventricle and aorta samples, for every junction
   (input to the genome-wide exon-skip base rate, 06_baserate.py).
Outputs: DATA/d16her2-heart/gtex_portal/erbb2_rows.tsv.gz, pooled_heart_aorta.tsv.gz; results/portal_vs_recount3.tsv,
results/n05.json
"""
import json
import subprocess
from scipy import stats
from common import *

rng = np.random.default_rng(SEED)
GCT = GTEXP / "GTEx_Analysis_2017-06-05_v8_STARv2.5.3a_junctions.gct.gz"
attr = pd.read_csv(GTEXP / "GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt", sep="\t", usecols=["SAMPID", "SMTSD"],
                   low_memory=False)
tissue = dict(zip(attr.SAMPID, attr.SMTSD))
with gzip.open(GCT, "rt") as f:
    f.readline(), f.readline()
    header = f.readline().rstrip("\n").split("\t")
samples = header[2:]
ex, J = erbb2_junctions()
lo_, hi_ = int(ex.loc[1, "start"]), int(ex.loc[27, "end"])

# ------------------------------------------------------------------ 1. ERBB2 rows (all samples)
rows_path = GTEXP / "erbb2_rows.tsv.gz"        # intermediates in DATA are recomputed on every run
cmd = f"zcat {GCT} | grep -E '^chr17_397[0-2][0-9]{{4}}_397[0-2][0-9]{{4}}\\s'"
out = subprocess.run(cmd, shell=True, capture_output=True, text=True, check=True).stdout
keep = []
for ln in out.splitlines():
    name = ln.split("\t", 1)[0]
    _, s, e = name.split("_")
    if lo_ <= int(s) and int(e) <= hi_:
        keep.append(ln)
if not keep:
    raise SystemExit("no ERBB2 rows found in the GTEx portal table")
with gzip.open(rows_path, "wt") as f:
    f.write("\t".join(header) + "\n" + "\n".join(keep) + "\n")
E = pd.read_csv(rows_path, sep="\t", index_col=0).drop(columns="Description")
key = lambda j: f"chr17_{j[0]}_{j[1]}"
for k, v in J.items():
    if key(v) not in E.index:
        raise SystemExit(f"{k} {v} not in the GTEx portal table")
P = pd.DataFrame({k: E.loc[key(v)] for k, v in J.items()})
P["inc"] = (P.inc1 + P.inc2) / 2
P["inf"] = P.skip + P.inc
P["share"] = np.where(P.inf >= MIN_INF, P.skip / P.inf.where(P.inf > 0, 1), np.nan)
P["tissue"] = [tissue.get(s) for s in P.index]
P.index.name = "SAMPID"

S = pd.read_csv(RES / "sample_shares.tsv.gz", sep="\t", low_memory=False)
S = S[S.source == "GTEx"].groupby("SAMPID")[["skip", "inc1", "inc2"]].sum()   # a few samples have two runs
S["inf"] = S.skip + (S.inc1 + S.inc2) / 2
S["share"] = np.where(S.inf >= MIN_INF, S.skip / S.inf.where(S.inf > 0, 1), np.nan)
both = P.join(S[["share", "skip", "inc1", "inc2"]], rsuffix="_rc3", how="inner")
rows = []
for t, d in sorted(both.groupby("tissue")):
    a = d[d.share.notna()]
    b = d[d.share_rc3.notna()]
    if len(a) < MIN_N or len(b) < MIN_N:
        continue
    ab = d[d.share.notna() & d.share_rc3.notna()]
    rows.append({"tissue": t, "n_portal": int(len(a)), "median_portal": float(a.share.median()),
                 "n_recount3": int(len(b)), "median_recount3": float(b.share_rc3.median()),
                 "pooled_portal": float(d.skip.sum() / (d.skip.sum() + d.inc.sum())),
                 "rho_per_sample_skip": float(stats.spearmanr(ab.skip, ab.skip_rc3).statistic) if len(ab) > 10 else np.nan})
T = pd.DataFrame(rows)
T.to_csv(RES / "portal_vs_recount3.tsv", sep="\t", index=False, float_format="%.6g")
N = {"n_samples_portal": len(samples), "n_matched": int(len(both)),
     "skip_reads_rho_all": float(stats.spearmanr(both.skip, both.skip_rc3).statistic),
     "tissue_medians_rho": float(stats.spearmanr(T.median_portal, T.median_recount3).statistic),
     "n_tissues": int(len(T)),
     "median_of_portal_over_recount3": float((T.median_portal / T.median_recount3).median())}
for lab, k in [("Heart - Atrial Appendage", "heart_aa"), ("Heart - Left Ventricle", "heart_lv"),
               ("Artery - Aorta", "aorta"), ("Breast - Mammary Tissue", "gtex_breast")]:
    r = T.set_index("tissue").loc[lab]
    x = both[(both.tissue == lab) & both.share.notna()].share
    N[k] = {"median_portal": float(r.median_portal), "median_recount3": float(r.median_recount3),
            "n_portal": int(r.n_portal), "ci_portal": list(boot_median_ci(x, rng)), "pooled_portal": float(r.pooled_portal)}

# ------------------------------------------------------------------ 2. pooled sums for the heart and aorta
pooled_path = GTEXP / "pooled_heart_aorta.tsv.gz"
groups = {"aa": "Heart - Atrial Appendage", "lv": "Heart - Left Ventricle", "aorta": "Artery - Aorta"}
cols = {g: [i + 2 for i, s in enumerate(samples) if tissue.get(s) == lab] for g, lab in groups.items()}
N["pooled_n_samples"] = {g: len(v) for g, v in cols.items()}
use = sorted({0, *[c for v in cols.values() for c in v]})
parts = []
for ch in pd.read_csv(GCT, sep="\t", skiprows=2, usecols=use, chunksize=20000, index_col=0):
    out = pd.DataFrame(index=ch.index)
    for g, v in cols.items():
        out[g] = ch[[header[c] for c in v]].sum(axis=1)
    parts.append(out)
    print(len(parts) * 20000, flush=True)
pooled = pd.concat(parts)
pooled.index.name = "junction"
pooled.to_csv(pooled_path, sep="\t")
pooled = pd.read_csv(pooled_path, sep="\t", index_col=0)
N["pooled_n_junctions"] = int(len(pooled))
json.dump(N, open(RES / "n05.json", "w"), indent=1, sort_keys=True, default=float)
print(T.to_string())
print(json.dumps(N, indent=1, default=float))
