"""Step 2: DDX24 protein and chromosome-arm dosage in CPTAC tumors.

Per tumor cohort (3 RNA + 3 protein components as covariates):
- every expressed RNA against DDX24 protein given DDX24 RNA; medians over the ten cohorts for transcripts tested in
  all ten, ranked from most negative;
- arm RNA-dosage scores (mean percentile rank of the arm's expressed transcripts, arms with at least 20 transcripts,
  Y excluded) against DDX24 protein given DDX24 RNA, with and without the components;
- DDX24 specificity: every protein measured in at least 70% of tumors against the 6q score given that protein's RNA,
  and DDX24's rank from most negative;
- TSPYL1 and DDX24 protein coupling after both RNAs;
- a null: 200 proteins drawn at random (seed 401) from those measured in at least 70% of tumors of every cohort, each
  scanned like DDX24, counting how many of its ten most negative transcripts share one arm.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
import pandas as pd

import coabund as cb
from common import ARM, CANDIDATES, TARGET, write_tsv

T = TARGET
arms = cb.arm_map()
cohorts = {}
for c in cb.COHORTS:
    r, p = cb.cptac_cohort(c, "Tumor")
    rf, _ = cb.cptac_filters(r, p)
    cohorts[c] = (r, p, rf, cb.cptac_covariates(r, p))
    print(c, r.shape, p.shape, flush=True)


def g(df, k):
    return df[k].values.astype(float) if k in df else np.full(len(df), np.nan)


def arm_scores(rf, exclude):
    am = arms.reindex(rf.columns).dropna()
    am = am[~am.str.startswith("Y")]
    pr = rf.rank(pct=True)
    out = {}
    for k, genes in am.groupby(am).groups.items():
        if len(genes) < 20:
            continue
        out[k] = pr[[x for x in genes if x not in exclude]].mean(axis=1).values
    return out


def median_scan(target):
    d = {}
    for c, (r, p, rf, X) in cohorts.items():
        if target not in p or target not in r or p[target].notna().sum() < 25:
            continue
        d[c], _ = cb.scan_rna(p[target].values, r[target].values, rf, X, cb.CPTAC_RNA_MIN, exclude=[target])
    return pd.DataFrame(d)


# ------------------------------------------------------------------ DDX24 transcriptome scan
M = median_scan(T)
Mc = M.dropna()
med = Mc.median(axis=1).sort_values(kind="mergesort")
scan = pd.DataFrame({"gene": med.index, "median_rho": med.values, "rank": np.arange(1, len(med) + 1),
                     "tested": len(med), "cohorts": Mc.shape[1], "arm": [arms.get(x) for x in med.index]})
write_tsv(scan, "scan_DDX24prot_by_rna.tsv")
per = []
for c in M.columns:
    s = M[c].dropna().sort_values(kind="mergesort")
    for gene in CANDIDATES:
        per.append([c, gene, float(s[gene]), int(s.index.get_loc(gene)) + 1, len(s)])
write_tsv(pd.DataFrame(per, columns=["cohort", "rna", "rho", "rank_from_most_negative", "tested"]),
          "scan_candidates_by_cohort.tsv")
print(scan.head(15).to_string(index=False))

# ------------------------------------------------------------------ arm scores, pair models, and DDX24 specificity
arm_rows, pair_rows, spec_rows = [], [], []
for c, (r, p, rf, X) in cohorts.items():
    sc = arm_scores(rf, exclude=[T])
    for k, v in sc.items():
        for comp, C in [(True, X), (False, None)]:
            n, rho = cb.pcor(g(p, T), v, [g(r, T)], C)
            arm_rows.append([c, k, comp, n, rho])
    for cand in CANDIDATES:
        n, rho = cb.pcor(g(p, T), g(p, cand), [g(r, T), g(r, cand)], X)
        pair_rows.append([c, f"PP_{cand}_both_RNAs", n, rho])
    ps = cb.scan_proteins(sc[ARM], p, r, X, min_cov=0.7, min_n=30)
    ps = ps.sort_values(kind="mergesort")
    spec_rows.append([c, float(ps[T]), int(ps.index.get_loc(T)) + 1, len(ps)])
    print(c, "arm scores", len(sc), "DDX24 protein rank", spec_rows[-1][2], "of", len(ps), flush=True)
write_tsv(pd.DataFrame(arm_rows, columns=["cohort", "arm", "components", "n", "rho"]), "arm_scores_tumors.tsv")
write_tsv(pd.DataFrame(pair_rows, columns=["cohort", "model", "n", "rho"]), "tumor_pair_models.tsv")
write_tsv(pd.DataFrame(spec_rows, columns=["cohort", "rho_6q", "rank_from_most_negative", "proteins"]),
          "ddx24_specificity_tumors.tsv")

# ------------------------------------------------------------------ random-protein null for single-arm clustering
eligible = None
for c, (r, p, rf, X) in cohorts.items():
    s = set(p.columns[p.notna().mean() >= 0.7]) & set(r.columns)
    eligible = s if eligible is None else eligible & s
eligible = sorted(eligible)
rng = np.random.default_rng(401)
pick = [g for g in rng.choice(eligible, size=200, replace=False) if g != T]   # DDX24 itself is never a null draw
if len(pick) < 200:
    print("WARNING: DDX24 was drawn and removed; null has", len(pick), "proteins", flush=True)
null = []
for i, prot in enumerate(pick):
    Mn = median_scan(prot).dropna()
    if Mn.shape[1] < 10:
        print("WARNING: null protein", prot, "has", Mn.shape[1], "cohorts; skipped", flush=True)
        continue
    top = Mn.median(axis=1).sort_values(kind="mergesort").head(10)
    counts = arms.reindex(top.index).value_counts()
    null.append([prot, arms.get(prot), counts.index[0], int(counts.iloc[0]), float(top.iloc[0])])
    if i % 20 == 0:
        print("null", i, flush=True)
write_tsv(pd.DataFrame(null, columns=["protein", "protein_arm", "modal_arm", "top10_on_modal_arm",
                                      "most_negative_rho"]).assign(eligible=len(eligible)), "null_arm_clustering.tsv")
print("done")
