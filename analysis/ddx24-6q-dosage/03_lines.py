"""Step 3: DDX24 protein and chromosome-arm dosage in two cell-line proteomes (CCLE and ProCan without CCLE patients).

- every expressed RNA against DDX24 protein given DDX24 RNA, ranked from most negative;
- arm RNA-dosage scores (mean percentile rank of expressed arm transcripts, at least 20, Y excluded) against DDX24
  protein given DDX24 RNA;
- arm copy-number scores (mean and median DepMap relative gene copy number over the arm's genes, at least 20)
  against DDX24 protein given DDX24 RNA and DDX24 copy number; for 6q, also with TSPYL1 and HDAC2 RNA adjusted;
- DDX24 specificity: every protein measured in at least 70% of lines against the 6q RNA score given its own RNA;
- TSPYL1 and DDX24 protein coupling after both RNAs.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
import pandas as pd

import coabund as cb
from common import ARM, CANDIDATES, PREP, TARGET, write_tsv

T = TARGET
arms = cb.arm_map()
cn_all = pd.read_parquet(PREP / "depmap_cn.parquet")


def g(df, k):
    return df[k].values.astype(float) if k in df else np.full(len(df), np.nan)


def arm_groups(columns):
    am = arms.reindex(columns).dropna()
    am = am[~am.str.startswith("Y")]
    return {k: list(v) for k, v in am.groupby(am).groups.items() if len(v) >= 20}


rows, scans, arm_rows, spec_rows = [], [], [], []
for panel in ["CCLE", "ProCan"]:
    meta, R, P, X = cb.lines_panel(panel)
    CN = cn_all.reindex(R.index)
    s, n = cb.scan_rna(P[T].values, R[T].values, R, X, cb.LINE_RNA_MIN, exclude=[T])
    s = s.sort_values(kind="mergesort")
    t = pd.DataFrame({"panel": panel, "rna": s.index, "rho": s.values, "rank": np.arange(1, len(s) + 1),
                      "tested": len(s), "n": n, "arm": [arms.get(x) for x in s.index]})
    scans.append(t[(t["rank"] <= 10) | t.rna.isin(CANDIDATES)])
    Rexp = R.loc[:, R.gt(cb.LINE_RNA_MIN).mean() >= 0.6]
    pr = Rexp.rank(pct=True)
    score = {}
    for k, genes in arm_groups(Rexp.columns).items():
        score[k] = pr[[x for x in genes if x != T]].mean(axis=1).values
        n, rho = cb.pcor(g(P, T), score[k], [g(R, T)], X)
        arm_rows.append([panel, "rna", k, len(genes), n, rho])
    for k, genes in arm_groups(CN.columns).items():
        for stat, v in [("cn_mean", CN[genes].mean(axis=1).values), ("cn_median", CN[genes].median(axis=1).values)]:
            n, rho = cb.pcor(g(P, T), v, [g(R, T), g(CN, T)], X)
            arm_rows.append([panel, stat, k, len(genes), n, rho])
            if k == ARM:
                n, rho = cb.pcor(g(P, T), v, [g(R, T), g(CN, T)] + [g(R, x) for x in CANDIDATES], X)
                rows.append([panel, f"{stat}_6q_adj_TSPYL1_HDAC2_RNA", n, rho])
    for cand in CANDIDATES:
        n, rho = cb.pcor(g(P, T), g(P, cand), [g(R, T), g(R, cand)], X)
        rows.append([panel, f"PP_{cand}_both_RNAs", n, rho])
    ps = cb.scan_proteins(score[ARM], P, R, X, min_cov=0.7, min_n=30)
    ps = ps.sort_values(kind="mergesort")
    spec_rows.append([panel, float(ps[T]), int(ps.index.get_loc(T)) + 1, len(ps)])
    print(panel, len(meta), "DDX24 protein rank", spec_rows[-1][2], "of", len(ps), flush=True)
write_tsv(pd.DataFrame(rows, columns=["panel", "model", "n", "rho"]), "lines_models.tsv")
write_tsv(pd.concat(scans, ignore_index=True), "lines_rna_scans.tsv")
write_tsv(pd.DataFrame(arm_rows, columns=["panel", "score", "arm", "genes", "n", "rho"]), "arm_scores_lines.tsv")
write_tsv(pd.DataFrame(spec_rows, columns=["panel", "rho_6q", "rank_from_most_negative", "proteins"]),
          "ddx24_specificity_lines.tsv")
print(pd.DataFrame(rows).to_string(index=False))
print(pd.concat(scans).to_string(index=False))
