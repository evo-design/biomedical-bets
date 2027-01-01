"""Step 3: ATP9A, ATP9B, and ITFG1 in two cell-line proteomes (CCLE and ProCan, the latter without CCLE patients).

Pair models as in the tumors, transcriptome scans for ITFG1 protein given ITFG1 RNA, the protein-side scan of ATP9A
RNA against every protein given that protein's RNA (proteins measured in at least 70% of lines), and copy-number
models: ATP9A copy number against ITFG1 protein given ITFG1 copy number and RNA, then also given ATP9A RNA.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
import pandas as pd

import coabund as cb
from common import CLIENT, FLIPPASE, PARALOG, PREP, write_tsv

F, C, B = FLIPPASE, CLIENT, PARALOG
CARGO = ["TFRC", "SLC2A1", "ITGB1"]   # surface proteins whose recycling has been tied to ATP9A
arms = cb.arm_map()
cn_all = pd.read_parquet(PREP / "depmap_cn.parquet")


def g(df, k):
    return df[k].values.astype(float) if k in df else np.full(len(df), np.nan)


rows, scans, pscans = [], [], []
for panel in ["CCLE", "ProCan"]:
    meta, R, P, X = cb.lines_panel(panel)
    CN = cn_all.reindex(R.index)
    models = {
        "forward": (g(P, C), g(R, F), [g(R, C)]),
        "forward_adj_ATP9B": (g(P, C), g(R, F), [g(R, C), g(R, B)]),
        "paralog": (g(P, C), g(R, B), [g(R, C)]),
        "paralog_adj_ATP9A": (g(P, C), g(R, B), [g(R, C), g(R, F)]),
        "reverse": (g(P, F), g(R, C), [g(R, F)]),
        "PP_both_RNAs": (g(P, C), g(P, F), [g(R, C), g(R, F)]),
        "cn_forward": (g(P, C), g(CN, F), [g(CN, C), g(R, C)]),
        "cn_forward_adj_ATP9A_RNA": (g(P, C), g(CN, F), [g(CN, C), g(R, C), g(R, F)]),
        "cn_own_RNA": (g(R, F), g(CN, F), []),
    }
    for name, (y, x, adj) in models.items():
        n, rho = cb.pcor(y, x, adj, X)
        rows.append([panel, name, n, rho])
    s, n = cb.scan_rna(P[C].values, R[C].values, R, X, cb.LINE_RNA_MIN, exclude=[C])
    s = s.sort_values(ascending=False, kind="mergesort")
    t = pd.DataFrame({"panel": panel, "rna": s.index, "rho": s.values, "rank": np.arange(1, len(s) + 1),
                      "tested": len(s), "n": n, "arm": [arms.get(x) for x in s.index]})
    scans.append(t[(t["rank"] <= 10) | t.rna.isin([F, B])])
    ps = cb.scan_proteins(R[F].values, P, R, X, min_cov=0.7, min_n=30, exclude=[F])
    ps = ps.sort_values(ascending=False, kind="mergesort")
    t = pd.DataFrame({"panel": panel, "protein": ps.index, "rho": ps.values, "rank": np.arange(1, len(ps) + 1),
                      "tested": len(ps)})
    pscans.append(t[(t["rank"] <= 10) | t.protein.isin([C, B] + CARGO)])
    print(panel, len(meta), "ITFG1 protein in", int(P[C].notna().sum()), flush=True)
write_tsv(pd.DataFrame(rows, columns=["panel", "model", "n", "rho"]), "lines_models.tsv")
write_tsv(pd.concat(scans, ignore_index=True), "lines_rna_scans.tsv")
write_tsv(pd.concat(pscans, ignore_index=True), "lines_protein_scans.tsv")
print(pd.DataFrame(rows, columns=["panel", "model", "n", "rho"]).to_string(index=False))
print(pd.concat(scans).to_string(index=False))
print(pd.concat(pscans).to_string(index=False))
