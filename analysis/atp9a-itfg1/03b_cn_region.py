"""Step 3b: does ATP9A copy number move with that of its chromosome 20q neighbors in the cell lines?

For each panel (CCLE and ProCan lines, as in step 3), Spearman correlation of ATP9A copy number (DepMap 24Q4, gene
level) with the copy number of every other gene measured in all of those lines, then the median by chromosome arm
(HGNC location). Writes results/lines_cn_region.tsv (one row per panel and arm group: 20q, other arms).
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
import pandas as pd

import coabund as cb
from common import FLIPPASE, PREP, write_tsv

arms = cb.arm_map()
cn_all = pd.read_parquet(PREP / "depmap_cn.parquet")
rows = []
for panel in ["CCLE", "ProCan"]:
    meta, R, P, X = cb.lines_panel(panel)
    cn = cn_all.reindex(R.index)
    cn = cn[np.isfinite(cn[FLIPPASE])]
    cn = cn.loc[:, cn.notna().all()]           # genes measured in every one of these lines
    r = cn.rank()
    rho = r.drop(columns=FLIPPASE).corrwith(r[FLIPPASE])
    arm = rho.index.map(arms.get)
    target_arm = arms.get(FLIPPASE)
    assert target_arm == "20q", target_arm
    for group, sel in [("20q", arm == "20q"), ("other arms", pd.notna(arm) & (arm != "20q"))]:
        v = rho[sel].dropna()
        if len(v) == 0:
            raise ValueError(f"no genes in group {group} for {panel}")
        rows.append({"panel": panel, "group": group, "lines": len(cn), "genes": len(v),
                     "median_rho": float(v.median()), "frac_rho_gt_0.5": float((v > 0.5).mean())})
    print(panel, len(cn), "lines", rows[-2], rows[-1], flush=True)
write_tsv(pd.DataFrame(rows), "lines_cn_region.tsv")
