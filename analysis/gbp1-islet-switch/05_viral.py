"""Step 5. GBP1 in primary human beta cells after viral stimuli (GSE274264, Veronese-Paniagua et al.): islets treated
for 24 or 48 h with water (control), the double-stranded RNA mimic poly(I:C), or coxsackievirus B3 (CVB3). One 10x
matrix per sample; beta gate and pseudobulks as in common.py; pseudobulks need >= 20 gated beta cells. Samples without a
time label in the file name are kept in the table but not used in the 48 h comparison.

Output: results/viral_beta.tsv
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import glob
import os

import numpy as np
import pandas as pd

from common import DL, RES, Cells, cpm, log, read_10x

GENES = ["GBP1", "STAT1", "CXCL10", "IRF1", "CD274", "INS", "IL18BP"]
rows = []
for mf in sorted(glob.glob(str(DL / "GSE274264" / "GSM*_matrix.mtx.gz"))):
    prefix = mf[: -len("_matrix.mtx.gz")]
    name = os.path.basename(prefix)
    low = name.lower()
    cond = "control" if "control" in low else "poly(I:C)" if "polyic" in low else "CVB3" if "cvb3" in low else None
    if cond is None:
        raise SystemExit(f"cannot parse condition from {name}")
    patient = [p for p in name.split("_") if p.lower().startswith("patient")][0].lower()
    time = "48 h" if "48hr" in low else "24 h" if "24hr" in low else "unlabelled"
    feats, M = read_10x(prefix)
    ge = (feats[2] == "Gene Expression").to_numpy()
    c = Cells(M[np.where(ge)[0], :], feats.loc[ge, 1])
    beta = c.beta()
    r = dict(sample=name, gsm=name.split("_")[0], patient=patient, time=time, condition=cond, n_cells=int(M.shape[1]),
             n_qc=int(c.qc.sum()), n_beta=int(beta.sum()))
    if beta.sum() > 0:
        pb = c.pseudobulk(beta)
        pc = cpm(pb)
        r["GBP1_umis"] = int(pb["GBP1"])
        for g_ in GENES:
            r[f"{g_}_cpm"] = float(pc[g_])
    rows.append(r)
    log(f"{name}: beta {r['n_beta']}, GBP1 {r.get('GBP1_cpm', np.nan):.2f} CPM")
R = pd.DataFrame(rows).sort_values(["patient", "time", "condition"]).reset_index(drop=True)
R["evaluable"] = R.n_beta >= 20
R.to_csv(RES / "viral_beta.tsv", sep="\t", index=False, float_format="%.6g")
log(R[["patient", "time", "condition", "n_beta", "GBP1_umis", "GBP1_cpm", "STAT1_cpm"]].round(2).to_string())
log("DONE")
