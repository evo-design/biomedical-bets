"""DPEP1 in marker-defined cells of each Tsukui et al. 2020 sample (GEO GSE132771; human normal, IPF, and SSc-ILD
lungs; mouse untreated and bleomycin-treated lungs).

Cells with at least 500 counts pass quality control. Classes are set per cell from raw counts, with no clustering:
  fibroblast   COL1A2 >= 1 and PDGFRA >= 1, and no PTPRC, PECAM1, or EPCAM count
  endothelial  PECAM1 >= 1, and no PTPRC, COL1A2, or EPCAM count
For each sample and class: the number of cells and the fraction with at least one DPEP1 (Dpep1) count. Writes
results/tsukui_by_sample.tsv. Human Lin- samples were depleted of immune, endothelial, and epithelial cells before
sequencing, so their endothelial class is tiny; the human all-cell sorts (All) and the mouse GFP- sorts carry the
endothelial cells.
"""
import glob
import os
import re

import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp

from common import IN, RES, log

D = IN / "tsukui"
rows = []
mtxs = sorted(glob.glob(str(D / "*_matrix.mtx.gz")))
if len(mtxs) != 17:
    raise SystemExit(f"expected 17 Tsukui samples, found {len(mtxs)}")
for mtx in mtxs:
    stem = mtx.replace("_matrix.mtx.gz", "")
    feat = stem + "_genes.tsv.gz" if os.path.exists(stem + "_genes.tsv.gz") else stem + "_features.tsv.gz"
    sym = pd.read_csv(feat, sep="\t", header=None)[1].astype(str).values
    M = sp.csr_matrix(scipy.io.mmread(mtx))  # genes x cells
    tot = np.asarray(M.sum(0)).ravel()
    keep = tot >= 500

    def gene(human, mouse):
        for nm in (human, mouse):
            ix = np.where(sym == nm)[0]
            if len(ix):
                return np.asarray(M[ix[0], :].todense()).ravel()
        raise SystemExit(f"{stem}: {human}/{mouse} missing")

    dp = gene("DPEP1", "Dpep1")
    c2, pa = gene("COL1A2", "Col1a2"), gene("PDGFRA", "Pdgfra")
    pt, pe, ep = gene("PTPRC", "Ptprc"), gene("PECAM1", "Pecam1"), gene("EPCAM", "Epcam")
    fib = keep & (c2 >= 1) & (pa >= 1) & (pt == 0) & (pe == 0) & (ep == 0)
    ec = keep & (pe >= 1) & (pt == 0) & (c2 == 0) & (ep == 0)
    name = os.path.basename(stem)
    tag = name.split("_", 1)[1]
    species = "mouse" if re.match(r"(UT|Bleo)\d", tag) else "human"
    cond = re.match(r"([A-Za-z]+)\d", tag).group(1)
    cond = {"UT": "untreated", "Bleo": "bleomycin", "NML": "normal", "IPF": "IPF", "SCD": "SSc-ILD"}[cond]
    for cls, m in (("all_qc", keep), ("fibroblast", fib), ("endothelial", ec)):
        n = int(m.sum())
        rows.append(dict(sample=name, species=species, condition=cond, sort=tag.split("_", 1)[1], cls=cls, n=n,
                         n_dpep1=int((dp[m] >= 1).sum()), F_dpep1=float((dp[m] >= 1).mean()) if n else np.nan,
                         n_cells_raw=M.shape[1]))
    log(name, M.shape, "qc", int(keep.sum()), "fib", int(fib.sum()), "ec", int(ec.sum()))
out = pd.DataFrame(rows)
out.to_csv(RES / "tsukui_by_sample.tsv", sep="\t", index=False, float_format="%.6g")
log(out[out.cls != "all_qc"].to_string())
