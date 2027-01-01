"""Step 2. IL18BP in adult human beta cells exposed to IL-1beta and interferon gamma (GSE251730, Stancill et al. 2024).

Three islet preparations, each untreated or exposed for 6 h or 18 h to IL-1beta, IFN-gamma or both, with or without
the nitric oxide synthase inhibitor NMMA (23 samples). Per sample: beta, alpha, immune and other cells (gates in
common.py; alpha = GCG >= 2% of UMIs and dominant, no PTPRC; immune = PTPRC >= 2), pseudobulk CPM and positive fraction.

Rule: each IFN-gamma-containing arm without NMMA (6 h IFN-gamma, 6 h IL-1beta + IFN-gamma, 18 h IL-1beta
+ IFN-gamma) is paired with the untreated sample of the same preparation. Pass if beta-cell IL18BP log2((CPM treated + 1)
/ (CPM untreated + 1)) >= 1 in at least half of the pairs and the median treated CPM is >= 5, provided the positive
control (GBP1 or STAT1 log2 fold change >= 1) passes in at least half of the pairs.

Outputs: results/adult_cytokines_by_sample.tsv, results/adult_cytokines_pairs.tsv, results/adult_cytokines_test.tsv
"""
import glob
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
import pandas as pd

from common import DL, QC_MAIN, RES, Cells, log, read_10x, series_titles

GENES = ["IL18BP", "GBP1", "STAT1", "IRF1", "CXCL10", "IL18", "INS", "GCG"]
meta = series_titles(DL / "geo" / "GSE251730_series_matrix.txt.gz").set_index("gsm")

rows = []
for mtx in sorted(glob.glob(str(DL / "GSE251730" / "GSM*_matrix.mtx.gz"))):
    gsm = Path(mtx).name.split("_")[0]
    title = meta.loc[gsm, "title"]
    mt = re.match(r"Human_islets_(.+)_(\d)$", title)
    if not mt:
        raise SystemExit(f"cannot parse title {title}")
    arm, prep = mt.group(1), mt.group(2)
    feats, M = read_10x(mtx[: -len("_matrix.mtx.gz")])
    ge = (feats[2] == "Gene Expression").to_numpy()
    c = Cells(M[np.where(ge)[0], :], feats.loc[ge, 1], QC_MAIN)
    beta, alpha = c.beta(), c.alpha()
    immune = c.qc & (c.g("PTPRC") >= 2)
    other = c.qc & ~beta & ~alpha & ~immune
    for cname, mask in {"all_qc": c.qc, "beta": beta, "alpha": alpha, "immune": immune, "other": other}.items():
        r = dict(gsm=gsm, title=title, arm=arm, prep=prep, cls=cname)
        r.update(c.summary(mask, GENES))
        rows.append(r)
    log(f"{gsm} {title}: cells {M.shape[1]} qc {int(c.qc.sum())} beta {int(beta.sum())} alpha {int(alpha.sum())}")
R = pd.DataFrame(rows)
R.to_csv(RES / "adult_cytokines_by_sample.tsv", sep="\t", index=False, float_format="%.6g")

pairs = []
for cls in ["beta", "alpha"]:
    x = R[R.cls == cls]
    for prep, g in x.groupby("prep"):
        u = g[g.arm == "untreated"]
        if len(u) != 1:
            raise SystemExit(f"preparation {prep}: {len(u)} untreated samples")
        u = u.iloc[0]
        for _, t in g[g.arm != "untreated"].iterrows():
            l2 = lambda gn: np.log2((t[f"{gn}_cpm"] + 1) / (u[f"{gn}_cpm"] + 1))
            pairs.append(dict(cls=cls, prep=prep, arm=t.arm, n_ctrl=int(u.n_cells), n_trt=int(t.n_cells),
                              IL18BP_ctrl=u.IL18BP_cpm, IL18BP_trt=t.IL18BP_cpm, IL18BP_pos_ctrl=u.IL18BP_pos,
                              IL18BP_pos_trt=t.IL18BP_pos, IL18BP_l2fc=l2("IL18BP"), GBP1_ctrl=u.GBP1_cpm,
                              GBP1_trt=t.GBP1_cpm, GBP1_l2fc=l2("GBP1"), STAT1_l2fc=l2("STAT1")))
P = pd.DataFrame(pairs).sort_values(["cls", "arm", "prep"])
P.to_csv(RES / "adult_cytokines_pairs.tsv", sep="\t", index=False, float_format="%.6g")
arms = sorted(a for a in P.arm.unique() if re.search("IFN", a) and not re.search("NMMA", a))
log("IFN-gamma arms used:", arms)
p = P[(P.cls == "beta") & P.arm.isin(arms)]
pc = int(((p.GBP1_l2fc >= 1) | (p.STAT1_l2fc >= 1)).sum())
il = int((p.IL18BP_l2fc >= 1).sum())
med = float(p.IL18BP_trt.median())
test = dict(n_pairs=len(p), posctrl_pass_pairs=pc, posctrl_pass=pc >= len(p) / 2, il18bp_pass_pairs=il,
            median_treated_cpm=med, il18bp_pass=(il >= len(p) / 2) and (med >= 5) and (pc >= len(p) / 2),
            l2fc_min=float(p.IL18BP_l2fc.min()), l2fc_max=float(p.IL18BP_l2fc.max()))
pd.DataFrame([test]).to_csv(RES / "adult_cytokines_test.tsv", sep="\t", index=False, float_format="%.6g")
with pd.option_context("display.width", 250, "display.max_rows", 200):
    log(R[R.cls == "beta"][["title", "n_cells", "IL18BP_umi", "IL18BP_cpm", "IL18BP_pos", "GBP1_cpm"]].round(2).to_string())
    log(P.round(3).to_string())
log(test)
log("DONE")
