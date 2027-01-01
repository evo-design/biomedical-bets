"""Step 1. IL18BP in stem-cell-derived beta (SC-beta) cells of SC-islet grafts attacked by human immune cells
(GSE200083) and of SC-islets cultured with allogeneic blood mononuclear cells (GSE200084); data of Sintov et al. 2022.

Per sample and cell class: cells, UMIs, CPM and fraction of positive cells for selected genes, and each class's share
of all IL18BP UMIs in the sample. Classes (QC cells only):
  beta            INS >= 2% of UMIs, INS > GCG, INS > SST, no PTPRC or CD3E reads
  beta_clean      beta cells with zero UMIs of CD52, CORO1A, LAPTM5, CCL5 and NKG7
  endocrine_other not beta, not immune, not stromal, no PTPRC, (GCG + SST + TTR) >= 1% of UMIs
  immune          PTPRC >= 2 UMIs and INS < 1% of UMIs
  stromal         not beta or immune, COL1A1 + COL3A1 >= 3 UMIs, no PTPRC, INS < 1%
  other           the remaining QC cells
Ambient-RNA expectation for SC-beta IL18BP = (share of the five ambient markers in SC-beta UMIs / their share in all
QC UMIs) x IL18BP CPM in all QC cells.

Tests on grafts (infiltrated vs control; infiltrated grafts need >= 10 SC-beta cells for the per-cell rule):
  - one-sided Mann-Whitney on SC-beta IL18BP CPM;
  - per-cell rule: clean SC-beta CPM >= 10 x control-graft median clean CPM (pseudocount 1 CPM on both), observed /
    ambient expectation >= 5, and fraction of IL18BP+ SC-beta cells >= 3% and >= 3 x the pooled control fraction.
Sensitivity: SC-beta medians with the looser QC of the sibling GBP1 analysis (>= 500 UMIs, >= 200 genes).

Outputs: results/graft_by_class.tsv, results/graft_beta_cells.tsv.gz, results/graft_tests.tsv
"""
import glob
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
import pandas as pd
import scipy.stats as st

from common import AMBIENT_MARKERS, DL, QC_LOOSE, QC_MAIN, RES, Cells, log, read_10x, series_titles

GENES = ["IL18BP", "GBP1", "STAT1", "IRF1", "CXCL10", "IL18", "IL18R1", "IL18RAP", "CD8A", "GZMB", "IFNG", "INS", "GCG",
         "SST", "PTPRC"] + AMBIENT_MARKERS
GROUP = {"hPi grafts": "graft_infiltrated", "Control grafts": "graft_control", "SCb": "alone", "SCb + PBMC": "coculture"}

meta = []
for gse in ["GSE200083", "GSE200084"]:
    m = series_titles(DL / "geo" / f"{gse}_series_matrix.txt.gz")
    m["gse"] = gse
    meta.append(m)
meta = pd.concat(meta, ignore_index=True)
meta = meta[meta.sample_type.isin(GROUP)].copy()
meta["group"] = meta.sample_type.map(GROUP)
log(meta[["gse", "gsm", "title", "group"]].to_string())

rows, cells, loose = [], [], []
for _, m in meta.sort_values("gsm").iterrows():
    mtx = glob.glob(str(DL / m.gse / f"{m.gsm}_*_matrix.mtx.gz"))
    if len(mtx) != 1:
        raise SystemExit(f"{m.gsm}: expected one matrix, found {mtx}")
    feats, M = read_10x(mtx[0][: -len("_matrix.mtx.gz")])
    if not (feats[2] == "Gene Expression").all():
        raise SystemExit(f"{m.gsm}: unexpected feature types")
    c = Cells(M, feats[1], QC_MAIN)
    beta = c.beta()
    clean = beta & (c.ambient_reads() == 0)
    insf = c.share("INS")
    ptprc = c.g("PTPRC")
    immune = c.qc & (ptprc >= 2) & (insf < 0.01)
    stromal = c.qc & ~beta & ~immune & ((c.g("COL1A1") + c.g("COL3A1")) >= 3) & (ptprc == 0) & (insf < 0.01)
    endo = (c.qc & ~beta & ~immune & ~stromal & (ptprc == 0)
            & (((c.g("GCG") + c.g("SST") + c.g("TTR")) / np.maximum(c.tot, 1)) >= 0.01))
    other = c.qc & ~beta & ~immune & ~stromal & ~endo
    classes = {"all_qc": c.qc, "beta": beta, "beta_clean": clean, "endocrine_other": endo, "immune": immune,
               "stromal": stromal, "other": other}
    il_all = c.g("IL18BP")[c.qc].sum()
    for cname, mask in classes.items():
        r = dict(gse=m.gse, gsm=m.gsm, title=m.title, group=m.group, cls=cname)
        r.update(c.summary(mask, GENES))
        r["IL18BP_share_of_sample"] = float(c.g("IL18BP")[mask].sum() / il_all) if il_all > 0 else np.nan
        rows.append(r)
    bi = np.where(beta)[0]
    cells.append(pd.DataFrame(dict(gsm=m.gsm, title=m.title, group=m.group, umis=c.tot[bi], IL18BP=c.g("IL18BP")[bi],
                                   GBP1=c.g("GBP1")[bi], ambient=c.ambient_reads()[bi])))
    cl = Cells(M, feats[1], QC_LOOSE)
    bl = cl.beta()
    loose.append(dict(gsm=m.gsm, group=m.group, n_beta_loose=int(bl.sum()),
                      IL18BP_cpm_loose=float(cl.g("IL18BP")[bl].sum() / cl.tot[bl].sum() * 1e6) if bl.any() else np.nan))
    log(f"{m.gsm} {m.title} {m.group}: qc {int(c.qc.sum())} beta {int(beta.sum())} clean {int(clean.sum())} "
        f"endo {int(endo.sum())} immune {int(immune.sum())} stromal {int(stromal.sum())} other {int(other.sum())}")

R = pd.DataFrame(rows)
# ambient expectation for SC-beta cells
amb_cols = [f"{g}_umi" for g in AMBIENT_MARKERS]
W = R.set_index(["gsm", "cls"])
share = W[amb_cols].sum(axis=1) / W["umis"]
rho = (share.xs("beta", level="cls") / share.xs("all_qc", level="cls"))
R["rho"] = R.gsm.map(rho)
R["IL18BP_ambient_expected_cpm"] = R.gsm.map(rho * W.xs("all_qc", level="cls")["IL18BP_cpm"])
R = R.merge(pd.DataFrame(loose)[["gsm", "n_beta_loose", "IL18BP_cpm_loose"]], on="gsm", how="left")
R.to_csv(RES / "graft_by_class.tsv", sep="\t", index=False, float_format="%.6g")
pd.concat(cells, ignore_index=True).to_csv(RES / "graft_beta_cells.tsv.gz", sep="\t", index=False, float_format="%.6g",
                                          compression={"method": "gzip", "mtime": 0})

# ------------------------------------------------------------------ tests
T = []
b = R[R.cls == "beta"].set_index("gsm")
cl = R[R.cls == "beta_clean"].set_index("gsm")
ctrl = b[b.group == "graft_control"]
inf = b[(b.group == "graft_infiltrated") & (b.n_cells > 0)]
mw = st.mannwhitneyu(inf.IL18BP_cpm, ctrl.IL18BP_cpm, alternative="greater")
ratio = (inf.IL18BP_cpm.median() + 1) / (ctrl.IL18BP_cpm.median() + 1)
T.append(dict(test="graft_mwu", value=mw.pvalue, n_inf=len(inf), n_ctrl=len(ctrl),
              median_inf=inf.IL18BP_cpm.median(), median_ctrl=ctrl.IL18BP_cpm.median(), ratio_pc1=ratio))
# leave one out over the infiltrated grafts
for g in inf.index:
    p = st.mannwhitneyu(inf.drop(g).IL18BP_cpm, ctrl.IL18BP_cpm, alternative="greater").pvalue
    T.append(dict(test="graft_mwu_leave_one_out", left_out=g, value=p))
ctrl_clean_med = cl.loc[ctrl.index, "IL18BP_cpm"].median()
ctrl_pos_pooled = (b.loc[ctrl.index, "IL18BP_pos"] * b.loc[ctrl.index, "n_cells"]).sum() / b.loc[ctrl.index, "n_cells"].sum()
n_pass = 0
ev = inf[inf.n_cells >= 10]
for g, r in ev.iterrows():
    fold_clean = (cl.loc[g, "IL18BP_cpm"] + 1) / (ctrl_clean_med + 1)
    obs_amb = r.IL18BP_cpm / R[(R.gsm == g) & (R.cls == "beta")].IL18BP_ambient_expected_cpm.iloc[0]
    ok = (fold_clean >= 10) & (obs_amb >= 5) & (r.IL18BP_pos >= 0.03) & (r.IL18BP_pos >= 3 * ctrl_pos_pooled)
    n_pass += int(ok)
    T.append(dict(test="per_cell_rule_graft", gsm=g, title=r.title, n_beta=int(r.n_cells), clean_cpm=cl.loc[g, "IL18BP_cpm"],
                  fold_clean_pc1=fold_clean, obs_over_ambient=obs_amb, pos_frac=r.IL18BP_pos, passes=bool(ok)))
T.append(dict(test="per_cell_rule_summary", n_pass=n_pass, n_eval=len(ev), ctrl_clean_median=ctrl_clean_med,
              ctrl_pos_pooled=ctrl_pos_pooled, rule_passes=bool(n_pass >= 3)))
# loose-QC sensitivity
lo = R[R.cls == "beta"].drop_duplicates("gsm").set_index("gsm")
T.append(dict(test="loose_qc_medians", median_ctrl=lo.loc[ctrl.index, "IL18BP_cpm_loose"].median(),
              median_inf=lo.loc[lo.group.eq("graft_infiltrated") & lo.n_beta_loose.ge(5), "IL18BP_cpm_loose"].median()))
# co-positivity of IL18BP and GBP1 in SC-beta cells of infiltrated grafts
C = pd.concat(cells, ignore_index=True)
ci = C[C.group == "graft_infiltrated"]
T.append(dict(test="il18bp_pos_gbp1_pos", n_il18bp_pos=int((ci.IL18BP > 0).sum()),
              n_both=int(((ci.IL18BP > 0) & (ci.GBP1 > 0)).sum())))
TT = pd.DataFrame(T)
TT.to_csv(RES / "graft_tests.tsv", sep="\t", index=False, float_format="%.6g")
with pd.option_context("display.width", 250, "display.max_columns", 30, "display.max_rows", 200):
    show = ["title", "group", "cls", "n_cells", "IL18BP_umi", "IL18BP_cpm", "IL18BP_pos", "IL18BP_share_of_sample",
            "GBP1_cpm", "IL18BP_ambient_expected_cpm"]
    log(R[R.cls.isin(["beta", "beta_clean", "endocrine_other", "immune"])][show].round(3).to_string())
    log(TT.round(4).to_string())
log("DONE")
