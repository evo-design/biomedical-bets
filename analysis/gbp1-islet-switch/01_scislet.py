"""Step 1. GBP1 in stem-cell-derived beta (SC-beta) cells of SC-islet grafts attacked by human immune cells (GSE200083)
and of SC-islets co-cultured with allogeneic PBMCs (GSE200084) (data of Sintov et al. 2022).

Per sample: QC, SC-beta gate (common.py), SC-beta pseudobulk CPM, the share of SC-beta cells with a GBP1 read, the
GBP1 level of immune cells (>= 2 PTPRC reads) in the same sample, and the expected ambient contribution
(share of five immune markers in SC-beta cells / share in all QC cells x all-cell GBP1 CPM; PTPRC, which the gate
requires to be absent, is left out). A stricter SC-beta set also requires
zero reads of six immune markers. Graft test: one-sided exact (permutation) Mann-Whitney, infiltrated vs control grafts (grafts need >= 5
SC-beta cells), with leave-one-out. Genome-wide: log2((median infiltrated CPM + 1) / (median control CPM + 1)) over
genes with >= 10 CPM in either group; the same for co-culture vs SC-islets alone.

Outputs: results/scislet_by_sample.tsv, results/scislet_graft_test.tsv, results/scislet_genomewide.tsv,
         DATA/scislet_scbeta_pseudobulk.parquet (genes x samples, SC-beta counts)
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import glob
import os

import numpy as np
import pandas as pd
import scipy.stats as st

from common import DL, KEY, RES, Cells, cpm, log, read_10x, series_matrix

# Immune markers for the ambient-RNA estimate: those of common.IMMUNE_MARKERS that the SC-beta gate does not use.
AMBIENT_MARKERS = ["CD52", "CORO1A", "LAPTM5", "CCL5", "NKG7"]

meta = []
for gse in ["GSE200083", "GSE200084"]:
    m = series_matrix(DL / "geo" / f"{gse}_series_matrix.txt.gz")
    m["gse"] = gse
    meta.append(m)
meta = pd.concat(meta, ignore_index=True).set_index("gsm")
meta = meta[meta.sample_type != "PBMCs"]
meta = meta[meta.sample_type != "PBMC"]
log(meta[["gse", "title", "sample_type"]].to_string())

rows, pbs = [], {}
for gsm, m in meta.iterrows():
    mtx = glob.glob(str(DL / m.gse / f"{gsm}_*_matrix.mtx.gz"))
    if len(mtx) != 1:
        raise SystemExit(f"{gsm}: expected one matrix, found {mtx}")
    feats, M = read_10x(mtx[0][: -len("_matrix.mtx.gz")])
    if not (feats[2] == "Gene Expression").all():
        raise SystemExit(f"{gsm}: unexpected feature types")
    c = Cells(M, feats[1])
    beta = c.beta()
    imm_reads = c.immune_reads()
    strict = beta & (imm_reads == 0)
    immune = c.qc & (c.g("PTPRC") >= 2)
    allqc = c.pseudobulk(c.qc)
    r = dict(gse=m.gse, gsm=gsm, title=m.title, sample_type=m.sample_type,
             infiltration=m.get("immune infiltration", ""), timepoint=m.get("considered_timepoint", ""),
             n_cells=int(M.shape[1]), n_qc=int(c.qc.sum()), n_scbeta=int(beta.sum()), n_scbeta_strict=int(strict.sum()),
             n_immune=int(immune.sum()))
    if beta.sum() > 0:
        pb = c.pseudobulk(beta)
        pbs[gsm] = pb
        pc = cpm(pb)
        for gname in KEY:
            r[f"{gname}_cpm"] = float(pc[gname])
        r["GBP1_umis"] = int(pb["GBP1"])
        r["scbeta_umis"] = float(pb.sum())
        r["INS_share"] = float(pb["INS"] / pb.sum())
        r["frac_scbeta_gbp1_pos"] = float((c.g("GBP1")[beta] > 0).mean())
        if strict.sum() > 0:
            r["GBP1_cpm_strict"] = float(cpm(c.pseudobulk(strict))["GBP1"])
        # PTPRC is left out: the SC-beta gate requires zero PTPRC reads, which would bias the beta-cell share down.
        imm_share_beta = sum(pb[g_] for g_ in AMBIENT_MARKERS) / pb.sum()
        imm_share_all = sum(allqc[g_] for g_ in AMBIENT_MARKERS) / allqc.sum()
        r["immune_marker_share_scbeta"] = float(imm_share_beta)
        r["immune_marker_share_all"] = float(imm_share_all)
        r["GBP1_cpm_allcells"] = float(cpm(allqc)["GBP1"])
        r["GBP1_ambient_expected_cpm"] = (float(imm_share_beta / imm_share_all * r["GBP1_cpm_allcells"])
                                          if imm_share_all > 0 else 0.0)
    if immune.sum() >= 20:
        r["GBP1_cpm_immune"] = float(cpm(c.pseudobulk(immune))["GBP1"])
    rows.append(r)
    log(f"{m.gse} {gsm} {m.title}: qc {r['n_qc']}, SC-beta {r['n_scbeta']}, immune {r['n_immune']}, "
        f"GBP1 {r.get('GBP1_cpm', np.nan):.2f} CPM")

S = pd.DataFrame(rows).sort_values(["gse", "gsm"]).reset_index(drop=True)
S.to_csv(RES / "scislet_by_sample.tsv", sep="\t", index=False, float_format="%.6g")
P = pd.DataFrame(pbs).fillna(0)
P = P[sorted(P.columns)]
P.to_parquet(DL / "scislet_scbeta_pseudobulk.parquet")

# ---------------- graft test
G = S[S.gse == "GSE200083"]
inf = G[(G.infiltration == "Yes") & (G.n_scbeta >= 5)]
ctl = G[(G.infiltration == "No") & (G.n_scbeta >= 5)]
# Exact permutation P values (every split of the grafts is enumerated; ties are handled), because the groups are small
# and several control grafts tie at 0, where the normal approximation is not accurate.
EXACT = st.PermutationMethod()
mw = st.mannwhitneyu(inf.GBP1_cpm, ctl.GBP1_cpm, alternative="greater", method=EXACT)
loo = [st.mannwhitneyu(inf.GBP1_cpm.drop(i), ctl.GBP1_cpm, alternative="greater", method=EXACT).pvalue
       for i in inf.index]
mw_strict = st.mannwhitneyu(inf.GBP1_cpm_strict, ctl.GBP1_cpm_strict, alternative="greater", method=EXACT)
co = S[(S.gse == "GSE200084") & (S.sample_type == "SCb + PBMC")]
alone = S[(S.gse == "GSE200084") & (S.sample_type == "SCb")]
T = pd.DataFrame([dict(
    n_infiltrated_grafts=int((G.infiltration == "Yes").sum()), n_infiltrated_with_scbeta=len(inf),
    n_control_grafts=len(ctl), infiltrated_min=inf.GBP1_cpm.min(), infiltrated_max=inf.GBP1_cpm.max(),
    infiltrated_median=inf.GBP1_cpm.median(), control_median=ctl.GBP1_cpm.median(), control_max=ctl.GBP1_cpm.max(),
    n_control_zero=int((ctl.GBP1_cpm == 0).sum()), mw_p_one_sided=mw.pvalue, loo_p_max=max(loo), loo_p_min=min(loo),
    mw_p_strict=mw_strict.pvalue, strict_inf_min=inf.GBP1_cpm_strict.min(), strict_inf_max=inf.GBP1_cpm_strict.max(),
    scbeta_cells_inf_min=int(inf.n_scbeta.min()), scbeta_cells_inf_max=int(inf.n_scbeta.max()),
    frac_pos_inf_min=inf.frac_scbeta_gbp1_pos.min(), frac_pos_inf_max=inf.frac_scbeta_gbp1_pos.max(),
    frac_pos_ctl_max=ctl.frac_scbeta_gbp1_pos.max(),
    ambient_inf_min=inf.GBP1_ambient_expected_cpm.min(), ambient_inf_max=inf.GBP1_ambient_expected_cpm.max(),
    obs_over_ambient_min=(inf.GBP1_cpm / inf.GBP1_ambient_expected_cpm).min(),
    obs_over_ambient_max=(inf.GBP1_cpm / inf.GBP1_ambient_expected_cpm).max(),
    immune_gbp1_inf_min=inf.GBP1_cpm_immune.min(), immune_gbp1_inf_max=inf.GBP1_cpm_immune.max(),
    ins_share_inf_min=inf.INS_share.min(), ins_share_inf_max=inf.INS_share.max(),
    cocult_min=co.GBP1_cpm.min(), cocult_max=co.GBP1_cpm.max(), alone_values=";".join(f"{v:.4g}" for v in alone.GBP1_cpm),
    alone_max=alone.GBP1_cpm.max(), n_cocult=len(co), n_alone=len(alone),
    cocult_frac_pos_min=co.frac_scbeta_gbp1_pos.min(), cocult_frac_pos_max=co.frac_scbeta_gbp1_pos.max(),
    gbp1_over_cd274_inf_min=(inf.GBP1_cpm / inf.CD274_cpm).min(), gbp1_over_cd274_inf_max=(inf.GBP1_cpm / inf.CD274_cpm).max(),
    gbp1_over_cd274_co_min=(co.GBP1_cpm / co.CD274_cpm).min(), gbp1_over_cd274_co_max=(co.GBP1_cpm / co.CD274_cpm).max(),
    cd274_inf_min=inf.CD274_cpm.min(), cd274_inf_max=inf.CD274_cpm.max(), cd274_co_min=co.CD274_cpm.min(),
    cd274_co_max=co.CD274_cpm.max(),
)])
T.T.to_csv(RES / "scislet_graft_test.tsv", sep="\t", header=["value"], float_format="%.6g")
log(T.T.to_string())


# ---------------- genome-wide
def med(gsms):
    X = np.vstack([P[g_].to_numpy() / P[g_].sum() * 1e6 for g_ in gsms])
    return np.median(X, axis=0)


W = pd.DataFrame(index=P.index)
W["graft_inf_median"] = med(list(inf.gsm))
W["graft_ctl_median"] = med(list(ctl.gsm))
W["cocult_median"] = med(list(co.gsm))
W["alone_median"] = med(list(alone.gsm))
W["log2_graft"] = np.log2((W.graft_inf_median + 1) / (W.graft_ctl_median + 1))
W["log2_cocult"] = np.log2((W.cocult_median + 1) / (W.alone_median + 1))
W["graft_tested"] = (W.graft_inf_median >= 10) | (W.graft_ctl_median >= 10)
W["cocult_tested"] = (W.cocult_median >= 10) | (W.alone_median >= 10)
W["graft_rank"] = np.nan
gt = W[W.graft_tested].sort_values("log2_graft", ascending=False, kind="mergesort")
W.loc[gt.index, "graft_rank"] = np.arange(1, len(gt) + 1)
W["cocult_rank"] = np.nan
ct = W[W.cocult_tested].sort_values("log2_cocult", ascending=False, kind="mergesort")
W.loc[ct.index, "cocult_rank"] = np.arange(1, len(ct) + 1)
W = W[(W[["graft_inf_median", "graft_ctl_median", "cocult_median", "alone_median"]].max(axis=1) >= 1)]
W.index.name = "gene"
W.sort_values(["graft_rank", "gene"]).to_csv(RES / "scislet_genomewide.tsv", sep="\t", float_format="%.6g")
log("graft genes tested", int(gt.shape[0]), "GBP1 rank", W.loc["GBP1", "graft_rank"], "top 6:\n",
    gt.head(6)[["graft_inf_median", "graft_ctl_median", "log2_graft"]].round(3).to_string())
log("co-culture genes tested", int(ct.shape[0]), "GBP1 rank", W.loc["GBP1", "cocult_rank"], "top 6:\n",
    ct.head(6)[["cocult_median", "alone_median", "log2_cocult"]].round(3).to_string())
log("DONE")
