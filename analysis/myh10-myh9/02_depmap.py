#!/usr/bin/env python3
"""Step 02: DepMap 24Q4 analyses of MYH10 level against MYH9 CRISPR dependency.

RNA design (all models with CRISPR, RNA, copy number and genomic signatures; non-cancer lineages removed; one model per
patient, lowest ModelID): partial correlation of MYH10 log2(TPM+1) with the MYH9 Chronos effect given lineage
indicators, the model's median gene effect (screen strength), MKI67 RNA (proliferation) and MYH9 copy number.
  - held-out split: patients whose SHA-256 digest of the patient ID, read as a fraction of 2^256, is >= 0.7 form the
    test set (a deterministic split that depends only on the patient ID); the 17p arm dosage is compared and
    conditioned on
  - genome-wide scan: the same partial correlation (without MYH9 copy number) for every gene with effects in >= 98% of
    models; within-lineage shuffles of MYH10 RNA (1,000, seed 0) give the null of the scan-wide maximum
  - positive control: the same scan with SMARCA4 RNA as predictor (SMARCA2 expected near the top)
  - reverse direction: MYH9 RNA against MYH10 effect
Protein design (models whose 17p is retained, median relative copy number >= 0.8, and with ProCan MYH10 protein):
HC3 least squares of z(-MYH9 effect) on z(MYH10 protein) with z-scored MYH9 copy number, 17p dosage and MKI67 RNA and
lineage indicators (models of lineages with < 3 models left out), one model per patient; variants and controls listed in
the README.

Outputs: results/depmap_lines.tsv, results/genomewide_rna.tsv, results/genomewide_protein.tsv, results/perm_max_r.tsv,
results/protein_fits.tsv, results/numbers_02.json
"""
import hashlib
import json

import numpy as np
import pandas as pd
from scipy import stats

import common as c

N_PERM = 1000
M = c.models()
GE = c.gene_effect()
EXP = c.expression()
N = {}

# ---------------------------------------------------------------- RNA design: sample and covariates
ids = M.index[M.in_model & M.crispr & M.rna & M.in_cn & M.in_sig]
m = M.loc[ids].dropna(subset=["PatientID", "OncotreeLineage"])
m = m[~m.OncotreeLineage.isin(c.EXCLUDED_LINEAGES)].sort_index().drop_duplicates("PatientID")
I = m.index
test = m.PatientID.map(lambda x: int(hashlib.sha256(x.encode()).hexdigest(), 16) / 2 ** 256 >= 0.7).values
Zl = pd.get_dummies(m.OncotreeLineage, dtype=float)
Zl["median_effect"] = GE.loc[I].median(axis=1)
Zl["MKI67"] = EXP.loc[I, "MKI67"]
Zl["cn_MYH9"] = m["cn_MYH9"]
x = EXP.loc[I, "MYH10"].values
y = GE.loc[I, "MYH9"].values
A = m["arm17p"].values
N["n_rna_sample"] = int(len(I))
N["n_lineages_rna_sample"] = int(m.OncotreeLineage.nunique())
for lab, mask in [("test", test), ("dev", ~test), ("all", np.ones(len(I), bool))]:
    Z = Zl.values[mask]
    main = c.partial_r(x[mask], y[mask], Z)
    armr = c.partial_r(A[mask], y[mask], Z)
    cond = c.partial_r(x[mask], y[mask], np.column_stack([Z, A[mask]]))
    lo = A[mask] < c.ARM_RETAINED
    lost = c.partial_r(x[mask][lo], y[mask][lo], Z[lo])
    kept = c.partial_r(x[mask][~lo], y[mask][~lo], Z[~lo])
    cnm = c.partial_r(m["cn_MYH10"].values[mask], y[mask], Z)
    N[f"H1_{lab}"] = dict(n=main["n"], r=main["r"], p=main["p"], lo=main["lo"], hi=main["hi"], r_17p=armr["r"],
                          r_17p_lo=armr["lo"], r_17p_hi=armr["hi"], r_cond_17p=cond["r"], r_cond_17p_lo=cond["lo"],
                          r_cond_17p_hi=cond["hi"], n_17p_lost=lost["n"], r_17p_lost=lost["r"], n_17p_kept=kept["n"],
                          r_17p_kept=kept["r"], r_cn_MYH10=cnm["r"], r_cn_MYH10_lo=cnm["lo"],
                          r_cn_MYH10_hi=cnm["hi"])
    print(f"H1 {lab}: n {main['n']} r {main['r']:.4f} ({main['lo']:.3f}-{main['hi']:.3f}); 17p r {armr['r']:.4f}; "
          f"conditional {cond['r']:.4f}; 17p lost n {lost['n']} r {lost['r']:.4f}; kept n {kept['n']} r {kept['r']:.4f}",
          flush=True)

# how strongly MYH10 copy number and 17p dosage drive MYH10 RNA
ok = np.isfinite(m["cn_MYH10"].values) & np.isfinite(x)
N["MYH10_rna_vs_cn_spearman"] = float(stats.spearmanr(m["cn_MYH10"].values[ok], x[ok]).statistic)
N["MYH10_rna_vs_17p_spearman"] = float(stats.spearmanr(A[np.isfinite(A) & np.isfinite(x)],
                                                       x[np.isfinite(A) & np.isfinite(x)]).statistic)
N["frac_17p_lost_rna_sample"] = float(np.mean(A < c.ARM_RETAINED))
q20 = np.nanquantile(x, 0.2)
low = x <= q20
N["n_MYH10_lowest_fifth"] = int(low.sum())
N["frac_lowest_fifth_17p_retained"] = float(np.mean(A[low] >= c.ARM_RETAINED))
N["MYH9_effect_median_lowest_fifth"] = float(np.nanmedian(y[low]))
N["MYH9_effect_median_top_fifth"] = float(np.nanmedian(y[x >= np.nanquantile(x, 0.8)]))
N["MYH9_effect_median_all"] = float(np.nanmedian(y))
N["MYH9_frac_below_m05"] = float(np.mean(y < -0.5))
N["MYH9_frac_below_m05_lowest_fifth"] = float(np.mean(y[low] < -0.5))
N["MYH9_frac_below_m05_top_fifth"] = float(np.mean(y[x >= np.nanquantile(x, 0.8)] < -0.5))
quint = pd.qcut(pd.Series(x, index=I), 5, labels=False)
lines = pd.DataFrame({"lineage": m.OncotreeLineage, "MYH10_rna": x, "MYH9_effect": y, "arm17p": A,
                      "cn_MYH10": m["cn_MYH10"], "test_split": test, "MYH10_quintile": quint.values + 1}, index=I)

# reverse direction (descriptive): MYH9 RNA against MYH10 knockout effect
rev = c.partial_r(EXP.loc[I, "MYH9"].values, GE.loc[I, "MYH10"].values, Zl.values)
N["reverse_MYH9rna_MYH10effect"] = rev
N["MYH10_effect_median_all"] = float(np.nanmedian(GE.loc[I, "MYH10"]))
N["MYH10_frac_below_m05"] = float(np.mean(GE.loc[I, "MYH10"] < -0.5))
print("reverse:", rev, flush=True)

# ---------------------------------------------------------------- genome-wide scans (RNA predictor)
Z = Zl.drop(columns=["cn_MYH9"]).values
G = GE.loc[I]
G = G.loc[:, G.notna().mean() >= 0.98]
G = G.fillna(G.mean())
okr = np.isfinite(Z).all(1)
RY, _ = c.resid(G.values[okr], Z[okr])
RYn = RY / np.sqrt((RY * RY).sum(0))


def scan(pred):
    rx, _ = c.resid(pred[okr][:, None], Z[okr])
    rx = rx[:, 0] / np.sqrt(rx[:, 0] @ rx[:, 0])
    return pd.Series(rx @ RYn, index=G.columns)


if not np.isfinite(x[okr]).all():
    raise SystemExit("MYH10 RNA missing in the scan sample")
gw = scan(x).sort_values(ascending=False)
gwt = pd.DataFrame({"gene": gw.index, "r": gw.values})
gwt["rank"] = np.arange(1, len(gwt) + 1)
gwt.to_csv(c.RES / "genomewide_rna.tsv", sep="\t", index=False, float_format="%.6g")
N["gw_rna_n_genes"] = int(len(gw))
N["gw_rna_MYH9_rank"] = int(gwt.set_index("gene").loc["MYH9", "rank"])
N["gw_rna_MYH9_r"] = float(gw["MYH9"])
N["gw_rna_second_gene"], N["gw_rna_second_r"] = gw.index[1], float(gw.iloc[1])
N["gw_rna_most_negative_r"] = float(gw.min())
N["gw_rna_top10"] = [[g, round(float(v), 4)] for g, v in gw.head(10).items()]
print("genome-wide (MYH10 RNA): top 6", gw.head(6).round(4).to_dict(), "of", len(gw), flush=True)

# positive control: SMARCA4 RNA against every dependency (SMARCA2 expected near the top)
s4 = EXP.loc[I, "SMARCA4"].values
gs = scan(s4).sort_values(ascending=False)
N["pc_smarca4_SMARCA2_rank"] = int(list(gs.index).index("SMARCA2") + 1)
N["pc_smarca4_SMARCA2_r"] = float(gs["SMARCA2"])
N["pc_smarca4_top_gene"] = gs.index[0]
print("positive control SMARCA4 -> SMARCA2 rank", N["pc_smarca4_SMARCA2_rank"], "r", round(gs["SMARCA2"], 4), flush=True)

# negative control: within-lineage shuffles of MYH10 RNA, maximum r over all genes in each shuffle
rng = np.random.default_rng(0)
lin = m.OncotreeLineage.values[okr]
groups = [np.where(lin == L)[0] for L in sorted(set(lin))]
xo = x[okr]
mx = np.empty(N_PERM)
for k in range(N_PERM):
    xp = xo.copy()
    for g in groups:
        xp[g] = xo[rng.permutation(g)]
    rx, _ = c.resid(xp[:, None], Z[okr])
    rx = rx[:, 0] / np.sqrt(rx[:, 0] @ rx[:, 0])
    mx[k] = (rx @ RYn).max()
pd.DataFrame({"perm": np.arange(N_PERM), "max_r": mx}).to_csv(c.RES / "perm_max_r.tsv", sep="\t", index=False,
                                                              float_format="%.6g")
N["perm_n"] = N_PERM
N["perm_max_r_median"] = float(np.median(mx))
N["perm_max_r_max"] = float(mx.max())
N["perm_n_ge_MYH9"] = int((mx >= gw["MYH9"]).sum())
print(f"shuffles: median max r {np.median(mx):.3f}, largest {mx.max():.3f}", flush=True)

# ---------------------------------------------------------------- protein design (17p-retained lines)
mm = pd.DataFrame(index=M.index[M.in_model & ~M.OncotreeLineage.isin(c.EXCLUDED_LINEAGES)])
mm["PatientID"] = M.PatientID
mm["lineage"] = M.OncotreeLineage
mm["disease"] = M.OncotreePrimaryDisease
mm["protein"] = M.prot_MYH10
mm["cnMYH9"] = M.cn_MYH9
mm["arm"] = M.arm17p
mm["prolif"] = EXP["MKI67"].reindex(mm.index)
mm["growth"] = M.growth
mm["ce_mean"] = M.ce_mean_effect
for g in ["VIM", "CDH1", "EPCAM", "MYH14", "MYH10"]:
    mm[g + "_rna"] = EXP[g].reindex(mm.index)
mm["cr"] = -GE["MYH9"].reindex(mm.index)
mm["libraries"] = M.libraries
if mm.PatientID.isna().any():
    raise SystemExit("models without a patient ID; the one-per-patient rule assumes complete IDs")
ret = mm[mm.arm >= c.ARM_RETAINED]
base = ["protein", "cnMYH9", "arm", "prolif"]
fits = {}
fits["primary"], t2 = c.protein_fit(ret, "cr", base)
fits["growth_rate"], _ = c.protein_fit(ret, "cr", ["protein", "cnMYH9", "arm", "growth"])
noky = ret[~ret.libraries.fillna("").str.contains("KY")]
fits["no_KY"], _ = c.protein_fit(noky, "cr", base)
fits["drop_low_decile"], _ = c.protein_fit(ret[ret.protein > ret.protein.quantile(0.1)], "cr", base)
fits["plus_common_essential_mean"], tce = c.protein_fit(ret, "cr", base + ["ce_mean"])
fits["plus_cell_state"], _ = c.protein_fit(ret, "cr", base + ["VIM_rna", "CDH1_rna", "EPCAM_rna", "MYH14_rna"])
fits["disease_fixed_effects"], _ = c.protein_fit(ret, "cr", base, lincol="disease")
fits["plus_MYH10_rna"], _ = c.protein_fit(ret, "cr", base + ["MYH10_rna"])
lolo = {}
for L in sorted(t2.lineage.unique()):
    lolo[L] = c.protein_fit(ret[ret.lineage != L], "cr", base)[0]["coef"]
N["lolo_min"], N["lolo_max"] = float(min(lolo.values())), float(max(lolo.values()))
N["lolo_n_lineages"] = int(len(lolo))
lost = mm[mm.arm < c.ARM_RETAINED]
fits["arm_lost_lines"], _ = c.protein_fit(lost, "cr", base)
N["corr_cr_vs_ce_mean"] = float(np.corrcoef(tce.cr, tce.ce_mean)[0, 1])
N["protein_vs_rna_spearman_primary"] = float(stats.spearmanr(t2.protein, t2.MYH10_rna, nan_policy="omit").statistic)
N["n_protein_primary_lineages"] = int(t2.lineage.nunique())
for k, v in fits.items():
    print(f"protein fit {k}: n {v['n']} slope {v['coef']:.4f} ({v['lo']:.4f} to {v['hi']:.4f}) p {v['p']:.2e}", flush=True)
N["protein_fits"] = fits
pd.DataFrame(fits).T.rename_axis("fit").reset_index().to_csv(c.RES / "protein_fits.tsv", sep="\t", index=False,
                                                              float_format="%.6g")
# undetected MYH10 protein among ProCan-profiled 17p-retained lines (excluded from the fits)
und = ret[M.procan_profiled.reindex(ret.index).astype(bool) & ret.protein.isna()].dropna(subset=["cr"])
und = und.sort_index().drop_duplicates("PatientID")
det = t2
N["n_protein_undetected"] = int(len(und))
N["MYH9_effect_mean_undetected"] = float(-und.cr.mean())
N["MYH9_effect_mean_detected"] = float(-det.cr.mean())

# genome-wide protein scan in the primary-fit lines (lineage, 17p dosage, MKI67 as covariates)
t = t2
Zp = np.column_stack([pd.get_dummies(t.lineage, dtype=float).values, c.z(t["arm"]).values, c.z(t["prolif"]).values])
Gp = GE.reindex(t.index)
Gp = Gp.loc[:, Gp.notna().all()]
xp = t["protein"].values
RX, q = c.resid(xp[:, None], Zp)
RYp, _ = c.resid(Gp.values, Zp)
rx = RX[:, 0]
b = (rx @ RYp) / (rx @ rx)
ss = (RYp * RYp).sum(0) - b * b * (rx @ rx)
dfree = len(xp) - q - 1
tt = b / np.sqrt(ss / dfree / (rx @ rx))
gp = pd.Series(tt, index=Gp.columns).sort_values(ascending=False)   # positive t: effect less negative with more protein
gpt = pd.DataFrame({"gene": gp.index, "t": gp.values})
gpt["rank"] = np.arange(1, len(gpt) + 1)
gpt.to_csv(c.RES / "genomewide_protein.tsv", sep="\t", index=False, float_format="%.6g")
N["gw_prot_n_genes"], N["gw_prot_n_lines"] = int(len(gp)), int(len(xp))
N["gw_prot_MYH9_rank"] = int(gpt.set_index("gene").loc["MYH9", "rank"])
N["gw_prot_MYH9_t"] = float(gp["MYH9"])
N["gw_prot_second_gene"], N["gw_prot_second_t"] = gp.index[1], float(gp.iloc[1])
print("genome-wide (protein): top 5", gp.head(5).round(3).to_dict(), flush=True)

lines["protein"] = M.prot_MYH10.reindex(I)
lines["in_protein_fit"] = lines.index.isin(set(t2.index))
lines.sort_index().to_csv(c.RES / "depmap_lines.tsv", sep="\t", float_format="%.6g")
json.dump(N, open(c.RES / "numbers_02.json", "w"), indent=1, sort_keys=True, default=float)
print("done", flush=True)
