#!/usr/bin/env python3
"""Step 03: screens outside the DepMap CRISPR set.

1. DEMETER2 combined RNAi (McFarland et al. 2018): the protein design of step 02 with -DEMETER2 MYH9 score as
   outcome; the RNA partial correlation (lineage, MKI67 RNA, the line's median RNAi score, MYH9 copy number), in all
   RNAi lines and in lines from patients without a DepMap CRISPR screen; CRISPR and RNAi slopes in the same lines.
2. BioGRID ORCS 2.0.19: genome-wide knockout proliferation screens from other studies (DepMap's Avana screens,
   Meyers 2017, and Sanger Project Score, Behan 2019, excluded; the DepMap group's earlier GeCKO screens, Aguirre 2016,
   are kept and also left out in a check), at least 15,000 genes, no treatment; a screen is kept
   if its scores separate DepMap common-essential from nonessential control genes (AUROC >= 0.8). Each screen's genes
   are ranked to an essentiality percentile (1 = most essential); MYH9 percentiles are averaged (median) per DepMap
   model and compared with DepMap MYH10 RNA (Spearman; lineage-adjusted rank partial correlation; solid lines).
3. Cell Model Passports organoid CRISPR screens (162 organoids, none a DepMap 24Q4 model): one-sided Spearman
   correlation of MYH10 RNA (log2 of mean TPM + 1 over Sanger RNA-seq profiles) with the MYH9 fold change; tissue-
   adjusted rank partial correlation; one organoid per patient; genome-wide rank of MYH9; positive controls DDX3Y RNA
   against DDX3X and SMARCA4 RNA against SMARCA2.

Outputs: results/orcs_myh9_lines.tsv, results/organoids.tsv, results/organoid_genomewide.tsv, results/numbers_03.json
"""
import csv
import json
import re
import zipfile

import numpy as np
import pandas as pd
from scipy import stats

import common as c

M = c.models()
GE = c.gene_effect(columns=["MYH9"])
EXP = c.expression(columns=["MYH10", "MYH9", "MKI67"])
D2 = pd.read_parquet(c.EX / "demeter2.parquet")
N = {}


def key(s):
    return re.sub(r"[^A-Z0-9]", "", str(s).upper())


# ---------------------------------------------------------------- 1. DEMETER2 RNAi
mm = pd.DataFrame(index=M.index[M.in_model & ~M.OncotreeLineage.isin(c.EXCLUDED_LINEAGES)])
mm["PatientID"] = M.PatientID
mm["lineage"] = M.OncotreeLineage
mm["protein"] = M.prot_MYH10
mm["cnMYH9"] = M.cn_MYH9
mm["arm"] = M.arm17p
mm["prolif"] = EXP["MKI67"].reindex(mm.index)
mm["cr"] = -GE["MYH9"].reindex(mm.index)
mm["rnai"] = -D2["MYH9"].reindex(mm.index)
ret = mm[mm.arm >= c.ARM_RETAINED]
N["rnai_protein"], _ = c.protein_fit(ret, "rnai")
both, tb = c.protein_fit(ret.dropna(subset=["cr"]), "rnai")
N["rnai_protein_same_lines"] = both
N["crispr_protein_same_lines"], _ = c.protein_fit(tb, "cr")
N["crispr_rnai_MYH9_corr_same_lines"] = float(np.corrcoef(tb.cr, tb.rnai)[0, 1])
print("RNAi protein slope:", N["rnai_protein"], flush=True)
print("same lines: RNAi", N["rnai_protein_same_lines"]["coef"], "CRISPR", N["crispr_protein_same_lines"]["coef"],
      "n", N["crispr_protein_same_lines"]["n"], flush=True)

ii = [i for i in D2.index if i in EXP.index and i in M.index and M.at[i, "in_cn"] and np.isfinite(D2.at[i, "MYH9"])]
ii = [i for i in ii if M.at[i, "OncotreeLineage"] not in c.EXCLUDED_LINEAGES]
ii = c.one_per_patient(M, ii)
ZL = pd.get_dummies(M.loc[ii, "OncotreeLineage"].fillna("Unknown"), dtype=float)
ZL["MKI67"] = EXP.loc[ii, "MKI67"].values
ZL["median_rnai"] = D2.loc[ii].median(axis=1).values
ZL["cn_MYH9"] = M.loc[ii, "cn_MYH9"].values
N["rnai_rna_all"] = c.partial_r(EXP.loc[ii, "MYH10"].values, D2.loc[ii, "MYH9"].values, ZL.values)
crispr_patients = set(M.loc[M.crispr, "PatientID"].dropna())
ex = [i for i in ii if M.at[i, "PatientID"] not in crispr_patients]
ZE = pd.get_dummies(M.loc[ex, "OncotreeLineage"].fillna("Unknown"), dtype=float)
ZE["MKI67"] = EXP.loc[ex, "MKI67"].values
ZE["median_rnai"] = D2.loc[ex].median(axis=1).values
ZE["cn_MYH9"] = M.loc[ex, "cn_MYH9"].values
N["rnai_rna_no_crispr_patients"] = c.partial_r(EXP.loc[ex, "MYH10"].values, D2.loc[ex, "MYH9"].values, ZE.values)
print("RNAi RNA all:", N["rnai_rna_all"], "| no-CRISPR patients:", N["rnai_rna_no_crispr_patients"], flush=True)

# ---------------------------------------------------------------- 2. BioGRID ORCS screens from other laboratories
ORCS = c.PUBLIC / "data" / "biogrid_orcs" / "screens"
idx = list(csv.DictReader(open(ORCS / "BIOGRID-ORCS-SCREEN_INDEX-2.0.19.index.tab.txt"), delimiter="\t"))
excl = {"Meyers RM (2017)", "Behan FM (2019)"}
sel = [r for r in idx if r["SCREEN_TYPE"] == "Negative Selection" and r["LIBRARY_METHODOLOGY"] == "Knockout"
       and r["CONDITION_NAME"] in ("-", "") and int(r["FULL_SIZE"] or 0) >= 15000 and r["AUTHOR"] not in excl
       and any(k_ in r["PHENOTYPE"].lower() for k_ in ("prolif", "viab", "fitness", "growth", "survival"))]


def entrez(path):
    return {re.search(r"\((\d+)\)", g).group(1) for g in pd.read_csv(path)["Gene"]}


ess = entrez(c.DL / "depmap_24q4" / "AchillesCommonEssentialControls.csv")
non = entrez(c.DL / "depmap_24q4" / "AchillesNonessentialControls.csv")
name2m = {}
for col in ["CellLineName", "StrippedCellLineName"]:
    for k_, v in zip(M.loc[M.in_model, col], M.index[M.in_model]):
        if isinstance(k_, str):
            name2m.setdefault(key(k_), v)
orows, nqc, nmap = [], 0, 0
for r in sel:
    d = pd.read_csv(ORCS / f"BIOGRID-ORCS-SCREEN_{r['#SCREEN_ID']}-2.0.19.screen.tab.txt", sep="\t", dtype=str)
    sc = pd.to_numeric(d["SCORE.1"], errors="coerce")
    d = d.assign(score=sc)[sc.notna()].drop_duplicates("IDENTIFIER_ID")
    ise, isn = d["IDENTIFIER_ID"].isin(ess), d["IDENTIFIER_ID"].isin(non)
    if ise.sum() < 50 or isn.sum() < 50:
        print(f"warning: ORCS screen {r['#SCREEN_ID']}: too few control genes, skipped", flush=True)
        continue
    s = d["score"]
    s = -s if s[ise].median() < s[isn].median() else s          # higher = more essential
    auc = stats.mannwhitneyu(s[ise], s[isn]).statistic / (ise.sum() * isn.sum())
    if auc < 0.8:
        continue
    nqc += 1
    mid = name2m.get(key(r["CELL_LINE"]))
    if mid is None:
        continue
    nmap += 1
    pct = (s.rank(method="average") - 1) / (len(s) - 1)
    it = d.index[d["OFFICIAL_SYMBOL"] == "MYH9"]
    if len(it):
        orows.append(dict(screen=r["#SCREEN_ID"], author=r["AUTHOR"], model=mid, pct=float(pct.loc[it[0]])))
N["orcs_n_candidate"], N["orcs_n_qc"], N["orcs_n_mapped"] = len(sel), nqc, nmap
orc = pd.DataFrame(orows)
orc = orc[orc.model.isin(EXP.index)]   # screens of lines with DepMap RNA, the lines compared below
N["orcs_n_screens_myh9"] = int(len(orc))
N["orcs_n_studies"] = int(orc.author.nunique())
o = orc.groupby("model", as_index=False)["pct"].median()
o["MYH10_rna"] = EXP.loc[o.model, "MYH10"].values
o["in_depmap_crispr"] = o.model.isin(set(M.index[M.crispr]))
o["MYH9_chronos"] = GE["MYH9"].reindex(o.model).values
o["lineage"] = M.loc[o.model, "OncotreeLineage"].fillna("Unknown").values
o["heme"] = o.lineage.isin(c.HEME)
o = o.sort_values("model").reset_index(drop=True)
o.to_csv(c.RES / "orcs_myh9_lines.tsv", sep="\t", index=False, float_format="%.6g")
N["orcs_n_not_in_depmap_crispr"] = int((~o.in_depmap_crispr).sum())
for lab, oo in [("all", o), ("solid", o[~o.heme])]:
    oo = oo.reset_index(drop=True)
    rho, p = stats.spearmanr(oo.MYH10_rna, oo.pct)
    Z = np.column_stack([np.ones(len(oo)), c.lineage_dummies(oo.lineage, min_n=2, drop_first=True).values])
    pr = c.partial_r(stats.rankdata(oo.MYH10_rna).astype(float), stats.rankdata(oo.pct).astype(float), Z)
    N[f"orcs_{lab}"] = dict(n=int(len(oo)), spearman=float(rho), p=float(p), adj_r=pr["r"], adj_p=pr["p"])
    print(f"ORCS {lab}: n {len(oo)} rho {rho:.4f} (p {p:.2g}); lineage-adjusted rank partial r {pr['r']:.4f} "
          f"(p {pr['p']:.2g})", flush=True)
# the same Spearman correlations without the DepMap group's earlier GeCKO screens (Aguirre et al. 2016)
GECKO = "Aguirre AJ (2016)"
N["orcs_n_screens_depmap_gecko"] = int((orc.author == GECKO).sum())
og = orc[orc.author != GECKO].groupby("model", as_index=False)["pct"].median()
og["MYH10_rna"] = EXP.loc[og.model, "MYH10"].values
og["heme"] = M.loc[og.model, "OncotreeLineage"].isin(c.HEME).values
for lab, oo in [("all", og), ("solid", og[~og.heme])]:
    rho, p = stats.spearmanr(oo.MYH10_rna, oo.pct)
    N[f"orcs_no_gecko_{lab}"] = dict(n=int(len(oo)), spearman=float(rho), p=float(p))
    print(f"ORCS without GeCKO screens, {lab}: n {len(oo)} rho {rho:.4f} (p {p:.2g})", flush=True)
oc = o.dropna(subset=["MYH9_chronos"])
rho, p = stats.spearmanr(oc.MYH9_chronos, oc.pct)
N["orcs_vs_chronos"] = dict(n=int(len(oc)), spearman=float(rho), p=float(p))

# ---------------------------------------------------------------- 3. Cell Model Passports organoids
CMP = c.DL / "cmp"
with zipfile.ZipFile(CMP / "Organoids_fitness_scores_20260723.zip") as zf:
    with zf.open("Organoids_fitness_scores_fold_change_values_20260723.tsv") as f:
        raw = pd.read_csv(f, sep="\t", header=None, low_memory=False, dtype=str)
hdr = raw.iloc[:4, 3:]
cols = pd.DataFrame({"model_name": hdr.iloc[0].values, "model_id": hdr.iloc[1].values,
                     "source": hdr.iloc[2].values, "qc_pass": hdr.iloc[3].values})
body = raw.iloc[5:]
fc = body.iloc[:, 3:].apply(pd.to_numeric, errors="coerce")
fc.index = body.iloc[:, 1].values
fc.columns = cols.model_id.values
if fc.index.duplicated().any():
    fc = fc.groupby(level=0).mean()
if cols.model_id.duplicated().any() or (cols.qc_pass.str.upper() != "TRUE").any():
    raise SystemExit("unexpected duplicate or QC-failed organoid screens; the analysis assumes one passing screen each")
ml = pd.read_csv(CMP / "model_list_20261013.csv", low_memory=False).set_index("model_id")
dm = pd.read_csv(c.PUBLIC / "data" / "depmap_24q4" / "Model.csv", low_memory=False)
dm_names = set(dm.CellLineName.dropna().map(key)) | set(dm.StrippedCellLineName.dropna().map(key))
dm_sanger = set(dm.SangerModelID.dropna())
dm_hcmi = set(dm.HCMIID.dropna())
dm_patients = set(ml.loc[ml.index.isin(dm_sanger), "patient_id"].dropna())
O = cols.set_index("model_id")[["model_name"]].join(
    ml[["patient_id", "parent_id", "tissue", "cancer_type", "gender", "HCMI", "BROAD_ID", "CCLE_ID", "synonyms"]])
match = {}
for mid, r in O.iterrows():
    why = []
    if mid in dm_sanger:
        why.append("SangerModelID")
    for s in [r.model_name] + str(r.synonyms).split(";"):
        if s and s != "nan" and key(s) in dm_names:
            why.append("name")
    if isinstance(r.HCMI, str) and r.HCMI in dm_hcmi:
        why.append("HCMI")
    for col in ["BROAD_ID", "CCLE_ID"]:
        if isinstance(r[col], str) and r[col].strip() not in ("", "nan"):
            why.append(col)
    if r.patient_id in dm_patients:
        why.append("patient")
    if isinstance(r.parent_id, str) and r.parent_id.strip():
        why.append("parent")
    match[mid] = ";".join(sorted(set(why)))
O["depmap_match"] = pd.Series(match)
rna = pd.read_csv(c.EX / "cmp_rna_sel.tsv", sep="\t")
rna = rna[rna.data_source == "Sanger"].copy()
rna["tpm"] = 2.0 ** rna.rsem_tpm - 1   # the rsem_tpm column holds log2(TPM + 1) (checked in step 01)
tpm = rna.pivot_table(index="model_id", columns="gene_symbol", values="tpm", aggfunc="mean")
for g in ["MYH10", "MYH9", "DDX3Y", "SMARCA4"]:
    O[g + "_rna"] = np.log2(tpm[g].reindex(O.index) + 1)
for g in ["MYH9", "MYH10", "DDX3X", "SMARCA2"]:
    O[g + "_fc"] = fc.loc[g, O.index].values if g in fc.index else np.nan
if O.MYH10_rna.isna().any():
    raise SystemExit(f"organoids without MYH10 RNA: {O.index[O.MYH10_rna.isna()].tolist()}")
N["org_n"] = int(len(O))
N["org_n_patients"] = int(O.patient_id.nunique())
N["org_n_depmap_matches"] = int((O.depmap_match != "").sum())
N["org_tissues"] = {k: int(v) for k, v in O.tissue.value_counts().sort_index().items()}
N["org_MYH10_rna_median"] = float(O.MYH10_rna.median())
N["org_MYH10_rna_iqr"] = [float(O.MYH10_rna.quantile(0.25)), float(O.MYH10_rna.quantile(0.75))]
N["org_MYH9_fc_median"] = float(O.MYH9_fc.median())


def sp(dat, xcol, ycol):
    d = dat.dropna(subset=[xcol, ycol])
    res = stats.spearmanr(d[xcol], d[ycol])
    p1 = stats.spearmanr(d[xcol], d[ycol], alternative="greater").pvalue
    lo, hi = c.spearman_ci(float(res.statistic), len(d))
    return {"n": int(len(d)), "rho": float(res.statistic), "p_one_sided": float(p1), "lo": lo, "hi": hi}


N["org_primary"] = sp(O, "MYH10_rna", "MYH9_fc")
D1 = O.reset_index().sort_values(["patient_id", "model_id"]).drop_duplicates("patient_id").set_index("model_id")
N["org_one_per_patient"] = sp(D1, "MYH10_rna", "MYH9_fc")
Ot = O.reset_index(drop=True)
Zt = np.column_stack([np.ones(len(Ot)), c.lineage_dummies(Ot.tissue.fillna("Unknown"), min_n=5, drop_first=True).values])
pr = c.partial_r(stats.rankdata(Ot.MYH10_rna).astype(float), stats.rankdata(Ot.MYH9_fc).astype(float), Zt)
N["org_tissue_adjusted"] = dict(r=pr["r"], p_two_sided=pr["p"], n=pr["n"], lo=pr["lo"], hi=pr["hi"])
by_t = {}
for tname, g in O.groupby("tissue"):
    if len(g) >= 10:
        res = stats.spearmanr(g.MYH10_rna, g.MYH9_fc)
        by_t[tname] = {"n": int(len(g)), "rho": float(res.statistic), "p": float(res.pvalue)}
N["org_by_tissue"] = by_t
# screen strength: mean fold change of the DepMap common-essential control genes in each organoid screen
ce_sym = [re.sub(r" \(\d+\)$", "", g) for g in pd.read_csv(c.DL / "depmap_24q4" / "AchillesCommonEssentialControls.csv")["Gene"]]
ce_sym = [g for g in ce_sym if g in fc.index]
O["ce_mean_fc"] = fc.loc[ce_sym, O.index].mean(axis=0).values
N["org_n_common_essential_genes"] = int(len(ce_sym))
N["org_MYH10_vs_screen_strength"] = sp(O, "MYH10_rna", "ce_mean_fc")
Zs = np.column_stack([Zt, stats.rankdata(O.ce_mean_fc.values)])   # O and Ot share row order
pr2 = c.partial_r(stats.rankdata(Ot.MYH10_rna).astype(float), stats.rankdata(Ot.MYH9_fc).astype(float), Zs)
N["org_tissue_strength_adjusted"] = dict(r=pr2["r"], p_two_sided=pr2["p"], n=pr2["n"], lo=pr2["lo"], hi=pr2["hi"])
N["org_n_smarca4_low"] = int((O.SMARCA4_rna < 1).sum())
N["org_pc_ddx3"] = sp(O, "DDX3Y_rna", "DDX3X_fc")
N["org_pc_smarca"] = sp(O, "SMARCA4_rna", "SMARCA2_fc")
O.sort_index().to_csv(c.RES / "organoids.tsv", sep="\t", float_format="%.6g")
print("organoids primary:", N["org_primary"], flush=True)
print("organoids tissue-adjusted:", N["org_tissue_adjusted"], "| one per patient:", N["org_one_per_patient"], flush=True)
print("organoid positive controls: DDX3", N["org_pc_ddx3"], "SMARCA", N["org_pc_smarca"], flush=True)
print("by tissue:", by_t, flush=True)
print("screen strength:", N["org_MYH10_vs_screen_strength"], "| tissue + strength adjusted:", N["org_tissue_strength_adjusted"],
      "| SMARCA4-low organoids:", N["org_n_smarca4_low"], flush=True)

# genome-wide: Spearman of MYH10 RNA with every gene's fold change
F = fc.loc[:, O.index]
F = F[F.notna().all(axis=1) & (F.std(axis=1) > 0)]
rx = stats.rankdata(O.MYH10_rna.values)
RF = np.apply_along_axis(stats.rankdata, 1, F.values)
rxc = (rx - rx.mean()) / np.sqrt(((rx - rx.mean()) ** 2).sum())
RFc = RF - RF.mean(axis=1, keepdims=True)
RFc = RFc / np.sqrt((RFc ** 2).sum(axis=1, keepdims=True))
rho_g = pd.Series(RFc @ rxc, index=F.index).sort_values(ascending=False)
G = pd.DataFrame({"gene": rho_g.index, "rho": rho_g.values})
G["rank"] = np.arange(1, len(G) + 1)
G.to_csv(c.RES / "organoid_genomewide.tsv", sep="\t", index=False, float_format="%.6g")
N["org_gw_n_genes"] = int(len(G))
N["org_gw_MYH9_rank"] = int(G.set_index("gene").loc["MYH9", "rank"])
N["org_gw_MYH9_rho"] = float(rho_g["MYH9"])
N["org_gw_top5"] = [[g, round(float(v), 4)] for g, v in rho_g.head(5).items()]
print("organoid genome-wide: MYH9 rank", N["org_gw_MYH9_rank"], "of", len(G), "top", N["org_gw_top5"], flush=True)
json.dump(N, open(c.RES / "numbers_03.json", "w"), indent=1, sort_keys=True, default=float)
print("done", flush=True)
