#!/usr/bin/env python3
"""Step 01: every computation for the page (a few minutes, under 12 GB).

Inputs (see fetch_data.sh): DepMap 24Q4 Chronos gene effects, model table and RNA; BioGRID ORCS 2.0.19 (qGI scores for the 222
HAP1 query genes of Billmann et al. 2026); the K562 genome-wide Perturb-seq pseudobulk of Replogle
et al. 2022; CCLE proteomics (Nusinow et al. 2020).
Outputs: results/*.tsv and results/compute.json.

Statistic: Pearson correlation of knockout effects across cell lines (pairwise complete), as a co-dependency; where
stated, after removing each lineage's mean.
"""
import json

import anndata as ad
import numpy as np
import pandas as pd

from common import (BILLMANN_PMID, BOTTOM, CNS_LINEAGES, COMPARE, DEATH, DEPMAP, MIN_COVERAGE, ORCS, ORCS_RELEASE,
                    PAIR, PATHWAY, PERTURB, PROT, RES, TOP, lineage_residuals, pearson, symbols)

RES.mkdir(exist_ok=True)
out = {}

# ===================================================================================== DepMap 24Q4
print("DepMap 24Q4", flush=True)
ge = pd.read_csv(DEPMAP / "CRISPRGeneEffect.csv", index_col=0)
ge.columns = symbols(ge.columns)
dup = ge.columns.duplicated(keep=False)
out["depmap_n_duplicated_symbols"] = int(dup.sum())
ge = ge.loc[:, ~dup]
model = pd.read_csv(DEPMAP / "Model.csv", low_memory=False).set_index("ModelID")
lineage = model.reindex(ge.index).OncotreeLineage
cns = ge.index[lineage.isin(CNS_LINEAGES).values]
out["depmap_n_lines"] = int(len(ge))
out["depmap_n_genes"] = int(ge.shape[1])
out["depmap_n_cns"] = int(len(cns))


def profile(M, q):
    """Pearson r of gene q with every other gene (pairwise complete), with positive and negative ranks."""
    r = M.corrwith(M[q]).drop(q).dropna()
    t = pd.DataFrame({"gene": r.index, "r": r.values})
    v = t.r.values
    s = np.sort(v)
    t["rank_neg"] = np.searchsorted(s, v, side="left") + 1
    t["rank_pos"] = len(v) - np.searchsorted(s, v, side="right") + 1
    return t


named = []
for sub_label, M in [("all", ge), ("cns", ge.loc[cns])]:
    for q in COMPARE:
        t = profile(M, q)
        if q in PAIR and sub_label == "all":
            t.to_csv(RES / f"depmap_profile_{q}.tsv", sep="\t", index=False, float_format="%.6g")
        tt = t.set_index("gene")
        for g in DEATH + PAIR + ["FADD", "RNF31", "MAP3K7", "SLTM", "PPHLN1"]:
            if g in tt.index:
                named.append(dict(subset=sub_label, query=q, partner=g, r=tt.loc[g, "r"], rank_neg=int(tt.loc[g, "rank_neg"]),
                                  rank_pos=int(tt.loc[g, "rank_pos"]), n_genes=len(t)))
        if q in PAIR:
            out[f"depmap_{sub_label}_{q}_top5"] = list(t.sort_values("rank_pos").gene.head(5))
            out[f"depmap_{sub_label}_{q}_bottom5"] = list(t.sort_values("rank_neg").gene.head(5))
NM = pd.DataFrame(named)
NM.to_csv(RES / "depmap_named.tsv", sep="\t", index=False, float_format="%.6g")

# exact pairwise r and n for the headline pairs
for sub_label, M in [("all", ge), ("cns", ge.loc[cns])]:
    for a, b in [("ZNF638", "NCOA5")] + [(p, d) for p in PAIR for d in DEATH]:
        r, n = pearson(M[a].values, M[b].values)
        out[f"depmap_{sub_label}_{a}_{b}_r"] = r
        out[f"depmap_{sub_label}_{a}_{b}_n"] = n

# lineage-adjusted: each gene minus its lineage mean, then the same profiles
print("lineage-adjusted profiles", flush=True)
geA = lineage_residuals(ge, lineage)
for q in PAIR:
    t = profile(geA, q).set_index("gene")
    for g in DEATH + PAIR:
        if g != q:
            out[f"depmap_linadj_{q}_{g}_r"] = float(t.loc[g, "r"])
            out[f"depmap_linadj_{q}_{g}_rank_neg"] = int(t.loc[g, "rank_neg"])
            out[f"depmap_linadj_{q}_{g}_rank_pos"] = int(t.loc[g, "rank_pos"])
del geA

# mean dependency
for q in PAIR:
    v = ge[q].dropna()
    out[f"depmap_{q}_median_effect"] = float(v.median())
    out[f"depmap_{q}_frac_below_-0.5"] = float((v < -0.5).mean())
a172 = model.index[model.StrippedCellLineName.astype(str).str.upper() == "A172"]
if len(a172) != 1 or a172[0] not in ge.index:
    raise KeyError(f"A172 in DepMap: {list(a172)}")
out["a172_ZNF638_effect"] = float(ge.loc[a172[0], "ZNF638"])
out["a172_ZNF638_cns_fraction_more_negative"] = float((ge.loc[cns, "ZNF638"] < ge.loc[a172[0], "ZNF638"]).mean())

# RNA of the death-receptor genes against the pair's knockout effects
EXF = DEPMAP / "OmicsExpressionProteinCodingGenesTPMLogp1.csv"
hdr = list(pd.read_csv(EXF, nrows=0).columns)
pos = [0] + [i for i, c in enumerate(hdr) if i > 0 and c.split(" (")[0] in DEATH]
if len(pos) != 1 + len(DEATH):
    raise KeyError(f"RNA columns for {DEATH}: {[hdr[i] for i in pos[1:]]}")
ex = pd.read_csv(EXF, index_col=0, usecols=pos)
ex.columns = symbols(ex.columns)
J = ge[PAIR].join(ex, rsuffix="_rna", how="inner")
for sub_label, idx in [("all", J.index), ("cns", J.index.intersection(cns))]:
    for q in PAIR:
        for d in DEATH:
            r, n = pearson(J.loc[idx, q].values, J.loc[idx, d].values)
            out[f"rna_{sub_label}_{q}_effect_vs_{d}_rna_r"] = r
            out[f"rna_{sub_label}_n"] = n


# ===================================================================================== pattern count (all genes)
def pattern_ranks(M, label):
    """For every gene: rank of DR5 and of caspase-8 among its most negative partners and of c-FLIP among its most
    positive partners. Genes scored in at least 90% of the lines; missing values set to the gene's mean."""
    M = M.loc[:, M.notna().sum() >= MIN_COVERAGE * len(M)]
    M = M.fillna(M.mean())
    M = M.loc[:, M.std() > 0]
    X = ((M - M.mean()) / M.std(ddof=0)).values.astype(np.float32)
    n = X.shape[0]
    genes = M.columns.values
    t = {g: int(np.where(genes == g)[0][0]) for g in DEATH}
    neg = {g: np.zeros(len(genes), dtype=np.int32) for g in ["TNFRSF10B", "CASP8"]}
    pos = np.zeros(len(genes), dtype=np.int32)
    for s in range(0, len(genes), 2000):
        C = X[:, s:s + 2000].T @ X / n
        for i in range(C.shape[0]):
            C[i, s + i] = np.nan
        for g in neg:
            neg[g][s:s + C.shape[0]] = 1 + np.sum(C < C[:, t[g]][:, None], axis=1)
        pos[s:s + C.shape[0]] = 1 + np.sum(C > C[:, t["CFLAR"]][:, None], axis=1)
    r = pd.DataFrame({"gene": genes, "TNFRSF10B_rank_neg": neg["TNFRSF10B"], "CASP8_rank_neg": neg["CASP8"],
                      "CFLAR_rank_pos": pos})
    rr = r[~r.gene.isin(PATHWAY)]
    both = rr[(rr.TNFRSF10B_rank_neg <= BOTTOM) & (rr.CASP8_rank_neg <= BOTTOM)]
    trip = both[both.CFLAR_rank_pos <= TOP]
    out[f"pattern_{label}_n_lines"] = int(n)
    out[f"pattern_{label}_n_genes"] = int(len(genes))
    out[f"pattern_{label}_n_tested"] = int(len(rr))
    out[f"pattern_{label}_n_dr5_bottom5"] = int((rr.TNFRSF10B_rank_neg <= BOTTOM).sum())
    out[f"pattern_{label}_n_casp8_bottom5"] = int((rr.CASP8_rank_neg <= BOTTOM).sum())
    out[f"pattern_{label}_both_bottom5"] = sorted(both.gene)
    out[f"pattern_{label}_both_plus_cflar_top10"] = sorted(trip.gene)
    out[f"pattern_{label}_n_both_plus_cflar_top10"] = int(len(trip))
    rt = r.set_index("gene")
    for g in COMPARE:
        if g in rt.index:
            for c in rt.columns:
                out[f"pattern_{label}_{g}_{c}"] = int(rt.loc[g, c])
    return r


print("pattern count", flush=True)
P_all = pattern_ranks(ge, "all")
P_cns = pattern_ranks(ge.loc[cns], "cns")
pd.concat([P_all.assign(subset="all"), P_cns.assign(subset="cns")]).to_csv(RES / "pattern_ranks.tsv", sep="\t",
                                                                           index=False)
del ge

# ===================================================================================== HAP1 genetic interactions
print("HAP1 qGI", flush=True)
idx = pd.read_csv(ORCS / f"BIOGRID-ORCS-SCREEN_INDEX-{ORCS_RELEASE}.index.tab.txt", sep="\t", dtype=str,
                  low_memory=False)
idx.columns = [c.lstrip("#") for c in idx.columns]
bil = idx[(idx.SOURCE_ID == BILLMANN_PMID) & idx["SCORE.1_TYPE"].str.contains("qGI", na=False, regex=False)]
if len(bil) != 222:
    raise ValueError(f"expected 222 HAP1 query screens, found {len(bil)}")
cols = {}
for sid in bil.SCREEN_ID:
    d = pd.read_csv(ORCS / f"BIOGRID-ORCS-SCREEN_{sid}-{ORCS_RELEASE}.screen.tab.txt", sep="\t", low_memory=False,
                    usecols=["OFFICIAL_SYMBOL", "SCORE.1"])
    d["SCORE.1"] = pd.to_numeric(d["SCORE.1"], errors="coerce")
    d = d[~d.OFFICIAL_SYMBOL.duplicated(keep=False)]   # symbols listed twice in a screen are left out
    cols[sid] = d.set_index("OFFICIAL_SYMBOL")["SCORE.1"]
QT = pd.DataFrame(cols).T.rename(columns={"FAM208A": "TASOR"})   # screens x library genes
out["hap1_n_screens"] = int(QT.shape[0])
out["hap1_n_genes"] = int(QT.shape[1])
t = profile(QT, "ZNF638")
t.to_csv(RES / "hap1_profile_ZNF638.tsv", sep="\t", index=False, float_format="%.6g")
tt = t.set_index("gene")
out["hap1_ZNF638_top5"] = list(t.sort_values("rank_pos").gene.head(5))
for g in ["NCOA5", "PPHLN1", "TASOR", "SAFB", "SAFB2"] + DEATH:
    out[f"hap1_ZNF638_{g}_r"] = float(tt.loc[g, "r"])
    out[f"hap1_ZNF638_{g}_rank_pos"] = int(tt.loc[g, "rank_pos"])
for g in DEATH:
    r, n = pearson(QT["NCOA5"].values, QT[g].values)
    out[f"hap1_NCOA5_{g}_r"] = r
out["hap1_has_MPHOSPH8"] = bool("MPHOSPH8" in QT.columns)
del QT

# ===================================================================================== proteomics
print("proteomics", flush=True)
p = pd.read_csv(PROT, low_memory=False)
samp = [c for c in p.columns if "_TenPx" in c and not c.endswith("_Peptides")]
Pm = p[samp].copy()
Pm.index = p.Gene_Symbol.astype(str)
Pm = Pm[~Pm.index.duplicated(keep=False)].T.rename(columns={"FAM208A": "TASOR"})   # samples x proteins
c2lin = model.reset_index().dropna(subset=["CCLEName"]).drop_duplicates("CCLEName").set_index("CCLEName") \
    .OncotreeLineage
pname = pd.Series(Pm.index.str.split("_TenPx").str[0], index=Pm.index)
plin = pname.map(c2lin)
if plin.isna().any():
    raise ValueError(f"proteomics samples without a DepMap lineage: {list(pname[plin.isna()])}")
out["prot_n_samples"] = int(Pm.shape[0])
out["prot_n_lines"] = int(pname.nunique())                       # a few lines were profiled twice
out["prot_n_samples_repeated_lines"] = int(pname.duplicated(keep=False).sum())
need = sorted({"ZNF638", "NCOA5", "SLTM", "SAFB", "SAFB2", "MPHOSPH8", "FADD"} | set(DEATH))
need = [g for g in need if g in Pm.columns]
PA = lineage_residuals(Pm[need].astype(float), plin)
prot_rows = []
for a, b in [("ZNF638", "NCOA5"), ("ZNF638", "SLTM"), ("ZNF638", "SAFB"), ("NCOA5", "SAFB"), ("ZNF638", "MPHOSPH8")] + \
        [(q, d) for q in PAIR for d in DEATH]:
    if a in PA.columns and b in PA.columns:
        r, n = pearson(PA[a].values, PA[b].values)
        r0, _ = pearson(Pm[a].values.astype(float), Pm[b].values.astype(float))
    else:
        r, n, r0 = np.nan, 0, np.nan
    prot_rows.append(dict(a=a, b=b, r_lineage_adj=r, r_raw=r0, n=n))
    out[f"prot_{a}_{b}_r"] = r
    out[f"prot_{a}_{b}_n"] = n
pd.DataFrame(prot_rows).to_csv(RES / "proteomics_pairs.tsv", sep="\t", index=False, float_format="%.6g")

# ===================================================================================== K562 Perturb-seq
print("Perturb-seq", flush=True)
A = ad.read_h5ad(PERTURB)
obs_gene = A.obs.index.to_series().str.split("_").str[1].values
vn = A.var.gene_name.astype(str).values
X = np.asarray(A.X)
out["perturb_n_perturbations"] = int(X.shape[0])
out["perturb_n_measured_genes"] = int(X.shape[1])
j = {g: int(np.where(vn == g)[0][0]) for g in ["TNFRSF10B", "ZNF638", "NCOA5", "ISG15", "ATF4", "DDIT3", "CASP8", "CFLAR"]}
col = X[:, j["TNFRSF10B"]]
# Rank among gene knockdowns only: drop the non-targeting control profiles and the TNFRSF10B knockdown itself.
nontarget = obs_gene == "non-targeting"
out["perturb_n_nontargeting"] = int(nontarget.sum())
out["perturb_n_gene_knockdowns"] = int((~nontarget).sum())
keep = (obs_gene != "TNFRSF10B") & ~nontarget
out["perturb_n_compared"] = int(keep.sum())
out["perturb_n_compared_genes"] = int(pd.Series(obs_gene[keep]).nunique())
pd.DataFrame({"perturbation": A.obs.index[keep], "target": obs_gene[keep], "TNFRSF10B_z": col[keep]}).to_csv(
    RES / "perturbseq_TNFRSF10B.tsv", sep="\t", index=False, float_format="%.6g")
for q in PAIR:
    h = np.where(obs_gene == q)[0]
    if len(h) != 1:
        raise ValueError(f"{q}: {len(h)} perturbations in the K562 genome-wide screen")
    h = h[0]
    v = float(col[h])
    out[f"perturb_{q}_TNFRSF10B_z"] = v
    out[f"perturb_{q}_TNFRSF10B_frac_ge"] = float(np.mean(col[keep] >= v))
    out[f"perturb_{q}_on_target_z"] = float(X[h, j[q]])
    out[f"perturb_{q}_n_cells"] = int(A.obs.num_cells_filtered.iloc[h])
    row = X[h]
    out[f"perturb_{q}_TNFRSF10B_rank_up"] = int(np.sum(row > row[j["TNFRSF10B"]]) + 1)
    for g in ["ISG15", "ATF4", "DDIT3", "CASP8", "CFLAR"]:
        out[f"perturb_{q}_{g}_z"] = float(row[j[g]])

json.dump(out, open(RES / "compute.json", "w"), indent=1, sort_keys=True)
print(json.dumps(out, indent=1, sort_keys=True))
