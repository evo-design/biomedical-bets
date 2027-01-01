#!/usr/bin/env python3
"""Step 01: every computation for the page (about 1 minute, under 4 GB).

Inputs (see fetch_data.sh): DepMap 24Q4 Chronos gene effects (corrected and uncorrected), model table, damaging
mutation matrix, relative copy number, RNA (TPM, log), inferred screen efficacy and growth rate and the common-
essential list; DEMETER2 Achilles RNAi scores; Project Score 2019 corrected log fold changes.
Outputs: results/assoc.tsv, results/lineage.tsv, results/genewide.tsv, results/models.tsv, results/compute.json.

Question: do cancer cell lines that have lost PTEN depend more on PISD than other lines?
Eligible models: a PISD gene effect, PTEN mutation and copy-number calls, not engineered; one model per patient
(the one with the highest mean screen efficacy); lineages with at least 8 such models. PTEN loss: a damaging PTEN
mutation or relative copy number below 0.2. Association: partial Spearman correlation of the loss indicator with
the gene effect (negative = stronger dependency in PTEN-loss lines), adjusted for lineage and, where stated, sex
and the ranked screen efficacy and growth rate.
"""
import io
import json
import re
import zipfile

import numpy as np
import pandas as pd
from scipy import stats

from common import (CN_LOSS, DEPMAP, DEPMAP_DL, DL, GENES, GENEWIDE_AVAIL, GENEWIDE_MAX_MISSING, MIN_LINEAGE, RES,
                    STRONG, TARGET, partial_spearman, read_columns, symbols)

RES.mkdir(exist_ok=True)
out = {}
rows = []

# ===================================================================================== inputs
print("reading DepMap 24Q4", flush=True)
ge = pd.read_csv(DEPMAP / "CRISPRGeneEffect.csv", index_col=0)
ge.columns = symbols(ge.columns)
ge = ge.loc[:, ~ge.columns.duplicated(keep=False)]
model = pd.read_csv(DEPMAP / "Model.csv").set_index("ModelID")
dam = read_columns(DEPMAP_DL / "OmicsSomaticMutationsMatrixDamaging.csv", ["PTEN"]).PTEN
cn = read_columns(DEPMAP / "OmicsCNGene.csv", ["PTEN"]).PTEN
myc = read_columns(DEPMAP / "OmicsExpressionProteinCodingGenesTPMLogp1.csv", ["MYC"]).MYC
unc = read_columns(DEPMAP_DL / "CRISPRGeneEffectUncorrected.csv", ["PISD", "PCYT2", "PIK3CB"])
eff_t = pd.read_csv(DEPMAP_DL / "CRISPRInferredModelEfficacy.csv", index_col=0)
gro_t = pd.read_csv(DEPMAP_DL / "CRISPRInferredModelGrowthRate.csv", index_col=0)
eff = eff_t.mean(axis=1)      # mean over the screens of each model (Avana, Humagne, KY libraries)
gro = gro_t.mean(axis=1)
ess = symbols(pd.read_csv(DEPMAP_DL / "CRISPRInferredCommonEssentials.csv").Essentials)
out["depmap_models_with_pisd"] = int(ge[TARGET].notna().sum())
out["depmap_pisd_common_essential"] = bool(TARGET in ess)
out["depmap_n_common_essentials"] = len(ess)


def eligible(frame, target):
    """Apply the eligibility rules to a frame with columns target, dam, cn, eff, PatientID, OncotreeLineage."""
    d = frame.dropna(subset=[target, "dam", "cn"])
    d = d[d.EngineeredModel.isna()]
    d = d.sort_values("eff", ascending=False, kind="mergesort").drop_duplicates("PatientID")
    d = d[d.groupby("OncotreeLineage")[target].transform("size") >= MIN_LINEAGE].copy()
    d["loss"] = ((d.dam > 0) | (d.cn < CN_LOSS)).astype(int)
    d["biallelic"] = ((d.dam == 2) | (d.cn < CN_LOSS)).astype(int)
    return d


def annotate(frame):
    f = frame.join(model[["PatientID", "OncotreeLineage", "Sex", "EngineeredModel"]], how="left")
    f["dam"] = dam.reindex(f.index)
    f["cn"] = cn.reindex(f.index)
    f["eff"] = eff.reindex(f.index)
    f["gro"] = gro.reindex(f.index)
    return f


base = annotate(ge[GENES].copy())
for g in ["PISD", "PCYT2", "PIK3CB"]:
    base["U_" + g] = unc[g].reindex(base.index)
base["MYC"] = myc.reindex(base.index)
base["ess_med"] = ge[[g for g in ess if g in ge.columns and g != TARGET]].median(axis=1).reindex(base.index)
d = eligible(base, TARGET)
x = d.loss.values
out["n"] = int(len(d))
out["n_loss"] = int(x.sum())
out["n_biallelic"] = int(d.biallelic.sum())
out["n_lineages"] = int(d.OncotreeLineage.nunique())
out["n_loss_mutation_only"] = int(((d.dam > 0) & ~(d.cn < CN_LOSS)).sum())
out["n_loss_deletion"] = int((d.cn < CN_LOSS).sum())


def dummies(sub, col):
    return pd.get_dummies(sub[col].fillna("NA"), drop_first=True, dtype=float).values


def covariates(sub, which):
    parts = []
    if "lineage" in which:
        parts.append(dummies(sub, "OncotreeLineage"))
    if "sex" in which:
        parts.append(dummies(sub, "Sex"))
    if "screen" in which:
        q = sub[["eff", "gro"]]
        parts.append(q.fillna(q.median()).rank(pct=True).values)
    if "essential" in which:
        parts.append(sub[["ess_med"]].rank(pct=True).values)
    return np.column_stack(parts) if parts else None


COVSETS = {"none": (), "lineage": ("lineage",), "lineage_sex": ("lineage", "sex"),
           "lineage_sex_screen": ("lineage", "sex", "screen"),
           "lineage_sex_screen_essential": ("lineage", "sex", "screen", "essential")}


def record(analysis, sub, col, covset, exposure="loss", gene=None):
    sub = sub.dropna(subset=[col])
    e = sub[exposure].values
    v = sub[col].values
    s = partial_spearman(e, v, covariates(sub, COVSETS[covset]))
    a, b = v[e == 1], v[e == 0]
    row = dict(analysis=analysis, gene=gene or col, covariates=covset, exposure=exposure, n=s["n"], exposed=int(e.sum()),
               r=s["r"], p=s["p"], lo=s["lo"], hi=s["hi"], k=s["k"], med_loss=float(np.median(a)),
               med_other=float(np.median(b)), shift=float(np.median(a) - np.median(b)),
               frac_strong_loss=float(np.mean(a < STRONG)), frac_strong_other=float(np.mean(b < STRONG)))
    rows.append(row)
    return row


# ===================================================================================== main association
print("association", flush=True)
for g in GENES:
    for cs in COVSETS:
        record("main", d, g, cs)
for g in ["PISD", "PIK3CB", "PIK3CA", "PCYT2"]:
    for cs in ["lineage", "lineage_sex_screen"]:
        record("biallelic", d, g, cs, exposure="biallelic")
y = d[TARGET].values
out["median_loss"] = float(np.median(y[x == 1]))
out["median_other"] = float(np.median(y[x == 0]))
out["shift"] = out["median_loss"] - out["median_other"]
out["mwu_p"] = float(stats.mannwhitneyu(y[x == 1], y[x == 0]).pvalue)
out["n_strong"] = int((y < STRONG).sum())
out["frac_strong"] = float((y < STRONG).mean())
out["frac_strong_loss"] = float((y[x == 1] < STRONG).mean())
out["frac_strong_other"] = float((y[x == 0] < STRONG).mean())
out["p10"] = float(np.percentile(y, 10))
out["frac_loss_below_p10"] = float((y[x == 1] < np.percentile(y, 10)).mean())
out["pisd_median_all"] = float(np.median(y))

# MYC strata: MYC RNA above or below the median of the model's lineage (among eligible models with RNA)
dm = d.dropna(subset=["MYC"]).copy()
dm["myc_high"] = dm.MYC > dm.groupby("OncotreeLineage").MYC.transform("median")
out["n_myc"] = int(len(dm))
for lab, sub in [("myc_high", dm[dm.myc_high]), ("myc_low", dm[~dm.myc_high])]:
    for g in ["PISD", "PCYT2", "PIK3CB"]:
        record(lab, sub, g, "lineage")
# uncorrected gene effects (before the Chronos corrections)
for g in ["PISD", "PCYT2", "PIK3CB"]:
    record("uncorrected", d, "U_" + g, "lineage", gene=g)

# per lineage (lineages with at least 5 PTEN-loss and 5 other models)
lrows = []
for L, g in d.groupby("OncotreeLineage"):
    if g.loss.sum() >= 5 and (g.loss == 0).sum() >= 5:
        a, b = g[TARGET][g.loss == 1], g[TARGET][g.loss == 0]
        lrows.append(dict(lineage=L, n=len(g), loss=int(g.loss.sum()), med_loss=a.median(), med_other=b.median(),
                          shift=a.median() - b.median(), mwu_p=stats.mannwhitneyu(a, b).pvalue))
pd.DataFrame(lrows).to_csv(RES / "lineage.tsv", sep="\t", index=False, float_format="%.6g")

# ===================================================================================== gene-wide comparison
print("gene-wide", flush=True)
G = ge.reindex(d.index)
G = G.loc[:, G.notna().mean() > GENEWIDE_AVAIL]
Z = np.column_stack([np.ones(len(d)), dummies(d, "OncotreeLineage")])
rx = stats.rankdata(x)
ex = rx - Z @ np.linalg.lstsq(Z, rx, rcond=None)[0]
miss = G.isna().sum()
full = G.columns[miss == 0]
R = np.apply_along_axis(stats.rankdata, 0, G[full].values)
E = R - Z @ np.linalg.lstsq(Z, R, rcond=None)[0]
gw = pd.Series((E * ex[:, None]).sum(0) / np.sqrt((E ** 2).sum(0) * (ex ** 2).sum()), index=full)
part = {}
for g in G.columns[(miss > 0) & (miss <= GENEWIDE_MAX_MISSING)]:
    m = G[g].notna().values
    Zg = Z[m]
    ry = stats.rankdata(G[g].values[m])
    ey = ry - Zg @ np.linalg.lstsq(Zg, ry, rcond=None)[0]
    exg = rx[m] - Zg @ np.linalg.lstsq(Zg, rx[m], rcond=None)[0]
    part[g] = np.corrcoef(exg, ey)[0, 1]
gw = pd.concat([gw, pd.Series(part, dtype=float)]).sort_values(kind="mergesort")
if gw.isna().any():
    raise ValueError(f"gene-wide correlations with NaN: {list(gw.index[gw.isna()])[:5]}")
gwt = pd.DataFrame({"gene": gw.index, "r": gw.values, "common_essential": gw.index.isin(ess)})
gwt["rank_neg"] = np.searchsorted(np.sort(gwt.r.values), gwt.r.values, side="left") + 1   # 1 = most negative
gwt.to_csv(RES / "genewide.tsv", sep="\t", index=False, float_format="%.6g")
out["gw_n_genes"] = int(len(gwt))
out["gw_n_essential"] = int(gwt.common_essential.sum())
out["gw_median_r"] = float(gwt.r.median())
out["gw_median_r_essential"] = float(gwt.r[gwt.common_essential].median())
t = gwt.set_index("gene")
for g in ["PISD", "PIK3CB", "PIK3CA", "PCYT2", "PTEN"]:
    out[f"gw_{g}_r"] = float(t.loc[g, "r"])
    out[f"gw_{g}_rank_neg"] = int(t.loc[g, "rank_neg"])
out["gw_PISD_pct"] = 100.0 * (out["gw_PISD_rank_neg"] - 1) / len(gwt)
es = gwt[gwt.common_essential]
out["gw_PISD_rank_neg_essential"] = int((es.r < t.loc["PISD", "r"]).sum()) + 1
out["gw_top10_neg"] = list(gwt.gene.head(10))
out["gw_n_r_le_minus0.1"] = int((gwt.r <= -0.1).sum())

# ===================================================================================== Project Score 2019
print("Project Score", flush=True)
with zipfile.ZipFile(DL / "projectscore" / "essentiality_matrices.zip") as zf:
    name = [n for n in zf.namelist() if n.endswith("01_corrected_logFCs.tsv")]
    if len(name) != 1:
        raise FileNotFoundError(f"01_corrected_logFCs.tsv in Project Score archive: {name}")
    ps = pd.read_csv(io.BytesIO(zf.read(name[0])), sep="\t", index_col=0)
out["ps_n_lines"] = int(ps.shape[1])


def norm(s):
    return re.sub(r"[^A-Z0-9]", "", str(s).upper())


key = model.assign(k=model.CellLineName.map(norm)).reset_index().drop_duplicates("k").set_index("k").ModelID
pst = ps.loc[["PISD", "PIK3CB", "PCYT2"]].T
pst.index = [key.get(norm(c)) for c in pst.index]
pst = pst[pst.index.notnull()]
pst = pst[~pst.index.duplicated()]
out["ps_n_matched"] = int(len(pst))
dps = eligible(annotate(pst), TARGET)
out["ps_n"] = int(len(dps))
out["ps_n_loss"] = int(dps.loss.sum())
for g in ["PISD", "PIK3CB", "PCYT2"]:
    record("projectscore", dps, g, "lineage_sex")
out["ps_pisd_median"] = float(dps.PISD.median())

# ===================================================================================== DEMETER2 Achilles RNAi
print("DEMETER2 Achilles", flush=True)
d2 = pd.read_csv(DL / "demeter2" / "D2_Achilles_gene_dep_scores.csv", index_col=0)
row = [i for i in d2.index if i.startswith("PISD (")]
if len(row) != 1:
    raise KeyError(f"PISD rows in DEMETER2 Achilles: {row}")
v = d2.loc[row[0]].dropna()
out["d2_pisd_n_lines"] = int(len(v))
out["d2_pisd_median"] = float(v.median())
out["d2_pisd_n_strong"] = int((v < STRONG).sum())
out["d2_pisd_min"] = float(v.min())
key2 = model.assign(k=model.StrippedCellLineName.astype(str).str.upper()).reset_index().drop_duplicates("k") \
    .set_index("k").ModelID
v.index = [key2.get(c.split("_")[0].upper()) for c in v.index]
v = v[v.index.notnull()]
v = v[~v.index.duplicated()]
dd2 = eligible(annotate(v.rename("PISD").to_frame()), TARGET)
out["d2_n"] = int(len(dd2))
record("demeter2", dd2, "PISD", "lineage_sex")

# ===================================================================================== second rule set
# Cross-check of the headline with a second, independently written rule set: cell lines not engineered, models
# without a mutation call counted as unmutated, the first model per patient in table order, lineage and sex only.
cl = model[(model.ModelType == "Cell Line") & model.EngineeredModel.isna()].join(ge[[TARGET]], how="inner")
cl["dam"] = dam.reindex(cl.index)
cl["cn"] = cn.reindex(cl.index)
cl["loss"] = ((cl.dam.fillna(0) > 0) | (cl.cn < CN_LOSS)).astype(int)
cl = cl.dropna(subset=[TARGET, "Sex"])
cl = cl[~cl.PatientID.duplicated()]
cl = cl[cl.groupby("OncotreeLineage").PatientID.transform("size") >= MIN_LINEAGE]
Zc = pd.get_dummies(cl[["OncotreeLineage", "Sex"]], drop_first=True, dtype=float).values
s = partial_spearman(cl.loss.values, cl[TARGET].values, Zc)
out["alt_n"] = s["n"]
out["alt_n_loss"] = int(cl.loss.sum())
out["alt_r"] = s["r"]
out["alt_p"] = s["p"]

# ===================================================================================== write
A = pd.DataFrame(rows)
A.to_csv(RES / "assoc.tsv", sep="\t", index=False, float_format="%.6g")
d[["OncotreeLineage", "loss", "biallelic", "PISD", "PIK3CB", "PCYT2"]].rename_axis("ModelID") \
    .to_csv(RES / "models.tsv", sep="\t", float_format="%.6g")
json.dump(out, open(RES / "compute.json", "w"), indent=1, sort_keys=True)
print(A.round(4).to_string())
print(json.dumps(out, indent=1, sort_keys=True))
