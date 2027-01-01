"""Step 03: how much of each metric's age effect in GTEx v8 is absorbed by a myeloid score.

Per tissue (detailed site, at least 40 samples and 3 age brackets, cell lines excluded), each metric is standardized and
regressed on age (decade, bracket midpoint) with sex, RNA integrity, and ischemic time (z-scored) as covariates (base);
the myeloid-adjusted model adds the z-scored myeloid score (mean of within-tissue z-scores of 12 myeloid genes), and
the immune-adjusted model adds the lymphoid score as well. Attenuation = 100 x (1 - b_adjusted / b_base), summarized
over tissues where the base age t exceeds 1.5. Metrics: the senescence score (the 125-gene SenMayo set), the same
without the genes that step 02 found to be myeloid-expressed in Tabula Sapiens, the two halves of the set split by
median within-tissue correlation with the myeloid score, CDKN2A, CDKN1A, GLB1, three macrophage genes outside the set
(positive controls), and ALB (negative control). Expression is log2(TPM + 0.1); log2(TPM + 1) is a sensitivity
analysis, and so is adding the Hardy scale of death and the collection center as covariates (senescence score, CDKN2A,
CDKN1A).
Outputs: results/gtex_attenuation_per_tissue.tsv, results/gtex_attenuation_death_center.tsv,
results/senmayo_myeloid_corr.tsv, results/numbers_03.json.
"""
import numpy as np
import pandas as pd
from scipy import stats

from common import (GTEX_SAMPLES, GTEX_SELECTED, GTEX_SUBJECTS, LYMPHOID, MACROPHAGE_CONTROLS, MIN_SAMPLES, MYELOID,
                    NEGATIVE_CONTROL, PSEUDO, PSEUDO_ALT, RESULTS, SENESCENCE, SENESCENCE_EXCLUDED, SENMAYO, SINGLE,
                    T_RISE, TS_GENE_SHARE, dump, nanmed, r)

# myeloid-expressed genes of the senescence score, from the Tabula Sapiens shares of step 02
gm = pd.read_csv(TS_GENE_SHARE, sep="\t")
if sorted(gm.gene) != sorted(SENESCENCE):
    raise RuntimeError(f"{TS_GENE_SHARE.name} does not cover the senescence score; rerun step 02")
MYELOID_EXPRESSED = sorted(gm.gene[gm.myeloid_expressed.astype(bool)])
SEN_NONMYELOID = [g for g in SENESCENCE if g not in MYELOID_EXPRESSED]

tpm = pd.read_parquet(GTEX_SELECTED)
sa = pd.read_csv(GTEX_SAMPLES, sep="\t", low_memory=False, usecols=["SAMPID", "SMTSD", "SMRIN", "SMTSISCH", "SMCENTER"])
sp = pd.read_csv(GTEX_SUBJECTS, sep="\t")
sa["SUBJID"] = sa.SAMPID.str.split("-").str[:2].str.join("-")
meta = sa.merge(sp, on="SUBJID").set_index("SAMPID")
meta["age"] = meta.AGE.str[:2].astype(float) + 5.0
keep = [s for s in tpm.index if s in meta.index]
tpm, meta = tpm.loc[keep], meta.loc[keep]


def zcols(x):
    sd = x.std(axis=0)
    sd[sd < 1e-8] = 1
    return (x - x.mean(axis=0)) / sd


def score(lx, genes):
    missing = [g for g in genes if g not in lx.columns]
    if missing:
        raise RuntimeError(f"score genes missing from the GTEx table: {missing}")
    return zcols(lx[genes]).mean(axis=1).to_numpy()


def zv(v):
    return (v - v.mean()) / v.std()


def ols(y, cols):
    """Coefficient and t of the second column (age)."""
    X = np.column_stack(cols)
    b = np.linalg.lstsq(X, y, rcond=None)[0]
    res = y - X @ b
    s2 = res @ res / (len(y) - X.shape[1])
    cov = s2 * np.linalg.pinv(X.T @ X)
    return b[1], b[1] / np.sqrt(cov[1, 1])


def tissues():
    for tis, grp in meta.groupby("SMTSD"):
        if tis.startswith("Cells -") or len(grp) < MIN_SAMPLES or grp.age.nunique() < 3:
            continue
        yield tis, grp


def covariates(grp):
    cov = [np.ones(len(grp)), (grp.age.to_numpy() - grp.age.mean()) / 10]
    if grp.SEX.nunique() > 1:
        cov.append((grp.SEX.to_numpy() == 2).astype(float))
    for c in ["SMRIN", "SMTSISCH"]:
        v = pd.to_numeric(grp[c], errors="coerce").to_numpy(dtype=float)
        v = np.where(np.isfinite(v), v, np.nanmedian(v))
        if v.std() > 1e-6:
            cov.append(zv(v))
    return cov


# split of the senescence score by median within-tissue Spearman correlation with the myeloid score (log2(TPM + 0.1));
# a gene constant in a tissue has no correlation there, and its median covers the other tissues
lx01 = np.log2(tpm + PSEUDO)
corr = {}
for tis, grp in tissues():
    lx = lx01.loc[grp.index]
    my = score(lx, MYELOID)
    corr[tis] = {g: stats.spearmanr(lx[g].to_numpy(), my)[0] for g in SENESCENCE if lx[g].std() > 1e-6}
corr = pd.DataFrame(corr)
med_corr = corr.median(axis=1)
if med_corr.isna().any() or len(med_corr) != len(SENESCENCE):
    raise RuntimeError(f"no correlation with the myeloid score for {sorted(set(SENESCENCE) - set(med_corr.dropna().index))}")
med_corr = med_corr.sort_values(kind="mergesort")
half = len(med_corr) // 2
LOW, HIGH = list(med_corr.index[:half]), list(med_corr.index[half:])
med_corr.rename("median_spearman_with_myeloid_score").to_frame().assign(
    half=["low"] * half + ["high"] * (len(med_corr) - half),
    n_tissues=corr.notna().sum(axis=1).reindex(med_corr.index),
    myeloid_expressed=[g in MYELOID_EXPRESSED for g in med_corr.index]).to_csv(
    RESULTS / "senmayo_myeloid_corr.tsv", sep="\t", float_format="%.4f", index_label="gene")

rows = []
for pc in [PSEUDO, PSEUDO_ALT]:
    lx_all = np.log2(tpm + pc)
    for tis, grp in tissues():
        lx = lx_all.loc[grp.index]
        cov = covariates(grp)
        myz, lyz = zv(score(lx, MYELOID)), zv(score(lx, LYMPHOID))
        targets = {"SenMayo": score(lx, SENESCENCE), "SenMayo_nonmyeloid": score(lx, SEN_NONMYELOID),
                   "SenMayo_low_myeloid_corr": score(lx, LOW), "SenMayo_high_myeloid_corr": score(lx, HIGH)}
        for g in SINGLE + MACROPHAGE_CONTROLS + NEGATIVE_CONTROL:
            targets[g] = lx[g].to_numpy()
        for name, y in targets.items():
            if y.std() < 1e-8:
                print(f"warning: {name} constant in {tis}; skipped")
                continue
            yz = zv(y)
            b0, t0 = ols(yz, cov)
            b1, t1 = ols(yz, cov + [myz])
            b2, t2 = ols(yz, cov + [myz, lyz])
            rows.append(dict(pseudocount=pc, tissue=tis, n=len(grp), metric=name, b_base=b0, t_base=t0, b_myeloid=b1,
                             t_myeloid=t1, b_immune=b2, t_immune=t2, att_myeloid=100 * (1 - b1 / b0),
                             att_immune=100 * (1 - b2 / b0)))
res = pd.DataFrame(rows)
res.to_csv(RESULTS / "gtex_attenuation_per_tissue.tsv", sep="\t", index=False, float_format="%.6g")

n = {"gtex_n_tissues": int(res.tissue.nunique()), "gtex_n_samples": int(res.drop_duplicates("tissue").n.sum()),
     "n_senmayo_published": len(SENMAYO), "n_senescence_genes": len(SENESCENCE),
     "n_senescence_excluded": len(SENESCENCE_EXCLUDED), "n_senescence_nonmyeloid": len(SEN_NONMYELOID),
     "n_myeloid_genes": len(MYELOID), "n_lymphoid_genes": len(LYMPHOID), "n_senescence_half_low": len(LOW),
     "n_senescence_half_high": len(HIGH),
     "n_myeloid_expressed_in_high_half": int(len(set(MYELOID_EXPRESSED) & set(HIGH)))}
for pc, tag in [(PSEUDO, ""), (PSEUDO_ALT, "_tpm1")]:
    d = res[res.pseudocount == pc]
    for m, g in d.groupby("metric"):
        rise = g[g.t_base > T_RISE]
        if (rise.b_base <= 0).any():
            raise RuntimeError(f"{m}: a rising tissue has a non-positive coefficient")
        k = f"{m}{tag}"
        n[f"{k}_n_rise"] = int(len(rise))
        n[f"{k}_n_neg"] = int((g.t_base < 0).sum())
        n[f"{k}_median_t_base"] = r(nanmed(g.t_base))
        if len(rise) == 0:
            continue
        n[f"{k}_att_myeloid"] = r(nanmed(rise.att_myeloid), 1)
        n[f"{k}_att_immune"] = r(nanmed(rise.att_immune), 1)
        if tag == "":
            a = rise.att_myeloid.to_numpy()
            n[f"{k}_att_myeloid_q1"] = r(np.percentile(a, 25), 1)
            n[f"{k}_att_myeloid_q3"] = r(np.percentile(a, 75), 1)
            n[f"{k}_n_att_over50"] = int((a > 50).sum())
            n[f"{k}_n_att_under25"] = int((a < 25).sum())
            n[f"{k}_n_still_rise"] = int((rise.t_myeloid > T_RISE).sum())
            n[f"{k}_median_t_base_rise"] = r(nanmed(rise.t_base))
            n[f"{k}_median_t_myeloid_rise"] = r(nanmed(rise.t_myeloid))
n["senescence_low_half_max_corr"] = r(med_corr.iloc[half - 1])
n["senescence_high_half_min_corr"] = r(med_corr.iloc[half])


def median_att(metric):
    """Unrounded median myeloid attenuation over rising tissues (log2(TPM + 0.1))."""
    d = res[(res.pseudocount == PSEUDO) & (res.metric == metric) & (res.t_base > T_RISE)]
    return nanmed(d.att_myeloid)


for m in ["SenMayo", "SenMayo_nonmyeloid", "SenMayo_low_myeloid_corr"]:
    n[f"{m}_vs_CDKN2A_ratio"] = r(median_att(m) / median_att("CDKN2A"), 1)

# sensitivity: the same models with the Hardy scale of death (DTHHRDY; missing as its own level) and the collection
# center (SMCENTER) added as indicator covariates, log2(TPM + 0.1), for the senescence score, CDKN2A, and CDKN1A


def dummies(v):
    v = pd.Series(v).fillna("missing").astype(str)
    levels = sorted(v.unique())
    return [(v == lv).to_numpy(dtype=float) for lv in levels[1:]]


srows = []
for tis, grp in tissues():
    lx = lx01.loc[grp.index]
    cov = covariates(grp) + dummies(grp.DTHHRDY) + dummies(grp.SMCENTER)
    myz = zv(score(lx, MYELOID))
    for name, y in (("SenMayo", score(lx, SENESCENCE)), ("CDKN2A", lx["CDKN2A"].to_numpy()),
                    ("CDKN1A", lx["CDKN1A"].to_numpy())):
        yz = zv(y)
        b0, t0 = ols(yz, cov)
        b1, t1 = ols(yz, cov + [myz])
        srows.append(dict(tissue=tis, metric=name, b_base=b0, t_base=t0, b_myeloid=b1, t_myeloid=t1,
                          att_myeloid=100 * (1 - b1 / b0)))
sres = pd.DataFrame(srows)
sres.to_csv(RESULTS / "gtex_attenuation_death_center.tsv", sep="\t", index=False, float_format="%.6g")
for m, g in sres.groupby("metric"):
    rise = g[g.t_base > T_RISE]
    n[f"dthhrdy_center_{m}_n_rise"] = int(len(rise))
    n[f"dthhrdy_center_{m}_att_myeloid"] = r(nanmed(rise.att_myeloid), 1)
dump(n, "numbers_03.json")
for m in ["SenMayo", "SenMayo_nonmyeloid", "SenMayo_low_myeloid_corr", "SenMayo_high_myeloid_corr", "CDKN2A", "CDKN1A",
          "GLB1", "LYZ", "MRC1", "MS4A7", "ALB"]:
    print(m, n.get(f"{m}_att_myeloid"), f"({n[f'{m}_n_rise']}/{n['gtex_n_tissues']})")
