"""Step 3. Does human plasma-CSF correlation separate mouse brain-permeable from barrier-retained plasma proteins?

Inputs: Zhou et al. 2026 Table S3 (mmc4): mouse plasma proteins tagged in donor plasma and traced after injection,
classed as brain-permeable (sheet 'Brain-permeable 92 hits_WT'), retained by the blood-brain barrier ('BBB-retained 99
hits_WT') or not detected in brain ('Impermeable plasma 670 proteins'); the mouse plasma signal of each tagged protein
(mean of the 12 'TCO-plasma' intensity columns of sheet 0); MGI one-to-one mouse-human orthologs; Farinas ST2/ST3.

Per human gene, the plasma-CSF r is the median over its SomaScan assays in each cohort and the mean over the three
cohorts. The genetics-adjusted r replaces each assay's r by its implied within-genotype correlation from step 1
(assays without a matched cis-pQTL keep their r). AUC = Mann-Whitney U / (n1*n2), permeable vs retained, with a
2,000-resample bootstrap (genes resampled within class).
"""
import numpy as np
import pandas as pd
from statsmodels.discrete.discrete_model import Logit
from scipy import stats

from common import COHORTS, DL, RES, farinas, need, write_tsv

rng = np.random.default_rng(21)

# ---------------------------------------------------------------- one-to-one orthologs (MGI)
h = pd.read_table(need(DL / "HOM_MouseHumanSequence.rpt"), usecols=[0, 2, 3], low_memory=False)
h.columns = ["cls", "tax", "sym"]
h = h[h.tax.isin([9606, 10090])].drop_duplicates()
cnt = h.groupby(["cls", "tax"]).size().unstack(fill_value=0)
good = cnt[(cnt.get(9606, 0) == 1) & (cnt.get(10090, 0) == 1)].index
hh = h[h.cls.isin(good)]
m = hh[hh.tax == 10090].set_index("cls").sym
hu = hh[hh.tax == 9606].set_index("cls").sym
m2h = dict(zip(m.loc[good], hu.loc[good]))
ms = h[h.tax == 10090].groupby("sym").cls.nunique()
hs = h[h.tax == 9606].groupby("sym").cls.nunique()
m2h = {k: v for k, v in m2h.items() if ms.get(k, 0) == 1 and hs.get(v, 0) == 1}
print("one-to-one orthologs", len(m2h))

# ---------------------------------------------------------------- mouse classes
x = pd.ExcelFile(need(DL / "zhou2026_mmc4.xlsx"), engine="openpyxl")
allp = pd.read_excel(x, sheet_name=0)
allp["plasma"] = allp.filter(like="TCO-plasma").mean(axis=1)
cls = []
for sh, lab in [(1, "other"), (3, "retained"), (4, "permeable")]:
    d = pd.read_excel(x, sheet_name=sh)
    d = d.rename(columns={d.columns[0]: "ids", d.columns[2]: "mass", d.columns[3]: "mgene"})
    d["label"] = lab
    cls.append(d[["ids", "mgene", "mass", "label"]])
z = pd.concat(cls, ignore_index=True)
mouse_sizes = z.label.value_counts().to_dict()
print("mouse class sizes", mouse_sizes)
pid = dict(zip(allp.iloc[:, 0], allp.plasma))
pg = allp.groupby("Gene names").plasma.agg(["count", "mean"])


def plas(r):
    if r.ids in pid:
        return pid[r.ids]
    g = r.mgene
    if isinstance(g, str) and g in pg.index and pg.loc[g, "count"] == 1:
        return pg.loc[g, "mean"]
    return np.nan


z["plasma"] = z.apply(plas, axis=1)
z["gene"] = z.mgene.map(lambda g: np.nan if (not isinstance(g, str) or ";" in g) else m2h.get(g, np.nan))
g = z.dropna(subset=["gene"])
amb = g.groupby("gene").label.nunique()
g = g[~g.gene.isin(amb[amb > 1].index)]
g = g.groupby("gene", as_index=False).agg(label=("label", "first"), plasma=("plasma", "mean"), mass=("mass", "mean"),
                                          mgene=("mgene", "first"))

# ---------------------------------------------------------------- human correlations per gene
f = farinas()
f = f[f.EntrezGeneSymbol.astype(str).str.match(r"^[A-Za-z0-9\-\.]+$")]
am = pd.read_csv(RES / "assays_matched.tsv", sep="\t", dtype={"SeqId": str})
f = f.merge(am[["SeqId", "r_csf", "r_pl", "r_g"]], on="SeqId", how="left")
for c in COHORTS:
    adj = (f[c] - f.r_g) / np.sqrt((1 - f.r_csf ** 2) * (1 - f.r_pl ** 2))
    f[c + "_adj"] = np.where(f.r_g.notna(), adj, f[c])
fa = f.groupby("EntrezGeneSymbol").agg(**{c: (c, "median") for c in COHORTS + [k + "_adj" for k in COHORTS]},
                                       n_assays=("SeqId", "size"),
                                       has_cis=("r_g", lambda s: bool(s.notna().any()))).reset_index()
fa = fa.rename(columns={"EntrezGeneSymbol": "gene"})
j = g.merge(fa, on="gene", how="inner")
n_unrestricted = len(j)
print("matched genes before requiring a mouse plasma signal", n_unrestricted, j.label.value_counts().to_dict())
j = j[j.plasma.notna()].copy()
print("matched genes with a mouse plasma signal", len(j), j.label.value_counts().to_dict())
j["mean_r"] = j[COHORTS].mean(axis=1)
j["mean_r_adj"] = j[[c + "_adj" for c in COHORTS]].mean(axis=1)
j = j.sort_values("mean_r", ascending=False).reset_index(drop=True)
j["rank_r"] = np.arange(1, len(j) + 1)
j["rank_r_adj"] = j.mean_r_adj.rank(ascending=False, method="first").astype(int)
for c in COHORTS:
    j["rank_" + c] = j[c].rank(ascending=False, method="first").astype(int)
write_tsv(j, "genes_classes.tsv")


def auc(pos, neg):
    """Mann-Whitney U / (n1*n2): probability that a random positive exceeds a random negative, ties counted half."""
    pos = np.asarray(pos, float)[:, None]; neg = np.asarray(neg, float)[None, :]
    return float((pos > neg).mean() + 0.5 * (pos == neg).mean())


def boot(pos, neg, n=2000):
    a = [auc(rng.choice(pos, len(pos)), rng.choice(neg, len(neg))) for _ in range(n)]
    return np.percentile(a, [2.5, 97.5])


p = j[j.label == "permeable"]; r = j[j.label == "retained"]
rows = []
for name, col, pp, rr in [("mean_r", "mean_r", p, r), ("mean_r_adj", "mean_r_adj", p, r), ("plasma", "plasma", p, r),
                          ("mean_r_without_VTN_COL6A1", "mean_r", p, r[~r.gene.isin(["VTN", "COL6A1"])])] + \
                         [(c, c, p, r) for c in COHORTS]:
    a = auc(pp[col].values, rr[col].values); lo, hi = boot(pp[col].values, rr[col].values)
    mw = stats.mannwhitneyu(pp[col].values, rr[col].values)
    rows.append(dict(measure=name, auc=a, lo=lo, hi=hi, mw_p=mw.pvalue, n_perm=len(pp), n_ret=len(rr)))
    print(f"AUC permeable vs retained, {name}: {a:.4f} ({lo:.3f}-{hi:.3f}) MW P {mw.pvalue:.3g}, n {len(pp)}/{len(rr)}")
# barrier-interacting (permeable + retained) versus not detected, by mean r
bi = j[j.label != "other"]; ot = j[j.label == "other"]
a = auc(bi.mean_r.values, ot.mean_r.values); lo, hi = boot(bi.mean_r.values, ot.mean_r.values)
rows.append(dict(measure="mean_r_interacting_vs_other", auc=a, lo=lo, hi=hi,
                 mw_p=stats.mannwhitneyu(bi.mean_r, ot.mean_r).pvalue, n_perm=len(bi), n_ret=len(ot)))
print(f"AUC barrier-interacting vs not detected, mean r: {a:.4f} ({lo:.3f}-{hi:.3f})")
write_tsv(pd.DataFrame(rows), "class_auc.tsv")

# logistic model: does correlation add anything to mouse plasma abundance?
s = j[j.label != "other"].copy()
s["y"] = (s.label == "permeable").astype(float)
X = pd.DataFrame({"const": 1.0, "z_mean_r": (s.mean_r - s.mean_r.mean()) / s.mean_r.std(),
                  "z_plasma": (s.plasma - s.plasma.mean()) / s.plasma.std()})
fit = Logit(s.y.values, X.values).fit(disp=0)
lg = pd.DataFrame(dict(term=X.columns, coef=fit.params, se=fit.bse, p=fit.pvalues))
lg["n"] = len(s)
print(lg.round(4).to_string(index=False))
write_tsv(lg, "class_logistic.tsv")

top = j[j.gene.isin(["VTN", "COL6A1"])][["gene", "label", "mean_r", "mean_r_adj", "rank_r", "rank_r_adj"] +
                                         COHORTS + ["rank_" + c for c in COHORTS]]
print(top.round(3).to_string(index=False))
med = j.groupby("label").mean_r.median()
print("class medians of mean r", med.round(3).to_dict())
summ = pd.DataFrame([dict(n_genes=len(j), n_unrestricted=n_unrestricted, n_perm=len(p), n_ret=len(r),
                          n_other=int((j.label == "other").sum()), n_with_cis=int(j.has_cis.sum()),
                          median_perm=med["permeable"], median_ret=med["retained"], median_other=med["other"],
                          mouse_perm=mouse_sizes["permeable"], mouse_ret=mouse_sizes["retained"],
                          mouse_other=mouse_sizes["other"])])
write_tsv(summ, "class_summary.tsv")
