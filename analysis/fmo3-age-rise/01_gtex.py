"""Adult age slopes of FMO3 RNA in every GTEx v8 tissue, and the genome-wide rank of FMO3 among age-rising genes.

    python3 analysis/fmo3-age-rise/01_gtex.py

For each tissue with at least 100 donors that have RIN and ischemic time (cultured cells excluded), log2(1 + TPM) is
regressed on age (bracket midpoint, per decade) with sex, Hardy death class, collection center, RIN and ischemic time
as covariates. FMO3 gets ordinary and HC3 (robust) standard errors, with Benjamini-Hochberg q values over the tissues.
Every protein-coding gene gets an ordinary age t statistic in every tissue (same model, Frisch-Waugh projection). Genes
are ranked by their mean t over the tissues where their median TPM exceeds 0.3, among genes with median TPM above 0.3 in
at least 20 tissues.

The other flavin monooxygenase genes (FMO1, FMO2, FMO4, FMO5) get the same per-tissue model. For broad changes in
tissue makeup, FMO3 is refitted with seven cell-type marker scores added as covariates (fibroblast, adipocyte,
endothelial, smooth muscle, immune, mesothelial, and epithelial; each score is the mean z score of the panel's markers
with a median of at least 0.5 TPM in the tissue, used when at least two markers qualify). In breast, FMO3 is also fitted
in men and women separately.

Writes results/gtex_tissues.tsv, results/gtex_rank.tsv (every ranked gene), results/gtex_rank_summary.tsv, results/gtex_pancreas_age.tsv,
results/gtex_pancreas_donors.tsv (age bracket and FMO3 per pancreas sample), results/gtex_fmo_family.tsv,
results/gtex_makeup.tsv, and results/gtex_breast_sex.tsv.
"""
import gzip
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from statsmodels.regression.linear_model import OLS

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

A = Path(__file__).resolve().parent
R = A / "results"
R.mkdir(exist_ok=True)
DL = DATA / "fmo3-age-rise" / "dl"
G = DL / "gtex"
FMO3 = "ENSG00000007933"
FAMILY = {"FMO1": "ENSG00000010932", "FMO2": "ENSG00000094963", "FMO4": "ENSG00000076258", "FMO5": "ENSG00000131781"}
PANELS = {
    "fibroblast": ["DCN", "LUM", "COL1A2", "PDGFRA", "FBLN1"],
    "adipocyte": ["ADIPOQ", "PLIN1", "LEP", "PLIN4", "CIDEC"],
    "endothelial": ["PECAM1", "VWF", "CDH5", "CLDN5", "EMCN"],
    "smooth_muscle": ["MYH11", "ACTA2", "DES", "CNN1", "TAGLN"],
    "immune": ["PTPRC", "CD68", "CD163", "CD3E", "LYZ"],
    "mesothelial": ["MSLN", "UPK3B", "CALB2", "WT1"],
    "epithelial": ["EPCAM", "KRT8", "KRT18", "CDH1", "CLDN4"],
}
MIN_MARKER_TPM = 0.5

h = pd.read_csv(DL / "hgnc_complete_set.tsv", sep="\t", low_memory=False)
pc = h[(h.locus_group == "protein-coding gene") & h.ensembl_gene_id.notna()].drop_duplicates("ensembl_gene_id")
pc_ids = set(pc.ensembl_gene_id)
sym = dict(zip(pc.ensembl_gene_id, pc.symbol))
ens = {v: k for k, v in sym.items()}

sa = pd.read_csv(G / "GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt", sep="\t", index_col=0, low_memory=False)
sp = pd.read_csv(G / "GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt", sep="\t", index_col=0)
with gzip.open(G / "GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz", "rt") as fh:
    fh.readline()
    fh.readline()
    samples = fh.readline().rstrip("\n").split("\t")[2:]
    ids, vals = [], []
    for line in fh:
        a, b, rest = line.split("\t", 2)
        e = a.split(".")[0]
        if e in pc_ids and not a.endswith("_PAR_Y"):
            ids.append(e)
            vals.append(np.array(rest.split("\t"), dtype=np.float32))
X = pd.DataFrame(np.vstack(vals).T, index=samples, columns=ids)
X = X.loc[:, ~X.columns.duplicated()]
print("GTEx matrix", X.shape, flush=True)
meta = sa.loc[samples, ["SMTSD", "SMRIN", "SMTSISCH", "SMCENTER"]].copy()
meta["donor"] = ["-".join(s.split("-")[:2]) for s in samples]
meta = meta.join(sp, on="donor")
meta["age_dec"] = (meta.AGE.str[:2].astype(float) + 5 - 45) / 10.0  # bracket midpoint, centered at 45, per decade


def design(m):
    cov = pd.get_dummies(pd.DataFrame({"sex": m.SEX.astype(str), "hardy": m.DTHHRDY.fillna(-1).astype(int).astype(str),
                                       "center": m.SMCENTER.fillna("NA").astype(str)}), drop_first=True, dtype=float)
    return np.column_stack([np.ones(len(m)), m.SMRIN.values, m.SMTSISCH.values / 60.0, cov.values])


def marker_scores(m):
    sc = []
    for markers in PANELS.values():
        zs = []
        for g in markers:
            v = np.log2(1 + X.loc[m.index, ens[g]].values.astype(np.float64))
            if np.median(2 ** v - 1) >= MIN_MARKER_TPM and v.std() > 0:
                zs.append((v - v.mean()) / v.std())
        if len(zs) >= 2:
            sc.append(np.mean(zs, axis=0))
    return np.column_stack(sc), len(sc)


rows, tstats, medians, fam, makeup, bsex = [], {}, {}, [], [], []
for t, m in meta.groupby("SMTSD"):
    if t.startswith("Cells"):
        continue
    m = m.dropna(subset=["SMRIN", "SMTSISCH"])
    if len(m) < 100:
        continue
    assert m.donor.is_unique, t
    Z = design(m)
    age = m.age_dec.values
    y = np.log2(1 + X.loc[m.index, FMO3].values.astype(np.float64))
    D2 = np.column_stack([age, Z])
    fit = OLS(y, D2).fit()
    f3 = OLS(y, D2).fit(cov_type="HC3")
    rows.append(dict(tissue=t, n=len(m), median_tpm=float(np.median(X.loc[m.index, FMO3])), slope=fit.params[0],
                     se=fit.bse[0], p=fit.pvalues[0], se_hc3=f3.bse[0], p_hc3=f3.pvalues[0], lo_hc3=f3.conf_int()[0][0],
                     hi_hc3=f3.conf_int()[0][1]))
    for gname, gid in FAMILY.items():
        yg = np.log2(1 + X.loc[m.index, gid].values.astype(np.float64))
        fg = OLS(yg, D2).fit()
        fam.append(dict(tissue=t, gene=gname, median_tpm=float(np.median(X.loc[m.index, gid])), slope=fg.params[0],
                        p=fg.pvalues[0]))
    SC, npan = marker_scores(m)
    fa = OLS(y, np.column_stack([D2, SC])).fit()
    makeup.append(dict(tissue=t, panels=npan, slope=fit.params[0], p=fit.pvalues[0], slope_adj=fa.params[0],
                       p_adj=fa.pvalues[0]))
    if t == "Breast - Mammary Tissue":
        for sx, lab in [(1, "men"), (2, "women")]:
            ms = m[m.SEX == sx]
            Zs = design(ms)
            Zs = Zs[:, np.abs(Zs).sum(axis=0) > 0]
            ys = np.log2(1 + X.loc[ms.index, FMO3].values.astype(np.float64))
            fs = OLS(ys, np.column_stack([ms.age_dec.values, Zs])).fit(cov_type="HC3")
            bsex.append(dict(sex=lab, n=len(ms), slope=fs.params[0], lo=fs.conf_int()[0][0], hi=fs.conf_int()[0][1],
                             p=fs.pvalues[0]))
    if t == "Pancreas":
        pdon = pd.DataFrame({"age_bracket": m.AGE.values, "log2_tpm": y}).sort_values(["age_bracket", "log2_tpm"])
        pdon.to_csv(R / "gtex_pancreas_donors.tsv", sep="\t", index=False, float_format="%.6g")
        pdon.groupby("age_bracket")["log2_tpm"].agg(["count", "mean", "median", "std"]).to_csv(
            R / "gtex_pancreas_age.tsv", sep="\t", float_format="%.6g")
    Y = np.log2(1 + X.loc[m.index].values.astype(np.float64))
    P = Z @ np.linalg.pinv(Z)
    ar = age - P @ age
    Yr = Y - P @ Y
    b = ar @ Yr / (ar @ ar)
    dfree = len(m) - np.linalg.matrix_rank(Z) - 1
    rss = ((Yr - np.outer(ar, b)) ** 2).sum(axis=0)
    tstats[t] = pd.Series(b / np.sqrt(np.maximum(rss, 1e-16) / dfree / (ar @ ar)), index=X.columns)
    medians[t] = X.loc[m.index].median(axis=0)
    print(t, len(m), flush=True)

T = pd.DataFrame(rows).sort_values("slope", ascending=False).reset_index(drop=True)
for col in ["p", "p_hc3"]:
    p = T[col].values
    o = np.argsort(p)
    q = p[o] * len(p) / (np.arange(len(p)) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    qq = np.empty_like(q)
    qq[o] = np.minimum(q, 1)
    T["q" + col[1:]] = qq
T.to_csv(R / "gtex_tissues.tsv", sep="\t", index=False, float_format="%.6g")


def bh(p):
    p = np.asarray(p, dtype=float)
    o = np.argsort(p)
    q = p[o] * len(p) / (np.arange(len(p)) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty_like(q)
    out[o] = np.minimum(q, 1)
    return out


F = pd.DataFrame(fam)
F["q"] = F.groupby("gene").p.transform(bh)
F = F.merge(T[["tissue", "slope"]].rename(columns={"slope": "fmo3_slope"}), on="tissue")
F.sort_values(["gene", "tissue"]).to_csv(R / "gtex_fmo_family.tsv", sep="\t", index=False, float_format="%.6g")
MK = pd.DataFrame(makeup).merge(T[["tissue", "q"]], on="tissue")
MK.sort_values("tissue").to_csv(R / "gtex_makeup.tsv", sep="\t", index=False, float_format="%.6g")
pd.DataFrame(bsex).to_csv(R / "gtex_breast_sex.tsv", sep="\t", index=False, float_format="%.6g")
print(F.groupby("gene").apply(lambda d: pd.Series(dict(pos=(d.slope > 0).sum(), q05=(d.q < 0.05).sum()))).to_string())
print(pd.DataFrame(bsex).to_string())

TT, M = pd.DataFrame(tstats), pd.DataFrame(medians)
passing = (M > 0.3).sum(axis=1) >= 20
mean_expr = TT.where(M > 0.3).loc[passing].mean(axis=1)
mean_all = TT.loc[passing].mean(axis=1)
rk = pd.DataFrame({"gene": TT.index[passing], "symbol": [sym.get(i, i) for i in TT.index[passing]],
                   "mean_t_expressed": mean_expr.values, "mean_t_all": mean_all.values,
                   "tissues_positive": (TT.loc[passing] > 0).sum(axis=1).values,
                   "tissues_expressed": (M.loc[passing] > 0.3).sum(axis=1).values})
rk["rank_expressed"] = rk.mean_t_expressed.rank(ascending=False, method="min").astype(int)
rk["rank_all"] = rk.mean_t_all.rank(ascending=False, method="min").astype(int)
rk = rk.sort_values(["rank_expressed", "gene"]).reset_index(drop=True)
rk.to_csv(R / "gtex_rank.tsv", sep="\t", index=False, float_format="%.6g")
f = rk[rk.gene == FMO3].iloc[0]
pd.Series(dict(genes_ranked=len(rk), fmo3_rank_expressed=int(f.rank_expressed), fmo3_rank_all=int(f.rank_all),
               fmo3_mean_t_expressed=f.mean_t_expressed, fmo3_tissues_expressed=int(f.tissues_expressed),
               fmo3_tissues_positive_t=int(f.tissues_positive), tissues=TT.shape[1],
               fmo3_percentile=100 * (1 - (f.rank_expressed - 1) / len(rk)))).to_csv(
    R / "gtex_rank_summary.tsv", sep="\t", header=["value"], float_format="%.6g")
print(T.to_string())
print(rk.head(15).to_string())
print(f)
