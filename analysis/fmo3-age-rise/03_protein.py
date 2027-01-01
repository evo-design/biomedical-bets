"""FMO3 protein and donor age: CPTAC tumor-adjacent lung proteomes, and the published adrenal association of a
lifespan proteome study (Ding et al. 2025, Cell).

    python3 analysis/fmo3-age-rise/03_protein.py

CPTAC: the pan-cancer harmonized proteome (Baylor College of Medicine pipeline, GENCODE v34 gene abundances, log2
ratios to the common reference) of tumor-adjacent ("Normal") lung specimens from the adenocarcinoma (LUAD) and squamous
cell (LSCC) cohorts, one per case, with age, sex, and smoking history from the pan-cancer clinical table. FMO3 against
age is a Spearman correlation within each cohort, pooled across the two cohorts by Fisher z with weights n - 3 - k
(k = number of covariate columns). The adjusted version partials sex, smoking history, and case-ID prefix (C3L, C3N, or
other, a proxy for enrolling site) out of the ranks of both variables. Every protein measured in at least 80% of
specimens in both cohorts gets the same pooled raw correlation, and FMO3 is ranked among them.

Ding et al.: the adrenal FMO3 row (Spearman rho and P) of supplementary Table S2 and the donor ages of the adrenal
samples from Table S1. The adult bound is the smallest Spearman rho among donors at or above an age cutoff that is
compatible with the published rho for all donors: it is reached when the excluded younger donors hold the lowest protein
ranks in age order (derivation in the README).

Writes results/cptac_fmo3_age.tsv (cohort, age, FMO3 per specimen; no case IDs), results/cptac_fmo3_models.tsv,
results/cptac_age_all_proteins.tsv.gz, results/cptac_rank_summary.tsv, results/ding_adrenal.tsv, results/ding_bounds.tsv.
"""
import sys
import zipfile
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd
from scipy.stats import norm, rankdata
from scipy.stats import t as tdist

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

A = Path(__file__).resolve().parent
R = A / "results"
R.mkdir(exist_ok=True)
DL = DATA / "fmo3-age-rise" / "dl"
MIN_OBS = 0.8  # proteins measured in at least 80% of specimens of both cohorts enter the proteome-wide ranking

# ---------------- CPTAC ----------------
h = pd.read_csv(DL / "hgnc_complete_set.tsv", sep="\t", low_memory=False, usecols=["symbol", "ensembl_gene_id"]).dropna()
h = h.drop_duplicates("ensembl_gene_id", keep=False).set_index("ensembl_gene_id").symbol.to_dict()
zc = zipfile.ZipFile(DL / "cptac" / "Clinical_meta_data_v1.zip")
zp = zipfile.ZipFile(DL / "cptac" / "Proteome_BCM_GENCODE_v34_harmonized_v1.zip")
data = {}
for c in ["LUAD", "LSCC"]:
    cl = pd.read_table(zc.open(f"Clinical_meta_data_v1/{c}_meta.txt"), index_col="idx", skiprows=[1], low_memory=False)
    p = pd.read_table(zp.open(f"Proteome_BCM_GENCODE_v34_harmonized_v1/{c}_proteomics_gene_abundance_log2_reference_"
                              "intensity_normalized_Normal.txt"), index_col=0)
    p.index = [h.get(i.split(".")[0], i) for i in p.index]
    p = p[~p.index.duplicated(keep=False)].T
    assert p.index.is_unique
    data[c] = (cl.reindex(p.index), p)
    print(c, "normal proteomes", p.shape, "with age", int(cl.reindex(p.index).Age.notna().sum()), flush=True)


def resid_rank(y, Z):
    yr = rankdata(y)
    X = np.column_stack([np.ones(len(yr)), Z]) if Z is not None and Z.shape[1] else np.ones((len(yr), 1))
    b, *_ = np.linalg.lstsq(X, yr, rcond=None)
    return yr - X @ b


def partial_spearman(df, x, y, cat):
    sub = df[[x, y] + cat].dropna()
    Z = np.column_stack([pd.get_dummies(sub[ct].astype(str), drop_first=True, dtype=float).values for ct in cat]) \
        if cat else None
    rx, ry = resid_rank(sub[x].values, Z), resid_rank(sub[y].values, Z)
    return np.corrcoef(rx, ry)[0, 1], len(sub), (0 if Z is None else Z.shape[1])


def pool(res):
    z = np.array([np.arctanh(r) for r, n, k in res])
    w = np.array([n - 3 - k for r, n, k in res], dtype=float)
    zm, se = (z * w).sum() / w.sum(), 1 / np.sqrt(w.sum())
    return dict(rho=np.tanh(zm), lo=np.tanh(zm - 1.96 * se), hi=np.tanh(zm + 1.96 * se), p=2 * norm.sf(abs(zm / se)),
                n=int(sum(n for r, n, k in res)))


frames = {}
for c, (cl, p) in data.items():
    frames[c] = pd.DataFrame({"age": cl.Age.astype(float), "sex": cl.Sex, "smoke": cl.Tobacco_smoking_history,
                              "prefix": [i[:3] if i[:3] in ("C3L", "C3N") else "other" for i in cl.index],
                              "FMO3": p["FMO3"]}, index=p.index)

rows = []
for model, cat in [("raw", []), ("sex_smoking_prefix", ["sex", "smoke", "prefix"])]:
    res = []
    for c in ["LUAD", "LSCC"]:
        r, n, k = partial_spearman(frames[c], "age", "FMO3", cat)
        res.append((r, n, k))
        t = r * np.sqrt((n - 2 - k) / (1 - r * r))
        rows.append(dict(model=model, cohort=c, n=n, rho=r, lo=np.nan, hi=np.nan, p=2 * tdist.sf(abs(t), n - 2 - k)))
    rows.append(dict(model=model, cohort="pooled", **pool(res)))
M = pd.DataFrame(rows)
M.to_csv(R / "cptac_fmo3_models.tsv", sep="\t", index=False, float_format="%.6g")
print(M.to_string(), flush=True)

pts = pd.concat([frames[c].assign(cohort=c)[["cohort", "age", "FMO3"]].dropna() for c in ["LUAD", "LSCC"]])
pts.sort_values(["cohort", "age", "FMO3"]).to_csv(R / "cptac_fmo3_age.tsv", sep="\t", index=False, float_format="%.6g")

# proteome-wide pooled raw rank correlation with age (pairwise complete observations within each cohort)
common = None
for c, (cl, p) in data.items():
    ok = set(p.columns[p.notna().mean() >= MIN_OBS])
    common = ok if common is None else common & ok
common = sorted(common)
zs, ws = [], []
for c, (cl, p) in data.items():
    age = cl.Age.astype(float).values
    zc_, wc_ = [], []
    for g in common:
        v = p[g].values
        m = np.isfinite(v) & np.isfinite(age)
        r = np.corrcoef(rankdata(age[m]), rankdata(v[m]))[0, 1]
        zc_.append(np.arctanh(r))
        wc_.append(m.sum() - 3)
    zs.append(np.array(zc_))
    ws.append(np.array(wc_, dtype=float))
zpool = (zs[0] * ws[0] + zs[1] * ws[1]) / (ws[0] + ws[1])
S = pd.DataFrame({"protein": common, "rho_luad": np.tanh(zs[0]), "rho_lscc": np.tanh(zs[1]), "rho_pooled": np.tanh(zpool)})
S = S.sort_values(["rho_pooled", "protein"], ascending=[False, True]).reset_index(drop=True)
S["rank"] = np.arange(1, len(S) + 1)
S.to_csv(R / "cptac_age_all_proteins.tsv.gz", sep="\t", index=False, float_format="%.6g")
f = S[S.protein == "FMO3"].iloc[0]
summ = dict(proteins=len(S), fmo3_rank=int(f["rank"]), fmo3_rho_pooled=f.rho_pooled,
            fmo3_top_percent=100 * f["rank"] / len(S), proteome_median_rho=float(S.rho_pooled.median()),
            proteome_p99_rho=float(S.rho_pooled.quantile(0.99)), fmo2_rank=int(S.loc[S.protein == "FMO2", "rank"].iloc[0])
            if "FMO2" in set(S.protein) else -1)
pd.Series(summ).to_csv(R / "cptac_rank_summary.tsv", sep="\t", header=["value"], float_format="%.6g")
print(summ, flush=True)

# ---------------- Ding et al. 2025 ----------------
wb = openpyxl.load_workbook(DL / "ding" / "ding2025_mmc1.xlsx", read_only=True)
rws = list(wb["Human samples for proteomics"].iter_rows(values_only=True))
s = pd.DataFrame([r for r in rws[3:] if isinstance(r[0], int)], columns=rws[2])
deps = pd.DataFrame(list(openpyxl.load_workbook(DL / "ding" / "ding2025_mmc2.xlsx", read_only=True)["DEPs"]
                         .iter_rows(values_only=True))[3:],
                    columns=["Tissue", "Protein", "Uniprot", "Desc", "rho", "P", "Type"]).dropna(subset=["Tissue"])
ages = s.loc[s["Adrenal gland"] == 1, "Age (y)"].astype(float).values
d = deps[deps.Tissue == "Adrenal"].copy()
d["P"], d["rho"] = d.P.astype(float), d.rho.astype(float)
f = d[d.Protein == "FMO3"].iloc[0]
n = len(ages)
tt = f.rho * np.sqrt((n - 2) / (1 - f.rho ** 2))
fmo3_rows = deps[deps.Protein == "FMO3"][["Tissue", "rho", "P", "Type"]]
fmo3_up = fmo3_rows[fmo3_rows.Type == "Upregulated"]   # tissues listing FMO3 as rising with age
pd.DataFrame([dict(tissue="Adrenal", n=n, age_min=ages.min(), age_max=ages.max(), under_18=int((ages < 18).sum()),
                   rho=f.rho, p=f.P, p_t_approx=2 * tdist.sf(abs(tt), n - 2), type=f.Type,
                   rank_by_p=int((d.P < f.P).sum() + 1), tissues_listing_fmo3=";".join(sorted(fmo3_up.Tissue)),
                   tissues_fmo3_not_up=int(len(fmo3_rows) - len(fmo3_up)))]) \
    .to_csv(R / "ding_adrenal.tsv", sep="\t", index=False, float_format="%.6g")


def adult_bound(ages, rho, cutoff):
    """Smallest Spearman rho among donors >= cutoff given the full-sample rho (untied protein ranks). The full-sample
    centered cross-product of age ranks and protein ranks is fixed by rho; it splits into the excluded donors' part,
    the kept donors' own cross-product, and a shift term. The kept part is smallest when the excluded donors take the
    lowest protein ranks in age order, which also maximizes their own contribution."""
    x = rankdata(ages)
    n = len(ages)
    keep = ages >= cutoff
    m, k = keep.sum(), n - keep.sum()
    S_all = ((x - x.mean()) ** 2).sum()
    xk = rankdata(ages[keep])
    S_k = ((xk - xk.mean()) ** 2).sum()
    xe = x[~keep]
    ye = rankdata(xe, method="ordinal")
    contrib_ex = ((xe - x.mean()) * (ye - (n + 1) / 2)).sum()
    T_all, T_k = n * (n * n - 1) / 12, m * (m * m - 1) / 12
    C_kept = rho * np.sqrt(S_all * T_all) - contrib_ex - m * k * k / 4
    return C_kept / np.sqrt(S_k * T_k), int(m), int(k)


bt = []
for cut in [18, 20, 25, 30, 35]:
    b, m, k = adult_bound(ages, float(f.rho), cut)
    bt.append(dict(cutoff=cut, kept=m, excluded=k, min_rho=b))
B = pd.DataFrame(bt)
B.to_csv(R / "ding_bounds.tsv", sep="\t", index=False, float_format="%.6g")
print(B.to_string(), flush=True)
