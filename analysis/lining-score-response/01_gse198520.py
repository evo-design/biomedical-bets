"""Lining-gene score and TNF-blocker response in GSE198520: the apparent prediction and its non-specific controls.

Scores follow the original definition: counts per million (library = all genes in the table), percentile rank of
each gene across the 90 biopsies of the 45 patients with both visits in both public tables, mean over the genes of
the set. AUC compares good responders (EULAR "Responder") with non-responders at the baseline visit as labelled in
the deposited matrix (19 against 14); moderate responders are left out. Controls:
  - five housekeeping genes scored the same way, single genes, leave-one-gene-out, and each drug separately;
  - 5,000 random five-gene panels matched gene by gene on mean and SD of log2 CPM (15 x 10 bins, seed 20261225);
  - exploratory composition measures: log library size of the deposited column, and the share of NCBI's recount of the
    same biopsy (matched by correlation) that falls in genes absent from the deposited table (chiefly rRNA), with the
    lining score's AUC after regressing out these measures;
  - the same biopsies in NCBI's table, with libraries summed over genes shared with the deposited table or over the
    whole table (NCBI's visit labels are the opposite of the deposited ones, so its "post" samples are these biopsies).
  - the AUC of every expressed gene against its abundance, and the share of counts in the 100 most abundant genes.
  - the RNA integrity number (RIN) that the series matrix reports for most biopsies, by response group and against
    the share of counts in the 100 most abundant genes.
Writes results/gse198520_scores.tsv, results/gene_auc.tsv, results/matched_panels.tsv, results/gse198520.json and
results/input_sha256.tsv.
"""
import hashlib
import json

import numpy as np
import pandas as pd
from scipy import stats

from common import DATA, HOUSEKEEPING, LINING, RES, auc, deposited, gene_info, gse198520_meta, ncbi_raw, series_weeks

rows = []
for p in sorted(DATA.rglob("*")):
    if p.is_file() and ".part" not in p.name:
        rows.append((str(p.relative_to(DATA)), hashlib.sha256(p.read_bytes()).hexdigest()))
pd.DataFrame(rows, columns=["file", "sha256"]).to_csv(RES / "input_sha256.tsv", sep="\t", index=False)

meta = gse198520_meta()
dep = deposited(meta)
nc = ncbi_raw()
gi = gene_info()
sym = pd.Series(nc.index.map(gi.Symbol), index=nc.index)
nsym = nc[sym.notna().values].groupby(sym.dropna()).sum()          # NCBI counts per symbol (mapped IDs only)
shared = dep.index.intersection(nsym.index)

ok = meta[meta.index.isin(nc.columns)]
both = ok.donor.value_counts()[lambda s: s == 2].index
A = meta[meta.donor.isin(both)].copy()                              # 45 patients, 90 biopsies
out = {"patients": int(meta.donor.nunique()), "weeks": series_weeks("GSE198520", "!Series_summary", r"(\d+) weeks after"),
       "patients_both": int(A.donor.nunique()), "biopsies_both": int(len(A)), "deposited_genes": int(dep.shape[0]),
       "ncbi_ids": int(nc.shape[0]), "shared_genes": int(len(shared))}


def groups(when, labels=A):
    s = labels[labels.visit == when]
    return s.index[s.status == "Responder"], s.index[s.status == "Non-Responder"]


def score(cpm, genes, cols):
    return cpm.loc[genes, cols].T.rank(pct=True).mean(axis=1)


def auc_p(v, when="pre"):
    g, n = groups(when)
    return auc(v[g], v[n]), float(stats.mannwhitneyu(v[g], v[n], alternative="two-sided").pvalue)


g_pre, n_pre = groups("pre")
out["n_good"], out["n_non"] = len(g_pre), len(n_pre)

# ---- deposited matrix, original definition ----
cpm = dep[A.index] / dep[A.index].sum() * 1e6
lin, hk = score(cpm, LINING, A.index), score(cpm, HOUSEKEEPING, A.index)
out["lining_pre"], out["lining_pre_P"] = auc_p(lin)
out["lining_post"], _ = auc_p(lin, "post")
out["housekeeping_pre"], out["housekeeping_pre_P"] = auc_p(hk)
out["lining_minus_housekeeping_pre"], _ = auc_p(lin - hk)
pre_cols = A.index[A.visit == "pre"]
out["lining_pre_rank_within_pre"], _ = auc_p(score(cpm, LINING, pre_cols))
out["single_gene_pre"] = {g: auc_p(cpm.loc[g])[0] for g in LINING + HOUSEKEEPING + ["FN1"]}
out["leave_one_out_pre"] = {g: auc_p(score(cpm, [x for x in LINING if x != g], A.index))[0] for g in LINING}
out["by_drug_pre"] = {}
for drug, d in A[A.visit == "pre"].groupby("biologic"):
    gg, nn = d.index[d.status == "Responder"], d.index[d.status == "Non-Responder"]
    out["by_drug_pre"][drug] = {"auc": auc(lin[gg], lin[nn]), "n_good": len(gg), "n_non": len(nn)}

# ---- every expressed gene (at least 10 of the 90 biopsies with counts): AUC against abundance ----
ex = cpm[(dep[A.index] > 0).sum(axis=1) >= 10]
Gp, Np = ex[g_pre].to_numpy(), ex[n_pre].to_numpy()
dd = Gp[:, :, None] - Np[:, None, :]
gene_auc = pd.DataFrame({"auc": ((dd > 0).sum((1, 2)) + 0.5 * (dd == 0).sum((1, 2))) / (len(g_pre) * len(n_pre)),
                         "mean_log2cpm": np.log2(1 + ex).mean(axis=1)}, index=ex.index)
gene_auc["abundance_rank"] = gene_auc.mean_log2cpm.rank(ascending=False, method="first").astype(int)
gene_auc.sort_values("abundance_rank").to_csv(RES / "gene_auc.tsv", sep="\t", index_label="gene", float_format="%.6g")
top100 = gene_auc.index[gene_auc.abundance_rank <= 100]
share = dep.loc[top100, A.index].sum() / dep[A.index].sum()
out["genes_expressed"] = int(len(gene_auc))
out["gene_auc_median"] = float(gene_auc.auc.median())
out["gene_auc_below_0.3"] = float((gene_auc.auc < 0.3).mean())
out["top100_auc_median"] = float(gene_auc.loc[top100, "auc"].median())
out["top100_share_good"], out["top100_share_non"] = float(share[g_pre].median()), float(share[n_pre].median())
out["top100_share_auc"], out["top100_share_P"] = auc_p(share)
out["top100_mito"] = int(top100.str.startswith("MT-").sum())
out["abundance_rank"] = {k: int(gene_auc.loc[k, "abundance_rank"]) for k in LINING + HOUSEKEEPING + ["FN1"]}

# ---- matched random panels (deposited, genes shared with NCBI's table) ----
rng = np.random.default_rng(20261225)
X = dep.loc[shared, A.index]
lx = np.log2(1 + X / dep[A.index].sum() * 1e6)
nulls = {}
for universe in ["shared", "expressed"]:
    U = lx if universe == "shared" else lx[(X > 0).sum(axis=1) >= 10]
    bins = pd.DataFrame({"m": pd.qcut(U.mean(axis=1).rank(method="first"), 15, labels=False),
                         "s": pd.qcut(U.std(axis=1).rank(method="first"), 10, labels=False)})
    R = U.T.rank(pct=True)
    excl = set(LINING + HOUSEKEEPING)
    bg = np.zeros((5000, R.shape[0]))
    for g in LINING:
        pool = [x for x in bins.index[(bins.m == bins.loc[g, "m"]) & (bins.s == bins.loc[g, "s"])] if x not in excl]
        bg += R[rng.choice(pool, 5000)].to_numpy().T
    bg /= len(LINING)
    ri, ni = R.index.get_indexer(g_pre), R.index.get_indexer(n_pre)
    target = auc(R[LINING].mean(axis=1).iloc[ri], R[LINING].mean(axis=1).iloc[ni])
    d = bg[:, ri][:, :, None] - bg[:, ni][:, None, :]
    aucs = ((d > 0).sum((1, 2)) + 0.5 * (d == 0).sum((1, 2))) / (len(ri) * len(ni))
    nulls[universe] = aucs
    out[f"panels_{universe}"] = {"genes": int(U.shape[0]), "target": target, "ge": int((aucs >= target - 1e-12).sum()),
                                 "draws": 5000, "median": float(np.median(aucs))}
pd.DataFrame(nulls).to_csv(RES / "matched_panels.tsv", sep="\t", index_label="draw", float_format="%.6g")

# ---- exploratory composition measures ----
nonshared = ~sym.isin(dep.index).values
frac = nc.loc[nonshared, A.index].sum() / nc[A.index].sum()
rrna = sym.index[gi.type_of_gene.reindex(sym.index).eq("rRNA").values]
out["ncbi_nonshared_frac_median"] = float(frac.median())
out["ncbi_nonshared_frac_range"] = [float(frac.min()), float(frac.max())]
out["ncbi_rrna_share_of_nonshared"] = float(nc.loc[rrna, A.index].values.sum() / nc.loc[nonshared, A.index].values.sum())
# match each deposited biopsy to its NCBI profile (shared genes, gene-centred log CPM, Pearson)
ncs = nsym.loc[shared, A.index]
D = np.log2(1 + dep.loc[shared, A.index] / dep.loc[shared, A.index].sum() * 1e6)
N = np.log2(1 + ncs / ncs.sum() * 1e6)
keep = (dep.loc[shared, A.index].sum(axis=1) > 1000) & (ncs.sum(axis=1) > 1000)
D, N = D[keep], N[keep]
D, N = D.sub(D.mean(axis=1), axis=0), N.sub(N.mean(axis=1), axis=0)
C = pd.DataFrame(np.corrcoef(D.T.values, N.T.values)[:len(A), len(A):], index=A.index, columns=A.index)
best = C.idxmax(axis=1)
pre = A[A.visit == "pre"]
out["match_same_patient_other_label"] = int(((A.loc[best[pre.index], "donor"].values == pre.donor.values)
                                             & (A.loc[best[pre.index], "visit"].values == "post")).sum())
out["match_n"] = int(len(pre))
frac_dep = pd.Series(frac[best.values].values, index=best.index)   # composition of the same biopsy, by deposited GSM
loglib = np.log(dep[A.index].sum())
out["frac_pre"], out["frac_pre_P"] = auc_p(frac_dep)
out["loglib_pre"], out["loglib_pre_P"] = auc_p(loglib)
sel = g_pre.append(n_pre)
lab = np.r_[np.ones(len(g_pre), bool), np.zeros(len(n_pre), bool)]
out["spearman_lining_frac"] = float(stats.spearmanr(lin[sel], frac_dep[sel]).statistic)
out["spearman_lining_loglib"] = float(stats.spearmanr(lin[sel], loglib[sel]).statistic)
for grp, idx in (("good", g_pre), ("non", n_pre)):                  # the same correlations within each response group
    out[f"spearman_lining_frac_{grp}"] = float(stats.spearmanr(lin[idx], frac_dep[idx]).statistic)
    out[f"spearman_lining_loglib_{grp}"] = float(stats.spearmanr(lin[idx], loglib[idx]).statistic)
for name, cov in [("frac", np.c_[frac_dep[sel]]), ("loglib", np.c_[loglib[sel]]),
                  ("frac_loglib", np.c_[frac_dep[sel], loglib[sel]])]:
    Xd = np.c_[np.ones(len(sel)), cov]
    beta, *_ = np.linalg.lstsq(Xd, lin[sel].values, rcond=None)
    r = lin[sel].values - Xd @ beta
    out[f"lining_adjusted_{name}"] = auc(r[lab], r[~lab])
    out[f"lining_adjusted_{name}_P"] = float(stats.mannwhitneyu(r[lab], r[~lab], alternative="two-sided").pvalue)


# ---- RNA integrity number (RIN) of the baseline biopsies, where the series matrix reports one ----
rin = pd.to_numeric(A["rin"], errors="coerce")                     # "N/A" in the series matrix becomes missing
rg, rn = rin[g_pre].dropna(), rin[n_pre].dropna()
rsel = rin[sel].dropna().index
if len(rg) == 0 or len(rn) == 0:
    raise SystemExit("no RIN values for one of the response groups")
out["rin_n"], out["rin_n_good"], out["rin_n_non"] = int(len(rsel)), int(len(rg)), int(len(rn))
out["rin_median_good"], out["rin_median_non"] = float(rg.median()), float(rn.median())
out["rin_auc"] = auc(rg, rn)
out["rin_P"] = float(stats.mannwhitneyu(rg, rn, alternative="two-sided").pvalue)
out["spearman_rin_top100"] = float(stats.spearmanr(rin[rsel], share[rsel]).statistic)
out["spearman_rin_lining"] = float(stats.spearmanr(rin[rsel], lin[rsel]).statistic)

# ---- the same scores in NCBI's table (its labels are the opposite of the deposited ones) ----
for libname, lib in [("shared", nsym.loc[shared, A.index].sum()), ("whole", nsym[A.index].sum())]:
    ncpm = nsym[A.index] / lib * 1e6
    s = score(ncpm, LINING, A.index)
    lab_ncbi = A.copy()
    for when in ["pre", "post"]:
        g, n = groups(when, lab_ncbi)
        out[f"ncbi_{libname}_{when}"] = auc(s[g], s[n])

pd.DataFrame({"donor": A.donor, "visit": A.visit, "status": A.status, "biologic": A.biologic, "lining": lin,
              "housekeeping": hk, "loglib": loglib, "top100_share": share, "ncbi_nonshared_frac_matched": frac_dep}).to_csv(
    RES / "gse198520_scores.tsv", sep="\t", index_label="gsm", float_format="%.6g")
json.dump(out, open(RES / "gse198520.json", "w"), indent=1)
print(json.dumps(out, indent=1))
