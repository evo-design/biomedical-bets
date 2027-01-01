"""Step 1. How much of each SomaScan assay's plasma-CSF correlation could one shared cis-pQTL produce?

Inputs: Farinas et al. 2025 ST2/ST3 (paired plasma-CSF Pearson r for 2,304 assays in three cohorts) and Puerta et al.
2026 Supplementary Table 29 (CSF cis-pQTL lead variants with the same variant's effect in WashU plasma).

For each assay with a cis row we take the variant's partial correlation with the protein signal in each fluid,
r = sign(beta) * |t| / sqrt(t^2 + n) (the beta sign is used because the t statistics in Table 29 are signed to a
different allele in about half the rows). If CSF = a*G + e1 and plasma = b*G + e2 with G independent of (e1, e2), the
cross-fluid correlation is r_CSF*r_plasma + rho_e*sqrt((1 - r_CSF^2)(1 - r_plasma^2)); r_g = r_CSF*r_plasma is the
part one shared variant produces with no exchange between the fluids, and rho_e is the implied correlation within a
genotype. The strength proxy |r_g| is tested against the observed r by Spearman correlation.
"""
import numpy as np
import pandas as pd
from scipy import stats

from common import COHORTS, farinas, puerta_table29, write_tsv

rng = np.random.default_rng(20261226)

f = farinas()
t = puerta_table29()
print("Table 29 rows", len(t), "; pQTL types", t.pQTL_Type.value_counts().to_dict())
cis = t[t.pQTL_Type == "CIS"].copy()
if cis.SeqId.duplicated().any():
    raise ValueError("duplicated SeqId among cis rows")

j = f.merge(cis, on="SeqId", how="inner", suffixes=("", "_p"))
n_cis = len(j)
j = j[(j.UniProt == j.UniProt_p) & (j.A1 == j.pA1) & (j.A2 == j.pA2)]
j = j.dropna(subset=["T_STAT", "pT", "OBS_CT", "pN", "BETA", "pBETA"] + COHORTS).copy()
print(f"Farinas assays with a cis row {n_cis}; matched (same UniProt, same alleles, both fluids) {len(j)}")
if not 450 <= len(j) <= 550:
    raise ValueError(f"unexpected number of matched assays: {len(j)}")

j["r_csf"] = np.sign(j.BETA) * j.T_STAT.abs() / np.sqrt(j.T_STAT ** 2 + j.OBS_CT)
j["r_pl"] = np.sign(j.pBETA) * j.pT.abs() / np.sqrt(j.pT ** 2 + j.pN)
j["r_g"] = j.r_csf * j.r_pl
j["proxy"] = j.r_g.abs()
den = np.sqrt((1 - j.r_csf ** 2) * (1 - j.r_pl ** 2))
for c in COHORTS:
    j[f"share_{c}"] = j.r_g / j[c]
    j[f"within_{c}"] = (j[c] - j.r_g) / den
# t and beta signs disagree in some rows (the t statistic follows a different allele); count for the README
conf_csf = (np.sign(j.T_STAT) != np.sign(j.BETA)).sum()
conf_pl = (np.sign(j.pT) != np.sign(j.pBETA)).sum()
print(f"rows where the t sign differs from the beta sign: CSF {conf_csf}, plasma {conf_pl}")
write_tsv(pd.DataFrame([dict(n_table29=len(t), n_farinas_with_cis=n_cis, n_matched=len(j), t_beta_sign_conflict_csf=conf_csf,
                             t_beta_sign_conflict_plasma=conf_pl, n_farinas_assays=len(f),
                             n_farinas_peripheral=int((f.SourceAnnotation == "Peripheral").sum()))]), "counts.tsv")

cols = ["SeqId", "EntrezGeneSymbol", "UniProt", "SourceAnnotation", "RSID", "A1", "A2", "A1_FREQ", "OBS_CT", "BETA",
        "T_STAT", "pN", "pBETA", "pT", "r_csf", "r_pl", "r_g", "proxy"] + COHORTS + \
       [f"share_{c}" for c in COHORTS] + [f"within_{c}" for c in COHORTS]
j = j.sort_values("SeqId").reset_index(drop=True)
write_tsv(j[cols].rename(columns={"EntrezGeneSymbol": "gene"}), "assays_matched.tsv")

# ---------------------------------------------------------------- the relation, per cohort
rows = []
for c in COHORTS:
    y = j[["proxy", "r_g", c, f"share_{c}", f"within_{c}"]].dropna()
    rho = stats.spearmanr(y.proxy, y[c])
    bs = []
    for _ in range(2000):
        k = rng.integers(0, len(y), len(y))
        bs.append(stats.spearmanr(y.proxy.values[k], y[c].values[k]).statistic)
    lo, hi = np.percentile(bs, [2.5, 97.5])
    hi_p = y[y.proxy >= 0.25]; lo_p = y[y.proxy < 0.05]
    slope, icpt = np.polyfit(y.r_g, y[c], 1)
    strong = y[y[c] > 0.7]
    ctrl = y[y.r_g.abs() < 0.01]
    resid_rho = stats.spearmanr(y[f"within_{c}"], y.proxy).statistic
    rows.append(dict(cohort=c, n=len(y), rho=rho.statistic, rho_p=rho.pvalue, rho_lo=lo, rho_hi=hi,
                     n_proxy_ge025=len(hi_p), median_r_proxy_ge025=hi_p[c].median(),
                     median_share_proxy_ge025=hi_p[f"share_{c}"].median(),
                     n_proxy_lt005=len(lo_p), median_r_proxy_lt005=lo_p[c].median(),
                     summed_share=y.r_g.sum() / y[c].sum(), ols_slope=slope, ols_intercept=icpt,
                     n_r_gt07=len(strong), median_share_r_gt07=strong[f"share_{c}"].median(),
                     median_within_r_gt07=strong[f"within_{c}"].median(),
                     n_within_gt1_r_gt07=int((strong[f"within_{c}"] > 1).sum()),
                     n_ctrl=len(ctrl), ctrl_median_share=ctrl[f"share_{c}"].median(),
                     rho_within_vs_proxy=resid_rho))
rel = pd.DataFrame(rows)
print(rel.round(4).T.to_string())
write_tsv(rel, "proxy_relation.tsv")

# sensitivity: rows in which the t and beta signs agree in both fluids
k = j[(np.sign(j.T_STAT) == np.sign(j.BETA)) & (np.sign(j.pT) == np.sign(j.pBETA))]
sens = pd.DataFrame([dict(cohort=c, n=len(k), rho=stats.spearmanr(k.proxy, k[c]).statistic) for c in COHORTS])
print("sign-concordant rows:", sens.round(4).to_dict("records"))
write_tsv(sens, "proxy_relation_concordant_rows.tsv")

# binned medians for the figure (fixed bin edges)
edges = [0, 0.05, 0.1, 0.25, 0.5, 1.0]
j["bin"] = pd.cut(j.proxy, edges, right=False, labels=False)
b = j.groupby("bin").agg(n=("SeqId", "size"), proxy_median=("proxy", "median"),
                         **{f"median_{c}": (c, "median") for c in COHORTS}).reset_index()
b["lo"] = [edges[i] for i in b.bin]; b["hi"] = [edges[i + 1] for i in b.bin]
write_tsv(b, "proxy_bins.tsv")

# Stanford r bins: summed genetic share by strength of coupling
rb = [-1, 0.3, 0.5, 0.7, 1.01]
j["rbin"] = pd.cut(j.Stanford, rb, right=False, labels=False)
s = j.groupby("rbin").apply(lambda d: pd.Series(dict(n=len(d), r_sum=d.Stanford.sum(), rg_sum=d.r_g.sum(),
                                                     median_within=d.within_Stanford.median())),
                            include_groups=False).reset_index()
s["share"] = s.rg_sum / s.r_sum
s["lo"] = [rb[i] for i in s.rbin]; s["hi"] = [rb[i + 1] for i in s.rbin]
print(s.round(3).to_string(index=False))
write_tsv(s, "share_by_r_bin.tsv")

# ---------------------------------------------------------------- the two most correlated proteins
v = []
for gname in ["VTN", "COL6A1"]:
    x = j[j.EntrezGeneSymbol == gname]
    if len(x) != 1:
        raise ValueError(f"{gname}: expected one matched assay, found {len(x)}")
    x = x.iloc[0]
    for c in COHORTS:
        v.append(dict(gene=gname, SeqId=x.SeqId, variant=x.RSID, cohort=c, r_obs=x[c], r_csf=x.r_csf, r_plasma=x.r_pl,
                      r_g=x.r_g, share=x[f"share_{c}"], within=x[f"within_{c}"]))
v = pd.DataFrame(v)
print(v.round(4).to_string(index=False))
write_tsv(v, "vtn_col6a1_share.tsv")
# rank of each by r_g among matched assays
rk = j.sort_values("r_g", ascending=False).reset_index(drop=True)
ranks = pd.DataFrame([dict(gene=g, rank_rg=int(rk.index[rk.EntrezGeneSymbol == g][0]) + 1, n=len(rk))
                      for g in ["VTN", "COL6A1"]])
write_tsv(ranks, "vtn_col6a1_rg_rank.tsv")

# comparator: other assays with r > 0.7
comp = []
for c in COHORTS:
    y = j[(j[c] > 0.7) & (~j.EntrezGeneSymbol.isin(["VTN", "COL6A1"]))]
    comp.append(dict(cohort=c, n=len(y), median_share=y[f"share_{c}"].median(), median_within=y[f"within_{c}"].median()))
write_tsv(pd.DataFrame(comp), "comparator_r_gt07.tsv")
print(pd.DataFrame(comp).round(3).to_string(index=False))

# ---------------------------------------------------------------- Farinas's strongly correlated peripheral proteins
f2 = f.merge(j[["SeqId", "RSID", "r_g"]], on="SeqId", how="left")
per = f2[f2.SourceAnnotation == "Peripheral"]
s07 = per[per.Stanford > 0.7].copy()
s07["share"] = s07.r_g / s07.Stanford
s07 = s07.sort_values("Stanford", ascending=False)
write_tsv(s07[["SeqId", "EntrezGeneSymbol", "UniProt", "Stanford", "Knight", "GNPC", "RSID", "r_g", "share"]],
          "peripheral_r_gt07.tsv")
print(f"peripheral assays {len(per)}; Stanford r > 0.7: {len(s07)}; with a matched cis row {int(s07.r_g.notna().sum())};"
      f" share >= 0.5: {int((s07.share >= 0.5).sum())}: {sorted(s07.loc[s07.share >= 0.5, 'EntrezGeneSymbol'])}")
