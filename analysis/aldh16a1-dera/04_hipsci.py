"""Step 4: a germline test in HipSci induced pluripotent stem cell lines (Mirauta et al. 2020).

rs13394 is the published lead variant for ALDH16A1 RNA and protein in HipSci; its T allele lowers ALDH16A1. If
ALDH16A1 sets DERA protein, the ALDH16A1-lowering allele should lower DERA protein without changing DERA RNA (DERA is
on chromosome 12, ALDH16A1 on chromosome 19). Models: linear regression of each outcome on allele dosage, each donor
given equal total weight, donor-clustered standard errors, two-sided t tests with donors - 1 degrees of freedom.
Covariates: proteomic batch, sex, feeder-free culture, median log2 protein loading, and five genotype components
computed from the supplied genotype subset outside chromosomes 12, 19, and X.
"""
import sys
import zipfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
import pandas as pd
from scipy.stats import t as tdist

from common import DL, write_tsv

W = DL / "hipsci"
F = "elife-57390-fig"
ALDH16A1_ENSG, DERA_ENSG = "ENSG00000161618", "ENSG00000023697"
ALDH16A1_UP, DERA_UP, HPRT1_UP = "Q8IZ83", "Q9Y315", "P00492"


def read(i):
    return pd.read_table(W / f"{F}1-data{i}.xls", index_col=0, low_memory=False)


d = read(1)                                                       # line annotations
r = read(2).T.loc[d["Public name"]].set_axis(d.index).astype(float)                 # RNA (supplied scale)
p = read(3).T.loc[d.index].replace("None", np.nan).apply(pd.to_numeric, errors="coerce")  # protein intensities
with zipfile.ZipFile(W / "Hipsci_genotype_subset.zip") as z:
    g = pd.read_csv(z.open("hipsci_202_snp_df_eQTL.txt.gz"), compression="gzip", index_col=0)
g = g.loc[d["Public name"]].set_axis(d.index)
q = pd.read_table(W / f"{F}2-data2.xls")
lead = q[q.protein_id == ALDH16A1_UP].iloc[0]
assert lead.snp_rsid == "rs13394"
d["G"] = g[lead.snp_id]                       # dosage of the allele counted in the genotype table
assert np.isclose(d.G.mean() / 2, 1 - lead.maf_hipsci, atol=1e-5)
assert d.groupby("Donor").G.nunique().max() == 1
other = g[[c for c in g if c.split("_")[0] not in ("19", "12", "X")]]
z = other.groupby(d.Donor).mean()
z = ((z - z.mean()) / z.std()).fillna(0).values
pcs = pd.DataFrame(np.linalg.eigh(z @ z.T)[1][:, -5:], index=sorted(d.Donor.unique()),
                   columns=[f"pc{j}" for j in range(5)])
d = d.join(pcs, on="Donor")
d["A_RNA"] = r[ALDH16A1_ENSG]
d["D_RNA"] = r[DERA_ENSG]
d["A_Prot"] = np.log2(p[ALDH16A1_UP])
d["D_Prot"] = np.log2(p[DERA_UP])
d["H_Prot"] = np.log2(p[HPRT1_UP])
d["loading"] = np.log2(p.median(axis=1))
outcomes = ["A_RNA", "A_Prot", "D_RNA", "D_Prot"]
assert d[outcomes + ["G"]].notna().all().all() and d.Donor.nunique() == 151

# The genotype column counts the allele that raises ALDH16A1; report effects per ALDH16A1-lowering allele.
check = np.polyfit(d.G, d.A_RNA, 1)[0]
sign = -1.0 if check > 0 else 1.0
d["L"] = sign * d.G + (2 if sign < 0 else 0)  # number of ALDH16A1-lowering alleles (0, 1, 2)


def fitter(f, features, equal=True):
    """Return a function giving the allele effect on each column of Y (donor-weighted OLS, clustered SE)."""
    zc = pd.get_dummies(f[features], dtype=float, drop_first=True).values if features else np.empty((len(f), 0))
    Z = np.c_[np.ones(len(f)), zc]
    x = f.L.values.astype(float)
    donors = pd.get_dummies(f.Donor, dtype=float).values
    w = donors @ (1 / donors.sum(0)) if equal else np.ones(len(f))
    Am = np.c_[x, Z]
    n, k, m = len(f), np.linalg.matrix_rank(Am), donors.shape[1]
    proj = np.linalg.pinv(Am * np.sqrt(w[:, None])) * np.sqrt(w)

    def estimate(Y):
        Y = np.asarray(Y, float)
        b = proj @ Y
        u = Y - Am @ b
        score = donors.T @ (u * proj[0, :, None])
        se = np.sqrt((score ** 2).sum(0) * (m / (m - 1)) * ((n - 1) / (n - k)))
        tt = b[0] / se
        return pd.DataFrame(dict(beta=b[0], se=se, t=tt, p=2 * tdist.sf(np.abs(tt), m - 1), n=n, donors=m))
    return estimate


base = ["batch", "Gender", "feederfree", "loading"]
adj = base + list(pcs)
rows = []
for label, f, feats, equal in [("raw", d, [], True), ("adjusted", d, adj, True),
                               ("extra_age_channel", d, adj + ["Age", "channel"], True),
                               ("one_line_per_donor", d[~d.Donor.duplicated()], adj, True),
                               ("lines_equal_weight", d, adj, False),
                               ("without_smallest_group", d[d.L < 2] if (d.L == 2).sum() < (d.L == 0).sum()
                                else d[d.L > 0], adj, True)]:
    f = f.copy()
    f["channel"] = f.channel.astype(str)
    for tag, extra, targets in [("total", [], outcomes + ["H_Prot"]), ("DERA_RNA_adjusted", ["D_RNA"], ["D_Prot"]),
                                ("both_RNAs", ["D_RNA", "A_RNA"], ["D_Prot"]),
                                ("plus_ALDH16A1_protein", ["D_RNA", "A_Prot"], ["D_Prot"])]:
        res = fitter(f, feats + extra, equal)(f[targets].values)
        res.insert(0, "outcome", targets)
        res.insert(0, "covariates", tag)
        res.insert(0, "model", label)
        rows.append(res)
gen = pd.concat(rows, ignore_index=True)
gen["percent_per_allele"] = np.where(gen.outcome.str.endswith("Prot"), (2 ** gen.beta - 1) * 100, np.nan)
gen["ci_low_pct"] = np.where(gen.outcome.str.endswith("Prot"),
                             (2 ** (gen.beta - tdist.ppf(0.975, gen.donors - 1) * gen.se) - 1) * 100, np.nan)
gen["ci_high_pct"] = np.where(gen.outcome.str.endswith("Prot"),
                              (2 ** (gen.beta + tdist.ppf(0.975, gen.donors - 1) * gen.se) - 1) * 100, np.nan)
write_tsv(gen, "hipsci_models.tsv")

# genotype groups (raw means) and DERA protein residual after DERA RNA and covariates, for the figure
grp = d.groupby("L").agg(donors=("Donor", "nunique"), lines=("Donor", "size")).reset_index()
for col in ["D_Prot", "A_Prot", "D_RNA", "A_RNA"]:
    cov = np.c_[np.ones(len(d)), pd.get_dummies(d[adj + (["D_RNA"] if col == "D_Prot" else [])], dtype=float,
                                                drop_first=True).values]
    b = np.linalg.lstsq(cov, d[col].values, rcond=None)[0]
    d[col + "_resid"] = d[col].values - cov @ b
lines_out = d[["Donor", "L", "D_Prot_resid", "A_Prot_resid", "D_RNA_resid", "A_RNA_resid"]].copy()
lines_out = lines_out.sort_values(["L", "Donor"]).reset_index(drop=True)
lines_out["Donor"] = pd.factorize(lines_out["Donor"])[0] + 1          # anonymous donor numbers
write_tsv(lines_out, "hipsci_lines.tsv")
write_tsv(grp, "hipsci_groups.tsv")

# leave one donor out, DERA protein given DERA RNA
loo = []
for donor in sorted(d.Donor.unique()):
    dd = d[d.Donor != donor]
    e = fitter(dd, adj + ["D_RNA"])(dd[["D_Prot"]].values).iloc[0]
    loo.append([e.beta, e.p])
loo = pd.DataFrame(loo, columns=["beta", "p"])
write_tsv(pd.DataFrame({"stat": ["min", "median", "max"], "beta": [loo.beta.min(), loo.beta.median(), loo.beta.max()],
                        "p": [loo.p.min(), loo.p.median(), loo.p.max()]}), "hipsci_leave_one_donor_out.tsv")

# how unusual is DERA among all proteins for this variant (total protein, |t| rank)
x = np.log2(p)
x = x.loc[:, np.isfinite(x).all(axis=0)]
res = fitter(d, adj)(x.values)
res["protein"] = x.columns
res["rank"] = res.t.abs().rank(ascending=False, method="min").astype(int)
res["tested"] = len(x.columns)
write_tsv(res[(res["rank"] <= 10) | res.protein.isin([ALDH16A1_UP, DERA_UP, HPRT1_UP])].sort_values("rank"),
          "hipsci_protein_ranks.tsv")
print(gen[(gen.model == "adjusted")].round(4).to_string(index=False))
print(res[res.protein.isin([ALDH16A1_UP, DERA_UP, HPRT1_UP])][["protein", "t", "rank", "tested"]])
