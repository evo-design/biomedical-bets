#!/usr/bin/env python3
"""Pooled RPL22 NJ usage, NJ / (NJ + canonical) summed over all samples (no depth filter), per GTEx tissue and per
TCGA project, with each TCGA project's read length; and TCGA primary tumours against adjacent normal tissue within each
project (bootstrap 95% CI over samples of the log2 ratio of pooled usage).
Outputs (results/): gtex_tissue_pooled.tsv, gtex_tissue_pooled_2x76.tsv, gtex_by_readlength.tsv, tcga_project_pooled.tsv,
tcga_project_by_readlength.tsv, tumour_vs_gtex_matched.tsv, tcga_tumour_vs_normal.tsv."""
import numpy as np
import polars as pl

from rpl import INTER, write_tsv

CML = "Cells - Leukemia cell line (CML)"
N_BOOT = 2000
g = pl.read_parquet(INTER / "gtex_per_sample.parquet").filter(pl.col("SMTSD").is_not_null())
t = pl.read_parquet(INTER / "tcga_per_sample.parquet")


def pooled(df, key):
    return (df.group_by([key], maintain_order=True)
              .agg(pl.len().alias("n"), pl.col("c").sum().alias("c"), pl.col("canon").sum().alias("canon"),
                   (pl.col("c") >= 1).sum().alias("n_c_ge1"), pl.col("canon").median().alias("median_canon"),
                   pl.col("read_length").median().alias("median_read_length"),
                   pl.col("read_length").min().alias("min_read_length"),
                   pl.col("read_length").max().alias("max_read_length"))
              .with_columns((pl.col("c") / (pl.col("c") + pl.col("canon"))).alias("pooled_psi")))


G = pooled(g, "SMTSD").with_columns((pl.col("SMTSD") == CML).alias("cancer_line")).sort("SMTSD")
write_tsv(G, "gtex_tissue_pooled.tsv")
# GTEx tissues restricted to the 2x76-nt samples (the main GTEx read length)
g76 = g.filter(pl.col("read_length") == 152)
G76 = pooled(g76, "SMTSD").with_columns((pl.col("SMTSD") == CML).alias("cancer_line")).sort("SMTSD")
write_tsv(G76, "gtex_tissue_pooled_2x76.tsv")
# GTEx samples sequenced with longer reads (2x101 and 2x250 nt) against 2x76-nt samples of the same tissues:
# expected NJ reads in the long-read samples if they used the NJ at their tissue's 2x76 pooled share
gl = g.filter(pl.col("read_length").is_in([202.0, 500.0]) & (pl.col("SMTSD") != CML))
psi76 = G76.select("SMTSD", pl.col("pooled_psi").alias("psi76"))
gl = gl.join(psi76, on="SMTSD", how="left", coalesce=True)
rows = []
for rl, s_ in [(None, gl)] + [(v, gl.filter(pl.col("read_length") == v)) for v in (202.0, 500.0)]:
    exp = float((s_["canon"] * s_["psi76"] / (1 - s_["psi76"])).sum())
    rows.append(dict(read_length="202+500" if rl is None else str(int(rl)), n=s_.height,
                     n_tissues=s_["SMTSD"].n_unique(), c=int(s_["c"].sum()), canon=int(s_["canon"].sum()),
                     pooled_psi=float(s_["c"].sum() / (s_["c"].sum() + s_["canon"].sum())), expected_c=exp,
                     obs_over_exp=float(s_["c"].sum() / exp)))
n76 = g76.filter(pl.col("SMTSD") != CML)
rows.append(dict(read_length="152", n=n76.height, n_tissues=n76["SMTSD"].n_unique(), c=int(n76["c"].sum()),
                 canon=int(n76["canon"].sum()), pooled_psi=float(n76["c"].sum() / (n76["c"].sum() + n76["canon"].sum())),
                 expected_c=None, obs_over_exp=None))
write_tsv(pl.DataFrame(rows), "gtex_by_readlength.tsv")


def rl_class_expr(col="read_length"):
    """Per-sample read-length class from STAR's average input read length (both mates summed for paired runs)."""
    r = pl.col(col)
    return (pl.when((r >= 140) & (r <= 160)).then(pl.lit("2x75/2x76"))
              .when((r >= 90) & (r <= 110)).then(pl.lit("2x48/2x50"))
              .when((r >= 70) & (r <= 80)).then(pl.lit("1x76"))
              .otherwise(pl.lit("other")))


t = t.with_columns(rl_class_expr().alias("rl_class"))
tp = t.filter(pl.col("case_rep"))
TP = pooled(tp, "project").sort("project")
maj = (tp.group_by(["project", "rl_class"]).len().sort(["project", "len", "rl_class"], descending=[False, True, False])
         .group_by("project", maintain_order=True).agg(pl.col("rl_class").first().alias("majority_class"),
                                                       (pl.col("len").first() / pl.col("len").sum()).alias("majority_share")))
TP = TP.join(maj, on="project", how="left", coalesce=True)
write_tsv(TP, "tcga_project_pooled.tsv")
# the same, split by each sample's read-length class (groups of >= 20 tumours)
TPC = (tp.group_by(["project", "rl_class"], maintain_order=True)
         .agg(pl.len().alias("n"), pl.col("c").sum().alias("c"), pl.col("canon").sum().alias("canon"),
              pl.col("canon").median().alias("median_canon"))
         .with_columns((pl.col("c") / (pl.col("c") + pl.col("canon"))).alias("pooled_psi"))
         .filter(pl.col("n") >= 20).sort("project", "rl_class"))
write_tsv(TPC, "tcga_project_by_readlength.tsv")

# tumour vs adjacent normal (one sample of each kind per case; see below), projects with >= 10 normals;
# "all" uses every such sample, "matched" keeps only samples in the project's most common read-length class





def boot_ratio(tc, tk, nc, nk, seed, n_donor=None):
    """Bootstrap 95% CI of log2(pooled tumour share / pooled normal share). Tumours are resampled one sample per case.
    If n_donor (donor labels of the normal samples) is given, normal samples are resampled by donor, keeping all of a
    donor's samples together, since GTEx donors give several tissues."""
    rng = np.random.default_rng(seed)
    if n_donor is not None:
        _, inv = np.unique(np.asarray(n_donor), return_inverse=True)
        dc, dk = np.bincount(inv, weights=nc), np.bincount(inv, weights=nk)   # NJ and canonical reads per donor
    else:
        dc, dk = nc, nk
    bs = np.empty(N_BOOT)
    for b in range(N_BOOT):
        ii = rng.integers(0, len(tc), len(tc))
        jj = rng.integers(0, len(dc), len(dc))
        a = tc[ii].sum() / max(1, tc[ii].sum() + tk[ii].sum())
        z = dc[jj].sum() / max(1, dc[jj].sum() + dk[jj].sum())
        bs[b] = np.log2((a + 1e-6) / (z + 1e-6))
    return np.percentile(bs, [2.5, 97.5])


# tissue-matched tumour (TCGA, 2x75/2x76 nt, one per case) against GTEx normal tissue (2x76 nt): same read length
PAIRS = [("STAD", "Stomach", ["Stomach"]),
         ("OV", "Ovary", ["Ovary"]),
         ("ESCA", "Esophagus mucosa", ["Esophagus - Mucosa"]),
         ("GBM", "Brain (13 regions)", [v for v in G76["SMTSD"].to_list() if v.startswith("Brain")])]
rows = []
for i, (proj, label, tissues) in enumerate(PAIRS):
    T_ = tp.filter((pl.col("project") == proj) & (pl.col("rl_class") == "2x75/2x76"))
    N_ = g76.filter(pl.col("SMTSD").is_in(tissues))
    tc, tk = T_["c"].to_numpy(), T_["canon"].to_numpy()
    nc, nk = N_["c"].to_numpy(), N_["canon"].to_numpy()
    pt = tc.sum() / (tc.sum() + tk.sum())
    pn = nc.sum() / (nc.sum() + nk.sum())
    lo, hi = boot_ratio(tc, tk, nc, nk, 2000 + i, N_["SUBJID"].to_numpy())
    rows.append(dict(project=proj, normal=label, n_tissues=len(tissues), n_T=T_.height, n_N=N_.height,
                     n_N_donors=N_["SUBJID"].n_unique(),
                     c_T=int(tc.sum()), canon_T=int(tk.sum()), c_N=int(nc.sum()), canon_N=int(nk.sum()), psi_T=pt,
                     psi_N=pn, ratio=pt / pn, log2_T_over_N=float(np.log2(pt / pn)), lo95=float(lo), hi95=float(hi)))
# all four together, and all 2x75/2x76 tumours against all 2x76 GTEx normal tissue
T_ = tp.filter(pl.col("rl_class") == "2x75/2x76")
N_ = g76.filter(pl.col("SMTSD") != CML)
for label, Tsel, Nsel in (("all 2x75 tumours vs all 2x76 GTEx normal", T_, N_),):
    tc, tk = Tsel["c"].to_numpy(), Tsel["canon"].to_numpy()
    nc, nk = Nsel["c"].to_numpy(), Nsel["canon"].to_numpy()
    pt = tc.sum() / (tc.sum() + tk.sum())
    pn = nc.sum() / (nc.sum() + nk.sum())
    lo, hi = boot_ratio(tc, tk, nc, nk, 2100, Nsel["SUBJID"].to_numpy())
    rows.append(dict(project="ALL_2x75", normal=label, n_tissues=Nsel["SMTSD"].n_unique(), n_T=Tsel.height,
                     n_N=Nsel.height, n_N_donors=Nsel["SUBJID"].n_unique(), c_T=int(tc.sum()), canon_T=int(tk.sum()), c_N=int(nc.sum()), canon_N=int(nk.sum()),
                     psi_T=pt, psi_N=pn, ratio=pt / pn, log2_T_over_N=float(np.log2(pt / pn)), lo95=float(lo),
                     hi95=float(hi)))
write_tsv(pl.DataFrame(rows), "tumour_vs_gtex_matched.tsv")

# one sample per case for each kind: the primary tumour chosen in step 02 (case_rep, most junction coverage) and,
# by the same rule, one adjacent normal sample per case
nrep = (t.filter(pl.col("kind") == "adjacent_normal")
         .sort(["case_id", "junction_coverage", "rail_id"], descending=[False, True, False])
         .unique("case_id", keep="first", maintain_order=True)["rail_id"])
x = t.filter(((pl.col("kind") == "primary_tumour") & pl.col("case_rep"))
             | ((pl.col("kind") == "adjacent_normal") & pl.col("rail_id").is_in(nrep)))
rows = []
projects = sorted(x.filter(pl.col("kind") == "adjacent_normal").group_by("project").len()
                  .filter(pl.col("len") >= 10)["project"].to_list())
for i, proj in enumerate(projects):
    s_all = x.filter(pl.col("project") == proj)
    mc = (s_all.group_by("rl_class").len().sort(["len", "rl_class"], descending=[True, False])["rl_class"][0])
    for scope, s in (("all", s_all), ("matched", s_all.filter(pl.col("rl_class") == mc))):
        T_ = s.filter(pl.col("kind") == "primary_tumour")
        N_ = s.filter(pl.col("kind") == "adjacent_normal")
        tc, tk = T_["c"].to_numpy(), T_["canon"].to_numpy()
        nc, nk = N_["c"].to_numpy(), N_["canon"].to_numpy()
        pt = tc.sum() / (tc.sum() + tk.sum())
        pn = nc.sum() / (nc.sum() + nk.sum())
        lo, hi = boot_ratio(tc, tk, nc, nk, 1000 + i)
        rows.append(dict(project=proj, scope=scope, read_length_class=mc,
                         n_T=T_.height, n_N=N_.height, c_T=int(tc.sum()), canon_T=int(tk.sum()), c_N=int(nc.sum()),
                         canon_N=int(nk.sum()), psi_T=pt, psi_N=pn,
                         log2_T_over_N=float(np.log2((pt + 1e-6) / (pn + 1e-6))),
                         lo95=float(lo), hi95=float(hi), includes_parity=bool(lo <= 0 <= hi)))
TN = pl.DataFrame(rows).sort(["scope", "log2_T_over_N"], descending=[False, True])
write_tsv(TN, "tcga_tumour_vs_normal.tsv")
with pl.Config(tbl_rows=100, tbl_width_chars=220, tbl_cols=16):
    print(G.filter(pl.col("n") >= 10).select("SMTSD", "n", "c", "canon", "pooled_psi", "median_read_length")
          .sort("pooled_psi"))
    print(TP.select("project", "n", "c", "canon", "pooled_psi", "majority_class", "majority_share").sort("pooled_psi"))
    print(TPC)
    print(TN)
