#!/usr/bin/env python3
"""Paired tumour / adjacent-normal tests for the GNAS neojunction (NJ), a positive control for Kwok et al.'s per-sample
rule (EGFRvIII), and the rule applied to the paper's other public junction (RPL22) in the same data.

Paired test: for each TCGA project with at least 15 donors having a primary tumour and an adjacent normal library,
both with at least 1,000 local reads (first library per donor and sample type by rail_id), a one-sided Wilcoxon
signed-rank test of tumour minus normal usage on the non-zero differences (p = 1 when fewer than 5), Benjamini-Hochberg
across projects. A project is
tumour-biased when q < 0.05 and the median difference is positive. Positive control: tumour NJ reads doubled on
average by adding Poisson(NJ) reads (seed 139), the test rerun, and the share of projects detected recorded.
Outputs (results/): paired_signs.tsv, paired_observed.tsv, paired_spike2x.tsv, egfrviii_control.tsv, rpl22_kwok_rule.tsv."""
import numpy as np
import polars as pl
from scipy.stats import binomtest, wilcoxon
from statsmodels.stats.multitest import multipletests

from gnas import INTER, KWOK12, KWOK_GTEX, KWOK_TCGA, MIN_LOCAL, SEED, kwok_judge, wilson, write_tsv

t = pl.read_parquet(INTER / "tcga_per_sample.parquet")
g = pl.read_parquet(INTER / "gtex_per_sample.parquet")
t = t.with_columns((pl.col("nj") + pl.col("can")).alias("depth"))
t = t.with_columns((pl.col("nj") / pl.col("depth")).alias("usage"))
tp = t.filter(pl.col("sample_type").is_in(["Primary Tumor", "Solid Tissue Normal"])).sort("rail_id")
first = tp.unique(["donor", "sample_type"], keep="first", maintain_order=True)


def pairs(study):
    d = first.filter(pl.col("study") == study)
    tu = d.filter(pl.col("sample_type") == "Primary Tumor").select("donor", pl.col("nj").alias("nj_t"),
                                                                   pl.col("can").alias("can_t"), pl.col("depth").alias("dep_t"))
    no = d.filter(pl.col("sample_type") == "Solid Tissue Normal").select("donor", pl.col("usage").alias("u_n"),
                                                                         pl.col("depth").alias("dep_n"))
    return (tu.join(no, on="donor", how="inner").filter((pl.col("dep_t") >= MIN_LOCAL) & (pl.col("dep_n") >= MIN_LOCAL))
              .sort("donor"))


# sign counts in prostate and liver
sg = []
for st in ("PRAD", "LIHC"):
    a = pairs(st)
    dlt = (a["nj_t"] / (a["nj_t"] + a["can_t"]) - a["u_n"]).to_numpy()
    hi, lo = int((dlt > 0).sum()), int((dlt < 0).sum())
    sg.append(dict(study=st, pairs=len(dlt), higher=hi, lower=lo, tied=int((dlt == 0).sum()),
                   sign_p=float(binomtest(hi, hi + lo).pvalue)))
write_tsv(pl.DataFrame(sg), "paired_signs.tsv")

rng = np.random.default_rng(SEED)


def paired_test(spike):
    rows = []
    for st in sorted(first["study"].unique().to_list()):
        a = pairs(st)
        if a.height < 15:
            continue
        at = a["nj_t"].to_numpy().astype(float)
        rt = a["can_t"].to_numpy().astype(float)
        if spike:
            at = at + rng.poisson(at)
        ut = at / (at + rt)
        un = a["u_n"].to_numpy().astype(float)
        dlt = ut - un
        nz = dlt[dlt != 0]
        p = float(wilcoxon(nz, alternative="greater").pvalue) if len(nz) >= 5 else 1.0
        rows.append(dict(study=st, pairs=a.height, median_diff=float(np.median(dlt)), higher=int((dlt > 0).sum()),
                         lower=int((dlt < 0).sum()), tied=int((dlt == 0).sum()), median_tumour=float(np.median(ut)),
                         median_normal=float(np.median(un)), p=p))
    r = pl.DataFrame(rows)
    q = multipletests(r["p"].to_numpy(), method="fdr_bh")[1]
    r = r.with_columns(pl.Series("q", q))
    return r.with_columns(((pl.col("q") < 0.05) & (pl.col("median_diff") > 0)).alias("tumour_biased"))


obs = paired_test(False)
spk = paired_test(True)
write_tsv(obs, "paired_observed.tsv")
write_tsv(spk, "paired_spike2x.tsv")
print(obs)
print("projects", obs.height, "tumour-biased", int(obs["tumour_biased"].sum()), "min q", float(obs["q"].min()))
print("spike detected", int(spk["tumour_biased"].sum()), "of", spk.height)

# ---------------- positive control: EGFRvIII under the same per-sample rule ----------------
P = t.filter(pl.col("sample_type") == "Primary Tumor")
ec = []
JUNCS = (("EGFRvIII", pl.col("egfr_v3"), pl.col("egfr_v3") + pl.col("egfr_e12")),
         ("GNAS_NJ", pl.col("nj"), pl.col("nj") + pl.col("can")))
for jn, cnt, dep in JUNCS:
    for lab, d, rule in (("TCGA_GBM_primary", P.filter(pl.col("study") == "GBM"), KWOK_TCGA),
                         ("TCGA_LGG_primary", P.filter(pl.col("study") == "LGG"), KWOK_TCGA),
                         ("TCGA_primary_all", P, KWOK_TCGA),
                         ("TCGA_primary_not_glioma", P.filter(~pl.col("study").is_in(["GBM", "LGG"])), KWOK_TCGA),
                         ("GTEx_gtex_rule", g, KWOK_GTEX), ("GTEx_tcga_rule", g, KWOK_TCGA)):
        x = d.with_columns(kwok_judge(cnt, dep, rule).alias("pos"), dep.alias("jdep"), cnt.alias("jc"))
        k = int(x["pos"].sum())
        lo, hi = wilson(k, x.height)
        ec.append(dict(junction=jn, set=lab, n=x.height, n_pos=k, frac=k / x.height, lo95=lo, hi95=hi,
                       n_depth20=int((x["jdep"] >= 20).sum()), junction_reads=int(x["jc"].sum()),
                       depth_reads=int(x["jdep"].sum())))
write_tsv(pl.DataFrame(ec), "egfrviii_control.tsv")
print(pl.DataFrame(ec))

# ---------------- the paper's RPL22 junction under the same per-sample rule ----------------
rr = []
K12 = t.filter(pl.col("study").is_in(KWOK12) & pl.col("sample_type").is_in(["Primary Tumor", "Metastatic", "Recurrent Tumor"]))
dep = pl.col("rpl22_nj") + pl.col("rpl22_can")
for lab, d, rule in (("TCGA_primary", P, KWOK_TCGA), ("Kwok12_tumour_libraries", K12, KWOK_TCGA),
                     ("GTEx_gtex_rule", g, KWOK_GTEX), ("GTEx_tcga_rule", g, KWOK_TCGA)):
    x = d.with_columns(kwok_judge(pl.col("rpl22_nj"), dep, rule).alias("pos"))
    k = int(x["pos"].sum())
    lo, hi = wilson(k, x.height)
    rr.append(dict(set=lab, n=x.height, n_pos=k, frac=k / x.height, lo95=lo, hi95=hi))
write_tsv(pl.DataFrame(rr), "rpl22_kwok_rule.tsv")
print(pl.DataFrame(rr))
