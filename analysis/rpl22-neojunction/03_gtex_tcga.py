#!/usr/bin/env python3
"""Depth-informative RPL22 NJ positives in GTEx v8 tissues and TCGA primary tumours (one per case).

Informative: NJ + competing reads >= 300; positive: NJ share >= 1%, under four competitor definitions (rpl.DEFS).
Also: other depth thresholds, Kwok et al.'s read-frequency rule applied without a depth threshold and with a per-sample
minimum of 10 NJ reads and 20 spliced reads, the read counts of positive samples, and the GTEx centre of informative
lymphoblastoid (LCL) samples.
Outputs (results/): group_counts.tsv, gtex_informative_donors.tsv, positives.tsv, literal_rule.tsv, depth_bins.tsv,
lcl_centre.tsv."""
import polars as pl
from scipy.stats import hypergeom

from rpl import INTER, PSI_CUT, summarise, wilson, write_tsv

CML = "Cells - Leukemia cell line (CML)"   # GTEx's K-562 leukaemia line: a cancer line, kept out of GTEx normal totals
g = pl.read_parquet(INTER / "gtex_per_sample.parquet").with_columns(pl.col("SMTSD").fill_null("NA"))
t = pl.read_parquet(INTER / "tcga_per_sample.parquet")
tt = t.filter(pl.col("case_rep"))
gn = g.filter(pl.col("SMTSD") != CML)

res = []
for m in (200, 300, 500, 1000):
    res.append(summarise(g, "SMTSD", "GTEx", m))
    res.append(summarise(gn.with_columns(pl.lit("ALL_GTEx_normal").alias("SMTSD")), "SMTSD", "GTEx", m))
    res.append(summarise(g.with_columns(pl.lit("ALL_GTEx_incl_CML").alias("SMTSD")), "SMTSD", "GTEx", m))
    res.append(summarise(tt, "project", "TCGA", m))
    res.append(summarise(tt.with_columns(pl.lit("ALL_TCGA").alias("project")), "project", "TCGA", m))
# read-length-matched subsets: GTEx samples sequenced at 2x76 nt and TCGA tumours at 2x75/2x76 nt
g76 = gn.filter(pl.col("read_length") == 152)
t75 = tt.filter((pl.col("read_length") >= 140) & (pl.col("read_length") <= 160))
for m in (300, 500):
    res.append(summarise(g76, "SMTSD", "GTEx_2x76", m))
    res.append(summarise(g76.with_columns(pl.lit("ALL_GTEx_normal").alias("SMTSD")), "SMTSD", "GTEx_2x76", m))
    res.append(summarise(t75, "project", "TCGA_2x75", m))
    res.append(summarise(t75.with_columns(pl.lit("ALL_TCGA").alias("project")), "project", "TCGA_2x75", m))
R = pl.concat([r for r in res if r.height], how="diagonal_relaxed").sort("source", "D_def", "min_depth", "group")
write_tsv(R, "group_counts.tsv")

# GTEx donors behind the informative and positive normal samples (a donor can give several tissues), D_donor competitors
rows = []
for scope, d in (("all", gn), ("2x76", g76)):
    for m in (300, 500):
        x = d.filter((pl.col("c") + pl.col("D_donor")) >= m)
        pos = x.filter(pl.col("c") / (pl.col("c") + pl.col("D_donor")) >= PSI_CUT)
        rows.append(dict(scope=scope, min_depth=m, n_inf=x.height, n_inf_donors=x["SUBJID"].n_unique(),
                         n_pos=pos.height, n_pos_donors=pos["SUBJID"].n_unique()))
write_tsv(pl.DataFrame(rows), "gtex_informative_donors.tsv")

# positives under each definition at the default depth
rows = []
for src, d, gcol in (("GTEx", g, "SMTSD"), ("TCGA", tt, "project")):
    for D in ("D_canon", "D_donor", "D_proj", "D_accC"):
        x = (d.with_columns((pl.col("c") + pl.col(D)).alias("tot"))
              .filter(pl.col("tot") >= 300)
              .with_columns((pl.col("c") / pl.col("tot")).alias("psi"))
              .filter(pl.col("psi") >= PSI_CUT))
        rows.append(x.select(pl.lit(src).alias("source"), pl.lit(D).alias("D_def"), pl.col(gcol).alias("group"),
                             "rail_id", "c", "tot", "psi"))
P = pl.concat(rows).sort("source", "D_def", "group", "rail_id")
write_tsv(P, "positives.tsv")

# Kwok et al.'s rule read literally (canonical denominator): positive if NJ/(NJ + canonical) >= 1%, with (a) at least
# 1 NJ read and no depth threshold, (b) at least 10 NJ reads and 20 spliced reads per sample, (c) the 300-read rule,
# (d) the per-sample GTEx minimums of the study's released code (SSNIP step 09: at least 2 NJ reads and 10 NJ plus
# canonical reads, with the frequency rounded to four decimals as in the code)
lit = []
for src, d in (("GTEx_normal", gn), ("TCGA", tt)):
    x = d.with_columns((pl.col("c") + pl.col("canon")).alias("tot"))
    x = x.with_columns(pl.when(pl.col("tot") > 0).then(pl.col("c") / pl.col("tot")).otherwise(0.0).alias("psi"))
    for rule, cond in (("any_depth_c>=1", (pl.col("c") >= 1) & (pl.col("psi") >= PSI_CUT)),
                       ("c>=10_tot>=20", (pl.col("c") >= 10) & (pl.col("tot") >= 20) & (pl.col("psi") >= PSI_CUT)),
                       ("code_gtex_c>=2_tot>=10",
                        (pl.col("c") >= 2) & (pl.col("tot") >= 10) & (pl.col("psi").round(4) >= PSI_CUT)),
                       ("informative_tot>=300", (pl.col("tot") >= 300) & (pl.col("psi") >= PSI_CUT))):
        y = x.with_columns(cond.alias("pos"))
        parts = [("ALL", y)]
        if src == "TCGA":
            parts += [(p, s) for (p,), s in y.group_by(["project"], maintain_order=True)]
        for name, s in parts:
            lit.append(dict(source=src, group=name, rule=rule, n=s.height, n_pos=int(s["pos"].sum()),
                            n_tot_lt100=int((s["tot"] < 100).sum()), n_tot_ge300=int((s["tot"] >= 300).sum()),
                            n_c0=int((s["c"] == 0).sum()), median_tot=float(s["tot"].median())))
L = pl.DataFrame(lit).sort("source", "rule", "group")
write_tsv(L, "literal_rule.tsv")

# the read-frequency rule (>= 1 NJ read, NJ / (NJ + canonical) >= 1%) by junction depth, in GTEx normal samples and in
# TCGA primary tumours sequenced at 2x75/2x76 nt (the GTEx read length)
DEPTH_BINS = [(0, 0, "0"), (1, 29, "1-29"), (30, 99, "30-99"), (100, 299, "100-299"), (300, 10 ** 9, ">=300")]
db = []
for src, d in (("GTEx_normal_2x76", g76), ("TCGA_2x75", t75)):
    x = d.with_columns((pl.col("c") + pl.col("canon")).alias("tot"))
    x = x.with_columns(((pl.col("c") >= 1) & (pl.col("c") >= PSI_CUT * pl.col("tot"))).alias("pos"))
    for lo_, hi_, lab in DEPTH_BINS:
        sub = x.filter((pl.col("tot") >= lo_) & (pl.col("tot") <= hi_))
        k, n = int(sub["pos"].sum()), sub.height
        lo, hi = wilson(k, n)
        db.append(dict(source=src, depth_bin=lab, bin_lo=lo_, n=n, n_pos=k, frac=k / n if n else None, lo95=lo, hi95=hi,
                       pooled_psi=float(sub["c"].sum() / max(1, sub["tot"].sum()))))
write_tsv(pl.DataFrame(db).sort("source", "bin_lo"), "depth_bins.tsv")

# GTEx centre and extraction batch of informative LCL samples (donor definition)
lcl = (g.filter(pl.col("SMTSD") == "Cells - EBV-transformed lymphocytes")
        .with_columns((pl.col("c") + pl.col("D_donor")).alias("tot"))
        .filter(pl.col("tot") >= 300)
        .with_columns((pl.col("c") / pl.col("tot") >= PSI_CUT).alias("pos")))
C = (lcl.group_by(["SMCENTER", "SMNABTCHT"]).agg(pl.len().alias("n_inf"), pl.col("pos").sum().alias("n_pos"))
        .sort("SMCENTER", "SMNABTCHT"))
k_all = int(lcl["pos"].sum())
cen = lcl.group_by(["SMCENTER"]).agg(pl.len().alias("n"), pl.col("pos").sum().alias("k")).sort("n", descending=True)
top = cen.row(0, named=True)
# probability that all positives fall in the largest centre if positives were spread at random over informative LCLs
p_top = float(hypergeom.pmf(k_all, lcl.height, top["n"], k_all))
C = C.with_columns(pl.lit(lcl.height).alias("n_inf_total"), pl.lit(k_all).alias("n_pos_total"),
                   pl.lit(top["SMCENTER"]).alias("largest_centre"), pl.lit(top["n"]).alias("n_largest_centre"),
                   pl.lit(top["k"]).alias("pos_largest_centre"), pl.lit(p_top).alias("p_all_pos_in_largest_centre"))
write_tsv(C, "lcl_centre.tsv")

with pl.Config(tbl_rows=200, tbl_width_chars=220, tbl_cols=12, fmt_str_lengths=40):
    print(R.filter(pl.col("min_depth") == 300).filter(pl.col("group").is_in(
        ["Cells - EBV-transformed lymphocytes", "Skin - Sun Exposed (Lower leg)", "Cells - Cultured fibroblasts", CML,
         "ALL_GTEx_normal", "ALL_GTEx_incl_CML", "STAD", "OV", "ESCA", "GBM", "ALL_TCGA"]))
          .select("source", "group", "D_def", "n_inf", "n_pos", "frac", "lo95", "hi95", "pooled_psi"))
    print(L.filter(pl.col("group") == "ALL"))
    print(C)
