#!/usr/bin/env python3
"""GNAS neojunction (NJ) usage in TCGA and GTEx, and Kwok et al.'s per-sample positivity rule.

Usage = NJ / (NJ + canonical) reads; medians among libraries with at least 1,000 local (NJ + canonical) reads.
TCGA primary tumours are the libraries with recount3 sample type "Primary Tumor" (all libraries, as in the paper's
per-sample tables); paired analyses use the first library (lowest rail_id) per donor and sample type.
Outputs (results/): read_totals.tsv, card_checks.tsv, usage_by_cohort.tsv, usage_by_tissue.tsv, pan_summary.tsv, kwok_rule.tsv,
kwok12_per_cohort.tsv, positives.tsv, depth_bins.tsv, depth_usage.tsv, read_length.tsv, usage_cdf.tsv,
ratio_bootstrap.tsv."""
import numpy as np
import pandas as pd
import polars as pl

from gnas import (INTER, KWOK12, KWOK_GTEX, KWOK_TCGA, MIN_LOCAL, OWN, SEED, kwok_judge, wilson, write_tsv)

t = pl.read_parquet(INTER / "tcga_per_sample.parquet")
g = pl.read_parquet(INTER / "gtex_per_sample.parquet").with_columns(pl.col("SMTSD").fill_null("NA"))


def add_usage(d):
    d = d.with_columns((pl.col("nj") + pl.col("can")).alias("depth"),
                       (pl.col("nj") + pl.col("nj8") + pl.col("don4")).alias("pep"))
    return d.with_columns(
        pl.when(pl.col("depth") > 0).then(pl.col("nj") / pl.col("depth")).otherwise(None).alias("usage"),
        (pl.col("pep") + pl.col("can")).alias("pep_depth"),
        kwok_judge(pl.col("nj"), pl.col("depth"), KWOK_TCGA).alias("kwok_tcga"),
        kwok_judge(pl.col("nj"), pl.col("depth"), KWOK_GTEX).alias("kwok_gtex"),
        kwok_judge(pl.col("nj") + pl.col("nj8") + pl.col("don4"),
                   pl.col("nj") + pl.col("nj8") + pl.col("don4") + pl.col("can"), KWOK_TCGA).alias("kwok_tcga_pep"),
        kwok_judge(pl.col("nj") + pl.col("nj8") + pl.col("don4"),
                   pl.col("nj") + pl.col("nj8") + pl.col("don4") + pl.col("can"), KWOK_GTEX).alias("kwok_gtex_pep"),
    )


t = add_usage(t)
g = add_usage(g)
P = t.filter(pl.col("sample_type") == "Primary Tumor")
N = t.filter(pl.col("sample_type") == "Solid Tissue Normal")
deep = lambda d: d.filter(pl.col("depth") >= MIN_LOCAL)


def med(d):
    x = deep(d)["usage"]
    return float(x.median()) if x.len() else None


# ---------------- read totals over all libraries ----------------
rt = []
for src, d in (("TCGA", t), ("GTEx", g)):
    for k in ("can", "nj", "nj8", "don4", "acc_nj_all", "acc_nj_main", "donor_all"):
        rt.append(dict(source=src, junction=k, reads=int(d[k].sum()), libraries=d.height,
                       libraries_with_reads=int((d[k] > 0).sum())))
write_tsv(pl.DataFrame(rt), "read_totals.tsv")

# ---------------- per-group usage in prostate, liver, glioblastoma, and normal tissue ----------------
rows = []
for lab, d in [("PRAD_primary", P.filter(pl.col("study") == "PRAD")), ("PRAD_adjacent", N.filter(pl.col("study") == "PRAD")),
               ("GTEx_Prostate", g.filter(pl.col("SMTSD") == "Prostate")),
               ("LIHC_primary", P.filter(pl.col("study") == "LIHC")), ("GTEx_Liver", g.filter(pl.col("SMTSD") == "Liver")),
               ("GBM_primary", P.filter(pl.col("study") == "GBM")),
               ("GTEx_Cortex", g.filter(pl.col("SMTSD") == "Brain - Cortex")),
               ("GTEx_WholeBlood", g.filter(pl.col("SMTSD") == "Whole Blood"))]:
    e = deep(d)
    rows.append(dict(group=lab, n=d.height, n_ge2=int((d["nj"] >= 2).sum()), n_depth1k=e.height,
                     median_usage=med(d), max_usage_depth1k=float(e["usage"].max()) if e.height else None))
write_tsv(pl.DataFrame(rows), "card_checks.tsv")


# ---------------- usage by TCGA cohort and GTEx tissue ----------------
def by_group(d, col, src):
    out = []
    for (k,), s in d.group_by([col], maintain_order=True):
        e = deep(s)
        out.append(dict(source=src, group=k, n=s.height, n_depth1k=e.height,
                        median_usage=float(e["usage"].median()) if e.height else None,
                        pooled_usage=float(s["nj"].sum() / max(1, s["depth"].sum())),
                        frac_ge_0p1pct=float((e["usage"] >= 0.001).mean()) if e.height else None,
                        n_kwok=int(s["kwok_tcga"].sum() if src == "TCGA" else s["kwok_gtex"].sum())))
    return pl.DataFrame(out).sort("group")


bc = by_group(P, "study", "TCGA")
bt = by_group(g, "SMTSD", "GTEx")
write_tsv(bc, "usage_by_cohort.tsv")
write_tsv(bt, "usage_by_tissue.tsv")

# ---------------- pan-cohort summary ----------------
ps = []
for lab, d in (("TCGA_primary", P), ("GTEx", g), ("TCGA_adjacent_normal", N)):
    e = deep(d)
    u = e["usage"]
    ps.append(dict(set=lab, n=d.height, n_depth1k=e.height, median_usage=float(u.median()),
                   q25=float(u.quantile(0.25, "linear")), q75=float(u.quantile(0.75, "linear")),
                   frac_ge_0p1pct=float((u >= 0.001).mean()), n_ge_0p5pct=int((u >= 0.005).sum()),
                   n_ge_1pct=int((u >= 0.01).sum()), max_usage=float(u.max()), frac_zero=float((u == 0).mean()),
                   pooled_usage=float(d["nj"].sum() / d["depth"].sum()),
                   median_depth=float(d["depth"].median()), n_nj_ge10=int((d["nj"] >= 10).sum())))
PS = pl.DataFrame(ps)
prad_med = med(P.filter(pl.col("study") == "PRAD"))
PS = PS.with_columns(pl.lit(prad_med).alias("prad_median"),
                     pl.lit(int((bt.filter(pl.col("n_depth1k") > 0)["median_usage"] >= prad_med).sum())).alias("gtex_tissues_ge_prad"),
                     pl.lit(int(bt.filter(pl.col("n_depth1k") > 0).height)).alias("gtex_tissues"),
                     pl.lit(int((bt.filter(pl.col("n_depth1k") > 0)["median_usage"] == 0).sum())).alias("gtex_tissues_median0"),
                     pl.lit(int(bc.filter(pl.col("n_depth1k") > 0).height)).alias("tcga_cohorts"))
write_tsv(PS, "pan_summary.tsv")

# tumour / GTEx median ratio with a bootstrap 95% CI that resamples donors within each set: all of a donor's
# libraries enter or leave together (TCGA donor from the barcode, GTEx SUBJID; GTEx's K-562 libraries carry no
# SUBJID and form one cluster)
rng = np.random.default_rng(SEED)
ut = deep(P)["usage"].to_numpy()
ug = deep(g)["usage"].to_numpy()
assert deep(P)["donor"].null_count() == 0
assert set(deep(g).filter(pl.col("SUBJID").is_null())["SMTSD"].unique()) <= {"Cells - Leukemia cell line (CML)"}


def clusters(d, key):
    k = d[key].to_numpy()
    u = d["usage"].to_numpy()
    order = np.argsort(k, kind="stable")
    _, start, cnt = np.unique(k[order], return_index=True, return_counts=True)
    return [u[order][s:s + c] for s, c in zip(start, cnt)]


ct = clusters(deep(P), "donor")
cg = clusters(deep(g).with_columns(pl.col("SUBJID").fill_null("K-562")), "SUBJID")


def boot_median(cl):
    return np.median(np.concatenate([cl[i] for i in rng.integers(0, len(cl), len(cl))]))


boots = np.array([boot_median(ct) / boot_median(cg) for _ in range(2000)])
pool_t, pool_g = P["nj"].sum() / P["depth"].sum(), g["nj"].sum() / g["depth"].sum()
write_tsv(pl.DataFrame([dict(stat="median_ratio_tcga_over_gtex", value=float(np.median(ut) / np.median(ug)),
                             lo95=float(np.quantile(boots, 0.025)), hi95=float(np.quantile(boots, 0.975)),
                             pooled_ratio=float(pool_t / pool_g), n_donors_tcga=len(ct), n_donors_gtex=len(cg))]),
          "ratio_bootstrap.tsv")

# empirical survival curves for the figure (fraction of libraries with usage >= x)
grid = np.concatenate([[0.0], np.logspace(-5, -1.5, 141)])
cdf = []
for lab, u in (("TCGA_primary", ut), ("GTEx", ug)):
    for x in grid:
        cdf.append(dict(set=lab, x=float(x), frac_ge=float((u >= x).mean()) if x > 0 else float((u > 0).mean())))
write_tsv(pl.DataFrame(cdf), "usage_cdf.tsv")

# ---------------- Kwok et al.'s per-sample rule ----------------
# glioma cohort with tumour purity >= 0.60, as in the paper's code (step 01): RNA-seq cases of the 2018 glioma table with
# an IDH/codel subtype (GBM cases without one reassigned as in the code), then purity >= 0.60
pur = pl.from_pandas(pd.read_excel(OWN / "ssnip" / "step01_2018_tumor_purity_input.xlsx", sheet_name=0, dtype=str,
                                   keep_default_na=False, engine="openpyxl"))
pur = pur.filter(pl.col("RNAseq") == "Yes").with_columns(
    pl.col("ABSOLUTE purity").cast(pl.Float64, strict=False).alias("purity"),
    pl.when(pl.col("Study") == "Brain Lower Grade Glioma").then(pl.lit("LGG")).otherwise(pl.lit("GBM")).alias("st"))
sub = pl.col("IDH/codel subtype")
pur = pur.with_columns(pl.when((pl.col("st") == "GBM") & (sub == "NA")).then(pl.lit("reassigned")).otherwise(sub).alias("sub2"))
keep_code = set(pur.filter((pl.col("sub2") != "NA") & (pl.col("purity") >= 0.60))["Case"].to_list())
keep_any = set(pur.filter(pl.col("purity") >= 0.60)["Case"].to_list())
gl = (P.filter(pl.col("study").is_in(["GBM", "LGG"])).sort("rail_id").unique("donor", keep="first", maintain_order=True))

K12 = t.filter(pl.col("study").is_in(KWOK12) & pl.col("sample_type").is_in(["Primary Tumor", "Metastatic", "Recurrent Tumor"]))
sets = [("TCGA_primary", P, "kwok_tcga"), ("TCGA_primary_depth1k", deep(P), "kwok_tcga"),
        ("TCGA_primary_pep_sum", P, "kwok_tcga_pep"), ("TCGA_all_libraries", t, "kwok_tcga"),
        ("Kwok12_tumour_libraries", K12, "kwok_tcga"), ("Kwok12_tumour_libraries_pep_sum", K12, "kwok_tcga_pep"),
        ("glioma_purity60_code_filter", gl.filter(pl.col("donor").is_in(keep_code)), "kwok_tcga"),
        ("glioma_purity60_any_subtype", gl.filter(pl.col("donor").is_in(keep_any)), "kwok_tcga"),
        ("TCGA_adjacent_normal", N, "kwok_tcga"),
        ("GTEx_gtex_rule", g, "kwok_gtex"), ("GTEx_tcga_rule", g, "kwok_tcga"), ("GTEx_gtex_rule_pep_sum", g, "kwok_gtex_pep"),
        ("GTEx_depth1k_usage_ge1pct", deep(g), None), ("TCGA_primary_depth1k_usage_ge1pct", deep(P), None)]
kr = []
for lab, d, col in sets:
    pos = int(d[col].sum()) if col else int((d["usage"] >= 0.01).sum())
    lo, hi = wilson(pos, d.height)
    # for the *_pep_sum sets the read and usage columns use the summed peptide-encoding junctions, as the rule does
    cnt, dep = ("pep", "pep_depth") if lab.endswith("_pep_sum") else ("nj", "depth")
    kr.append(dict(set=lab, n=d.height, n_pos=pos, frac=pos / d.height, lo95=lo, hi95=hi,
                   n_nj_ge10=int((d[cnt] >= 10).sum()), n_nj_ge2=int((d[cnt] >= 2).sum()),
                   max_usage_depth20=float(d.filter(pl.col(dep) >= 20).select(pl.col(cnt) / pl.col(dep)).max().item())))
write_tsv(pl.DataFrame(kr), "kwok_rule.tsv")

k12 = []
for (st,), s in K12.group_by(["study"], maintain_order=True):
    k12.append(dict(study=st, n=s.height, n_kwok=int(s["kwok_tcga"].sum()), n_nj_ge10=int((s["nj"] >= 10).sum()),
                    frac_kwok=float(s["kwok_tcga"].mean()), frac_nj_ge10=float((s["nj"] >= 10).mean()),
                    median_usage=med(s), max_usage_depth20=float(s.filter(pl.col("depth") >= 20)["usage"].max())))
glc = gl.filter(pl.col("donor").is_in(keep_code))
k12.append(dict(study="Glioma_purity60", n=glc.height, n_kwok=int(glc["kwok_tcga"].sum()),
                n_nj_ge10=int((glc["nj"] >= 10).sum()), frac_kwok=float(glc["kwok_tcga"].mean()),
                frac_nj_ge10=float((glc["nj"] >= 10).mean()), median_usage=med(glc),
                max_usage_depth20=float(glc.filter(pl.col("depth") >= 20)["usage"].max())))
write_tsv(pl.DataFrame(k12).sort("study"), "kwok12_per_cohort.tsv")

# every library positive under either rule or with usage >= 0.5% at >= 1,000 local reads; kwok_rule and kwok_rule_pep
# apply the TCGA thresholds to TCGA libraries and the GTEx thresholds to GTEx samples
pos = pl.concat([
    t.filter(pl.col("kwok_tcga") | pl.col("kwok_tcga_pep") | ((pl.col("depth") >= MIN_LOCAL) & (pl.col("usage") >= 0.005)))
     .select(pl.lit("TCGA").alias("source"), pl.col("study").alias("group"), "sample_type", "rail_id", "nj", "can", "nj8",
             "don4", "depth", "usage", pl.col("kwok_tcga").alias("kwok_rule"), pl.col("kwok_tcga_pep").alias("kwok_rule_pep")),
    g.filter(pl.col("kwok_gtex") | pl.col("kwok_gtex_pep") | ((pl.col("depth") >= MIN_LOCAL) & (pl.col("usage") >= 0.005)))
     .select(pl.lit("GTEx").alias("source"), pl.col("SMTSD").alias("group"), pl.lit("GTEx").alias("sample_type"), "rail_id",
             "nj", "can", "nj8", "don4", "depth", "usage", pl.col("kwok_gtex").alias("kwok_rule"),
             pl.col("kwok_gtex_pep").alias("kwok_rule_pep")),
]).sort("source", "group", "rail_id")
write_tsv(pos, "positives.tsv")

# ---------------- depth: usage among libraries with many NJ reads, and by local depth ----------------
DB = [(0, 999, "<1,000"), (1000, 4999, "1,000-4,999"), (5000, 9999, "5,000-9,999"), (10000, 10 ** 12, ">=10,000")]
db = []
RULE = {"TCGA_primary": "kwok_tcga", "GTEx": "kwok_gtex"}   # each set judged by its own per-sample rule
for lab, d in (("TCGA_primary", P), ("GTEx", g)):
    for lo_, hi_, b in DB:
        s = d.filter((pl.col("depth") >= lo_) & (pl.col("depth") <= hi_))
        db.append(dict(set=lab, depth_bin=b, bin_lo=lo_, n=s.height, n_nj_ge10=int((s["nj"] >= 10).sum()),
                       median_usage=float(s["usage"].median()) if s.height else None,
                       n_ge_1pct=int((s["usage"] >= 0.01).sum()), n_kwok=int(s[RULE[lab]].sum())))
write_tsv(pl.DataFrame(db).sort("set", "bin_lo"), "depth_bins.tsv")
# NJ and local reads of every library with at least 1,000 local reads, in table order, for Fig. 1D
write_tsv(pl.concat([deep(d).select(pl.lit(lab).alias("set"), "nj", "depth") for lab, d in (("TCGA_primary", P), ("GTEx", g))]),
          "depth_usage.tsv")

# ---------------- read length (sensitivity) ----------------
cls = (pl.when((pl.col("read_length") >= 140) & (pl.col("read_length") <= 160)).then(pl.lit("2x75/2x76"))
         .when((pl.col("read_length") >= 90) & (pl.col("read_length") <= 110)).then(pl.lit("2x48/2x50"))
         .when((pl.col("read_length") >= 70) & (pl.col("read_length") <= 80)).then(pl.lit("1x76"))
         .otherwise(pl.lit("other")))
rl = []
for lab, d in (("TCGA_primary", P.with_columns(cls.alias("rl"))), ("GTEx", g.with_columns(
        pl.when(pl.col("read_length") == 152).then(pl.lit("2x76")).when(pl.col("read_length") >= 400)
          .then(pl.lit("2x250")).otherwise(pl.lit("other")).alias("rl")))):
    for (r,), s in d.group_by(["rl"], maintain_order=True):
        rl.append(dict(set=lab, read_length=r, n=s.height, n_depth1k=deep(s).height, median_usage=med(s),
                       pooled_usage=float(s["nj"].sum() / max(1, s["depth"].sum())), n_kwok=int(s[RULE[lab]].sum())))
write_tsv(pl.DataFrame(rl).sort("set", "read_length"), "read_length.tsv")

with pl.Config(tbl_rows=60, tbl_width_chars=250, tbl_cols=20):
    print(pl.read_csv(__import__("gnas").RES / "card_checks.tsv", separator="\t"))
    print(PS)
    print(pl.DataFrame(kr))
    print(pl.read_csv(__import__("gnas").RES / "kwok12_per_cohort.tsv", separator="\t"))
    print(pos)
    print(pl.DataFrame(rl))
