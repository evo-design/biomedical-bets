#!/usr/bin/env python3
"""TCGA: scorability of the RPL22 neojunction (NJ), loss of the canonical exon 2 -> 3 junction at short reads, NJ PSI by
sequencing group, and the same quantities for the RPL7 novel acceptor.

Primary tumours (all 10,140 primary-tumour samples, as in the earlier analysis; a one-per-case version is reported as a
sensitivity check). Groups are defined in 03_tables.py.
Outputs (results/): tcga_groups.tsv, tcga_ratio_per_tumour.tsv, tcga_contrasts.tsv, tcga_summary.json"""
import numpy as np
import polars as pl
from scipy.stats import mannwhitneyu

from srn import (GROUP_ORDER, INF_MIN, INTER, J1_MIN, LONG_GROUPS, POS_MIN_READS, POS_PSI, RES, write_json,
                 write_tsv)

t = pl.read_parquet(INTER / "tcga_per_sample.parquet")
tum = t.filter(pl.col("kind") == "primary_tumour")
tum = tum.with_columns(
    (pl.col("NJ") + pl.col("J2")).alias("nj_tot"),
    pl.max_horizontal("NJ_donorside", "NJ_accside").alias("nj_den"),
    pl.max_horizontal("R7nov_donorside", "R7nov_accside").alias("r7_den"),
    pl.col("grp").is_in(LONG_GROUPS).alias("long"))
tum = tum.with_columns(
    (pl.col("nj_tot") >= INF_MIN).alias("inf"),
    ((pl.col("NJ") >= POS_MIN_READS) & (pl.col("NJ") / pl.col("nj_den").clip(1) >= POS_PSI)).alias("pos"),
    ((pl.col("R7nov") >= POS_MIN_READS) & (pl.col("R7nov") / pl.col("r7_den").clip(1) >= POS_PSI)).alias("r7pos"))
# one primary tumour per case (sensitivity): the sample with the highest junction coverage, rail_id breaking ties
rep = (tum.sort(["case_id", "junction_coverage", "rail_id"], descending=[False, True, False])
          .unique("case_id", keep="first", maintain_order=True))

out = {}
for lab, d in [("all", tum), ("case_rep", rep)]:
    inf = d.filter(pl.col("inf"))
    pos = d.filter(pl.col("pos"))
    out[f"inf_{lab}"] = dict(n_tumours=d.height, n_inf=inf.height, n_inf_long=inf.filter(pl.col("long")).height,
                             pct_inf_long=100 * inf.filter(pl.col("long")).height / max(inf.height, 1),
                             n_pos=pos.height, n_pos_short=pos.filter(~pl.col("long")).height,
                             n_pos_long=pos.filter(pl.col("long")).height,
                             n_inf_by_grp={g: int(inf.filter(pl.col("grp") == g).height) for g in GROUP_ORDER},
                             n_inf_by_rl={str(k): int(v) for k, v in
                                          inf.group_by("read_length").agg(pl.len()).sort("read_length").iter_rows()})

# per-group table: counts, median reads, pooled PSI, informative and positive counts (all primary tumours)
rows = []
for g in GROUP_ORDER:
    d = tum.filter(pl.col("grp") == g)
    r = d.filter(pl.col("J1") >= J1_MIN)
    projects = ",".join(sorted(d["project"].unique().to_list()))
    rows.append(dict(
        grp=g, n=d.height, projects=projects if len(projects) < 60 else f"{d['project'].n_unique()} projects",
        median_J1=float(d["J1"].median()), median_J2=float(d["J2"].median()), median_J3=float(d["J3"].median()),
        mean_J1=float(d["J1"].mean()), mean_J2=float(d["J2"].mean()), mean_NJ=float(d["NJ"].mean()),
        n_J1ge100=r.height, median_J2_over_J1=float((r["J2"] / r["J1"]).median()) if r.height else None,
        median_J3_over_J1=float((r["J3"] / r["J1"]).median()) if r.height else None,
        pooled_J2_over_J1=float(d["J2"].sum() / max(d["J1"].sum(), 1)),
        nj_reads=int(d["NJ"].sum()), j2_reads=int(d["J2"].sum()),
        pooled_nj_psi=float(d["NJ"].sum() / max(d["NJ"].sum() + d["J2"].sum(), 1)),
        n_inf=int(d["inf"].sum()), pct_inf=100 * float(d["inf"].mean()), n_pos=int(d["pos"].sum()),
        # RPL7
        median_R7e1=float(d["R7e1"].median()), median_R7int=float(d["R7int"].median()),
        mean_R7e1=float(d["R7e1"].mean()), mean_R7int=float(d["R7int"].mean()),
        pooled_R7e1_over_int=float(d["R7e1"].sum() / max(d["R7int"].sum(), 1)),
        r7nov_reads=int(d["R7nov"].sum()),
        pooled_r7nov_psi=float(d["R7nov"].sum() / max(d["R7nov"].sum() + d["R7e1"].sum(), 1)),
        pooled_r7nov_over_int=float(d["R7nov"].sum() / max(d["R7int"].sum(), 1)),
        n_r7pos=int(d["r7pos"].sum())))
G = pl.DataFrame(rows)
write_tsv(G, "tcga_groups.tsv")

# per-tumour J2/J1 (J1 >= 100) for the figure
R = (tum.filter(pl.col("J1") >= J1_MIN)
        .select("rail_id", "project", "grp", "centre", "read_length", "J1", "J2", "J3", "NJ",
                (pl.col("J2") / pl.col("J1")).alias("r21"))
        .sort("grp", "rail_id"))
write_tsv(R, "tcga_ratio_per_tumour.tsv")


def contrast(lg, sh, tag, col="r21"):
    p = mannwhitneyu(lg[col].to_numpy(), sh[col].to_numpy(), alternative="greater").pvalue
    ml, ms = float(lg[col].median()), float(sh[col].median())
    return dict(contrast=tag, n_long=lg.height, n_short=sh.height, median_long=ml, median_short=ms,
                fold=ml / ms if ms > 0 else float("inf"), p_one_sided=float(p))


con = []
cru = R.filter(pl.col("project").is_in(["COAD", "READ", "UCEC"]))
con.append(contrast(cru.filter(pl.col("read_length") == 76), cru.filter(pl.col("read_length") == 96),
                    "UNC COAD/READ/UCEC 1x76 vs 2x48"))
s13 = R.filter((pl.col("project") == "STAD") & (pl.col("centre") == "13"))
con.append(contrast(s13.filter(pl.col("read_length") == 150), s13.filter(pl.col("read_length") == 100),
                    "BCGSC STAD (centre 13) 2x75 vs 2x50"))
C = pl.DataFrame(con)
write_tsv(C, "tcga_contrasts.tsv")
out["contrasts"] = {d["contrast"]: d for d in con}   # p-values kept at full precision here

# pooled NJ PSI inside the two within-centre contrasts (all primary tumours of those projects)
within = {}
for tag, d in [("UNC_CRU_1x76", tum.filter(pl.col("project").is_in(["COAD", "READ", "UCEC"]) & (pl.col("read_length") == 76))),
               ("UNC_CRU_2x48", tum.filter(pl.col("project").is_in(["COAD", "READ", "UCEC"]) & (pl.col("read_length") == 96))),
               ("STAD13_2x75", tum.filter((pl.col("project") == "STAD") & (pl.col("centre") == "13") & (pl.col("read_length") == 150))),
               ("STAD13_2x50", tum.filter((pl.col("project") == "STAD") & (pl.col("centre") == "13") & (pl.col("read_length") == 100)))]:
    within[tag] = dict(n=d.height, nj=int(d["NJ"].sum()), j2=int(d["J2"].sum()), j1=int(d["J1"].sum()),
                       pooled_nj_psi=float(d["NJ"].sum() / max(d["NJ"].sum() + d["J2"].sum(), 1)),
                       nj_per_j1=float(d["NJ"].sum() / max(d["J1"].sum(), 1)),
                       r7e1_over_int=float(d["R7e1"].sum() / max(d["R7int"].sum(), 1)),
                       r7nov_psi=float(d["R7nov"].sum() / max(d["R7nov"].sum() + d["R7e1"].sum(), 1)))
out["within"] = within

# RPL7 positive and informative calls (informative: >= 60 reads on the larger of the donor and acceptor sides)
r7inf = tum.filter(pl.col("r7_den") >= 60)
out["r7"] = dict(n_pos=int(tum["r7pos"].sum()), n_pos_long=int(tum.filter(pl.col("long"))["r7pos"].sum()),
                 n_inf=r7inf.height, n_inf_long=r7inf.filter(pl.col("long")).height,
                 n_pos_inf=int(r7inf["r7pos"].sum()), n_pos_inf_long=int(r7inf.filter(pl.col("long"))["r7pos"].sum()))

# Projects by read configuration (primary tumours), for the text
P = (tum.group_by("project").agg(pl.len().alias("n"), (pl.col("read_length") <= 100).sum().alias("n_short"),
                                 (pl.col("read_length") >= 150).sum().alias("n_long"),
                                 (pl.col("read_length") == 76).sum().alias("n_1x76"))
        .sort("project"))
write_tsv(P, "tcga_projects_readlength.tsv")
out["projects"] = dict(n=P.height, n_all_long=P.filter(pl.col("n_long") == pl.col("n")).height,
                       n_any_long=P.filter(pl.col("n_long") > 0).height,
                       n_mostly_short=P.filter(pl.col("n_short") + pl.col("n_1x76") > pl.col("n") / 2).height,
                       long_projects=",".join(P.filter(pl.col("n_long") > pl.col("n") / 2)["project"].to_list()))
# a per-tumour version of the 1% read-frequency rule (at least one NJ read and NJ / (NJ + canonical) >= 1%, no depth
# requirement), per project and read configuration
rule = tum.with_columns(((pl.col("NJ") >= 1) & (pl.col("NJ") / (pl.col("NJ") + pl.col("J2")).clip(1) >= 0.01)).alias("rf1"),
                        pl.when(pl.col("read_length") >= 150).then(pl.lit("2x75/2x76"))
                          .when(pl.col("read_length") == 76).then(pl.lit("1x76"))
                          .otherwise(pl.lit("2x48/2x50")).alias("rl_class"))
PR = (rule.group_by(["project", "rl_class"]).agg(pl.len().alias("n"), pl.col("rf1").sum().alias("n_rf1"),
                                                 pl.col("J2").median().alias("median_J2"))
          .with_columns((100 * pl.col("n_rf1") / pl.col("n")).alias("pct_rf1")).sort("project", "rl_class"))
write_tsv(PR, "tcga_rule1pct_by_project.tsv")
# the same rule among tumours with at least J1_MIN reads at the copy-free exon 1->2 junction (as for SRA runs)
dep = rule.filter(pl.col("J1") >= J1_MIN)
rule_dep = {c: dict(n=int(dep.filter(pl.col("rl_class") == c).height),
                    k=int(dep.filter(pl.col("rl_class") == c)["rf1"].sum())) for c in ["2x48/2x50", "1x76", "2x75/2x76"]}
main = PR.filter(pl.col("n") >= 30)
sh, lg = main.filter(pl.col("rl_class") == "2x48/2x50"), main.filter(pl.col("rl_class") == "2x75/2x76")
out["rule1pct"] = dict(n_short_groups=sh.height, n_short_ge10=sh.filter(pl.col("pct_rf1") >= 10).height,
                       short_min=float(sh["pct_rf1"].min()), short_median=float(sh["pct_rf1"].median()),
                       short_max=float(sh["pct_rf1"].max()),
                       n_long_groups=lg.height, n_long_ge10=lg.filter(pl.col("pct_rf1") >= 10).height,
                       long_min=float(lg["pct_rf1"].min()), long_max=float(lg["pct_rf1"].max()),
                       all_short=dict(n=int(rule.filter(pl.col("rl_class") == "2x48/2x50").height),
                                      k=int(rule.filter(pl.col("rl_class") == "2x48/2x50")["rf1"].sum())),
                       all_long=dict(n=int(rule.filter(pl.col("rl_class") == "2x75/2x76").height),
                                     k=int(rule.filter(pl.col("rl_class") == "2x75/2x76")["rf1"].sum())),
                       all_1x76=dict(n=int(rule.filter(pl.col("rl_class") == "1x76").height),
                                     k=int(rule.filter(pl.col("rl_class") == "1x76")["rf1"].sum())),
                       depth_matched=rule_dep)
# the 12 TCGA cohorts in which the published public neojunctions were called (Kwok et al. 2025, Extended Data Fig. 1d)
KWOK12 = ["COAD", "GBM", "KICH", "KIRP", "LGG", "LIHC", "LUAD", "LUSC", "MESO", "PRAD", "SKCM", "STAD"]
kw = rule.filter(pl.col("project").is_in(KWOK12))
mate = pl.when(pl.col("read_length") == 76).then(76).otherwise(pl.col("read_length") // 2)
out["kwok12"] = dict(n=kw.height, n_projects=kw["project"].n_unique(), n_2x48_50=kw.filter(pl.col("rl_class") == "2x48/2x50").height,
                     n_1x76=kw.filter(pl.col("rl_class") == "1x76").height,
                     n_2x75_76=kw.filter(pl.col("rl_class") == "2x75/2x76").height,
                     max_mate=int(kw.select(mate.max()).item()))
print(out["rule1pct"], out["kwok12"])
write_json(RES / "tcga_summary.json", out)
with pl.Config(tbl_rows=40, tbl_cols=40, tbl_width_chars=250):
    print(G.select("grp", "n", "median_J1", "median_J2", "median_J2_over_J1", "pooled_nj_psi", "n_inf", "n_pos",
                   "pooled_R7e1_over_int", "pooled_r7nov_psi", "mean_R7e1"))
    print(C)
print({k: v for k, v in out.items() if k != "within"})
print(within)
