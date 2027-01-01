#!/usr/bin/env python3
"""RPL22 NJ in SRA runs (Snaptron srav3h): the primary SRA test, its split by mate length, pooled NJ usage by
mate length and keyword class, and the independent lymphoblastoid-cell-line (LCL) test in GEUVADIS.

SRA test (primary): runs from the studies in inputs/discovery_panel_sra_studies.txt are
excluded; informative if NJ + canonical >= 300; positive if NJ / (NJ + canonical) >= 1%; the NJ would count as
replicated in normal tissue if the Wilson lower 95% bound among informative putative primary normal (PPN) runs exceeded
1%, with positives from at least 5 studies.
LCL test (primary LCL set): GEUVADIS runs (ERP001942) in the LCL keyword set; the LCL
rate replicates if the positive fraction is >= 2% and its Wilson CI overlaps the GTEx LCL interval; it does not
replicate if the upper bound is < 2% with >= 100 informative runs; otherwise inconclusive.
Outputs (results/): sra_test.tsv, sra_test_by_length.tsv, sra_pooled_by_length.tsv, sra_lcl_skin.tsv,
sra_lcl_skin_by_mate.tsv."""
import polars as pl

from rpl import HERE, INTER, PSI_CUT, rl_bin, summarise, wilson, write_tsv

s = pl.read_parquet(INTER / "sra_per_sample.parquet")
panel = [l.strip() for l in open(HERE / "inputs" / "discovery_panel_sra_studies.txt") if l.strip() and not l.startswith("#")]
if len(panel) != 76:
    raise SystemExit(f"expected 76 excluded studies, read {len(panel)}")
s = s.with_columns(pl.col("study").is_in(panel).alias("in_panel"), rl_bin(pl.col("mate_len")).alias("rlbin"))
print("runs", s.height, "in excluded studies", int(s["in_panel"].sum()), "studies present",
      s.filter(pl.col("in_panel"))["study"].n_unique(), flush=True)
write_tsv(pl.DataFrame(dict(runs=[s.height], runs_with_reads=[int(((s["donor_all"] + s["accNJ_all"] + s["accCAN_all"]) > 0).sum())],
                            runs_in_excluded_studies=[int(s["in_panel"].sum())])), "sra_counts.tsv")
x = s.filter(~pl.col("in_panel")).with_columns((pl.col("c") + pl.col("canon")).alias("tot"))
inf = x.filter(pl.col("tot") >= 300).with_columns((pl.col("c") / pl.col("tot") >= PSI_CUT).alias("pos"),
                                                  (pl.col("mate_len") >= 81).alias("long_ge81"))

# --- the SRA test, by class
rows = []
for cls in ["PPN", "cancer_or_line", "stem_or_derived", "engineered"]:
    for part, sub in (("all", inf.filter(pl.col("cls") == cls)),
                      ("mate<81", inf.filter((pl.col("cls") == cls) & (pl.col("long_ge81") == False))),
                      ("mate>=81", inf.filter((pl.col("cls") == cls) & (pl.col("long_ge81") == True))),
                      # runs whose SRA record gives no read length are kept apart (counted in neither stratum)
                      ("mate_unknown", inf.filter((pl.col("cls") == cls) & pl.col("long_ge81").is_null()))):
        k, n = int(sub["pos"].sum()), sub.height
        lo, hi = wilson(k, n)
        p = sub.filter(pl.col("pos"))
        rows.append(dict(cls=cls, part=part, n_inf=n, n_pos=k, frac=k / n if n else None, lo95=lo, hi95=hi,
                         pos_studies=p["study"].n_unique(),
                         max_pos_one_study=int(p.group_by("study").len()["len"].max()) if k else 0,
                         n_mate_null=int(sub["mate_len"].is_null().sum())))
T = pl.DataFrame(rows)
write_tsv(T, "sra_test.tsv")

# --- informative-run positive fractions by class and mate-length bin
rows = []
for (cls, b), sub in inf.group_by(["cls", "rlbin"], maintain_order=True):
    k, n = int(sub["pos"].sum()), sub.height
    lo, hi = wilson(k, n)
    rows.append(dict(cls=cls, rlbin=b, n_inf=n, n_pos=k, frac=k / n, lo95=lo, hi95=hi))
write_tsv(pl.DataFrame(rows).sort("cls", "rlbin"), "sra_test_by_length.tsv")

# --- pooled NJ / (NJ + canonical) over all runs (no depth filter) by mate length, for all runs and by class
def pooled(df, keys):
    return (df.group_by(keys, maintain_order=True)
              .agg(pl.len().alias("runs"), pl.col("c").sum().alias("c"), pl.col("canon").sum().alias("canon"),
                   (pl.col("c") + pl.col("canon") > 0).sum().alias("runs_with_reads"),
                   pl.col("canon").median().alias("median_canon"))
              .with_columns((pl.col("c") / (pl.col("c") + pl.col("canon"))).alias("pooled_psi")))

allruns = pooled(s.with_columns(pl.lit("all_runs").alias("cls"), pl.lit("all").alias("scope")),
                 ["scope", "cls", "rlbin"])
bycls = pooled(x.with_columns(pl.lit("test_runs").alias("scope")), ["scope", "cls", "rlbin"])
PB = pl.concat([allruns, bycls]).filter(pl.col("rlbin").is_not_null()).sort("scope", "cls", "rlbin")
write_tsv(PB, "sra_pooled_by_length.tsv")

# --- LCL and skin sets (GEUVADIS is the primary LCL set)
sets = {"LCL_GEUVADIS_ERP001942": s.filter(pl.col("lcl_set") & (pl.col("study") == "ERP001942")),
        "LCL_all_curated": s.filter(pl.col("lcl_set")),
        "LCL_non_GEUVADIS": s.filter(pl.col("lcl_set") & (pl.col("study") != "ERP001942")),
        "skin_curated": s.filter(pl.col("skin_set"))}
out = []
for name, d in sets.items():
    d = d.with_columns(pl.lit(name).alias("grp"))
    for m in (300, 1000):
        r = summarise(d, "grp", "SRA", m, defs=["D_canon", "D_donor"])
        if r.height:
            out.append(r.with_columns(pl.lit(d["study"].n_unique()).alias("n_studies_in_set"),
                                      pl.lit(d.height).alias("n_runs_in_set"),
                                      pl.lit(int(d["c"].sum()) / max(1, int(d["c"].sum() + d["canon"].sum())))
                                      .alias("pooled_psi_all_runs")))
LS = pl.concat(out).sort("group", "D_def", "min_depth")
write_tsv(LS, "sra_lcl_skin.tsv")

# --- mate-length make-up of the informative runs in each set (300 reads), split at 81 nt as in the SRA test
mrows = []
for name, d in sets.items():
    for D in ("D_canon", "D_donor"):
        i = (d.with_columns((pl.col("c") + pl.col(D)).alias("tot")).filter(pl.col("tot") >= 300)
              .with_columns((pl.col("c") / pl.col("tot") >= PSI_CUT).alias("pos")))
        for part, sub in (("mate<81", i.filter(pl.col("mate_len") < 81)),
                          ("mate>=81", i.filter(pl.col("mate_len") >= 81)),
                          ("mate_unknown", i.filter(pl.col("mate_len").is_null()))):
            mrows.append(dict(group=name, D_def=D, part=part, n_inf=sub.height, n_pos=int(sub["pos"].sum())))
write_tsv(pl.DataFrame(mrows).sort("group", "D_def", "part"), "sra_lcl_skin_by_mate.tsv")
with pl.Config(tbl_rows=100, tbl_width_chars=220, tbl_cols=14):
    print(T)
    print(PB.filter(pl.col("scope") == "all"))
    print(LS.select("group", "D_def", "min_depth", "n_inf", "n_pos", "frac", "lo95", "hi95", "pooled_psi",
                    "pooled_psi_all_runs"))
