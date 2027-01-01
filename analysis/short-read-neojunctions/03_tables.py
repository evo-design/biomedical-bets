#!/usr/bin/env python3
"""Per-sample junction counts at RPL22 and RPL7 joined to sample metadata, for TCGA (tcgav2) and SRA human (srav3h).

Writes to DATA/short-read-neojunctions/intermediate/:
  tcga_per_sample.parquet, sra_per_sample.parquet  one row per sample (zeros where a junction has no reads): counts of
      the named junctions (srn.J), and for the RPL22 NJ and the RPL7 novel acceptor the reads over all junctions that
      share the junction's donor or its acceptor (denominators of the positive call).
  {tcga,sra}_annotated_long.parquet  reads of every annotated junction in the two loci per sample (for the
      junction-level loss table).
TCGA groups: centre code = last field of the aliquot barcode (07 UNC, 13/31 BCGSC, 01 Broad); read length = STAR
average input read length (sum of both mates for paired libraries). SRA mate length = read length / 2 for paired runs."""
import polars as pl

from srn import INTER, J, NAMED_BY_LOCUS, SNAP, HERE, read_raw

INTER.mkdir(parents=True, exist_ok=True)


def named_counts(comp):
    parts = []
    for locus, names in NAMED_BY_LOCUS.items():
        lg = read_raw(comp, locus)
        for nm in names:
            c, s, e = J[nm]
            parts.append(lg.filter((pl.col("start") == s) & (pl.col("end") == e))
                           .select("rail_id", pl.lit(nm).alias("j"), "n"))
        # donor side (intron end on the minus strand) and acceptor side (intron start) of the two novel junctions
        nov = "NJ" if locus == "RPL22" else "R7nov"
        c, s, e = J[nov]
        parts.append(lg.filter(pl.col("end") == e).group_by("rail_id").agg(pl.col("n").sum())
                       .select("rail_id", pl.lit(f"{nov}_donorside").alias("j"), "n"))
        parts.append(lg.filter(pl.col("start") == s).group_by("rail_id").agg(pl.col("n").sum())
                       .select("rail_id", pl.lit(f"{nov}_accside").alias("j"), "n"))
    long = pl.concat(parts)
    w = long.pivot(index="rail_id", columns="j", values="n", aggregate_function="sum")
    cols = [nm for names in NAMED_BY_LOCUS.values() for nm in names] + \
           ["NJ_donorside", "NJ_accside", "R7nov_donorside", "R7nov_accside"]
    for c in cols:
        if c not in w.columns:
            w = w.with_columns(pl.lit(0).alias(c))
    return w.select(["rail_id"] + cols)


def annotated_long(comp, rails):
    parts = []
    for locus in NAMED_BY_LOCUS:
        lg = read_raw(comp, locus).filter(pl.col("annotated") == 1)
        parts.append(lg.filter(pl.col("rail_id").is_in(rails)).with_columns(pl.lit(locus).alias("locus")))
    return pl.concat(parts).select("locus", "chrom", "start", "end", "rail_id", "n").sort("locus", "start", "end", "rail_id")


def zero_fill(df, cols):
    return df.with_columns([pl.col(c).fill_null(0).cast(pl.Int64) for c in cols])


def read_samples(comp, cols):
    d = pl.read_csv(SNAP / f"{comp}_samples.tsv", separator="\t", infer_schema_length=0, quote_char=None, columns=cols)
    d = d.with_columns(pl.col("rail_id").cast(pl.Int64))
    if d["rail_id"].n_unique() != d.height:
        raise SystemExit(f"{comp}: duplicate rail_ids in sample table")
    return d


# ---------------- TCGA ----------------
tm = read_samples("tcgav2", ["rail_id", "tcga_barcode", "gdc_cases.project.project_id", "gdc_cases.case_id",
                             "gdc_cases.samples.sample_type", "junction_coverage", "star.average_input_read_length"])
tm = tm.rename({"gdc_cases.project.project_id": "project", "gdc_cases.case_id": "case_id",
                "gdc_cases.samples.sample_type": "sample_type", "star.average_input_read_length": "read_length"})
tm = tm.with_columns(pl.col("project").str.replace("^TCGA-", ""),
                     pl.col("junction_coverage").cast(pl.Float64),
                     pl.col("read_length").cast(pl.Float64).round(0).cast(pl.Int64),
                     pl.col("tcga_barcode").str.split("-").list.get(-1).alias("centre"))
kind = (pl.when(pl.col("sample_type").is_in(["Primary Tumor", "Primary Blood Derived Cancer - Peripheral Blood"]))
          .then(pl.lit("primary_tumour"))
          .when(pl.col("sample_type") == "Solid Tissue Normal").then(pl.lit("adjacent_normal"))
          .otherwise(pl.lit("other")))
grp = (pl.when(pl.col("project") == "GBM").then(pl.lit("Broad GBM 2x76"))
         .when((pl.col("project") == "STAD") & (pl.col("read_length") == 100)).then(pl.lit("BCGSC STAD 2x50"))
         .when((pl.col("project") == "STAD") & (pl.col("read_length") >= 150)).then(pl.lit("BCGSC STAD 2x75"))
         .when(pl.col("read_length") >= 150).then(pl.lit("BCGSC OV/ESCA 2x75"))
         .when(pl.col("project") == "LAML").then(pl.lit("BCGSC LAML 2x50"))
         .when(pl.col("read_length") == 76).then(pl.lit("UNC 1x76"))
         .otherwise(pl.lit("UNC 2x48/2x50")))
tm = tm.with_columns(kind.alias("kind"), grp.alias("grp"))
tc = named_counts("tcgav2")
miss = tc.join(tm, on="rail_id", how="anti").height
if miss:
    raise SystemExit(f"tcgav2: {miss} samples with junction reads lack metadata")
cnt_cols = [c for c in tc.columns if c != "rail_id"]
t = zero_fill(tm.join(tc, on="rail_id", how="left", coalesce=True), cnt_cols).sort("rail_id")
t.write_parquet(INTER / "tcga_per_sample.parquet")
print("TCGA samples", t.height, "primary tumours", t.filter(pl.col("kind") == "primary_tumour").height, flush=True)
print(t.group_by(["grp", "centre", "read_length"]).agg(pl.len()).sort("grp", "centre", "read_length"), flush=True)
annotated_long("tcgav2", t["rail_id"]).write_parquet(INTER / "tcga_annotated_long.parquet")

# ---------------- SRA ----------------
panel = pl.read_csv(HERE / "inputs" / "sra_panel_studies.tsv", separator="\t")
sm = read_samples("srav3h", ["rail_id", "external_id", "study", "library_layout", "star.average_input_read_length",
                             "junction_coverage"])
sm = sm.rename({"star.average_input_read_length": "read_length"}).with_columns(
    pl.col("read_length").cast(pl.Float64, strict=False), pl.col("junction_coverage").cast(pl.Float64, strict=False),
    pl.col("library_layout").str.to_lowercase())
sm = sm.with_columns(pl.when(pl.col("library_layout") == "paired").then(pl.col("read_length") / 2)
                       .otherwise(pl.col("read_length")).alias("mate_len"),
                     pl.col("study").is_in(panel["study"]).alias("panel"))
sc = named_counts("srav3h")
miss = sc.join(sm, on="rail_id", how="anti").height
if miss:
    raise SystemExit(f"srav3h: {miss} runs with junction reads lack metadata")
s = zero_fill(sm.join(sc, on="rail_id", how="left", coalesce=True), cnt_cols).sort("rail_id")
s.write_parquet(INTER / "sra_per_sample.parquet")
got = panel.join(s.filter(pl.col("panel")).group_by("study").agg(pl.len().alias("runs_snaptron")), on="study", how="left")
print("SRA runs", s.height, "panel runs", s.filter(pl.col("panel")).height, "panel studies found",
      got.filter(pl.col("runs_snaptron").is_not_null()).height, "of", panel.height, flush=True)
bad = got.filter(pl.col("runs_snaptron").is_null() | (pl.col("runs_snaptron") != pl.col("n_runs")))
if bad.height:
    print("WARNING: panel studies whose run count differs between the list and Snaptron:\n", bad, flush=True)
annotated_long("srav3h", s.filter(pl.col("panel"))["rail_id"]).write_parquet(INTER / "sra_panel_annotated_long.parquet")
print("done", flush=True)
