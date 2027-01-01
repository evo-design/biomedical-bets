#!/usr/bin/env python3
"""Per-sample junction counts joined to sample metadata, for TCGA and GTEx v8 (Snaptron compilations tcgav2, gtexv2).

Writes DATA/gnas-neojunction/intermediate/{tcga,gtex}_per_sample.parquet. Every sample in each compilation's sample
table is kept (samples without reads at a locus get zeros). Columns: nj, can, nj8, don4 (GNAS junctions in gnas.JX),
donor_all (all reads leaving the shared GNAS donor), acc_nj_all and acc_nj_main (all reads entering the shifted
acceptor, and those from the shared donor), egfr_v3 and egfr_e12 (EGFRvIII and wild-type exon 1 to exon 2), rpl22_nj
and rpl22_can (RPL22 neojunction and canonical exon 2 to exon 3)."""
import polars as pl

from gnas import INTER, SNAP, per_sample

INTER.mkdir(parents=True, exist_ok=True)
COUNT_COLS = ["nj", "can", "nj8", "don4", "donor_all", "acc_nj_all", "acc_nj_main", "egfr_v3", "egfr_e12",
              "rpl22_nj", "rpl22_can"]


def read_samples(comp, cols):
    d = pl.read_csv(SNAP / f"{comp}_samples.tsv", separator="\t", infer_schema_length=0, quote_char=None, columns=cols)
    d = d.with_columns(pl.col("rail_id").cast(pl.Int64))
    if d["rail_id"].n_unique() != d.height:
        raise SystemExit(f"{comp}: duplicate rail_ids in sample table")
    return d


def attach(meta, comp):
    c = per_sample(comp)
    miss = c.join(meta, on="rail_id", how="anti").height
    if miss:
        raise SystemExit(f"{comp}: {miss} samples with junction reads lack metadata")
    out = meta.join(c, on="rail_id", how="left", coalesce=True)
    return out.with_columns([pl.col(k).fill_null(0).cast(pl.Int64) for k in COUNT_COLS]).sort("rail_id")


# ---------------- TCGA ----------------
tm = read_samples("tcgav2", ["rail_id", "study", "tcga_barcode", "cgc_sample_sample_type",
                             "gdc_cases.samples.sample_type", "gdc_cases.case_id", "star.average_input_read_length"])
tm = tm.rename({"cgc_sample_sample_type": "sample_type", "gdc_cases.samples.sample_type": "gdc_sample_type",
                "gdc_cases.case_id": "case_id", "star.average_input_read_length": "read_length"})
tm = tm.with_columns(pl.col("tcga_barcode").str.slice(0, 12).alias("donor"),
                     pl.col("read_length").cast(pl.Float64))
t = attach(tm, "tcgav2")
t.write_parquet(INTER / "tcga_per_sample.parquet")
print("TCGA libraries", t.height, flush=True)
print(t.group_by("sample_type").len().sort("sample_type"), flush=True)

# ---------------- GTEx ----------------
gm = read_samples("gtexv2", ["rail_id", "SAMPID", "SUBJID", "SMTS", "SMTSD", "star.average_input_read_length"])
gm = gm.rename({"star.average_input_read_length": "read_length"}).with_columns(pl.col("read_length").cast(pl.Float64))
g = attach(gm, "gtexv2")
g.write_parquet(INTER / "gtex_per_sample.parquet")
print("GTEx samples", g.height, flush=True)
for name, d in (("TCGA", t), ("GTEx", g)):
    print(name, "read totals:", {k: int(d[k].sum()) for k in COUNT_COLS}, flush=True)
