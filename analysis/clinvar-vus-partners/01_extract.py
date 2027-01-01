"""Extract the columns used here from one monthly ClinVar release into parquet.

    python3 analysis/clinvar-vus-partners/01_extract.py 2020-12

Reads RAW/variant_summary_<month>.txt.gz and RAW/submission_summary_<month>.txt.gz (tab-delimited, header line
starting with '#') and writes PQ/<month>_vs.parquet (GRCh38 rows) and PQ/<month>_ss.parquet. All values are read as
strings. Existing outputs are kept.
"""
import gzip
import sys

import polars as pl

from common import PQ, RAW

VS_KEEP = ["VariationID", "Type", "GeneSymbol", "ClinicalSignificance", "ReviewStatus", "NumberSubmitters",
           "OriginSimple", "Assembly"]
SS_KEEP = ["VariationID", "ClinicalSignificance", "ReviewStatus", "CollectionMethod", "Submitter", "SCV"]


def header(path, prefix):
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith(prefix):
                return line.rstrip("\n").lstrip("#").split("\t")
            if not line.startswith("#"):
                break
    raise RuntimeError(f"no header line starting with {prefix!r} in {path}")


def read(path, prefix, keep):
    cols = header(path, prefix)
    missing = [k for k in keep if k not in cols]
    if missing:
        raise RuntimeError(f"{path}: missing columns {missing}")
    idx = [cols.index(k) for k in keep]
    df = pl.read_csv(path, separator="\t", has_header=False, comment_prefix="#", quote_char=None,
                     columns=idx, new_columns=[cols[i] for i in sorted(idx)], infer_schema_length=0,
                     truncate_ragged_lines=True)
    return df.select(keep)


month = sys.argv[1]
PQ.mkdir(parents=True, exist_ok=True)
out_vs, out_ss = PQ / f"{month}_vs.parquet", PQ / f"{month}_ss.parquet"
if not out_vs.exists():
    vs = read(RAW / f"variant_summary_{month}.txt.gz", "#AlleleID\t", VS_KEEP)
    n = vs.height
    vs = vs.filter(pl.col("Assembly") == "GRCh38")
    print(f"{month} variant_summary rows {n}, GRCh38 {vs.height}", flush=True)
    vs.write_parquet(out_vs)
if not out_ss.exists():
    ss = read(RAW / f"submission_summary_{month}.txt.gz", "#VariationID\t", SS_KEEP)
    print(f"{month} submission_summary rows {ss.height}", flush=True)
    if ss.height == 0:
        raise RuntimeError(f"{month}: empty submission_summary")
    ss.write_parquet(out_ss)
print("done", month, flush=True)
