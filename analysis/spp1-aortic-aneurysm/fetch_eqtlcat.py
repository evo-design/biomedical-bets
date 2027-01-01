"""Read the SPP1 window (chr4:87.70-88.25 Mb, GRCh38) of every bulk gene-level eQTL Catalogue release 8 dataset from
its release 8 summary-statistics Parquet file (pub/databases/spot/eQTL/r8/sumstats/<study>/<dataset>/<dataset>.all.parquet)
and keep the rows for SPP1, MEPE, IBSP, and DMP1, with the dataset metadata prepended.

Usage: python -I fetch_eqtlcat.py METADATA.tsv OUT.tsv.gz STATUS.tsv

Only the needed parts of each file are transferred, by HTTP range requests: the Parquet footer, the gene_id column of
the row groups whose chromosome and position statistics overlap the window, and then the full row groups that contain
one of the four genes. (The older unversioned sumstats/ folder holds release 7 and earlier files, with GTEx v8 in place
of GTEx v10 and without the datasets added in release 8, so it is not used.)

Datasets: every row of the release 8 metadata with study_type "bulk" and quant_method "ge" (RNA-seq gene
expression), "microarray", or "aptamer" (171 datasets). Each dataset is tried up to EQTL_TRIES times (default 6), with
EQTL_THREADS datasets read at a time (default 6). A dataset that still cannot be read is reported with a WARNING and
recorded as "unavailable" in STATUS.tsv (with the error); the run stops, without writing OUT, if more than
EQTL_MAX_UNAVAILABLE of the datasets (default 0) are unavailable. STATUS.tsv lists every selected dataset with its
status and the number of rows kept. Each dataset read is saved in OUT.cache/ as soon as it is read, so that an
interrupted run resumes where it stopped; the cache is removed once OUT is written.
"""
import csv
import gzip
import math
import os
import shutil
import sys
import time
from concurrent.futures import ThreadPoolExecutor

import aiohttp
import fsspec
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

META, OUT, STATUS = (os.path.abspath(a) for a in sys.argv[1:4])
BASE = "http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/r8/sumstats/{s}/{d}/{d}.all.parquet"
CHROM, START, END = "4", 87700000, 88250000
GENES = {"ENSG00000118785", "ENSG00000152595", "ENSG00000029559", "ENSG00000152592"}
GENE_SET = pa.array(sorted(GENES))
COLS = ["molecular_trait_id", "chromosome", "position", "ref", "alt", "variant", "ma_samples", "maf", "pvalue",
        "beta", "se", "type", "ac", "an", "r2", "molecular_trait_object_id", "gene_id", "median_tpm", "rsid"]
PRE = ["dataset_id", "study_label", "sample_group", "tissue_label", "condition_label", "sample_size", "quant_method"]
QUANT = {"ge", "microarray", "aptamer"}
TRIES = int(os.environ.get("EQTL_TRIES", "6"))
THREADS = int(os.environ.get("EQTL_THREADS", "6"))
MAXU = float(os.environ.get("EQTL_MAX_UNAVAILABLE", "0"))

meta = [r for r in csv.DictReader(open(META), delimiter="\t")
        if r["study_type"] == "bulk" and r["quant_method"] in QUANT]
if not meta:
    raise SystemExit(f"no bulk gene-level datasets in {META}")
print(f"{len(meta)} bulk gene-level datasets selected", flush=True)
FS = fsspec.filesystem("http")


def fmt(v):
    if v is None or (isinstance(v, float) and math.isnan(v)):
        return "NA"
    return str(v)


def read_once(url):
    with FS.open(url, block_size=2 ** 20, cache_type="none") as f:
        pf = pq.ParquetFile(f, pre_buffer=True)
        md = pf.metadata
        names = [md.row_group(0).column(j).path_in_schema for j in range(md.num_columns)]
        if [c for c in COLS if c not in names]:
            raise ValueError(f"columns missing from {url}: {[c for c in COLS if c not in names]}")
        ci, pi = names.index("chromosome"), names.index("position")
        cand = []
        for i in range(md.num_row_groups):
            rg = md.row_group(i)
            c, p = rg.column(ci).statistics, rg.column(pi).statistics
            if c is None or p is None or not (c.has_min_max and p.has_min_max):
                cand.append(i)
            elif c.min == c.max:
                if c.min == CHROM and p.min <= END and p.max >= START:
                    cand.append(i)
            elif c.min <= CHROM <= c.max:   # row group spans chromosomes: keep it if chromosome 4 can be in it
                cand.append(i)
        keep = [i for i in cand
                if pc.any(pc.is_in(pf.read_row_group(i, columns=["gene_id"])["gene_id"], value_set=GENE_SET)).as_py()]
        if not keep:
            return []
        tb = pf.read_row_groups(keep, columns=COLS)
    tb = tb.filter(pc.is_in(tb["gene_id"], value_set=GENE_SET))
    tb = tb.filter(pc.and_(pc.equal(tb["chromosome"], CHROM),
                           pc.and_(pc.greater_equal(tb["position"], START), pc.less_equal(tb["position"], END))))
    cols = [tb[c].to_pylist() for c in COLS]
    return [[fmt(v) for v in row] for row in zip(*cols)]


CACHE = OUT + ".cache"
os.makedirs(CACHE, exist_ok=True)


def read(row):
    d = row["dataset_id"]
    c = os.path.join(CACHE, d + ".tsv.gz")
    if os.path.exists(c):
        with gzip.open(c, "rt") as fh:
            rows = [ln.rstrip("\n").split("\t") for ln in fh]
        print(f"cached {d} rows={len(rows)}", flush=True)
        return d, rows, None
    url = BASE.format(s=row["study_id"], d=d)
    last = None
    for attempt in range(TRIES):
        try:
            t0 = time.time()
            rows = read_once(url)
            with gzip.open(c + ".part", "wt") as fh:
                fh.writelines("\t".join(f) + "\n" for f in rows)
            os.rename(c + ".part", c)
            print(f"{d} {row['study_label']} {row['sample_group']} rows={len(rows)} {time.time() - t0:.0f}s", flush=True)
            return d, rows, None
        except (OSError, ValueError, TimeoutError, aiohttp.ClientError, pa.ArrowException) as ex:
            last = ex
            print(f"retry {d} {attempt}: {ex!r}", flush=True)
            time.sleep(10 * (attempt + 1))
    return d, None, repr(last)


kept, status = {}, {}
with ThreadPoolExecutor(THREADS) as ex:
    for d, rows, err in ex.map(read, meta):
        if rows is None:
            status[d] = err
            print(f"WARNING: {d} not read: {err}", flush=True)
        else:
            kept[d] = rows

failed = [r for r in meta if r["dataset_id"] not in kept]
with open(STATUS, "w") as fh:
    fh.write("study_id\tdataset_id\tstudy_label\tsample_group\tquant_method\tstatus\tn_rows\terror\n")
    for row in meta:
        d = row["dataset_id"]
        ok = d in kept
        fh.write("\t".join([row["study_id"], d, row["study_label"], row["sample_group"], row["quant_method"],
                            "read" if ok else "unavailable", str(len(kept[d])) if ok else "", "" if ok else status[d]])
                 + "\n")
if len(failed) > MAXU * len(meta):
    raise SystemExit(f"{len(failed)} of {len(meta)} datasets unavailable; not writing {OUT}")

part = OUT + ".part"
with gzip.open(part, "wt") as out:
    out.write("\t".join(PRE + COLS) + "\n")
    for row in meta:
        pre = [row[k] for k in PRE]
        for f in kept.get(row["dataset_id"], []):
            out.write("\t".join(pre + f) + "\n")
os.rename(part, OUT)
shutil.rmtree(CACHE)
print(f"wrote {OUT} and {STATUS}: {len(kept)} read, {len(failed)} unavailable", flush=True)
