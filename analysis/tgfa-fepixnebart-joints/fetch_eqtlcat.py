"""Fetch eQTL Catalogue release 8 summary statistics for TGFA (chr2:70,240,000-70,740,000, GRCh38) by remote tabix.

Usage: python3 fetch_eqtlcat.py METADATA_TSV DATASET_LIST OUT_TSV_GZ
Only the datasets listed in DATASET_LIST (the 126 bulk gene-expression, microarray, and aptamer datasets with TGFA
rows; the rule is implemented in list_eqtlcat_datasets.py) are read. Each output row carries the dataset metadata
followed by the eQTL Catalogue columns (beta is for the ALT allele). A dataset that cannot be read after six tries
stops the run.
"""
import csv
import gzip
import os
import sys
import tempfile
import time

import pysam

META, LIST, OUT = sys.argv[1], sys.argv[2], os.path.abspath(sys.argv[3])  # absolute: the script changes directory below
BASE = "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/{s}/{d}/{d}.all.tsv.gz"
CHROM, START, END, GENE = "2", 70240000, 70740000, "ENSG00000163235"
COLS = ["molecular_trait_id", "chromosome", "position", "ref", "alt", "variant", "ma_samples", "maf", "pvalue",
        "beta", "se", "type", "ac", "an", "r2", "molecular_trait_object_id", "gene_id", "median_tpm", "rsid"]
want = [x.strip() for x in open(LIST) if x.strip()]
meta = {r["dataset_id"]: r for r in csv.DictReader(open(META), delimiter="\t")}
missing = [d for d in want if d not in meta]
if missing:
    raise SystemExit(f"datasets not in metadata: {missing}")

tmp = tempfile.mkdtemp(prefix="eqtl_tbi_")
os.chdir(tmp)  # pysam caches the remote index in the working directory
with gzip.open(OUT, "wt") as out:
    out.write("\t".join(["dataset_id", "study_label", "sample_group", "tissue_label", "condition_label",
                         "sample_size", "quant_method"] + COLS) + "\n")
    for i, d in enumerate(want):
        row = meta[d]
        url = BASE.format(s=row["study_id"], d=d)
        last = None
        for attempt in range(6):
            try:
                tb = pysam.TabixFile(url)
                rows = [f for f in (line.split("\t") for line in tb.fetch(CHROM, START, END)) if f[16] == GENE]
                tb.close()
                break
            except Exception as ex:  # network flakiness: retry, then stop the run
                last = ex
                time.sleep(5 * (attempt + 1))
        else:
            raise RuntimeError(f"could not read {d}: {last!r}")
        if not rows:
            print(f"warning: no TGFA rows in {d}", flush=True)
        pre = [d, row["study_label"], row["sample_group"], row["tissue_label"], row["condition_label"],
               row["sample_size"], row["quant_method"]]
        for f in rows:
            out.write("\t".join(pre + f) + "\n")
        print(i, d, row["study_label"], row["sample_group"], len(rows), flush=True)
for x in os.listdir(tmp):
    os.remove(os.path.join(tmp, x))
os.rmdir(tmp)
