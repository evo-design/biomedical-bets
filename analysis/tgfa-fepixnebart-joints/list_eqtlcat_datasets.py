"""Derive eqtlcat_datasets.txt: the eQTL Catalogue release 8 datasets read by fetch_eqtlcat.py.

Usage: python3 list_eqtlcat_datasets.py METADATA_TSV OUT_LIST
Rule: every bulk dataset (study_type "bulk") quantified as gene expression, microarray, or aptamer ("ge",
"microarray", "aptamer") that has at least one row for TGFA (ENSG00000163235) in chr2:70,240,000-70,740,000 (GRCh38),
checked by remote tabix. Single-cell datasets and splicing, exon, and transcript quantifications are not used.
The list is committed, so fetch_data.sh does not re-run this step; it is kept to show how the list was made. It writes
the excluded datasets (no TGFA rows) to OUT_LIST.excluded.tsv. A dataset that cannot be read after six tries stops
the run.
"""
import csv
import os
import sys
import tempfile
import time

import pysam

META, OUT = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
BASE = "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/{s}/{d}/{d}.all.tsv.gz"
CHROM, START, END, GENE = "2", 70240000, 70740000, "ENSG00000163235"
rows = [r for r in csv.DictReader(open(META), delimiter="\t")
        if r["study_type"] == "bulk" and r["quant_method"] in ("ge", "microarray", "aptamer")]
rows.sort(key=lambda r: r["dataset_id"])
print(f"{len(rows)} bulk ge/microarray/aptamer datasets in the metadata", flush=True)

tmp = tempfile.mkdtemp(prefix="eqtl_list_")
os.chdir(tmp)  # pysam caches the remote index in the working directory
keep, drop = [], []
for i, r in enumerate(rows):
    url = BASE.format(s=r["study_id"], d=r["dataset_id"])
    last = None
    for attempt in range(6):
        try:
            tb = pysam.TabixFile(url)
            lines = list(tb.fetch(CHROM, START, END))
            tb.close()
            break
        except Exception as ex:  # network flakiness: retry, then stop the run
            last = ex
            time.sleep(5 * (attempt + 1))
    else:
        raise RuntimeError(f"could not read {r['dataset_id']}: {last!r}")
    n_tgfa = sum(1 for line in lines if line.split("\t")[16] == GENE)
    (keep if n_tgfa else drop).append((r, len(lines), n_tgfa))
    print(i, r["dataset_id"], r["study_label"], r["sample_group"], len(lines), n_tgfa, flush=True)
    for x in os.listdir(tmp):
        os.remove(os.path.join(tmp, x))
os.rmdir(tmp)

with open(OUT, "w") as fh:
    fh.write("".join(f"{r['dataset_id']}\n" for r, _, _ in keep))
with open(OUT + ".excluded.tsv", "w") as fh:
    fh.write("dataset_id\tstudy_label\tsample_group\tquant_method\trows_in_window\ttgfa_rows\n")
    for r, n, k in drop:
        fh.write(f"{r['dataset_id']}\t{r['study_label']}\t{r['sample_group']}\t{r['quant_method']}\t{n}\t{k}\n")
print(f"kept {len(keep)}, excluded {len(drop)}", flush=True)
