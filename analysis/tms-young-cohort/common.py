"""Shared paths and helpers for analysis/tms-young-cohort."""
import gzip
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA as _DATA  # noqa: E402

SLUG = "tms-young-cohort"
DATA = _DATA / SLUG
RES = HERE / "results"
RES.mkdir(exist_ok=True)
SS2 = DATA / "cxg" / "98e5ea9f-16d6-47ec-a529-686e76515e39.h5ad"
TENX = DATA / "cxg" / "48b37086-25f7-4ecd-be66-f5bb378e3aea.h5ad"
GEO = DATA / "geo"
GTEX = DATA / "gtex"
MOUSE_GTF = DATA / "ref" / "gencode.vM23.annotation.gtf.gz"
HUMAN_GTF = DATA / "ref" / "gencode.v44.annotation.gtf.gz"
MOUSE_SPANS = RES / "mouse_gene_spans.tsv.gz"
HUMAN_SPANS = RES / "human_gene_spans.tsv.gz"

# Analysis thresholds, used by the scripts and written to numbers.json ("params").
MIN_CPM = {"ss2": 10.0, "10x": 1.0}  # pooled mean CPM for a gene in the pooled statistic, by platform
PSEUDO_CPM = 0.1                      # pseudocount added to each group's pooled mean CPM in the log2 ratio
MIN_CELLS_ORGAN = 50                  # cells per age group for an organ's pooled statistic
MIN_CELLS_STRATUM = 30                # cells per age group for a cell-type stratum
MIN_MICE = 2                          # mice per age group for the mouse-level statistic
MIN_DONOR_GENES = 2000                # genes with mean log2(CPM + 1) > 1 for the mouse-level statistic
S0_FRACTION = 0.1                     # variance offset of the mouse-level t, as a fraction of the median Welch SE
MIN_BULK_SAMPLES = 10                 # samples per organ in the bulk series
MIN_GTEX_SAMPLES = 40                 # samples per GTEx tissue
WITHIN_THRESHOLD = -0.2               # organs below this value between 18 and 24 months are counted on the page

# Gene types kept in the 10x Genomics mm10-2020-A reference built from GENCODE vM23.
TENX_TYPES = {"protein_coding", "lncRNA", "IG_C_gene", "IG_D_gene", "IG_J_gene", "IG_LV_gene", "IG_V_gene",
              "IG_V_pseudogene", "IG_J_pseudogene", "IG_C_pseudogene", "TR_C_gene", "TR_D_gene", "TR_J_gene",
              "TR_V_gene", "TR_V_pseudogene", "TR_J_pseudogene"}


def gene_spans(gtf):
    """Gene records of a GENCODE GTF: id (no version), name, type, chromosome, span (end - start + 1)."""
    rows = []
    att = re.compile(r'(gene_id|gene_name|gene_type) "([^"]+)"')
    with gzip.open(gtf, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            p = line.split("\t", 9)
            if p[2] != "gene":
                continue
            a = dict(att.findall(p[8]))
            gid = a["gene_id"]
            if gid.endswith("_PAR_Y"):
                continue
            rows.append((gid.split(".")[0], a["gene_name"], a["gene_type"], p[0], int(p[4]) - int(p[3]) + 1))
    return pd.DataFrame(rows, columns=["gene_id", "gene_name", "gene_type", "chrom", "span"])


def spearman(x, y):
    from scipy import stats
    r = stats.spearmanr(x, y)
    return float(r.statistic)
