"""Shared paths, constants and helpers for the natural-skip-screen analysis."""
import gzip
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO, DATA, PUBLIC  # noqa: E402

SLUG = "natural-skip-screen"
BIG = DATA / SLUG                       # downloads and intermediates for this bet
HERE = REPO / "analysis" / SLUG
RES = HERE / "results"
FIGS = HERE / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG

MANE_GTF = BIG / "mane" / "MANE.GRCh38.v1.5.ensembl_genomic.gtf.gz"
HG38 = PUBLIC / "hg38" / "hg38.fa"
GENCC = BIG / "gencc" / "gencc_submissions.tsv"
CLINGEN_VALIDITY = BIG / "clingen" / "clingen_gene_validity.csv"
CLINVAR_VCF = BIG / "clinvar" / "clinvar_20261215.vcf.gz"
R3 = BIG / "recount3"                   # recount3 GTEx v8 junctions and metadata, one folder per project
JX = BIG / "jcounts"                    # target-junction counts per project (step 03)

# The 31 recount3 GTEx tissue projects (GTEx SMTS tissues) and the two-letter folder recount3 files them under.
PROJECTS = ["ADIPOSE_TISSUE", "ADRENAL_GLAND", "BLADDER", "BLOOD", "BLOOD_VESSEL", "BONE_MARROW", "BRAIN", "BREAST",
            "CERVIX_UTERI", "COLON", "ESOPHAGUS", "FALLOPIAN_TUBE", "HEART", "KIDNEY", "LIVER", "LUNG", "MUSCLE",
            "NERVE", "OVARY", "PANCREAS", "PITUITARY", "PROSTATE", "SALIVARY_GLAND", "SKIN", "SMALL_INTESTINE",
            "SPLEEN", "STOMACH", "TESTIS", "THYROID", "UTERUS", "VAGINA"]
# recount3 has a 32nd GTEx project, STUDY_NA (samples without a tissue label), which is not used.

# Exon rules (the same for targets and background exons)
DET_READS, DET_SAMPLES = 2, 5            # detected: skip junction with >= 2 reads in >= 5 samples
ROB_PSI, ROB_MIN_SAMPLES = 0.01, 50      # robust: detected and pooled PSI >= 1% in a sub-tissue with >= 50 samples
POWER_READS = 5000                       # well-covered: >= 5,000 inclusion reads pooled over all samples
LOW_PSI = 0.001                          # "essentially never skipped": pooled PSI below 0.1%
NEG_PSI = 0.10                           # negative-set comparison: highest sub-tissue PSI >= 10%

# Sub-tissues that are cell lines rather than tissue (excluded in a sensitivity analysis)
CELL_LINES = ["Cells - Leukemia cell line (CML)", "Cells - EBV-transformed lymphocytes", "Cells - Cultured fibroblasts"]

# The 14 published or proposed ASO-targeted in-frame exons, in literature numbering, with the MANE Select exon that
# carries each. COL7A1: MANE NM_000094.4 has an extra 5' UTR exon, so literature exon N is MANE exon N+1. The other
# exons match MANE numbering (checked by length or position against the source papers).
POSITIVES = [
    # gene, literature exon, MANE exon, kind, experimental bypass evidence
    ("USH2A", 13, 13, "bypass", True),
    ("COL7A1", 73, 74, "bypass", True),
    ("COL7A1", 80, 81, "bypass", True),
    ("COL7A1", 105, 106, "bypass", True),
    ("CEP290", 36, 36, "bypass", True),
    ("DYSF", 32, 32, "bypass", True),
    ("CFTR", 23, 23, "bypass", True),
    ("NF1", 17, 17, "bypass", True),
    ("NF1", 52, 52, "proposed in silico", False),
    ("TECPR2", 8, 8, "bypass", True),
    ("ABCA4", 17, 17, "bypass", True),
    ("KCNH2", 6, 6, "proposed in a commentary", False),
    ("APP", 17, 17, "isoform switch", False),
    ("MAPT", 10, 10, "isoform switch", False),
]
# DMD exons with approved or clinical-stage skipping ASOs (context; out of frame on their own)
DMD_EXONS = [44, 45, 51, 53]


def pos_frame():
    return pd.DataFrame(POSITIVES, columns=["gene", "lit_exon", "exon_number", "kind", "bypass_tested"])


def write_tsv(df, path, **kw):
    """Deterministic TSV (plain or gzip without a timestamp), written to a temporary file and renamed into place."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f".{path.name}.{os.getpid()}.tmp")
    if str(path).endswith(".gz"):
        with open(tmp, "wb") as raw, gzip.GzipFile(filename=str(path), fileobj=raw, mode="wb", mtime=0) as fh:
            fh.write(df.to_csv(sep="\t", index=False, lineterminator="\n", **kw).encode())
    else:
        df.to_csv(tmp, sep="\t", index=False, lineterminator="\n", **kw)
    os.replace(tmp, path)


def read_tsv(path, **kw):
    return pd.read_csv(path, sep="\t", low_memory=False, **kw)
