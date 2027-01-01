"""Shared paths and parsers for analysis/lupus-neutrophil-series."""
import gzip
import os
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO, DATA, PUBLIC  # noqa: E402

SLUG = "lupus-neutrophil-series"
A = REPO / "analysis" / SLUG
RES = A / "results"
D = DATA / SLUG
DL = D / "dl"
READS = D / "reads"          # cached first reads of each run (public SRA data)
WORK = D / "work"            # read-name hashes and per-run statistics
PRIVATE = D / "private"      # per-run allele counts; deleted after the concordance matrix is computed
REF = D / "ref"
HG38 = PUBLIC / "hg38" / "hg38.fa"
# External tools: set LNS_BIN (directory with minimap2 and samtools) and LNS_FASTQ_DUMP (sra-tools fastq-dump),
# or put the tools on PATH.
BIN = os.environ.get("LNS_BIN") or str(Path(shutil.which("minimap2") or "minimap2").parent)
FQD = os.environ.get("LNS_FASTQ_DUMP") or shutil.which("fastq-dump") or "fastq-dump"
for p in (RES, READS, WORK, REF):
    p.mkdir(parents=True, exist_ok=True)

NGENO = 4_000_000   # first R1 reads used for genotyping
NHEAD = 100_000     # first R1 reads used for read identity

# The two GSE261866 runs deposited under sle_pmn5 and sle_pmn13
DUP_A, DUP_B = "SRR28380586", "SRR28380578"


def series_matrix(acc):
    """Sample table of a GEO series matrix: one row per sample, characteristics as columns."""
    import pandas as pd
    rows, chars, descs = {}, [], []
    with gzip.open(DL / "geo" / f"{acc}_series_matrix.txt.gz", "rt") as f:
        for line in f:
            if not line.startswith("!Sample_"):
                continue
            p = line.rstrip("\n").split("\t")
            v = [x.strip('"') for x in p[1:]]
            if p[0] == "!Sample_characteristics_ch1":
                chars.append(v)
            elif p[0] == "!Sample_description":
                descs.append(v)
            else:
                rows.setdefault(p[0], v)
    m = pd.DataFrame({"gsm": rows["!Sample_geo_accession"], "title": rows["!Sample_title"]})
    for i, v in enumerate(descs):
        m[f"description{i + 1}"] = v
    for v in chars:
        k = v[0].split(":")[0].strip().lower()
        m[k] = [x.split(":", 1)[1].strip() if ":" in x else x for x in v]
    return m


def live_record(acc):
    """Fields of a GEO record in SOFT text form, as downloaded by fetch_data.sh."""
    out = {}
    for line in open(DL / "live" / f"{acc}.txt"):
        if " = " in line:
            k, v = line.rstrip("\n").split(" = ", 1)
            out.setdefault(k.strip(), []).append(v)
    return out
