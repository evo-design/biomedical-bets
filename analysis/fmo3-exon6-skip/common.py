"""Shared paths, junction definitions, thresholds and helpers for the fmo3-exon6-skip analysis.

Coordinates are GRCh38, 1-based. A junction is written as its intron (first and last intronic base), as in Snaptron and
recount3. Exon numbers follow the MANE Select transcript of FMO3 (ENST00000367755) in GENCODE v44, whose exon 1 is
untranslated; exon 6 (chr1:171110798-171110997, 200 nt) is the skipped exon.
"""
import gzip
import json
import sys
import time
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO, DATA, PUBLIC  # noqa: E402,F401

SLUG = "fmo3-exon6-skip"
BIG = DATA / SLUG
SNAP = BIG / "snaptron"
HERE = REPO / "analysis" / SLUG
RES = HERE / "results"
FIG = HERE / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG
GTF = PUBLIC / "raw" / "gencode_v44_annotation.gtf.gz"
FASTA = PUBLIC / "hg38" / "hg38.fa"
UA = {"User-Agent": "biomedical-bets-analysis/0.1"}
GZ = {"method": "gzip", "mtime": 0}   # gzip without a timestamp, so tables are byte-identical across runs

CHROM, STRAND = "chr1", "+"
TX = "ENST00000367755"               # FMO3 MANE Select
# Junctions (intron coordinates). Checked against the GENCODE v44 exons of the MANE transcript in 05_frame.py.
J = {"skip": (171108222, 171114006),  # exon 5 to exon 7 (exon 6 skipped)
     "inc5": (171108222, 171110797),  # exon 5 to exon 6 (inclusion, same donor as the skip junction)
     "inc7": (171110998, 171114006)}  # exon 6 to exon 7 (inclusion, same acceptor; context only)
COMPS = ("gtexv2", "tcgav2", "srav3h")

MIN_LOCAL = 5      # a sample is informative with skip + inc5 >= 5 reads
MIN_AGE = 10       # stricter depth for the age models
NBOOT, SEED = 2000, 0
AGE_MID = {"20-29": 25, "30-39": 35, "40-49": 45, "50-59": 55, "60-69": 65, "70-79": 75}

PAIRS = [("Lung", "Liver"), ("Artery - Tibial", "Artery - Aorta"),
         ("Adipose - Visceral (Omentum)", "Adipose - Subcutaneous")]
# Series set aside from the held-out SRA comparison: the Human Protein Atlas tissue series and three lung-fibrosis series
SRA_SET_ASIDE = ["ERP003613", "SRP095361", "SRP108496", "SRP033095"]


def fetch(url, tries=6, timeout=900):
    """GET with retries and back-off; raises after the last try."""
    for k in range(tries):
        try:
            req = urllib.request.Request(url, headers=UA)
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read().decode()
        except Exception as e:  # network hiccup: retry, then raise
            if k == tries - 1:
                raise
            print(f"   retry {k + 1} {url[:120]} ({e})", flush=True)
            time.sleep(10 * 2 ** k)


def read_junction(comp, name):
    """Per-sample read counts (Series indexed by rail_id) for one exact plus-strand junction from a cached Snaptron
    response. Fails if the junction row is missing or duplicated."""
    start, end = J[name]
    path = SNAP / f"fmo3_{name}_{comp}.tsv.gz"
    df = pd.read_csv(path, sep="\t", low_memory=False)
    df = df[(df.start == start) & (df.end == end) & (df.strand == STRAND)]
    if len(df) != 1:
        raise SystemExit(f"{path.name}: expected one row for {start}-{end} on {STRAND}, got {len(df)}")
    counts = {}
    for tok in str(df.iloc[0]["samples"]).split(","):
        if tok:
            rid, c = tok.split(":")
            counts[int(rid)] = counts.get(int(rid), 0) + int(c)
    return pd.Series(counts, dtype=float)


def junction_table(comp):
    """rail_id x (skip, inc5, inc7) read counts for one Snaptron compilation (zero where absent)."""
    return pd.DataFrame({k: read_junction(comp, k) for k in J}).fillna(0.0)


def add_skip(s):
    """Local skip fraction = skip / (skip + inc5), defined where the sample has at least MIN_LOCAL local reads."""
    s = s.copy()
    s["local"] = s.skip + s.inc5
    s["frac"] = np.where(s.local >= MIN_LOCAL, s.skip / s.local.where(s.local > 0, 1), np.nan)
    return s


def boot_median(x, n=NBOOT):
    """Median and percentile bootstrap 95% CI of the median, with a fresh fixed-seed generator per call."""
    rng = np.random.default_rng(SEED)
    x = np.sort(np.asarray(x, dtype=float))
    b = np.median(rng.choice(x, size=(n, len(x)), replace=True), axis=1)
    return float(np.median(x)), float(np.percentile(b, 2.5)), float(np.percentile(b, 97.5))


def dump(obj, path):
    json.dump(obj, open(path, "w"), indent=1, sort_keys=True, default=float)
