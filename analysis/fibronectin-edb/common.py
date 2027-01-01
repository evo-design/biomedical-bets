"""Shared paths, junction definitions, thresholds and helpers for the fibronectin-edb analysis.

Coordinates are GRCh38, 1-based. A junction is written as its intron (first and last intronic base), as in Snaptron and
recount3. Exon numbers follow the MANE Select transcript of FN1 (ENST00000354785) in GENCODE v44, in which the extra
domain B (EDB) exon is exon 25.
"""
import gzip
import io
import json
import re
import sys
import time
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO, DATA, PUBLIC  # noqa: E402,F401

SLUG = "fibronectin-edb"
BIG = DATA / SLUG
SNAP = BIG / "snaptron"
GTEXP = BIG / "gtex_portal"
HERE = REPO / "analysis" / SLUG
RES = HERE / "results"
FIG = HERE / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG
GTF = PUBLIC / "raw" / "gencode_v44_annotation.gtf.gz"
UA = {"User-Agent": "biomedical-bets-analysis/0.1"}
GZ = {"method": "gzip", "mtime": 0}   # gzip without a timestamp, so tables are byte-identical across runs

# FN1 junctions around the EDB exon (minus strand). Checked against GENCODE v44 MANE exons in 02_shares.py.
J = {"inc1": (215393204, 215394527),   # exon 24 to EDB (exon 25)
     "inc2": (215391815, 215392930),   # EDB to exon 26
     "skip": (215391815, 215394527)}   # exon 24 to exon 26
CHROM, STRAND = "chr2", "-"

MIN_INF = 20      # informative sample: mean inclusion + skip >= 20 reads
MIN_N = 10        # a group is reported when it has >= 10 informative samples
NBOOT, SEED = 2000, 0
LEAD = ["SKCM", "LUAD", "LUSC", "KIRC", "PAAD", "BRCA", "HNSC", "OV", "SARC", "PRAD"]   # TCGA types with EDB drug trials
ORGANS = {"Prostate": "prostate", "Colon - Transverse": "transverse colon", "Stomach": "stomach"}
SAME_ORGAN = {"Prostate": ["PRAD"], "Colon - Transverse": ["COAD", "READ"], "Stomach": ["STAD"]}
ARTERIES = ["Artery - Aorta", "Artery - Coronary", "Artery - Tibial"]
HPA_STUDY = "ERP003613"   # Human Protein Atlas tissue RNA-seq (Fagerberg et al. 2014)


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


def read_snaptron_junction(path, start, end):
    """Per-sample read counts (Series indexed by rail_id) for one exact minus-strand junction from a cached Snaptron
    response. Fails if the junction row is missing or duplicated."""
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
    """rail_id x (inc1, inc2, skip) read counts for one Snaptron compilation (zero where absent)."""
    cols = {k: read_snaptron_junction(SNAP / f"fn1_{k}_{comp}.tsv.gz", *v) for k, v in J.items()}
    return pd.DataFrame(cols).fillna(0.0)


def add_metrics(s):
    """Share, informative flag and amount (RPM) from inc1, inc2, skip and junction_coverage columns."""
    s = s.copy()
    s["inc"] = (s.inc1 + s.inc2) / 2
    s["den"] = s.inc + s.skip
    s["informative"] = s.den >= MIN_INF
    s["share"] = np.where(s.informative, s.inc / s.den.where(s.den > 0, 1), np.nan)
    s["rpm"] = s.inc * 1e6 / s.junction_coverage
    return s


def boot_median(x, n=NBOOT):
    """Median and bootstrap 95% CI (percentile) of the median; a fresh generator with the fixed seed for every call, so
    each interval depends only on its own data (sorted first, so it does not depend on row order either)."""
    rng = np.random.default_rng(SEED)
    x = np.sort(np.asarray(x, dtype=float))
    if len(x) == 0:
        return float("nan"), float("nan"), float("nan")
    b = np.median(rng.choice(x, size=(n, len(x)), replace=True), axis=1)
    return float(np.median(x)), float(np.percentile(b, 2.5)), float(np.percentile(b, 97.5))


def dump(obj, path):
    json.dump(obj, open(path, "w"), indent=1, sort_keys=True, default=float)
