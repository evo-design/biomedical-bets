"""Shared constants and helpers for the short-read-neojunctions analysis.

Coordinates are GRCh38, 1-based. Junctions use Snaptron intron coordinates (first and last intronic base). RPL22 and
RPL7 are on the minus strand, so a junction's donor is at its intron end and its acceptor at its intron start."""
import gzip
import json
import math
import sys
import time
import urllib.request
from pathlib import Path

import polars as pl

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO, DATA, PUBLIC  # noqa: E402,F401

SLUG = "short-read-neojunctions"
HERE = REPO / "analysis" / SLUG
RES = HERE / "results"
OWN = DATA / SLUG
SNAP = OWN / "snaptron"
INTER = OWN / "intermediate"
BASE = "https://snaptron.cs.jhu.edu"
UA = {"User-Agent": "public-data-analysis/0.1"}
COMPS = ["tcgav2", "srav3h"]

# Loci fetched from Snaptron (every minus-strand junction lying inside the window)
LOCI = {
    "RPL22": "chr1:6180000-6210000",
    "RPL7": "chr8:73280000-73300000",
}
# Named junctions: name -> (chrom, intron start, intron end)
J = {
    "J1": ("chr1", 6197757, 6199561),     # RPL22 exon 1 -> exon 2 (internal control)
    "J2": ("chr1", 6193055, 6197651),     # RPL22 exon 2 -> exon 3, canonical
    "J3": ("chr1", 6186817, 6192929),     # RPL22 exon 3 -> exon 4
    "NJ": ("chr1", 6193049, 6197651),     # RPL22 neojunction: exon 2 -> 6 nt inside exon 3
    "R7e1": ("chr8", 73292798, 73293598),  # RPL7 exon 1 -> exon 2, canonical partner of the novel acceptor
    "R7int": ("chr8", 73291253, 73291551),  # RPL7 internal reference junction
    "R7nov": ("chr8", 73292992, 73293598),  # RPL7 novel acceptor (exon 1 donor -> inside intron/exon 2 region)
}
NAMED_BY_LOCUS = {"RPL22": ["J1", "J2", "J3", "NJ"], "RPL7": ["R7e1", "R7int", "R7nov"]}

# TCGA sequencing groups (centre code from the aliquot barcode; read length = STAR average input read length, the sum
# of both mates for paired libraries)
GROUP_ORDER = ["UNC 2x48/2x50", "UNC 1x76", "BCGSC STAD 2x50", "BCGSC LAML 2x50", "BCGSC STAD 2x75",
               "BCGSC OV/ESCA 2x75", "Broad GBM 2x76"]
LONG_GROUPS = ["BCGSC STAD 2x75", "BCGSC OV/ESCA 2x75", "Broad GBM 2x76"]

INF_MIN = 300      # informative for the NJ at 1%: NJ + canonical reads >= 300 (3 NJ reads expected at 1%)
J1_MIN = 100       # samples with >= 100 exon 1 -> 2 reads enter the J2/J1 ratio
STUDY_MIN_RUNS = 5  # SRA studies need >= 5 such runs per read-length class
SHORT_MAX = 52     # SRA mate length classes: <= 52 nt, 53-74 nt, >= 75 nt
LONG_MIN = 75
POS_MIN_READS = 3  # positive call: >= 3 NJ reads and PSI >= 5% (denominator: larger of donor-side and acceptor-side
POS_PSI = 0.05     # reads over all junctions sharing the NJ's donor or acceptor)


def fetch(url, tries=5):
    for k in range(tries):
        try:
            req = urllib.request.Request(url, headers=UA)
            with urllib.request.urlopen(req, timeout=1800) as r:
                return r.read().decode()
        except Exception as e:  # network errors: retry with backoff, then fail loudly
            print(f"retry {k + 1}/{tries} {url}: {e}", flush=True)
            time.sleep(10 * 2 ** k)
    raise SystemExit(f"FAILED {url}")


def raw_file(comp, locus):
    return SNAP / "junctions" / f"{locus}_{comp}.tsv.gz"


def read_raw(comp, locus, strand="-", keep=None):
    """Long table (chrom, start, end, annotated, rail_id, n) of the junctions on `strand` in a cached locus response.
    `keep(start, end, annotated)` optionally selects junctions before their sample lists are expanded."""
    return read_path(raw_file(comp, locus), strand, keep)


def read_path(path, strand, keep=None):
    import numpy as np
    meta, arrs = [], []
    with gzip.open(path, "rt") as f:
        hdr = f.readline().rstrip("\n").split("\t")
        ix = {h: i for i, h in enumerate(hdr)}
        for line in f:
            x = line.rstrip("\n").split("\t")
            if x[ix["strand"]] != strand:
                continue
            s, e, a = int(x[ix["start"]]), int(x[ix["end"]]), int(x[ix["annotated"]])
            if keep is not None and not keep(s, e, a):
                continue
            v = np.array(x[ix["samples"]].strip(",").replace(":", ",").split(","), dtype=np.int64).reshape(-1, 2)
            meta.append((x[ix["chromosome"]], s, e, a, v.shape[0]))
            arrs.append(v)
    if not arrs:
        raise SystemExit(f"no junction rows in {path}")
    v = np.concatenate(arrs)
    rep = np.array([m[4] for m in meta])
    return pl.DataFrame({
        "chrom": np.repeat(np.array([m[0] for m in meta]), rep),
        "start": np.repeat(np.array([m[1] for m in meta], dtype=np.int64), rep),
        "end": np.repeat(np.array([m[2] for m in meta], dtype=np.int64), rep),
        "annotated": np.repeat(np.array([m[3] for m in meta], dtype=np.int64), rep),
        "rail_id": v[:, 0], "n": v[:, 1]})


def wilson(k, n, z=1.96):
    if n == 0:
        return (float("nan"), float("nan"))
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (max(0.0, c - h), min(1.0, c + h))


def write_tsv(df, name):
    RES.mkdir(parents=True, exist_ok=True)
    df.write_csv(RES / name, separator="\t", float_precision=6)
    print("wrote", RES / name, df.shape, flush=True)


def write_json(path, d):
    with open(path, "w") as f:
        json.dump(d, f, indent=1, sort_keys=True)
        f.write("\n")
