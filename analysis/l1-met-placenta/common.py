"""Shared paths, coordinates and helpers for the l1-met-placenta analysis.

Junction coordinates are Snaptron intron coordinates (GRCh38, 1-based, first and last intronic base). Compilations:
tcgav2 (TCGA), gtexv2 (GTEx v8) and srav3h (SRA human), all aligned by recount3 (STAR)."""
import gzip
import sys
import time
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO, DATA, PUBLIC  # noqa: E402,F401

SLUG = "l1-met-placenta"
BIG = DATA / SLUG                 # downloads and per-sample intermediates (not in the repository)
SNAP = BIG / "snaptron"           # Snaptron sample metadata and cached junction responses
HERE = REPO / "analysis" / SLUG
RES = HERE / "results"
BASE = "https://snaptron.cs.jhu.edu"
UA = {"User-Agent": "public-data-analysis/0.1"}
COMPS = ["tcgav2", "gtexv2", "srav3h"]
SEED = 20261224
MIN_READS = 2      # a sample is positive at >= 2 junction reads, in every compilation
POWER = 0.9        # well covered: P(>= 2 reads | junction spliced at the tumour share) >= 0.9
HOST_MIN_FOR_ST = 20

# MET locus (GENCODE v44 MANE ENST00000397752: exon 1 116672196-116672577 ... exon 21 ends 116798377)
MET_LOCUS = ("chr7", 116672196, 116798377)
L1PA2 = ("chr7", 116718497, 116724489, "-")            # UCSC RepeatMasker element in MET intron 2
J1 = ("chr7", 116724165, 116724771, "+")               # primary target: L1-MET exon 1 -> exon 2 (B4 MET-L1PA2)
J1B = ("chr7", 116724250, 116724771, "+")              # GENCODE ENST00000495962 donor -> L1-MET exon 2
L1MET_ACCEPTOR_END = 116724771                         # last intronic base before L1-MET exon 2
MET_EX3_ACC_END = 116731667                            # last intronic base before MET exon 3
H23 = ("chr7", 116700285, 116731667, "+")              # host: canonical MET exon 2 -> 3
H12 = ("chr7", 116672578, 116699070, "+")              # canonical MET exon 1 -> 2 (first exon use)
MET_INTRON2 = (116700285, 116731667)

# Positive controls: junction from a TE-derived first exon to the next exon (GENCODE v44), placenta-restricted
# retroelement-driven transcripts. name, chrom, start, end, strand, TE of the first exon, note
POS_CONTROLS = [
    ("ERVW-1", "chr7", 92470609, 92477381, "-", "LTR17/HERV17", "syncytin-1 (MANE)"),
    ("ERVFRD-1", "chr6", 11105631, 11111676, "-", "MER50", "syncytin-2 (MANE)"),
    ("ERVV-2", "chr19", 53044959, 53048866, "+", "LTR43", "MANE"),
    ("ERVH48-1", "chr21", 42919292, 42925345, "-", "MER48/HERVH48", "suppressyn (MANE)"),
    ("CYP19A1 I.1", "chr15", 51242951, 51338494, "-", "MER21A", "placental exon I.1 to exon II (MANE)"),
    ("EDNRB HERV-E", "chr13", 77918625, 77975346, "-", "HERVE_a", "ENST00000646948"),
    ("MID1 LTR2B", "chrX", 10567604, 10589586, "-", "LTR2B/HERVE_a", "ENST00000380780"),
    ("IL2RB THE1D", "chr22", 37144206, 37174957, "-", "THE1D", "ENST00000429622"),
]
# Negative control: tumour-restricted deletion junction (EGFR exon 1 -> exon 8)
EGFRVIII = ("chr7", 55019366, 55155829, "+")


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
            print(f"   retry {k + 1} {url[:150]} ({e})", flush=True)
            time.sleep(15 * (k + 1))


def cached(path, url):
    """Fetch url into a gzipped cache file unless it exists; return the text. Raises on an empty response."""
    path = Path(path)
    if path.exists():
        with gzip.open(path, "rt") as f:
            return f.read()
    txt = fetch(url)
    if not txt.startswith("DataSource") and not txt.startswith("snaptron_id"):
        raise RuntimeError(f"unexpected Snaptron response for {url[:200]}: {txt[:200]!r}")
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".part")
    with gzip.open(tmp, "wt") as f:
        f.write(txt)
    tmp.rename(path)
    time.sleep(1.0)   # be gentle with the public API
    return txt


def parse_snaptron(txt):
    """Snaptron junction response (full fields) -> DataFrame with a samples dict {rail_id: reads}."""
    lines = txt.rstrip("\n").split("\n")
    hdr = lines[0].split("\t")
    ix = {k: hdr.index(k) for k in ["chromosome", "start", "end", "strand", "annotated", "samples"]}
    rows = []
    for ln in lines[1:]:
        p = ln.split("\t")
        sm = {}
        for tok in p[ix["samples"]].split(","):
            if tok:
                a, b = tok.split(":")
                sm[int(a)] = int(b)
        rows.append((p[ix["chromosome"]], int(p[ix["start"]]), int(p[ix["end"]]), p[ix["strand"]],
                     int(p[ix["annotated"]]), sm))
    return pd.DataFrame(rows, columns=["chrom", "start", "end", "strand", "annotated", "samples"])


def p_detect(host, share, k=MIN_READS):
    """P(>= k junction reads) given `host` reads if the junction is spliced at `share` (Poisson)."""
    from scipy.stats import poisson
    lam = np.asarray(host, float) * share / (1 - share)
    return poisson.sf(k - 1, lam)


def min_host_for_power(share, power=POWER, k=MIN_READS):
    r = 1
    while p_detect(r, share, k) < power:
        r += 1
        if r > 10 ** 7:
            raise ValueError(f"share {share} too small for power {power}")
    return r


def wilson(k, n, z=1.959963984540054):
    """Wilson 95% interval for k of n."""
    if n == 0:
        return (np.nan, np.nan)
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (max(0.0, c - h), min(1.0, c + h))


def upper95_zero(n):
    """One-sided 95% upper bound for a proportion when 0 of n are positive (exact binomial)."""
    return 1 - 0.05 ** (1 / n) if n else np.nan
