"""Shared constants and helpers for the sema6a-neo-exon analysis.

Coordinates are GRCh38, 1-based. A junction is written as its intron (first and last intronic base), as in Snaptron and
recount3. SEMA6A is on the minus strand, so in transcript order the upstream exon (exon 17 of the MANE Select transcript
ENST00000343348) ends at genomic position 116473073 and its donor intron ends at 116473072. The cassette exon studied
here spans chr5:116468850-116468915 (66 nt) and is not in GENCODE.

  J1  chr5:116468916-116473072   exon 17 -> cassette (the junction named in SNAF's analysis code)
  J2  chr5:116467748-116468849   cassette -> exon 18
  S   chr5:116467748-116473072   exon 17 -> exon 18 (MANE junction, skips the cassette)
  J1b chr5:116468916-116472884   alternative upstream donor -> cassette
  Sb  chr5:116467748-116472884   alternative upstream donor -> exon 18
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

SLUG = "sema6a-neo-exon"
HERE = REPO / "analysis" / SLUG
RES = HERE / "results"
FIG = HERE / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG
OWN = DATA / SLUG
SNAP = OWN / "snaptron"
ANNOT = OWN / "annot"
GTF = PUBLIC / "raw" / "gencode_v44_annotation.gtf.gz"
HG38 = PUBLIC / "hg38" / "hg38.fa"
GTEX_TPM = OWN / "gtex" / "GTEx_v8_gene_median_tpm.gct.gz"
BASE = "https://snaptron.cs.jhu.edu"
UA = {"User-Agent": "public-data-analysis/0.1"}
GZ = {"method": "gzip", "mtime": 0}

CHROM, STRAND = "chr5", "-"
REGION = "chr5:116466000-116475000"          # Snaptron region query (all minus-strand junctions inside)
J = {"J1": (116468916, 116473072),
     "J2": (116467748, 116468849),
     "S": (116467748, 116473072),
     "J1b": (116468916, 116472884),
     "Sb": (116467748, 116472884)}
DONOR_A = 116473072                           # intron end at the exon 17 donor (shared by J1 and S)
CASSETTE = (116468850, 116468915)
MANE_TX = "ENST00000343348"
UNIPROT = "Q9H2E6"
SNAF_UID = "ENSG00000092421:E22.1-E24.1_116468915"
GENES = {"SEMA6A": "ENSG00000092421", "PMEL": "ENSG00000185664"}

MIN_LOCAL = 20      # informative library: J1 + S >= 20 reads
NBOOT, SEED = 2000, 0

# Groups used on the page (Snaptron tcgav2 'study' and 'cgc_sample_sample_type'; gtexv2 'SMTSD')
MET = "TCGA|SKCM|Metastatic"
PRIM = "TCGA|SKCM|Primary Tumor"
NERVE = "GTEx|Nerve - Tibial"
CORD = "GTEx|Brain - Spinal cord (cervical c-1)"
ADRENAL = "GTEx|Adrenal Gland"
SKIN_SP = "GTEx|Skin - Not Sun Exposed (Suprapubic)"
SKIN_LL = "GTEx|Skin - Sun Exposed (Lower leg)"


def fetch(url, tries=6, timeout=1200):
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


def region_file(comp):
    return SNAP / "junctions" / f"{comp}_region.tsv.gz"


def gene_file(comp, gene):
    return SNAP / "genes" / f"{comp}_{gene}.tsv.gz"


def parse_samples(s):
    """Snaptron 'samples' field (',rail:count,rail:count') -> Series of counts indexed by rail_id."""
    d = {}
    for tok in str(s).split(","):
        if tok:
            r, c = tok.split(":")
            d[int(r)] = d.get(int(r), 0) + int(c)
    return pd.Series(d, dtype=float)


def read_region(comp):
    df = pd.read_csv(region_file(comp), sep="\t", low_memory=False)
    df = df[(df.chromosome == CHROM) & (df.strand == STRAND)].copy()
    if df.empty:
        raise SystemExit(f"no minus-strand junctions in {region_file(comp)}")
    return df


def junction_row(reg, start, end):
    r = reg[(reg.start == start) & (reg.end == end)]
    if len(r) != 1:
        raise SystemExit(f"expected one row for {start}-{end}, got {len(r)}")
    return r.iloc[0]


def junction_counts(reg, start, end):
    r = junction_row(reg, start, end)
    c = parse_samples(r["samples"])
    if int(c.sum()) != int(r["coverage_sum"]) or len(c) != int(r["samples_count"]):
        raise SystemExit(f"sample parse mismatch for {start}-{end}")
    return c


def gene_coverage(comp, gene):
    """Per-sample base-pair coverage of one gene (recount3 gene sums served by Snaptron)."""
    df = pd.read_csv(gene_file(comp, gene), sep="\t", low_memory=False)
    col = [c for c in df.columns if c.startswith("gene_id")][0]
    df = df[df[col].astype(str).str.split(".").str[0] == GENES[gene]]
    if len(df) != 1:
        raise SystemExit(f"{comp} {gene}: expected one gene row, got {len(df)}")
    return parse_samples(df.iloc[0]["samples"])


def boot_median(x, n=NBOOT, seed=SEED):
    """Median and percentile bootstrap 95% CI; sorted input and a fresh generator so results depend only on the data."""
    x = np.sort(np.asarray(x, dtype=float))
    rng = np.random.default_rng(seed)
    b = np.median(rng.choice(x, size=(n, len(x)), replace=True), axis=1)
    return float(np.median(x)), float(np.percentile(b, 2.5)), float(np.percentile(b, 97.5))


def boot_ratios(sa, sb):
    """Bootstrap ratios sa/sb; a zero denominator with a positive numerator gives +inf (kept, not dropped)."""
    sa, sb = np.asarray(sa, dtype=float), np.asarray(sb, dtype=float)
    if ((sa <= 0) & (sb <= 0)).any():
        raise SystemExit("bootstrap ratio with zero numerator and denominator")
    return np.where(sb > 0, sa / np.where(sb > 0, sb, 1), np.inf)


def pct_inf(r, qs=(2.5, 97.5)):
    """Percentiles of bootstrap ratios that may include +inf; an unbounded limit is returned as None."""
    r = np.asarray(r, dtype=float)
    fin = r[np.isfinite(r)]
    v = np.percentile(np.where(np.isfinite(r), r, np.finfo(float).max), qs)
    return [None if x > fin.max() else float(x) for x in v]


def boot_ratio(num, den, stat=np.median, n=NBOOT, seed=SEED):
    """stat(num)/stat(den) with a percentile bootstrap 95% CI (both groups resampled independently). Resamples whose
    denominator is zero count as +inf, so the upper limit is None (unbounded) when they exceed 2.5%."""
    a = np.sort(np.asarray(num, dtype=float))
    b = np.sort(np.asarray(den, dtype=float))
    rng = np.random.default_rng(seed)
    ia = rng.integers(0, len(a), size=(n, len(a)))
    ib = rng.integers(0, len(b), size=(n, len(b)))
    r = boot_ratios(stat(a[ia], axis=1), stat(b[ib], axis=1))
    return (float(stat(a) / stat(b)), *pct_inf(r))


def write_tsv(df, name, gz=False):
    RES.mkdir(parents=True, exist_ok=True)
    p = RES / name
    if gz:
        df.to_csv(p, sep="\t", index=False, float_format="%.6g", compression=GZ)
    else:
        df.to_csv(p, sep="\t", index=False, float_format="%.6g")
    print("wrote", p, df.shape, flush=True)


def dump(obj, path):
    json.dump(obj, open(path, "w"), indent=1, sort_keys=True, default=float)
