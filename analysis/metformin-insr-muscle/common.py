"""Shared settings for the metformin-insr-muscle analysis: paths, splice-junction coordinates and interval helpers."""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "metformin-insr-muscle"
IN = DATA / SLUG
AN = REPO / "analysis" / SLUG
RES = AN / "results"
TAB = RES / "tables"
COUNTS = IN / "kmer_counts"  # per-run junction k-mer counts written by 03_count_kmers.sh (kept between runs)
RES.mkdir(parents=True, exist_ok=True)
TAB.mkdir(parents=True, exist_ok=True)

# GRCh38 introns (1-based, inclusive) of the skip and the two inclusion junctions (MANE exon coordinates).
# INSR (minus strand): exon 12 ends at 7143090, exon 11 is 7150497-7150532 (36 nt), exon 10 starts at 7152726.
# FAS (plus strand): exon 5 ends at 89010600, exon 6 is 89010753-89010815 (63 nt), exon 7 starts at 89011999.
EVENTS = {
    "INSR_ex11": ("chr19", (7143091, 7152725), [(7143091, 7150496), (7150533, 7152725)]),
    "FAS_ex6": ("chr10", (89010601, 89011998), [(89010601, 89010752), (89010816, 89011998)]),
}
REGIONS = {"chr19": (IN / "ref" / "insr_chr19_7142990_7152830.txt", 7142990),
           "chr10": (IN / "ref" / "fas_chr10_89010500_89012100.txt", 89010500)}

# Eight MILES muscle runs used to check the k-mer counter against recount3 (a ninth run, whose download failed, is
# not included).
C1_RUNS = ["SRR6365487", "SRR6365493", "SRR6365496", "SRR6365499", "SRR6365515", "SRR6365516", "SRR6365517",
           "SRR6365525"]


def genome(chrom, a, b):
    """Plus-strand hg38 sequence of chrom:a-b (1-based, inclusive) from the downloaded regions."""
    path, start = REGIONS[chrom]
    s = path.read_text().strip().upper()
    assert start <= a <= b < start + len(s), (chrom, a, b)
    return s[a - start:b - start + 1]


def revcomp(x):
    return x[::-1].translate(str.maketrans("ACGT", "TGCA"))


def psi(inc1, inc2, skip):
    """PSI = mean of the two inclusion junctions / (that mean + skip junction); also returns the denominator."""
    inc = (np.asarray(inc1, float) + np.asarray(inc2, float)) / 2
    den = inc + np.asarray(skip, float)
    with np.errstate(invalid="ignore", divide="ignore"):
        p = np.where(den > 0, inc / den, np.nan)
    return p, den


def paired_ci(d):
    """Mean of paired differences with a t-based 95% CI and the one-sample t-test p value."""
    d = np.asarray(d, float)
    n = len(d)
    m = d.mean()
    h = stats.t.ppf(0.975, n - 1) * d.std(ddof=1) / np.sqrt(n)
    return dict(est=m, lo=m - h, hi=m + h, half=h, n=n, p=stats.ttest_1samp(d, 0).pvalue)


def welch_ci(x, y):
    """Difference of means x - y with a Welch 95% CI."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    vx, vy = x.var(ddof=1) / len(x), y.var(ddof=1) / len(y)
    se = np.sqrt(vx + vy)
    df = (vx + vy) ** 2 / (vx ** 2 / (len(x) - 1) + vy ** 2 / (len(y) - 1))
    m = x.mean() - y.mean()
    h = stats.t.ppf(0.975, df) * se
    return dict(est=m, lo=m - h, hi=m + h, half=h, df=df, n_x=len(x), n_y=len(y),
                p=stats.ttest_ind(x, y, equal_var=False).pvalue)


def parse_miles_title(t):
    """'Subject3_Rep1_Visit1-Placebo_Muscle' -> ('Subject3', 'Placebo', 'Muscle')."""
    m = re.match(r"Subject(\d+)_Rep\d+_Visit\d+[-_]?(Placebo|Metformin)_(Muscle|Adipose)", t.replace(" ", ""), re.I)
    if not m:
        raise ValueError(f"unparsed MILES sample title {t!r}")
    return f"Subject{m.group(1)}", m.group(2).capitalize(), m.group(3).capitalize()


def read_tsv(path, **kw):
    return pd.read_csv(path, sep="\t", **kw)
