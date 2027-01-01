"""Shared constants and helpers for the gnas-neojunction analysis.

Coordinates are GRCh38, 1-based. Junctions use Snaptron intron coordinates (first and last intronic base). GNAS is on
the plus strand. All junctions of interest leave the donor at the end of the second-to-last exon (intron start
58,910,402); the canonical junction enters the last exon at 58,910,683 (intron end 58,910,682), and the neojunction
(NJ) enters it 2 nt later (intron end 58,910,684), shifting the reading frame of the last exon.
Loading and counting follow analysis/rpl22-neojunction/rpl.py (same Snaptron parsing, same caching)."""
import gzip
import math
import sys
import time
import urllib.request
from pathlib import Path

import polars as pl

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO, DATA, PUBLIC  # noqa: E402,F401

SLUG = "gnas-neojunction"
HERE = REPO / "analysis" / SLUG
RES = HERE / "results"
OWN = DATA / SLUG
SNAP = OWN / "snaptron"
INTER = OWN / "intermediate"
BASE = "https://snaptron.cs.jhu.edu"
UA = {"User-Agent": "public-data-analysis/0.1"}
COMPS = ["tcgav2", "gtexv2"]

# GNAS junctions (chr20, + strand)
DONOR = 58910402
JX = {
    "nj": (58910402, 58910684),     # 2-nt acceptor shift (Kwok et al.'s "A3 loss of two nucleotides")
    "can": (58910402, 58910682),    # canonical junction into the last exon
    "nj8": (58910402, 58910690),    # 8-nt acceptor shift (also encodes the peptide)
    "don4": (58910406, 58910682),   # 4-nt donor shift (also encodes the peptide)
}
PEPTIDE = "SLLLPSFHL"
# Positive control: EGFRvIII (exon 1 joined to exon 8) against the wild-type exon 1 to exon 2 junction (chr7, +)
EGFR = {"v3": (55019366, 55155829), "e12": (55019366, 55142285)}
# Comparator: the paper's RPL22 neojunction and its canonical partner (chr1, - strand), as in rpl22-neojunction
RPL22 = {"nj": (6193049, 6197651), "can": (6193055, 6197651)}

QUERIES = {   # tag: (chromosome, strand, Snaptron query)
    "gnas_region": ("chr20", "+", "regions=chr20:58910300-58910900"),
    "egfr_ex1donor": ("chr7", "+", "regions=chr7:55019366-55019366&either=1"),
    "rpl22_donor_end6197651": ("chr1", "-", "regions=chr1:6197651-6197651&either=2"),
}

# Kwok et al. 2025 per-sample rules, as written in the released analysis code (SSNIP steps 07 and 09):
# TCGA: count >= 10, depth >= 20, frequency >= 0.01; GTEx: count >= 2, depth >= 10, frequency >= 0.01;
# depth = junction + overlapping canonical junction; frequency rounded to 4 decimals before the comparison.
KWOK_TCGA = dict(count=10, depth=20, freq=0.01)
KWOK_GTEX = dict(count=2, depth=10, freq=0.01)
KWOK12 = ["COAD", "GBM", "KICH", "KIRP", "LGG", "LIHC", "LUAD", "LUSC", "MESO", "PRAD", "SKCM", "STAD"]
MIN_LOCAL = 1000   # libraries with at least 1,000 NJ + canonical reads for usage medians
SEED = 139


def fetch(url, tries=5):
    for k in range(tries):
        try:
            req = urllib.request.Request(url, headers=UA)
            with urllib.request.urlopen(req, timeout=1200) as r:
                return r.read().decode()
        except Exception as e:  # network errors: retry with backoff, then fail loudly
            print(f"retry {k + 1}/{tries} {url}: {e}", flush=True)
            time.sleep(10 * 2 ** k)
    raise SystemExit(f"FAILED {url}")


def raw_file(comp, tag):
    return SNAP / "junctions" / f"{comp}_{tag}.tsv.gz"


def read_raw(comp, tag):
    """Per-sample read counts for every junction on the query's chromosome and strand in a cached Snaptron response.
    Checks that the per-sample counts add up to Snaptron's samples_count and coverage_sum for every junction."""
    chrom, strand, _ = QUERIES[tag]
    rows = []
    with gzip.open(raw_file(comp, tag), "rt") as f:
        hdr = f.readline().rstrip("\n").split("\t")
        ix = {h: i for i, h in enumerate(hdr)}
        for line in f:
            x = line.rstrip("\n").split("\t")
            if x[ix["strand"]] != strand or x[ix["chromosome"]] != chrom:
                continue
            s, e = int(x[ix["start"]]), int(x[ix["end"]])
            toks = x[ix["samples"]].strip(",").split(",")
            tot = 0
            for tok in toks:
                r, n = tok.split(":")
                rows.append((s, e, int(r), int(n)))
                tot += int(n)
            if len(toks) != int(x[ix["samples_count"]]) or tot != int(float(x[ix["coverage_sum"]])):
                raise SystemExit(f"{comp} {tag} {s}-{e}: per-sample counts do not match samples_count/coverage_sum")
    if not rows:
        raise SystemExit(f"no junction rows in {raw_file(comp, tag)}")
    return pl.DataFrame(rows, schema=["start", "end", "rail_id", "n"], orient="row")


def junction_reads(raw, start, end, name):
    """Reads per sample for one junction (rail_id, name)."""
    return (raw.filter((pl.col("start") == start) & (pl.col("end") == end))
               .group_by("rail_id").agg(pl.col("n").sum().alias(name)))


def per_sample(comp):
    """One row per sample with reads for every junction used in the analysis (missing = 0)."""
    gn = read_raw(comp, "gnas_region")
    eg = read_raw(comp, "egfr_ex1donor")
    rp = read_raw(comp, "rpl22_donor_end6197651")
    parts = [junction_reads(gn, s, e, k) for k, (s, e) in JX.items()]
    parts.append(gn.filter(pl.col("start") == DONOR).group_by("rail_id").agg(pl.col("n").sum().alias("donor_all")))
    parts.append(gn.filter(pl.col("end") == JX["nj"][1]).group_by("rail_id").agg(pl.col("n").sum().alias("acc_nj_all")))
    parts.append(gn.filter((pl.col("end") == JX["nj"][1]) & (pl.col("start") == DONOR))
                   .group_by("rail_id").agg(pl.col("n").sum().alias("acc_nj_main")))
    parts += [junction_reads(eg, s, e, f"egfr_{k}") for k, (s, e) in EGFR.items()]
    parts += [junction_reads(rp, s, e, f"rpl22_{k}") for k, (s, e) in RPL22.items()]
    df = parts[0]
    for t in parts[1:]:
        df = df.join(t, on="rail_id", how="full", coalesce=True)
    return df.fill_null(0).sort("rail_id")


def kwok_judge(count, depth, rule):
    """Kwok et al.'s per-sample judgement: count, depth and frequency (rounded to 4 decimals) at or above the rule."""
    freq = (pl.when(depth > 0).then(count / depth).otherwise(0.0)).round(4)
    return (count >= rule["count"]) & (depth >= rule["depth"]) & (freq >= rule["freq"])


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
    df.write_csv(RES / name, separator="\t", float_precision=8)
    print("wrote", RES / name, df.shape, flush=True)
