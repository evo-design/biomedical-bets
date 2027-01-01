"""Shared constants and helpers for the rpl22-neojunction analysis.

Coordinates are GRCh38, 1-based. Junctions use Snaptron intron coordinates (first and last intronic base). RPL22 is on
the minus strand, so the exon 2 donor is the intron's last base (6197651) and the exon 3 acceptors are the intron's
first base: 6193055 for the canonical junction and 6193049 for the neojunction (NJ), 6 nt into exon 3."""
import gzip
import math
import sys
import time
import urllib.request
from pathlib import Path

import numpy as np
import polars as pl
from scipy.stats import binom

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO, DATA, PUBLIC  # noqa: E402,F401

SLUG = "rpl22-neojunction"
HERE = REPO / "analysis" / SLUG
RES = HERE / "results"
OWN = DATA / SLUG
SNAP = OWN / "snaptron"
INTER = OWN / "intermediate"
BASE = "https://snaptron.cs.jhu.edu"
UA = {"User-Agent": "public-data-analysis/0.1"}
COMPS = ["gtexv2", "tcgav2", "srav3h"]

CHROM = "chr1"
DONOR_END = 6197651          # intron end at the shared exon 2 donor (minus strand)
NJ = (6193049, 6197651)      # neojunction (6-nt shorter exon 3)
CAN = (6193055, 6197651)     # canonical exon 2 -> exon 3
# Snaptron queries: all junctions ending at the shared donor, and all starting at either exon 3 acceptor
QUERIES = {
    "donor_end6197651": f"regions={CHROM}:{DONOR_END}-{DONOR_END}&either=2",
    "accNJ_start6193049": f"regions={CHROM}:{NJ[0]}-{NJ[0]}&either=1",
    "accCAN_start6193055": f"regions={CHROM}:{CAN[0]}-{CAN[0]}&either=1",
}

MIN_DEPTH = 300   # informative: NJ + competing reads >= 300 (3 NJ reads expected at 1%)
PSI_CUT = 0.01    # positive: NJ / (NJ + competing) >= 1% (Kwok et al. 2025 read frequency threshold)
DEFS = ["D_canon", "D_donor", "D_proj", "D_accC"]
DEF_LABEL = {
    "D_canon": "canonical junction only",
    "D_donor": "all other reads leaving the shared exon 2 donor",
    "D_proj": "larger of other reads at the NJ acceptor or at the shared donor",
    "D_accC": "all reads entering the canonical acceptor",
}
# Read-length bins for SRA runs (mate length in nt)
RL_BINS = [(0, 40, "<=40"), (41, 55, "41-55"), (56, 80, "56-80"), (81, 110, "81-110"), (111, 10 ** 6, ">110")]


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
    """Per-sample read counts for every minus-strand junction in a cached Snaptron response."""
    rows = []
    with gzip.open(raw_file(comp, tag), "rt") as f:
        hdr = f.readline().rstrip("\n").split("\t")
        ix = {h: i for i, h in enumerate(hdr)}
        for line in f:
            x = line.rstrip("\n").split("\t")
            if x[ix["strand"]] != "-" or x[ix["chromosome"]] != CHROM:
                continue
            s, e = int(x[ix["start"]]), int(x[ix["end"]])
            for tok in x[ix["samples"]].strip(",").split(","):
                r, n = tok.split(":")
                rows.append((s, e, int(r), int(n)))
    if not rows:
        raise SystemExit(f"no junction rows in {raw_file(comp, tag)}")
    return pl.DataFrame(rows, schema=["start", "end", "rail_id", "n"], orient="row")


def per_sample(comp):
    """One row per sample with NJ reads (c), canonical reads and the four competitor totals."""
    don = read_raw(comp, "donor_end6197651").filter(pl.col("end") == DONOR_END)
    accn = read_raw(comp, "accNJ_start6193049").filter(pl.col("start") == NJ[0])
    accc = read_raw(comp, "accCAN_start6193055").filter(pl.col("start") == CAN[0])
    c = don.filter(pl.col("start") == NJ[0]).group_by("rail_id").agg(pl.col("n").sum().alias("c"))
    ca = don.filter(pl.col("start") == CAN[0]).group_by("rail_id").agg(pl.col("n").sum().alias("canon"))
    da = don.group_by("rail_id").agg(pl.col("n").sum().alias("donor_all"))
    an = accn.group_by("rail_id").agg(pl.col("n").sum().alias("accNJ_all"))
    ac = accc.group_by("rail_id").agg(pl.col("n").sum().alias("accCAN_all"))
    df = da
    for t in (c, ca, an, ac):
        df = df.join(t, on="rail_id", how="full", coalesce=True)
    df = df.fill_null(0)
    return df.with_columns(
        pl.col("canon").alias("D_canon"),
        (pl.col("donor_all") - pl.col("c")).alias("D_donor"),
        pl.max_horizontal(pl.col("accNJ_all") - pl.col("c"), pl.col("donor_all") - pl.col("c")).alias("D_proj"),
        pl.col("accCAN_all").alias("D_accC"),
    ).sort("rail_id")


def wilson(k, n, z=1.96):
    if n == 0:
        return (float("nan"), float("nan"))
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (max(0.0, c - h), min(1.0, c + h))


def summarise(df, groupcol, label, minn=MIN_DEPTH, defs=DEFS):
    """Informative and positive counts per group under each competitor definition, with Wilson 95% CIs, pooled PSI
    among informative samples, and the positives expected if every sample had the group's pooled PSI (binomial)."""
    out = []
    for D in defs:
        x = (df.with_columns((pl.col("c") + pl.col(D)).alias("tot"))
               .filter(pl.col("tot") >= minn)
               .with_columns((pl.col("c") / pl.col("tot")).alias("psi")))
        for (g,), sub in x.group_by([groupcol], maintain_order=True):
            n = sub.height
            k = int((sub["psi"] >= PSI_CUT).sum())
            pooled = sub["c"].sum() / sub["tot"].sum()
            tot = sub["tot"].to_numpy()
            thr = np.ceil(PSI_CUT * tot - 1e-9)
            exp_h = float(binom.sf(thr - 1, tot, pooled).sum())
            lo, hi = wilson(k, n)
            pos = sub.filter(pl.col("psi") >= PSI_CUT)
            out.append(dict(source=label, group=g, D_def=D, min_depth=minn, n_inf=n, n_pos=k, frac=k / n,
                            lo95=lo, hi95=hi, pooled_psi=pooled, exp_pos_homog=exp_h,
                            n_c_ge1=int((sub["c"] >= 1).sum()),
                            pos_c_min=int(pos["c"].min()) if k else None, pos_c_max=int(pos["c"].max()) if k else None,
                            pos_tot_max=int(pos["tot"].max()) if k else None,
                            median_tot=float(sub["tot"].median())))
    if not out:
        return pl.DataFrame()
    return pl.DataFrame(out).sort("D_def", "group")


def rl_bin(expr):
    e = pl.lit(None, dtype=pl.Utf8)
    for lo, hi, lab in reversed(RL_BINS):
        e = pl.when((expr >= lo) & (expr <= hi)).then(pl.lit(lab)).otherwise(e)
    return e


def write_tsv(df, name):
    RES.mkdir(parents=True, exist_ok=True)
    df.write_csv(RES / name, separator="\t", float_precision=6)
    print("wrote", RES / name, df.shape, flush=True)
