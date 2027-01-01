"""Shared paths, annotation loaders and interval helpers for analysis/triploid-embryo-alu (hg19 throughout)."""
import gzip
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

SLUG = "triploid-embryo-alu"
DL = DATA / SLUG / "dl"
RES = HERE / "results"
CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX"]
STAGES = ["8cell", "2cell"]
FIG1D_YLIM = (-4.2, 3.2)  # y range of Fig. 1D; 05_numbers.py counts the values beyond it for the caption


def need(path):
    if not Path(path).exists() or Path(path).stat().st_size == 0:
        raise FileNotFoundError(f"missing input {path}; run analysis/{SLUG}/fetch_data.sh")
    return path


def load_peaks(name):
    """GEO MACS peak calls (chrom, start, end, name, score). Returns (all peaks, main-chromosome peaks with ids)."""
    df = pd.read_csv(need(DL / f"GSE101571_{name}_peaks.bed.gz"), sep="\t", header=None,
                     names=["chrom", "start", "end", "pname", "score"])
    if len(df) == 0:
        raise RuntimeError(f"empty peak file {name}")
    main = df[df.chrom.isin(CHROMS)].copy().reset_index(drop=True)
    main["id"] = [f"{name}_{i}" for i in range(len(main))]
    return df, main


def load_tss():
    """Unique transcript start sites of GENCODE V19 comprehensive plus RefSeq (UCSC genePred tables)."""
    parts = []
    for fn in ["wgEncodeGencodeCompV19.txt.gz", "refGene.txt.gz"]:
        g = pd.read_csv(need(DL / fn), sep="\t", header=None, usecols=[2, 3, 4, 5])
        g.columns = ["chrom", "strand", "txStart", "txEnd"]
        t = np.where(g.strand == "+", g.txStart, g.txEnd - 1)
        parts.append(pd.DataFrame({"chrom": g.chrom.values, "pos": t}))
    t = pd.concat(parts).drop_duplicates()
    t = t[t.chrom.isin(CHROMS)]
    return {c: np.sort(g.pos.values.astype(np.int64)) for c, g in t.groupby("chrom")}, len(t)


def load_rmsk():
    rm = pd.read_csv(need(DL / "rmsk.txt.gz"), sep="\t", header=None, usecols=[5, 6, 7, 11, 12],
                     names=["chrom", "start", "end", "repClass", "repFamily"])
    return rm[rm.chrom.isin(CHROMS)]


def to_ivs(df):
    """{chrom: (starts, ends, running max of ends)} sorted by start, for overlap queries."""
    out = {}
    for c, g in df.groupby("chrom"):
        s = g.start.values.astype(np.int64)
        e = g.end.values.astype(np.int64)
        o = np.argsort(s, kind="stable")
        s, e = s[o], e[o]
        out[c] = (s, e, np.maximum.accumulate(e))
    return out


def load_cgi():
    cgi = pd.read_csv(need(DL / "cpgIslandExt.txt.gz"), sep="\t", header=None, usecols=[1, 2, 3],
                      names=["chrom", "start", "end"])
    return to_ivs(cgi[cgi.chrom.isin(CHROMS)])


def overlaps(chrom, s, e, ivs):
    """Boolean per query interval [s, e): overlaps at least 1 bp of any interval in ivs[chrom]."""
    s = np.asarray(s, dtype=np.int64)
    e = np.asarray(e, dtype=np.int64)
    res = np.zeros(len(s), bool)
    if chrom not in ivs or len(s) == 0:
        return res
    st, _, mx = ivs[chrom]
    i = np.searchsorted(st, e, side="left") - 1      # last interval starting before the query end
    ok = i >= 0
    res[ok] = mx[i[ok]] > s[ok]
    return res


def near_points(chrom, s, e, pts, w):
    """Boolean per interval [s, e): any point within w bp, i.e. a point in [s - w, e + w)."""
    s = np.asarray(s, dtype=np.int64)
    e = np.asarray(e, dtype=np.int64)
    if chrom not in pts or len(s) == 0:
        return np.zeros(len(s), bool)
    p = pts[chrom]
    return np.searchsorted(p, e + w, side="left") > np.searchsorted(p, s - w, side="left")


def flag(df, ivs, half=None):
    """Overlap flag for each row of df (whole peak, or midpoint +-half window)."""
    out = np.zeros(len(df), bool)
    for c, g in df.groupby("chrom"):
        pos = df.index.get_indexer(g.index)
        if half is None:
            s, e = g.start.values, g.end.values
        else:
            m = (g.start.values + g.end.values) // 2
            s, e = np.clip(m - half, 0, None), m + half
        out[pos] = overlaps(c, s, e, ivs)
    return out


def flag_near(df, pts, w):
    out = np.zeros(len(df), bool)
    for c, g in df.groupby("chrom"):
        out[df.index.get_indexer(g.index)] = near_points(c, g.start.values, g.end.values, pts, w)
    return out


def match_pairs(A, B, rng, cal_gc=0.01, cal_cpg=0.02):
    """Greedy 1:1 nearest-neighbor matching of rows of A to rows of B on (gc, cpg_oe), without replacement,
    within calipers; A is visited in random order. Returns the matched rows of A and B, in pair order."""
    bgc, bcp = B.gc.values, B.cpg_oe.values
    agc, acp = A.gc.values, A.cpg_oe.values
    used = np.zeros(len(B), bool)
    pairs = []
    for i in rng.permutation(len(A)):
        dg = np.abs(bgc - agc[i])
        dc = np.abs(bcp - acp[i])
        ok = (dg <= cal_gc) & (dc <= cal_cpg) & (~used)
        if not ok.any():
            continue
        dist = (dg / cal_gc) ** 2 + (dc / cal_cpg) ** 2
        dist[~ok] = np.inf
        j = int(np.argmin(dist))
        used[j] = True
        pairs.append((i, j))
    ia = np.array([p[0] for p in pairs], dtype=int)
    ib = np.array([p[1] for p in pairs], dtype=int)
    return A.iloc[ia].reset_index(drop=True), B.iloc[ib].reset_index(drop=True)


def read_track(name):
    """GEO 100-bp RPKM track (chrom, start, end, value; bins with no reads are absent)."""
    t = pd.read_csv(need(DL / f"GSE101571_{name}_100bp_rpkm.wig.gz"), sep="\t", header=None,
                    names=["chrom", "s", "e", "v"], dtype={"chrom": str, "s": np.int64, "e": np.int64, "v": np.float64})
    if len(t) == 0:
        raise RuntimeError(f"empty track {name}")
    out = {}
    for c, g in t.groupby("chrom"):
        s, e, v = g.s.values, g.e.values, g.v.values
        if not ((e > s).all() and (s[1:] >= e[:-1]).all()):
            raise RuntimeError(f"track {name}, {c}: bins are not sorted and non-overlapping")
        out[c] = (s, e, v, np.concatenate([[0.0], np.cumsum(v * (e - s))]))
    return out


def track_mean(df, tr):
    """Mean RPKM over each interval: signal of the 100-bp bins that overlap it, counting only the part of each edge
    bin that lies inside the interval, divided by its width."""
    out = np.zeros(len(df))
    for c, g in df.groupby("chrom"):
        if c not in tr:
            continue
        s, e, v, cs = tr[c]
        st, en = g.start.values, g.end.values
        i0 = np.searchsorted(e, st, side="right")      # first bin ending after the interval start
        i1 = np.searchsorted(s, en, side="left")       # first bin starting at or after the interval end
        has = i1 > i0
        first, last = np.where(has, i0, 0), np.where(has, i1 - 1, 0)
        left = np.where(has, v[first] * np.clip(st - s[first], 0, None), 0.0)    # part of the first bin before start
        right = np.where(has, v[last] * np.clip(e[last] - en, 0, None), 0.0)     # part of the last bin after end
        out[df.index.get_indexer(g.index)] = (cs[i1] - cs[i0] - left - right) / (en - st)
    return out


def series_titles():
    """GSM accession -> sample title from the GEO series matrix."""
    acc, tit = None, None
    with gzip.open(need(DL / "GSE101571-GPL11154_series_matrix.txt.gz"), "rt") as f:
        for line in f:
            if line.startswith("!Sample_title"):
                tit = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_geo_accession"):
                acc = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
    if not acc or not tit:
        raise RuntimeError("series matrix lacks titles or accessions")
    return dict(zip(acc, tit))
