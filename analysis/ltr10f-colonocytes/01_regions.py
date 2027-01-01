"""Region sets for counting Tn5 insertions (step 01).

Writes DATA/ltr10f-colonocytes/regions/:
  ltr_copies.tsv.gz      every LTR copy on chr1-22 and chrX (RepeatMasker fragments of one subfamily on one strand joined
                         across gaps of <= 50 bp; copies touching the ENCODE blacklist removed), with length, GC,
                         Umap k100 uniquely mappable fraction, divergence and, for LTR10A/F, AP-1 motif counts
  promoters_gene.tsv.gz  one window per protein-coding gene, Ensembl canonical TSS +/- 500 bp
  sets.npz               merged, non-overlapping interval sets used for per-cell counts (including AP-1 motif
                         sites TGASTCA +/- 50 bp outside promoters and the blacklist)
  shuffles.tsv.gz        100 GC- and length-matched random intervals per LTR10F and LTR10A copy (same chromosome)
  flank_windows.tsv.gz   per-copy windows 5-25 kb on each side of every LTR10A/F copy (promoters, LTR10 copies and
                         blacklist removed)
Inputs: PUBLIC/hg38/{rmsk.txt.gz,hg38.fa}, PUBLIC/raw/gencode_v44_annotation.gtf.gz, DL/ref/{blacklist, umap}.
"""
import gzip
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from pyfaidx import Fasta

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, PUBLIC  # noqa: E402

DL = DATA / "ltr10f-colonocytes" / "dl"
OUT = DATA / "ltr10f-colonocytes" / "regions"
OUT.mkdir(parents=True, exist_ok=True)
CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX"]
JOIN_GAP = 50
PROM = 500
TSS_CORE = 50
TSS_FLANK = (1900, 2000)
FLANK = (5000, 25000)
N_SHUF = 100
GC_TOL = 0.03
SEED = 20261224
FOCUS = ["LTR10F", "LTR10A"]
AP1 = re.compile(r"(?=TGA[CG]TCA)")
AP1_HALF = 50


def merge_iv(df, gap=0, by=()):
    """Merge intervals (chrom, start, end) within `gap`, separately for each value of the `by` columns."""
    keys = ["chrom", *by]
    df = df.sort_values(keys + ["start"], kind="mergesort").reset_index(drop=True)
    new = np.ones(len(df), bool)
    same = np.ones(len(df) - 1, bool)
    for k in keys:
        same &= df[k].to_numpy()[1:] == df[k].to_numpy()[:-1]
    run_end = df.groupby(keys, sort=False)["end"].cummax().to_numpy()
    new[1:] = ~same | (df.start.to_numpy()[1:] > run_end[:-1] + gap)
    gid = np.cumsum(new) - 1
    agg = {"start": "min", "end": "max"}
    extra = [c for c in df.columns if c not in ("start", "end") and c not in keys]
    for c in extra:
        agg[c] = "first"
    out = df.groupby(gid).agg({**{k: "first" for k in keys}, **agg})
    out["n_frag"] = np.bincount(gid)
    return out.reset_index(drop=True)


def covered_bp(ref, chrom, s, e):
    """bp of [s, e) covered by merged reference intervals (dict chrom -> (starts, ends, cumulative length))."""
    s = np.asarray(s, np.int64)
    e = np.asarray(e, np.int64)
    if chrom not in ref:
        return np.zeros(len(s), np.int64)
    rs, re_, cum = ref[chrom]
    i = np.searchsorted(re_, s, side="right")
    j = np.searchsorted(rs, e, side="left")
    tot = cum[j] - cum[i]
    has = j > i
    ii = np.minimum(i, len(rs) - 1)
    jj = np.maximum(j - 1, 0)
    tot = tot - np.where(has, np.maximum(0, s - rs[ii]), 0) - np.where(has, np.maximum(0, re_[jj] - e), 0)
    return np.where(has, tot, 0)


def as_ref(df):
    ref = {}
    for c, g in df.groupby("chrom"):
        g = g.sort_values("start")
        s, e = g.start.to_numpy(np.int64), g.end.to_numpy(np.int64)
        ref[c] = (s, e, np.concatenate([[0], np.cumsum(e - s)]))
    return ref


def subtract(a, b):
    """Interval difference a - b (b merged)."""
    bref = as_ref(merge_iv(b[["chrom", "start", "end"]]))
    rows = []
    for c, ga in a.groupby("chrom", sort=False):
        if c not in bref:
            rows.append(ga)
            continue
        bs, be, _ = bref[c]
        recs = []
        for r in ga.itertuples(index=False):
            cur = r.start
            i = np.searchsorted(be, r.start, side="right")
            while i < len(bs) and bs[i] < r.end:
                if bs[i] > cur:
                    recs.append(r._replace(start=cur, end=int(bs[i])))
                cur = max(cur, int(be[i]))
                i += 1
            if cur < r.end:
                recs.append(r._replace(start=cur, end=r.end))
        rows.append(pd.DataFrame(recs, columns=ga.columns))
    return pd.concat(rows, ignore_index=True)


print("reading blacklist and mappability", flush=True)
bl = pd.read_csv(DL / "ref/hg38-blacklist.v2.bed.gz", sep="\t", header=None, usecols=[0, 1, 2],
                 names=["chrom", "start", "end"])
bl = merge_iv(bl[bl.chrom.isin(CHROMS)])[["chrom", "start", "end"]]
blref = as_ref(bl)
um = pd.read_csv(DL / "ref/k100.umap.bed.gz", sep="\t", header=None, skiprows=1, usecols=[0, 1, 2],
                 names=["chrom", "start", "end"])
um = merge_iv(um[um.chrom.isin(CHROMS)])[["chrom", "start", "end"]]
umref = as_ref(um)

print("reading RepeatMasker", flush=True)
cols = ["bin", "sw", "milliDiv", "milliDel", "milliIns", "chrom", "start", "end", "left", "strand", "subfamily",
        "cls", "family", "rs", "re", "rl", "id"]
rm = pd.read_csv(PUBLIC / "hg38/rmsk.txt.gz", sep="\t", header=None, names=cols,
                 usecols=["milliDiv", "chrom", "start", "end", "strand", "subfamily", "cls", "family"])
rm = rm[rm.chrom.isin(CHROMS) & (rm.cls == "LTR")]
rm = rm[~rm.subfamily.str.endswith("?")]
copies = merge_iv(rm[["chrom", "start", "end", "strand", "subfamily", "family", "milliDiv"]], gap=JOIN_GAP,
                  by=("subfamily", "strand"))
copies["length"] = copies.end - copies.start
copies["bl_bp"] = 0
copies["umap_frac"] = 0.0
for c, g in copies.groupby("chrom"):
    copies.loc[g.index, "bl_bp"] = covered_bp(blref, c, g.start, g.end)
    copies.loc[g.index, "umap_frac"] = covered_bp(umref, c, g.start, g.end) / g.length.to_numpy()
copies = copies[copies.bl_bp == 0].drop(columns="bl_bp")
copies = copies.sort_values(["chrom", "start", "subfamily"], key=lambda s: s.map(CHROMS.index) if s.name == "chrom"
                            else s).reset_index(drop=True)
print("LTR copies", len(copies), "subfamilies", copies.subfamily.nunique(), flush=True)

print("sequence features", flush=True)
fa = Fasta(str(PUBLIC / "hg38/hg38.fa"), as_raw=True, sequence_always_upper=True)
copies["gc"] = np.nan
copies["n_ap1"] = -1
focus = copies.subfamily.isin(FOCUS)
for idx in copies.index[focus]:
    r = copies.loc[idx]
    seq = fa[r.chrom][int(r.start):int(r.end)]
    acgt = sum(seq.count(b) for b in "ACGT")
    copies.at[idx, "gc"] = (seq.count("G") + seq.count("C")) / max(acgt, 1)
    copies.at[idx, "n_ap1"] = len(AP1.findall(seq))
copies["copy_id"] = [f"{s}|{c}:{a}-{b}" for s, c, a, b in zip(copies.subfamily, copies.chrom, copies.start, copies.end)]
copies.to_csv(OUT / "ltr_copies.tsv.gz", sep="\t", index=False)
for s in FOCUS:
    print(s, int((copies.subfamily == s).sum()), "copies", flush=True)

print("promoters", flush=True)
tss = []
with gzip.open(PUBLIC / "raw/gencode_v44_annotation.gtf.gz", "rt") as fh:
    for line in fh:
        if line[0] == "#":
            continue
        f = line.split("\t", 8)
        if f[2] != "transcript" or f[0] not in CHROMS:
            continue
        a = f[8]
        if 'gene_type "protein_coding"' not in a or 'tag "Ensembl_canonical"' not in a:
            continue
        g = re.search(r'gene_name "([^"]+)"', a).group(1)
        pos = int(f[3]) - 1 if f[6] == "+" else int(f[4]) - 1
        tss.append((f[0], pos, g))
tss = pd.DataFrame(tss, columns=["chrom", "tss", "gene"]).drop_duplicates("gene").sort_values(["chrom", "tss"])
prom = tss.assign(start=lambda d: d.tss - PROM, end=lambda d: d.tss + PROM)[["chrom", "start", "end", "gene", "tss"]]
prom.to_csv(OUT / "promoters_gene.tsv.gz", sep="\t", index=False)
print("genes", len(prom), flush=True)


def merged(df):
    return merge_iv(df[["chrom", "start", "end"]].copy())[["chrom", "start", "end"]]


tss_core = merged(tss.assign(start=tss.tss - TSS_CORE, end=tss.tss + TSS_CORE + 1))
fl = pd.concat([tss.assign(start=tss.tss - TSS_FLANK[1], end=tss.tss - TSS_FLANK[0]),
                tss.assign(start=tss.tss + TSS_FLANK[0], end=tss.tss + TSS_FLANK[1])])
tss_flank = subtract(merged(fl), merged(tss.assign(start=tss.tss - 1000, end=tss.tss + 1000)))
prom_m = merged(prom)

ltr10 = copies[copies.subfamily.isin(FOCUS)]
flank_rows = []
for r in ltr10.itertuples(index=False):
    flank_rows.append((r.chrom, max(0, r.start - FLANK[1]), r.start - FLANK[0], r.copy_id, "left"))
    flank_rows.append((r.chrom, r.end + FLANK[0], r.end + FLANK[1], r.copy_id, "right"))
flanks = pd.DataFrame(flank_rows, columns=["chrom", "start", "end", "copy_id", "side"])
flanks = flanks[flanks.end > flanks.start]
excl = pd.concat([prom_m, bl, ltr10[["chrom", "start", "end"]]])
flanks = subtract(flanks, excl)
flanks = flanks[flanks.end > flanks.start].reset_index(drop=True)
flanks.to_csv(OUT / "flank_windows.tsv.gz", sep="\t", index=False)

print("AP-1 motif sites", flush=True)
ap1_rows = []
for c in CHROMS:
    seq = fa[c][:]
    st = np.array([m.start() for m in AP1.finditer(seq)], np.int64)
    ap1_rows.append(pd.DataFrame({"chrom": c, "start": np.maximum(st + 3 - AP1_HALF, 0), "end": st + 4 + AP1_HALF}))
    del seq
ap1 = subtract(merged(pd.concat(ap1_rows, ignore_index=True)), pd.concat([prom_m, bl]))

sets = {
    "ap1": ap1,
    "prom": prom_m, "tss_core": tss_core, "tss_flank": tss_flank, "blacklist": bl,
    "LTR10F": merged(copies[copies.subfamily == "LTR10F"]), "LTR10A": merged(copies[copies.subfamily == "LTR10A"]),
    "flank_LTR10F": merged(flanks[flanks.copy_id.str.startswith("LTR10F|")]),
    "flank_LTR10A": merged(flanks[flanks.copy_id.str.startswith("LTR10A|")]),
}
arr = {}
for k, d in sets.items():
    for c in CHROMS:
        g = d[d.chrom == c].sort_values("start")
        arr[f"{k}|{c}|s"] = g.start.to_numpy(np.int64)
        arr[f"{k}|{c}|e"] = g.end.to_numpy(np.int64)
    print("set", k, len(d), "intervals", int((d.end - d.start).sum()), "bp", flush=True)
np.savez(OUT / "sets.npz", **arr)

# genome background length: chr1-22 and X, non-N, outside the blacklist
eff = {}
for c in CHROMS:
    seq = np.frombuffer(fa[c][:].encode(), dtype=np.uint8)
    nonN = int((seq != ord("N")).sum())
    eff[c] = nonN - int(covered_bp(blref, c, [0], [len(seq)])[0])
pd.Series(eff, name="effective_bp").rename_axis("chrom").to_csv(OUT / "effective_bp.tsv", sep="\t")
print("effective genome", sum(eff.values()), flush=True)

print("shuffles", flush=True)
rng = np.random.default_rng(SEED)
excl_ref = as_ref(merge_iv(pd.concat([bl, ltr10[["chrom", "start", "end"]]])[["chrom", "start", "end"]]))
shuf = []
for c in CHROMS:
    sub = ltr10[ltr10.chrom == c]
    if sub.empty:
        continue
    seq = np.frombuffer(fa[c][:].encode(), dtype=np.uint8)
    gcs = np.concatenate([[0], np.cumsum((seq == ord("G")) | (seq == ord("C")), dtype=np.int64)])
    ns = np.concatenate([[0], np.cumsum(seq == ord("N"), dtype=np.int64)])
    L = len(seq)
    for r in sub.itertuples(index=False):
        ln = r.end - r.start
        got = []
        while len(got) < N_SHUF:
            st = rng.integers(0, L - ln, size=4000)
            en = st + ln
            ok = (ns[en] - ns[st]) == 0
            gc = (gcs[en] - gcs[st]) / ln
            ok &= np.abs(gc - r.gc) <= GC_TOL
            ok &= covered_bp(excl_ref, c, st, en) == 0
            got.extend(st[ok][: N_SHUF - len(got)].tolist())
        for k, s0 in enumerate(got):
            shuf.append((c, s0, s0 + ln, r.copy_id, k))
    del seq, gcs, ns
shuf = pd.DataFrame(shuf, columns=["chrom", "start", "end", "copy_id", "rep"])
shuf.to_csv(OUT / "shuffles.tsv.gz", sep="\t", index=False)
print("shuffle intervals", len(shuf), flush=True)
print("done", flush=True)
