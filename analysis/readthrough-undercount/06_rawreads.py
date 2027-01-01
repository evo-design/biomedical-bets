"""Raw reads against the deposited matrix, gene by gene, in four re-aligned runs.

For the GSE293075 runs, the deposited sample is identified by barcode overlap (the best sample's overlap fraction must
be >= 10 times the runner-up's). For each gene of the same-strand and opposite-strand classes (results/n2_genes.tsv),
1,000 'other' genes drawn with a fixed seed, every other gene low in both matrices, and a few named genes, we count
unique sense-strand (cell barcode, UMI) pairs among the sample's deposited barcodes whose aligned blocks overlap
(a) the GENCODE v32 gene span or (b) its exons, and compare with the deposited UMIs of that sample:
  R = ((raw + 1) / raw sum over the opposite-strand class) / ((matrix + 1) / matrix sum over the opposite-strand class)
A gene is evaluable when raw >= 5; recovery means R >= 10.
Outputs: results/raw_<tag>_genes.tsv, results/raw_<tag>_summary.tsv, results/raw_sample_match.tsv, results/raw_named.tsv
"""
import collections
import gzip
import re
import subprocess
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

A = Path(__file__).resolve().parent
R = A / "results"
W = DATA / "readthrough-undercount" / "work"
DL = DATA / "readthrough-undercount" / "dl"
ALN = DATA / "readthrough-undercount" / "aln"
RUNS = {  # tag: (run, dataset, label)
    "CTRL1": ("SRR13005783", "GSE161045", "GSE161045 control 1"),
    "PD1": ("SRR13005791", "GSE161045", "GSE161045 Parkinson's 1"),
    "PUT1": ("SRR32883897", "GSE293075", "GSE293075 putamen 1"),
    "CAU1": ("SRR32883911", "GSE293075", "GSE293075 caudate 1"),
}
NAMED = ["ADORA2A", "SPECC1L-ADORA2A", "GPR6", "PPP1R1B", "PENK", "MTAP", "SSTR2", "CRHR1", "BDKRB2",
         "GAPDH", "ACTB", "MALAT1", "NEAT1", "SNAP25"]


def match_sample(tag):
    """Return (whitelist set, deposited totals by gene name, match row) for a GSE293075 run."""
    run = RUNS[tag][0]
    meta = pd.read_csv(DL / "geo" / "GSE293075_human_caudate_putamen_metadata.tsv.gz", sep="\t", index_col=0)
    meta["cb"] = [b.split("-")[0] for b in meta.index]
    cbs = collections.Counter()
    p = subprocess.Popen(["samtools", "view", str(ALN / f"{run}.bam")], stdout=subprocess.PIPE, text=True)
    for i, line in enumerate(p.stdout):
        cbs[line.split("\t", 1)[0].rsplit("_", 2)[1]] += 1
        if i >= 5_000_000:
            break
    p.kill()
    p.wait()
    seen = {c for c, n in cbs.items() if n >= 3}
    ov = meta.groupby("orig.ident").cb.apply(lambda s: len(set(s) & seen) / len(set(s))).sort_values(ascending=False)
    best, second = ov.index[0], ov.iloc[1]
    if not ov.iloc[0] >= 10 * second:
        raise SystemExit(f"{run}: barcode match rejected ({ov.head(3).to_dict()})")
    region = meta.loc[meta["orig.ident"] == best, "Brain_Region"].iloc[0]
    wl = set(meta.loc[meta["orig.ident"] == best, "cb"])
    st = pd.read_csv(W / "gse293075_sample_totals.tsv", sep="\t", index_col=0)[best]
    st = st[~st.index.duplicated(keep=False)]
    row = dict(tag=tag, run=run, sample=best, region=region, overlap_best=round(float(ov.iloc[0]), 4),
               runner_up=ov.index[1], overlap_runner_up=round(float(second), 4), n_barcodes=len(wl))
    return wl, st, row


def deposited(tag):
    if RUNS[tag][1] == "GSE161045":
        d = pd.read_csv(W / f"dep_{tag}.tsv", sep="\t")
        wl = set(x.strip() for x in open(W / f"wl_{tag}.txt") if x.strip())
        row = dict(tag=tag, run=RUNS[tag][0], sample=tag, region="putamen", overlap_best=np.nan, runner_up="",
                   overlap_runner_up=np.nan, n_barcodes=len(wl))
        return wl, d[~d.gene.duplicated(keep=False)].set_index("gene").umis, row
    return match_sample(tag)


def gene_table():
    n2 = pd.read_csv(R / "n2_genes.tsv", sep="\t")
    sel = n2[n2.cls.isin(["same", "opposite"])]
    oth = n2[n2.cls == "other"].sort_values("gene").sample(n=1000, random_state=0)
    olow = n2[(n2.cls == "other") & n2.low_both & ~n2.gene.isin(oth.gene)].copy()
    olow["cls"] = "other_low_extra"
    v32 = pd.read_csv(W / "ref" / "v32_genes.tsv", sep="\t")
    v32 = v32[~v32.gene_name.duplicated(keep=False)].set_index("gene_name")
    taken = set(sel.gene) | set(oth.gene) | set(olow.gene)
    ext = pd.DataFrame({"gene": [g for g in NAMED if g in v32.index and g not in taken]})
    ext["chrom"] = ext.gene.map(v32.chrom)
    ext["strand"] = ext.gene.map(v32.strand)
    ext["start"] = ext.gene.map(v32.start) - 1
    ext["end"] = ext.gene.map(v32.end)
    ext["cls"] = "named"
    ext["low_both"] = False
    return pd.concat([sel, oth, olow, ext])[["gene", "chrom", "strand", "start", "end", "cls", "low_both"]].set_index("gene")


def exons(want):
    ex = collections.defaultdict(list)
    att = re.compile(r'gene_name "([^"]+)"')
    with gzip.open(DL / "gencode" / "gencode.v32.annotation.gtf.gz", "rt") as f:
        for line in f:
            if line[0] == "#":
                continue
            p = line.split("\t", 9)
            if p[2] != "exon":
                continue
            g = att.search(p[8]).group(1)
            if g in want:
                ex[g].append((p[0], p[6], int(p[3]) - 1, int(p[4])))
    return ex


def count(tag):
    run = RUNS[tag][0]
    bam = ALN / f"{run}.bam"
    wl, dep, mrow = deposited(tag)
    genes = gene_table()
    genes["matrix_umis"] = dep.reindex(genes.index)
    ex = exons(set(genes.index))
    B = 100000
    idx_span, idx_ex = collections.defaultdict(list), collections.defaultdict(list)
    for g, r in genes.iterrows():
        for b in range(int(r.start) // B, (int(r.end) - 1) // B + 1):
            idx_span[(r.chrom, r.strand, b)].append((int(r.start), int(r.end), g))
        for c, s, a, e in ex.get(g, []):
            if c == r.chrom and s == r.strand:
                for b in range(a // B, (e - 1) // B + 1):
                    idx_ex[(c, s, b)].append((a, e, g))
    bed = W / f"regions_{tag}.bed"
    with open(bed, "w") as fh:
        for g, r in genes.sort_values(["chrom", "start"]).iterrows():
            fh.write(f"{r.chrom}\t{int(r.start)}\t{int(r.end)}\n")
    cig = re.compile(r"(\d+)([MIDNSHP=X])")
    umi_s, umi_e = collections.defaultdict(set), collections.defaultdict(set)
    nread = 0
    p = subprocess.Popen(["samtools", "view", "-q", "30", "-F", "0x904", "-L", str(bed), str(bam)], stdout=subprocess.PIPE, text=True)
    for line in p.stdout:
        f = line.split("\t", 6)
        _, cb, umi = f[0].rsplit("_", 2)
        if cb not in wl:
            continue
        flag, chrom, pos = int(f[1]), f[2], int(f[3]) - 1
        strand = "-" if flag & 16 else "+"
        blocks, x = [], pos
        for L, op in cig.findall(f[5]):
            L = int(L)
            if op in "M=X":
                blocks.append((x, x + L))
                x += L
            elif op in "DN":
                x += L
        nread += 1
        for idx, store in ((idx_span, umi_s), (idx_ex, umi_e)):
            cand = set()
            for s, e in blocks:
                for b in range(s // B, (e - 1) // B + 1):
                    for gs, ge, g in idx.get((chrom, strand, b), ()):
                        if s < ge and e > gs:
                            cand.add(g)
            for g in cand:
                store[g].add((cb, umi))
    assert p.wait() == 0, "samtools failed"
    if nread == 0:
        raise SystemExit(f"{tag}: no reads from whitelisted barcodes")
    genes["raw_span"] = [len(umi_s.get(g, ())) for g in genes.index]
    genes["raw_exon"] = [len(umi_e.get(g, ())) for g in genes.index]
    rows = []
    for kind in ["span", "exon"]:
        c = genes[genes.cls == "opposite"]
        sr, sm = c[f"raw_{kind}"].sum(), c.matrix_umis.sum()
        genes[f"R_{kind}"] = ((genes[f"raw_{kind}"] + 1) / sr) / ((genes.matrix_umis + 1) / sm)
        for name, mask in [("same_low", (genes.cls == "same") & genes.low_both),
                           ("same_notlow", (genes.cls == "same") & ~genes.low_both),
                           ("opposite", genes.cls == "opposite"),
                           ("other_random", genes.cls == "other"),
                           ("other_low_all", genes.cls.isin(["other", "other_low_extra"]) & genes.low_both)]:
            d = genes[mask & genes.matrix_umis.notna()]
            e = d[d[f"raw_{kind}"] >= 5]
            rows.append([tag, kind, name, len(d), len(e), int((e[f"R_{kind}"] >= 10).sum()),
                         round(float((e[f"R_{kind}"] >= 10).mean()), 4) if len(e) else np.nan,
                         round(float(e[f"R_{kind}"].median()), 3) if len(e) else np.nan, int(sr), int(sm)])
    s = pd.DataFrame(rows, columns="tag count_kind set n n_evaluable n_R_ge10 frac_R_ge10 median_R ctl_raw_sum ctl_matrix_sum".split())
    s.to_csv(R / f"raw_{tag}_summary.tsv", sep="\t", index=False)
    genes.reset_index().sort_values(["cls", "gene"]).to_csv(R / f"raw_{tag}_genes.tsv", sep="\t", index=False, float_format="%.6g")
    named = genes.loc[[g for g in NAMED if g in genes.index], ["cls", "raw_span", "raw_exon", "matrix_umis", "R_span"]].copy()
    named.insert(0, "tag", tag)
    print(s.to_string(), flush=True)
    return mrow, named.reset_index()


if __name__ == "__main__":
    with Pool(4) as pool:
        out = pool.map(count, list(RUNS))
    pd.DataFrame([o[0] for o in out]).to_csv(R / "raw_sample_match.tsv", sep="\t", index=False)
    pd.concat([o[1] for o in out]).to_csv(R / "raw_named.tsv", sep="\t", index=False, float_format="%.6g")
