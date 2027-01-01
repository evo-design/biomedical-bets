#!/usr/bin/env python3
"""Junction set and spliced junction sequences.

Genes:
  - core: RPL22 and RPL7;
  - extension: every cytosolic ribosomal-protein gene (protein-coding, name RPL<n>, RPS<n> with optional A/X/Y suffix,
    RPLP0-2 or RPSA) and the 100 non-ribosomal protein-coding genes with the highest GTEx v8 median TPM summed over
    tissues (mitochondrial, histone and mitochondrial-ribosome genes excluded).
For each gene, the GENCODE v44 MANE Select transcript gives the introns (Snaptron coordinates) and the mature mRNA. Each
junction is stored with up to 150 nt of spliced mRNA on each side. Two unannotated junctions are added: the RPL22
neojunction (exon 3 acceptor moved 6 nt into exon 3) and the RPL7 novel acceptor (exon 2 acceptor moved 194 nt into
intron 1), built by moving the acceptor of the downstream exon.
Outputs: results/junction_set.tsv, results/gene_set.tsv"""
import gzip
import re

import polars as pl
from pyfaidx import Fasta

from srn import DATA, J, OWN, PUBLIC, write_tsv

GTF = PUBLIC / "raw" / "gencode_v44_annotation.gtf.gz"
GTEX = OWN / "gtex" / "GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz"
FA = PUBLIC / "hg38" / "hg38.fa"
FLANK = 150
N_CTRL = 100
PRIMARY = {f"chr{i}" for i in list(range(1, 23)) + ["X", "Y"]}
RP_RE = re.compile(r"^(RP[LS]\d+[AXY]?\d*|RPLP[0-2]|RPSA)$")
EXCL_RE = re.compile(r"^(MT-|H1-|H2A|H2B|H3-|H3C|H4C|H4-|HIST|RP[LS]|MRP[LS])")
COMP = str.maketrans("ACGTN", "TGCAN")


def rc(s):
    return s.translate(COMP)[::-1]


attr = lambda a, k: (re.search(k + r' "([^"]+)"', a) or [None, None])[1]
genes, mane = {}, {}
with gzip.open(GTF, "rt") as f:
    for line in f:
        if line.startswith("#"):
            continue
        x = line.rstrip("\n").split("\t")
        if x[0] not in PRIMARY:
            continue
        if x[2] == "gene":
            gid = attr(x[8], "gene_id").split(".")[0]
            genes[gid] = (attr(x[8], "gene_name"), attr(x[8], "gene_type"))
        elif x[2] == "exon" and "MANE_Select" in x[8]:
            nm = attr(x[8], "gene_name")
            mane.setdefault(nm, []).append((x[0], int(x[3]), int(x[4]), x[6], int(re.search(r"exon_number (\d+);", x[8]).group(1))))

# extension gene set
rp = sorted(nm for (nm, ty) in genes.values() if ty == "protein_coding" and RP_RE.match(nm) and nm in mane)
gt = pl.read_csv(GTEX, separator="\t", skip_rows=2)
tis = [c for c in gt.columns if c not in ("Name", "Description")]
gt = gt.with_columns(pl.col("Name").str.split(".").list.get(0).alias("gid"),
                     pl.sum_horizontal(tis).alias("tpm_sum"))
cand = []
for gid, tsum in gt.select("gid", "tpm_sum").sort("tpm_sum", descending=True).iter_rows():
    if gid not in genes:
        continue
    nm, ty = genes[gid]
    if ty != "protein_coding" or EXCL_RE.match(nm) or RP_RE.match(nm) or nm not in mane or len(mane[nm]) < 2:
        continue
    cand.append((nm, gid, tsum))
    if len(cand) == N_CTRL:
        break
ctrl = [c[0] for c in cand]
gs = ([dict(gene=g, set="core", gtex_tpm_sum=None) for g in ["RPL22", "RPL7"]]
      + [dict(gene=g, set="ribosomal", gtex_tpm_sum=None) for g in rp if g not in ("RPL22", "RPL7")]
      + [dict(gene=n, set="top_expressed", gtex_tpm_sum=float(t)) for n, _, t in cand])
GS = pl.DataFrame(gs, schema={"gene": pl.Utf8, "set": pl.Utf8, "gtex_tpm_sum": pl.Float64})
write_tsv(GS, "gene_set.tsv")
print("ribosomal genes", len(rp), "top-expressed controls", len(ctrl), flush=True)

fa = Fasta(str(FA), as_raw=True, sequence_always_upper=True)


def exon_seq(c, s, e, strand):
    q = fa[c][s - 1:e]
    return q if strand == "+" else rc(q)


rows = []


def add_junctions(gene, ex, tag_set, only=None, label=None):
    """ex: exons in transcript order (chrom, start, end, strand). Adds every junction (or junction index `only`)."""
    c, strand = ex[0][0], ex[0][3]
    seqs = [exon_seq(c, s, e, strand) for (_, s, e, _) in ex]
    m = "".join(seqs)
    p = 0
    for k in range(len(ex) - 1):
        p += len(seqs[k])
        if only is not None and k != only:
            continue
        a, b = ex[k], ex[k + 1]
        if strand == "+":
            istart, iend = a[2] + 1, b[1] - 1
        else:
            istart, iend = b[2] + 1, a[1] - 1
        lo = max(0, p - FLANK)
        rows.append(dict(gene=gene, set=tag_set, junction=label or f"{gene}_e{k + 1}_e{k + 2}", chrom=c,
                         start=istart, end=iend, strand=strand, exon_left_len=len(seqs[k]),
                         exon_right_len=len(seqs[k + 1]), tx_len=len(m), tx_pos=p,
                         ctx=m[lo:p + FLANK], cpos=p - lo))


for g in GS["gene"].to_list():
    ex = sorted(mane[g], key=lambda r: r[4])
    if any(r[3] != ex[0][3] for r in ex) or [r[4] for r in ex] != list(range(1, len(ex) + 1)):
        raise SystemExit(f"unexpected MANE exons for {g}")
    st = GS.filter(pl.col("gene") == g)["set"][0]
    add_junctions(g, [r[:4] for r in ex], st)


def add_alt_acceptor(gene, k, intron_start, label):
    """Junction from exon k's donor (1-based exon index) to a moved acceptor of exon k + 1 (minus-strand genes)."""
    ex = [list(r[:4]) for r in sorted(mane[gene], key=lambda r: r[4])]
    if ex[0][3] != "-":
        raise SystemExit("alternative acceptors are built for minus-strand genes only")
    ex[k][2] = intron_start - 1      # minus strand: the acceptor is the exon's upper end
    add_junctions(gene, [tuple(r) for r in ex], "core", only=k - 1, label=label)


add_alt_acceptor("RPL22", 2, J["NJ"][1], "RPL22_NJ")
add_alt_acceptor("RPL7", 1, J["R7nov"][1], "RPL7_novel")
T = pl.DataFrame(rows).sort("set", "gene", "start")
# the named junctions must be in the set with the expected coordinates
for nm, (c, s, e) in J.items():
    if T.filter((pl.col("chrom") == c) & (pl.col("start") == s) & (pl.col("end") == e)).height != 1:
        raise SystemExit(f"named junction {nm} {c}:{s}-{e} not found exactly once in the junction set")
write_tsv(T, "junction_set.tsv")
print(T.group_by("set").agg(pl.len(), pl.col("gene").n_unique()), flush=True)
print(T.filter(pl.col("set") == "core").select("junction", "start", "end", "exon_left_len", "exon_right_len", "cpos"))
