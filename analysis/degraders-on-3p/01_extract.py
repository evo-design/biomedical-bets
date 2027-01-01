#!/usr/bin/env python3
"""Extract the small tables this bet needs from large public matrices (run on SLURM via 01_extract.sbatch).

Outputs (to DATA/degraders-on-3p/extract/):
  genes.tsv                    GENCODE v44 gene coordinates with UCSC cytoband and arm
  depmap_arm_cn.tsv            per model, median relative CN (ploidy-normalised) of every chromosome arm
  depmap_cn_sel.tsv            gene-level relative CN for selected genes
  depmap_expr_chr3_sel.tsv     log2(TPM+1) for all chr3 genes plus selected genes
  depmap_crispr_sel.tsv        Chronos gene effect for selected genes
  tcga_rna_chr3_sel.tsv.gz     EB++ normalised RSEM (already log2(x+1) in the Xena release) for chr3 + selected genes,
                               primary tumours
  tcga_gistic_sel.tsv.gz       GISTIC2 thresholded calls for chr3 + selected genes, primary tumours
  tcga_mc3_sel.tsv             MC3 non-silent mutation indicator for selected genes
  ccle_prot_chr3_sel.tsv       Nusinow 2020 normalised protein abundance (chr3 + selected genes)
"""
import gzip, os, re, sys
import numpy as np
import pandas as pd
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO, DATA, PUBLIC, ATLAS  # noqa: E402,F401

DEP = PUBLIC / "data" / "depmap_24q4"            # DepMap 24Q4 (figshare 27993248)
DL = DATA / "degraders-on-3p" / "dl"              # downloads from fetch_data.sh
TCGA = DL / "tcga_xena"                           # UCSC Xena PanCanAtlas / TCGA PANCAN matrices
OUT = DATA / "degraders-on-3p" / "extract"
GTF = PUBLIC / "raw" / "gencode_v44_annotation.gtf.gz"
CYTO = DL / "ucsc" / "cytoBand.txt.gz"
os.makedirs(OUT, exist_ok=True)

E3 = ["CRBN", "VHL", "DCAF1", "DCAF15", "DCAF16", "DCAF11", "KEAP1", "RNF4", "RNF114", "FEM1B", "KLHDC2", "KLHDC3",
      "MDM2", "BIRC2", "BIRC3", "XIAP", "TRIM21", "FBXO22", "AHR", "DTL", "KLHL20", "TRIM24", "DCAF7", "UBR5"]
MACH = ["DDB1", "CUL4A", "CUL4B", "CUL2", "RBX1", "ELOB", "ELOC", "UBE2G1", "UBE2D3", "COPS7B", "COPS8", "NEDD8", "UBA3",
        "NAE1", "CAND1", "COPS5", "CDK12", "CCNK", "RBM39", "BRD4", "BRD2", "BRD3", "GSPT1", "IKZF1", "IKZF3", "CK1A", "CSNK1A1",
        "ACTB", "GAPDH", "HIF1A", "EPAS1"]
SEL = sorted(set(E3 + MACH))
ALIAS = {"DCAF1": ["VPRBP"], "ELOB": ["TCEB2"], "ELOC": ["TCEB1"]}  # old symbols used in TCGA files


def log(*a):
    print(*a, flush=True)


# ---------------------------------------------------------------- genes
log("genes: parsing GENCODE v44")
rows = []
with gzip.open(GTF, "rt") as f:
    for line in f:
        if line.startswith("#"):
            continue
        p = line.split("\t", 9)
        if p[2] != "gene":
            continue
        name = re.search(r'gene_name "([^"]+)"', p[8]).group(1)
        gtype = re.search(r'gene_type "([^"]+)"', p[8]).group(1)
        rows.append((name, p[0], int(p[3]), int(p[4]), p[6], gtype))
genes = pd.DataFrame(rows, columns=["symbol", "chrom", "start", "end", "strand", "gene_type"])
genes = genes[genes.chrom.str.match(r"^chr[0-9XY]+$")]
genes = genes.sort_values("gene_type", key=lambda s: s != "protein_coding").drop_duplicates("symbol")
cyto = pd.read_csv(CYTO, sep="\t", header=None, names=["chrom", "s", "e", "band", "stain"])
cen = {}
for c, d in cyto.groupby("chrom"):
    q = d[(d.stain == "acen") & d.band.str.startswith("q")]
    if len(q):
        cen[c] = int(q.s.min())
# band lookup per chromosome by gene midpoint
genes["mid"] = (genes.start + genes.end) // 2
genes["band"] = ""
for c, d in cyto.groupby("chrom"):
    m = genes.chrom == c
    if not m.any():
        continue
    d = d.sort_values("s")
    idx = np.searchsorted(d.e.values, genes.loc[m, "mid"].values, side="right")
    idx = np.clip(idx, 0, len(d) - 1)
    genes.loc[m, "band"] = d.band.values[idx]
genes["arm"] = genes.chrom.str.replace("chr", "") + genes.band.str[0]
genes = genes.drop(columns="mid")
genes.to_csv(f"{OUT}/genes.tsv", sep="\t", index=False)
g_arm = dict(zip(genes.symbol, genes.arm))
chr3 = set(genes.loc[genes.chrom == "chr3", "symbol"])
log(f"  {len(genes)} genes; chr3 {len(chr3)}; CRBN {g_arm.get('CRBN')} VHL {g_arm.get('VHL')}")


def depmap_cols(cols, keep):
    out = {}
    for c in cols:
        s = c.split(" (")[0]
        if s in keep:
            out[c] = s
    return out


# ---------------------------------------------------------------- DepMap CN
log("DepMap: OmicsCNGene")
cn = pd.read_csv(f"{DEP}/OmicsCNGene.csv", index_col=0, engine="pyarrow")
cn.columns = [c.split(" (")[0] for c in cn.columns]
cn = cn.loc[:, ~cn.columns.duplicated()]
rel = cn  # DepMap 24Q4 OmicsCNGene is already linear relative CN (1 = the line's average ploidy; not log-transformed)
arms = pd.Series({g: g_arm.get(g) for g in rel.columns}).dropna()
arm_cn = {}
for a, gs in arms.groupby(arms):
    gl = list(gs.index)
    if len(gl) >= 20:
        arm_cn[a] = rel[gl].median(axis=1, skipna=True)
arm_cn = pd.DataFrame(arm_cn)
arm_cn.to_csv(f"{OUT}/depmap_arm_cn.tsv", sep="\t")
keep = [g for g in SEL if g in rel.columns]
rel[keep].to_csv(f"{OUT}/depmap_cn_sel.tsv", sep="\t")
log(f"  CN models {rel.shape[0]}; arms {arm_cn.shape[1]}; selected {len(keep)}")
del cn, rel

# ---------------------------------------------------------------- DepMap expression
log("DepMap: expression")
ex = pd.read_csv(f"{DEP}/OmicsExpressionProteinCodingGenesTPMLogp1.csv", index_col=0, engine="pyarrow")
cm = depmap_cols(ex.columns, chr3 | set(SEL))
ex = ex[list(cm)].rename(columns=cm)
ex = ex.loc[:, ~ex.columns.duplicated()]
ex.to_csv(f"{OUT}/depmap_expr_chr3_sel.tsv", sep="\t")
log(f"  expression {ex.shape}")
del ex

# ---------------------------------------------------------------- DepMap CRISPR
log("DepMap: CRISPR")
cr = pd.read_csv(f"{DEP}/CRISPRGeneEffect.csv", index_col=0, engine="pyarrow")
cm = depmap_cols(cr.columns, set(SEL))
cr[list(cm)].rename(columns=cm).to_csv(f"{OUT}/depmap_crispr_sel.tsv", sep="\t")
log(f"  CRISPR models {cr.shape[0]}")
del cr

# ---------------------------------------------------------------- TCGA
want = chr3 | set(SEL) | {a for v in ALIAS.values() for a in v}


def tcga_subset(path, out, primary_only=True):
    with gzip.open(path, "rt") as f:
        hdr = f.readline().rstrip("\n").split("\t")
        idx = [0] + [i for i, s in enumerate(hdr[1:], start=1) if (not primary_only) or re.search(r"-(01|03)$", s)]
        keep_lines = ["\t".join(hdr[i] for i in idx)]
        n = 0
        for line in f:
            g = line.split("\t", 1)[0]
            if g in want:
                p = line.rstrip("\n").split("\t")
                keep_lines.append("\t".join(p[i] for i in idx))
                n += 1
    with gzip.open(out, "wt") as fo:
        fo.write("\n".join(keep_lines) + "\n")
    log(f"  {os.path.basename(out)}: {n} genes x {len(idx) - 1} samples")
    if n == 0:
        raise RuntimeError(f"no genes extracted from {path}")


log("TCGA: RNA, GISTIC, MC3")
tcga_subset(f"{TCGA}/EB++AdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.xena.gz", f"{OUT}/tcga_rna_chr3_sel.tsv.gz")
tcga_subset(f"{TCGA}/Gistic2_CopyNumber_Gistic2_all_thresholded.by_genes.gz", f"{OUT}/tcga_gistic_sel.tsv.gz")
tcga_subset(f"{TCGA}/mc3.v0.2.8.PUBLIC.nonsilentGene.xena.gz", f"{OUT}/tcga_mc3_sel.tsv.gz")

# ---------------------------------------------------------------- CCLE proteomics (Nusinow 2020)
log("CCLE proteomics")
pr = pd.read_csv(f"{DL}/ccle_prot/protein_quant_current_normalized.csv.gz")
wantp = chr3 | set(SEL) | {"VPRBP"}
pr = pr[pr.Gene_Symbol.isin(wantp)]
pr.to_csv(f"{OUT}/ccle_prot_chr3_sel.tsv", sep="\t", index=False)
log(f"  proteins kept {len(pr)}")

log("done")
