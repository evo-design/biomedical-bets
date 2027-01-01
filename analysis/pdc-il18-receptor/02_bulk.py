"""Sorted-cell bulk datasets: IL-18 receptor genes by immune cell type in mouse (ImmGen ULI RNA-seq, ImmGen MNP
RNA-seq, ImmGen microarray, Haemopedia RNA-seq) and human (Haemopedia RNA-seq, HPA blood atlas, Monaco et al.).

Writes results/bulk_long.tsv: one row per dataset, cell type, and gene, with the expression value in the dataset's own
unit and the within-cell-type percentile rank among one-to-one orthologs."""
import gzip
import io

import pandas as pd

from common import HUMAN_GENES, IN, MOUSE_GENES, RES, log, long_rows, orthologs, pct_rank

U = orthologs()
UM, UH = set(U.msym), set(U.hsym)
rows = []


def cpm_by_population(counts, sep):
    """Raw counts (genes x samples) -> CPM per sample -> mean over replicates of each population."""
    cpm = counts / counts.sum(0) * 1e6
    pops = [c.rsplit(sep, 1)[0] for c in cpm.columns]
    reps = pd.Series(pops).value_counts()
    return cpm.T.groupby(pops).mean().T, reps


# --- ImmGen ULI RNA-seq (GSE109125): raw counts, columns <population>#<replicate> ---
im = pd.read_csv(IN / "immgen" / "GSE109125_Genes_count_table.tsv.gz", sep="\t")
im = im.groupby("GeneSymbol").sum(numeric_only=True)
v, reps = cpm_by_population(im, "#")
r = pct_rank(v, UM)
log("ImmGen ULI", v.shape, "universe genes", r.shape[0])
rows += long_rows("ImmGen ULI RNA-seq", "mouse", "CPM", v, r, MOUSE_GENES, {p: {"n_reps": int(reps[p])} for p in v.columns})

# --- ImmGen MNP RNA-seq (GSE122108): raw counts, columns <population>.<replicate> ---
mn = pd.read_csv(IN / "immgen" / "GSE122108_Gene_count_table_GENCODE_vM25.csv.gz")
mn = mn.groupby("GeneSymbol").sum(numeric_only=True)
v, reps = cpm_by_population(mn, ".")
r = pct_rank(v, UM)
log("ImmGen MNP", v.shape, "universe genes", r.shape[0])
rows += long_rows("ImmGen MNP RNA-seq", "mouse", "CPM", v, r, MOUSE_GENES, {p: {"n_reps": int(reps[p])} for p in v.columns})

# --- ImmGen microarray (GSE15907, Affymetrix Mouse Gene 1.0 ST, GPL6246): series matrix values, mean of probes ---
with gzip.open(IN / "immgen" / "GPL6246.annot.gz", "rt", errors="ignore") as f:
    lines = f.readlines()
st = next(i for i, l in enumerate(lines) if l.startswith("!platform_table_begin"))
en = next(i for i, l in enumerate(lines) if l.startswith("!platform_table_end"))
ann = pd.read_csv(io.StringIO("".join(lines[st + 1:en])), sep="\t", low_memory=False)[["ID", "Gene symbol"]].dropna()
ann = ann[~ann["Gene symbol"].str.contains("///")]
ann["ID"] = ann["ID"].astype(str)
titles = []
with gzip.open(IN / "immgen" / "GSE15907_series_matrix.txt.gz", "rt", errors="ignore") as f:
    for line in f:
        if line.startswith("!Sample_title"):
            titles = [x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            break
mat = pd.read_csv(IN / "immgen" / "GSE15907_series_matrix.txt.gz", sep="\t", comment="!", index_col=0)
mat.index = mat.index.astype(str)
mat.columns = titles
log("GSE15907 value range", float(mat.min().min()), float(mat.max().max()), mat.shape)
mat = mat.join(ann.set_index("ID"), how="inner")
gm = mat.groupby("Gene symbol").mean(numeric_only=True)
pops = [t.split("#")[0] for t in gm.columns]
reps = pd.Series(pops).value_counts()
v = gm.T.groupby(pops).mean().T
r = pct_rank(v, UM)
log("ImmGen microarray", v.shape, "universe genes", r.shape[0])
rows += long_rows("ImmGen microarray", "mouse", "expression units", v, r, MOUSE_GENES, {p: {"n_reps": int(reps[p])} for p in v.columns})

# --- Haemopedia mouse RNA-seq (GSE116177): TPM, columns <celltype>-<replicate>, Ensembl gene IDs ---
hm = pd.read_csv(IN / "haemopedia" / "GSE116177_Haemopedia-Mouse-RNASeq_tpm.txt.gz", sep="\t", index_col=0)
pops = [c.rsplit("-", 1)[0] for c in hm.columns]
reps = pd.Series(pops).value_counts()
hm = hm.T.groupby(pops).mean().T
m2s = U.set_index("ensmusg").msym
hm = hm[hm.index.isin(m2s.index)]
hm.index = m2s.loc[hm.index].values
r = pct_rank(hm, UM)
log("Haemopedia mouse", hm.shape)
rows += long_rows("Haemopedia mouse RNA-seq", "mouse", "TPM", hm, r, MOUSE_GENES, {p: {"n_reps": int(reps[p])} for p in hm.columns})

# --- Haemopedia human RNA-seq (GSE115736): RPKM, columns <celltype>.<replicate> ---
hh = pd.read_csv(IN / "haemopedia" / "GSE115736_Haemopedia-Human-RNASeq_rpkm.txt.gz", sep="\t", index_col=0)
pops = [c.rsplit(".", 1)[0] for c in hh.columns]
reps = pd.Series(pops).value_counts()
hh = hh.T.groupby(pops).mean().T
e2s = U.set_index("ensg").hsym
hh = hh[hh.index.isin(e2s.index)]
hh.index = e2s.loc[hh.index].values
r = pct_rank(hh, UH)
log("Haemopedia human", hh.shape)
rows += long_rows("Haemopedia human RNA-seq", "human", "RPKM", hh, r, [g for g in HUMAN_GENES if g in UH], {p: {"n_reps": int(reps[p])} for p in hh.columns})

# --- Human Protein Atlas v26 blood atlas and Monaco et al. (nTPM per cell type) ---
for fn, name in [("rna_immune_cell.tsv.zip", "HPA blood atlas"), ("rna_immune_cell_monaco.tsv.zip", "Monaco sorted RNA-seq")]:
    d = pd.read_csv(IN / "hpa" / fn, sep="\t")
    d = d[d.Gene.isin(set(U.ensg))]
    t = d.pivot_table(index="Gene", columns="Immune cell", values="nTPM", aggfunc="mean")
    t.index = e2s.loc[t.index].values
    t = t.drop(columns=[c for c in t.columns if c == "total PBMC"])
    r = pct_rank(t, UH)
    log(name, t.shape)
    rows += long_rows(name, "human", "nTPM", t, r, [g for g in HUMAN_GENES if g in UH])

L = pd.DataFrame(rows).sort_values(["species", "dataset", "gene", "celltype"]).reset_index(drop=True)
L.to_csv(RES / "bulk_long.tsv", sep="\t", index=False, float_format="%.6g")
log("wrote bulk_long.tsv", L.shape)
show = L[L.gene.isin(["Il18r1", "IL18R1"]) & L.celltype.str.contains("pDC|plasmacytoid", case=False)]
log(show[["dataset", "celltype", "value", "pct_rank"]].to_string())
