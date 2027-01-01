"""Sorted-cell bulk datasets: cytidine deaminase (CDA/Cda) and lineage markers by immune cell type.

Mouse: ImmGen ULI RNA-seq (GSE109125), Haemopedia RNA-seq (GSE116177), ImmGen microarray (GSE15907), GNF mouse atlas
microarray (GSE10246).
Human: Haemopedia RNA-seq (GSE115736), HPA v26 blood atlas, Monaco et al. (via HPA v26), Linsley et al. 2014 (GSE60424).

Writes results/bulk_long.tsv: one row per dataset, cell type, and gene, with the value in the dataset's own unit and
the within-cell-type percentile rank among one-to-one orthologs."""
import gzip
import io

import pandas as pd

from common import HUMAN_GENES, IN, MOUSE_GENES, RES, log, long_rows, orthologs, pct_rank

U = orthologs()
UM, UH = set(U.msym), set(U.hsym)
e2s = U.set_index("ensg").hsym
m2s = U.set_index("ensmusg").msym
HG = [g for g in HUMAN_GENES if g in UH]
MG = [g for g in MOUSE_GENES if g in UM]
rows = []


def series_matrix(fn):
    """GEO series matrix -> (dict of !Sample_ fields, each a list of rows; expression table or None)."""
    meta, lines, intable = {}, [], False
    with gzip.open(fn, "rt", errors="replace") as f:
        for line in f:
            if line.startswith("!series_matrix_table_begin"):
                intable = True
                continue
            if line.startswith("!series_matrix_table_end"):
                break
            if intable:
                lines.append(line)
            elif line.startswith("!Sample_"):
                k = line.split("\t", 1)[0]
                meta.setdefault(k, []).append([x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]])
    table = pd.read_csv(io.StringIO("".join(lines)), sep="\t", index_col=0) if lines else None
    return meta, table


def characteristics(meta):
    """!Sample_characteristics_ch1 rows ("key: value") -> DataFrame, one column per key."""
    out = {}
    for row in meta["!Sample_characteristics_ch1"]:
        key = row[0].split(":", 1)[0].strip()
        out[key] = [v.split(":", 1)[1].strip() if ":" in v else v for v in row]
    return pd.DataFrame(out)


# --- ImmGen ULI RNA-seq (GSE109125): raw counts, columns <population>#<replicate> -> CPM, mean over replicates ---
im = pd.read_csv(IN / "immgen" / "GSE109125_Genes_count_table.tsv.gz", sep="\t")
im = im.groupby("GeneSymbol").sum(numeric_only=True)
cpm = im / im.sum(0) * 1e6
pops = [c.rsplit("#", 1)[0] for c in cpm.columns]
reps = pd.Series(pops).value_counts()
v = cpm.T.groupby(pops).mean().T
r = pct_rank(v, UM)
log("ImmGen ULI", v.shape, "universe genes", r.shape[0])
rows += long_rows("ImmGen ULI RNA-seq", "mouse", "CPM", v, r, MG, {p: {"n_reps": int(reps[p])} for p in v.columns})

# --- Haemopedia mouse RNA-seq (GSE116177): TPM, columns <celltype>-<replicate>, Ensembl gene IDs ---
hm = pd.read_csv(IN / "haemopedia" / "GSE116177_Haemopedia-Mouse-RNASeq_tpm.txt.gz", sep="\t", index_col=0)
pops = [c.rsplit("-", 1)[0] for c in hm.columns]
reps = pd.Series(pops).value_counts()
hm = hm.T.groupby(pops).mean().T
hm = hm[hm.index.isin(m2s.index)]
hm.index = m2s.loc[hm.index].values
r = pct_rank(hm, UM)
log("Haemopedia mouse", hm.shape)
rows += long_rows("Haemopedia mouse RNA-seq", "mouse", "TPM", hm, r, MG, {p: {"n_reps": int(reps[p])} for p in hm.columns})

# --- ImmGen microarray (GSE15907, Affymetrix Mouse Gene 1.0 ST, GPL6246): series matrix values, columns titled
#     <population>#<replicate>; gene = highest probe of the replicate means ---
meta, x = series_matrix(IN / "immgen" / "GSE15907_series_matrix.txt.gz")
with gzip.open(IN / "immgen" / "GPL6246.annot.gz", "rt", errors="replace") as f:
    txt = f.read()
tab = txt.split("!platform_table_begin\n", 1)[1].split("!platform_table_end", 1)[0]
ann6 = pd.read_csv(io.StringIO(tab), sep="\t", dtype=str)[["ID", "Gene symbol"]].dropna()
ann6 = ann6[~ann6["Gene symbol"].str.contains("///")].set_index("ID")["Gene symbol"]
x.index = x.index.astype(str)
assert list(x.columns) == meta["!Sample_geo_accession"][0], "GSE15907 sample order differs between header and table"
names = [t.split("#")[0] for t in meta["!Sample_title"][0]]
x = x.loc[x.index.isin(ann6.index)]
means = x.T.groupby(names).mean().T
reps = pd.Series(names).value_counts()
g = means.groupby(ann6.loc[means.index].values).max()
r = pct_rank(g, UM)
log("ImmGen microarray", g.shape, "universe genes", r.shape[0])
rows += long_rows("ImmGen microarray", "mouse", "expression units", g, r, MG, {p: {"n_reps": int(reps[p])} for p in g.columns})

# --- GNF mouse atlas (GSE10246, Affymetrix Mouse 430 2.0, GPL1261; GCRMA values): gene = highest probe of the
#     replicate means; tissues and cells named in the sample titles <name>_<replicate id> ---
meta, x = series_matrix(IN / "geo" / "GSE10246_series_matrix.txt.gz")
with gzip.open(IN / "geo" / "GPL1261.annot.gz", "rt", errors="replace") as f:
    txt = f.read()
tab = txt.split("!platform_table_begin\n", 1)[1].split("!platform_table_end", 1)[0]
ann = pd.read_csv(io.StringIO(tab), sep="\t", dtype=str)[["ID", "Gene symbol"]].dropna()
ann = ann[~ann["Gene symbol"].str.contains("///")].set_index("ID")["Gene symbol"]
x.index = x.index.astype(str)
names = [t.rsplit("_", 1)[0] for t in meta["!Sample_title"][0]]
gsm = meta["!Sample_geo_accession"][0]
assert list(x.columns) == gsm, "GSE10246 sample order differs between header and table"
x = x.loc[x.index.isin(ann.index)]
means = x.T.groupby(names).mean().T
reps = pd.Series(names).value_counts()
g = means.groupby(ann.loc[means.index].values).max()
r = pct_rank(g, UM)
log("GNF mouse atlas", g.shape, "universe genes", r.shape[0])
rows += long_rows("GNF mouse atlas microarray", "mouse", "GCRMA", g, r, MG, {p: {"n_reps": int(reps[p])} for p in g.columns})

# --- Haemopedia human RNA-seq (GSE115736): RPKM, columns <celltype>.<replicate> ---
hh = pd.read_csv(IN / "haemopedia" / "GSE115736_Haemopedia-Human-RNASeq_rpkm.txt.gz", sep="\t", index_col=0)
pops = [c.rsplit(".", 1)[0] for c in hh.columns]
reps = pd.Series(pops).value_counts()
hh = hh.T.groupby(pops).mean().T
hh = hh[hh.index.isin(e2s.index)]
hh.index = e2s.loc[hh.index].values
r = pct_rank(hh, UH)
log("Haemopedia human", hh.shape)
rows += long_rows("Haemopedia human RNA-seq", "human", "RPKM", hh, r, HG, {p: {"n_reps": int(reps[p])} for p in hh.columns})

# --- Human Protein Atlas v26 blood atlas and Monaco et al. (nTPM per cell type) ---
for fn, name in [("rna_immune_cell.tsv.zip", "HPA blood atlas"), ("rna_immune_cell_monaco.tsv.zip", "Monaco sorted RNA-seq")]:
    d = pd.read_csv(IN / "hpa" / fn, sep="\t")
    d = d[d.Gene.isin(set(U.ensg))]
    t = d.pivot_table(index="Gene", columns="Immune cell", values="nTPM", aggfunc="mean")
    t.index = e2s.loc[t.index].values
    t = t.drop(columns=[c for c in t.columns if c == "total PBMC"])
    r = pct_rank(t, UH)
    log(name, t.shape)
    rows += long_rows(name, "human", "nTPM", t, r, HG)

# --- Linsley et al. 2014 (GSE60424): normalized counts of sorted blood cells from healthy donors and patients;
#     mean over all samples of a cell type, and over healthy controls only ---
meta, _ = series_matrix(IN / "geo" / "GSE60424_series_matrix.txt.gz")
ch = characteristics(meta)
ch["title"] = meta["!Sample_title"][0]
x = pd.read_csv(IN / "geo" / "GSE60424_GEOSubmit_FC1to11_normalized_counts.txt.gz", sep="\t", index_col=0)
x.index = [i.split(".")[0] for i in x.index]
x = x[x.index.isin(e2s.index)]
x.index = e2s.loc[x.index].values
ch = ch.set_index("title").loc[x.columns]
log("Linsley", x.shape, ch.celltype.value_counts().to_dict())
for label, keep in [("Linsley 2014 RNA-seq", ch.index), ("Linsley 2014 RNA-seq, healthy donors", ch.index[ch.diseasestatus == "Healthy Control"])]:
    sub = x[keep]
    cts = ch.loc[keep, "celltype"]
    v = sub.T.groupby(cts.values).mean().T
    reps = cts.value_counts()
    r = pct_rank(v, UH)
    rows += long_rows(label, "human", "normalized counts", v, r, HG, {p: {"n_reps": int(reps[p])} for p in v.columns})

L = pd.DataFrame(rows).sort_values(["species", "dataset", "gene", "celltype"]).reset_index(drop=True)
L.to_csv(RES / "bulk_long.tsv", sep="\t", index=False, float_format="%.6g")
log("wrote bulk_long.tsv", L.shape)

show = L[L.gene.isin(["Cda", "CDA"])]
log(show[["dataset", "celltype", "value", "pct_rank"]].to_string())
