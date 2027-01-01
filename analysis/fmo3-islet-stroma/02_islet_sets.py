"""Per-cell tables for the smaller human islet and pancreas datasets.

    python3 analysis/fmo3-islet-stroma/02_islet_sets.py

Writes to DATA/fmo3-islet-stroma/work/:
  cells_segerstolpe.tsv.gz, cells_muraro.tsv.gz, cells_lawlor.tsv.gz, cells_enge.tsv.gz  one row per cell (author labels)
  nuclei_tosti.tsv.gz      one row per adult whole-pancreas nucleus (author cluster, donor, UMI count, selected genes)
  sorted_gse67543.tsv      FMO3 and marker TPM in sorted alpha and beta cell samples
  lcm_gse284772.tsv        per-islet expression of FMO3 and beta-cell and stromal genes, with insulin staining
"""
import gzip
import re
import sys
import tarfile
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

DL = DATA / "fmo3-islet-stroma" / "dl"
WORK = DATA / "fmo3-islet-stroma" / "work"
WORK.mkdir(parents=True, exist_ok=True)
GENES = ["FMO3", "FMO1", "FMO5", "PDGFRB", "COL1A1", "INS", "IAPP", "GCG", "SST", "GLP1R"]
# Ensembl identifiers, for the dataset whose rows are Ensembl genes (Lawlor)
ENS = {"FMO3": "ENSG00000007933", "FMO1": "ENSG00000010932", "FMO5": "ENSG00000131781", "PDGFRB": "ENSG00000113721",
       "COL1A1": "ENSG00000108821", "INS": "ENSG00000254647", "IAPP": "ENSG00000121351", "GCG": "ENSG00000115263",
       "SST": "ENSG00000157005", "GLP1R": "ENSG00000112164"}
TYPE = {"PSC cell": "stellate", "mesenchymal": "stellate", "Stellate": "stellate", "beta cell": "beta", "Beta": "beta",
        "alpha cell": "alpha", "Alpha": "alpha", "delta cell": "delta", "Delta": "delta", "ductal cell": "ductal",
        "duct": "ductal", "Ductal": "ductal", "acinar cell": "acinar", "Acinar": "acinar", "endothelial cell": "endothelial",
        "gamma cell": "gamma", "Gamma/PP": "gamma", "pp": "gamma"}


def takane_df(path):
    """Read a Bioconductor (takane) data frame stored in HDF5."""
    g = h5py.File(path, "r")["data_frame"]
    cols = [c.decode() for c in g["column_names"][:]]
    out = {}
    for i, c in enumerate(cols):
        o = g["data"][str(i)]
        if isinstance(o, h5py.Group):
            lev = [x.decode() for x in o["levels"][:]]
            out[c] = [lev[k] for k in o["codes"][:]]
        else:
            out[c] = [x.decode() if isinstance(x, bytes) else x for x in o[:]]
    return pd.DataFrame(out)


def rownames(path):
    return [x.decode() for x in h5py.File(path, "r")["data_frame"]["row_names"][:]]


def csc_rows(path, wanted):
    """Column totals and selected rows of a takane compressed sparse (column) matrix of genes x cells."""
    g = h5py.File(path, "r")["compressed_sparse_matrix"]
    data = g["data"][:].astype(np.float64)
    idx = g["indices"][:].astype(np.int64)
    ptr = g["indptr"][:].astype(np.int64)
    nrow, ncol = [int(x) for x in g["shape"][:]]
    colid = np.repeat(np.arange(ncol), np.diff(ptr))
    totals = np.bincount(colid, weights=data, minlength=ncol)
    sub = {}
    for name, r in wanted.items():
        m = idx == r
        v = np.zeros(ncol)
        np.add.at(v, colid[m], data[m])
        sub[name] = v
    return totals, sub


def write(name, cells):
    donors = sorted(set(cells["donor"]))
    cells["donor"] = cells["donor"].map({d: f"D{k + 1:02d}" for k, d in enumerate(donors)})
    cells["cell_type"] = cells["cell_type"].replace(TYPE)
    cells.to_csv(WORK / f"cells_{name}.tsv.gz", sep="\t", index=False, float_format="%.6g")
    print(name, cells.shape, cells["cell_type"].value_counts().to_dict(), flush=True)


def one_row(sym, g):
    hits = [i for i, s in enumerate(sym) if s == g]
    if len(hits) != 1:
        raise SystemExit(f"gene {g} matched {len(hits)} rows")
    return hits[0]


# Segerstolpe 2016 (Smart-seq2 read counts; authors' QC-passed cells)
d = DL / "gypsum" / "segerstolpe-pancreas-2016"
cd = takane_df(d / "column_data_basic_columns.h5")
rn = rownames(d / "row_data_basic_columns.h5")
tot, sub = csc_rows(d / "assays_0_matrix.h5", {g: one_row(rn, g) for g in GENES})
c = pd.DataFrame({"total": tot, **sub})
c["cell_type"] = cd["inferred cell type"].values
c["donor"] = cd["individual"].values
c["disease"] = np.where(cd["disease"].values == "normal", "ND", "T2D")
c = c[cd["single cell quality"].values == "OK"].reset_index(drop=True)
write("segerstolpe", c)

# Muraro 2016 (CEL-seq2, UMI-corrected counts; row names SYMBOL__chr)
d = DL / "gypsum" / "muraro-pancreas-2016"
cd = takane_df(d / "column_data_basic_columns.h5")
sym = [r.split("__")[0] for r in rownames(d / "row_data_basic_columns.h5")]
tot, sub = csc_rows(d / "assays_0_matrix.h5", {g: one_row(sym, g) for g in GENES})
c = pd.DataFrame({"total": tot, **sub})
c["cell_type"] = cd["label"].values
c["donor"] = cd["donor"].values
c["disease"] = "ND"
c = c[c["cell_type"].astype(str) != "NA"].reset_index(drop=True)
write("muraro", c)

# Lawlor 2017 (Fluidigm C1, RSEM expected counts; dense cells x genes; Ensembl rows)
d = DL / "gypsum" / "lawlor-pancreas-2017"
cd = takane_df(d / "column_data_basic_columns.h5")
rn = [r.split(".")[0] for r in rownames(d / "row_data_basic_columns.h5")]
arr = h5py.File(d / "assays_0_array.h5", "r")["dense_array"]["data"][:]
assert arr.shape == (len(cd), len(rn)), arr.shape
c = pd.DataFrame({"total": arr.sum(axis=1), **{g: arr[:, one_row(rn, e)] for g, e in ENS.items()}})
c["cell_type"] = cd["cell type"].values
c["donor"] = cd["islet unos id"].values
c["disease"] = np.where(cd["disease"].values == "Non-Diabetic", "ND", "T2D")
write("lawlor", c)

# Enge 2017 (Smart-seq2, htseq counts per cell; labels in the series matrix)
meta = {}
with gzip.open(DL / "geo" / "GSE81547_series_matrix.txt.gz", "rt") as f:
    for line in f:
        if line.startswith("!Sample_geo_accession"):
            meta["gsm"] = [x.strip('"\n') for x in line.split("\t")[1:]]
        elif line.startswith("!Sample_characteristics_ch1"):
            vals = [x.strip('"\n') for x in line.split("\t")[1:]]
            meta[vals[0].split(":")[0]] = [v.split(": ", 1)[1] if ": " in v else v for v in vals]
meta = pd.DataFrame(meta).set_index("gsm")
rows = []
with tarfile.open(DL / "geo" / "GSE81547_RAW.tar") as t:
    for m in sorted(t.getmembers(), key=lambda x: x.name):
        vals = {"gsm": m.name.split("_")[0], "total": 0.0}
        for ln in gzip.decompress(t.extractfile(m).read()).decode().splitlines():
            gname, cnt = ln.rsplit("\t", 1)
            if gname.startswith("__") or gname in {"no_feature", "ambiguous", "too_low_aQual", "not_aligned",
                                                   "alignment_not_unique"}:
                continue
            vals["total"] += float(cnt)
            if gname in GENES:
                vals[gname] = float(cnt)
        rows.append(vals)
c = pd.DataFrame(rows).set_index("gsm").join(meta).reset_index(drop=True)
c["cell_type"] = c["inferred_cell_type"]
c["donor"] = c["donor_age"].astype(str) + "_" + c["gender"].astype(str)
c["disease"] = "ND"
write("enge", c[["total"] + GENES + ["cell_type", "donor", "disease"]].copy())

# Tosti 2021 adult whole-pancreas nuclei: only the selected gene rows are parsed; the denominator is the authors'
# per-nucleus UMI count (equal to the column sum of the matrix).
meta = pd.read_csv(DL / "hca" / "tosti_adult_meta.tsv", sep="\t")
keep = set(GENES)
expr = {}
with gzip.open(DL / "hca" / "tosti_adult_exprMatrix.tsv.gz", "rt") as f:
    cells = f.readline().rstrip("\n").split("\t")[1:]
    for line in f:
        g, rest = line.split("\t", 1)
        s = g.split("|")[0]
        if s in keep:
            expr[s] = np.array(rest.rstrip("\n").split("\t"), dtype=np.float64)
missing = keep - set(expr)
if missing:
    raise SystemExit(f"Tosti matrix lacks {sorted(missing)}")
X = pd.DataFrame(expr, index=cells)[GENES]
m = meta.set_index("Cell").loc[cells]
X["UMI"] = m["UMI_count"].values
X["cluster"] = m["Cluster"].values
donors = sorted(m["patient_ID"].unique())
X["donor"] = m["patient_ID"].map({d: f"D{k + 1:02d}" for k, d in enumerate(donors)}).values
X["age"] = m["age"].values
X.reset_index(drop=True).to_csv(WORK / "nuclei_tosti.tsv.gz", sep="\t", index=False, float_format="%.6g")
print("tosti", X.shape, flush=True)

# Blodgett 2015 sorted alpha and beta cells (TPM)
x = pd.read_excel(DL / "geo" / "GSE67543_rna.seq.tpm.xlsx")
gcol = [c for c in x.columns if str(c).lower() in ("gene", "genes", "symbol", "gene_name", "gene name")]
gcol = gcol[0] if gcol else x.columns[0]
x = x.set_index(gcol)
sel = x.loc[x.index.intersection(["FMO3", "FMO1", "FMO5", "INS", "GCG", "COL1A1", "PDGFRB"])]
sel = sel.T
sel.index.name = "sample"
sel.reset_index().to_csv(WORK / "sorted_gse67543.tsv", sep="\t", index=False)
print("GSE67543 samples:", list(sel.index), flush=True)

# nPOD laser-captured single islets (GSE284772; Affymetrix HuGene 2.0 ST). Values are log2 when the maximum is below
# 100, otherwise log2 is applied.
meta = {}
with gzip.open(DL / "geo" / "GSE284772_series_matrix.txt.gz", "rt") as f:
    for line in f:
        if line.startswith("!Sample_geo_accession"):
            meta["gsm"] = [v.strip('"') for v in line.rstrip("\n").split("\t")[1:]]
        elif line.startswith("!Sample_source_name_ch1"):
            meta["src"] = [v.strip('"') for v in line.rstrip("\n").split("\t")[1:]]
        elif line.startswith("!Sample_characteristics_ch1") and "histological_phenotype" in line:
            meta["hist"] = [v.strip('"').split(": ")[1] for v in line.rstrip("\n").split("\t")[1:]]
        elif line.startswith("!series_matrix_table_begin"):
            break
    tab = pd.read_csv(f, sep="\t", index_col=0, comment="!", low_memory=False)
tab = tab.apply(pd.to_numeric, errors="coerce")
tab.index = tab.index.astype(str)
if np.nanmax(tab.values) > 100:
    tab = np.log2(tab.clip(lower=1e-3))
    print("GSE284772 values were linear; log2 applied", flush=True)
pl = pd.read_csv(DL / "geo" / "GPL17586_platform_table.tsv.gz", sep="\t", low_memory=False, comment="#")
pl["ID"] = pl["ID"].astype(str)


def symbol(s):
    parts = str(s).split(" /// ")[0].split(" // ")
    return parts[1].strip() if len(parts) > 1 else None


idsym = pl.set_index("ID")["gene_assignment"].map(symbol)
lgenes = ["FMO3", "INS", "IAPP", "G6PC2", "SLC30A8", "MAFA", "PDGFRB", "COL1A1", "COL1A2", "DCN", "RGS5", "GCG", "SST"]
E = {}
for g in lgenes:
    ids = [i for i in idsym.index[idsym == g] if i in tab.index]
    if not ids:
        raise SystemExit(f"GSE284772: no probe set for {g}")
    E[g] = tab.loc[ids].mean(axis=0)
E = pd.DataFrame(E)
E["donor_src"] = [re.sub(r".*donor ", "", s) for s in meta["src"]]
E["histology"] = meta["hist"]
allmean = tab.mean(axis=1)
E["FMO3_percentile_of_all_probes"] = 100 * float((allmean < E["FMO3"].mean()).mean())
donors = sorted(E["donor_src"].unique())
E["donor"] = E["donor_src"].map({d: f"D{k + 1:02d}" for k, d in enumerate(donors)})
E = E.drop(columns=["donor_src"]).reset_index(drop=True)
E.to_csv(WORK / "lcm_gse284772.tsv", sep="\t", index=False, float_format="%.6g")
print("GSE284772", E.shape, E["histology"].value_counts().to_dict(), flush=True)
