"""Cd38 in adult mouse lung cells of Tabula Muris (2018), Smart-seq2 (FACS) and 10x (droplet) counts.

Cell types are the consortium's annotations; library size is the sum of gene counts per cell (ERCC spike-ins excluded).

Writes
  results/tm_lung_by_type.tsv   per assay x cell type: cells, total counts, Cd38 sum and detection
  results/tm_lung_genes.tsv.gz  per gene: summed counts in type II pneumocytes and endothelial cells, per assay
"""
import io
import zipfile

import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp

from common import IN, RES, cpm, log

T = IN / "tabula_muris"


def load_facs():
    ann = pd.read_csv(T / "annotations_FACS.csv")
    ann = ann[ann.tissue == "Lung"]
    with zipfile.ZipFile(T / "FACS.zip") as z:
        m = pd.read_csv(io.BytesIO(z.read("FACS/Lung-counts.csv")), index_col=0)
    m = m[~m.index.astype(str).str.startswith("ERCC-")]
    return sp.csr_matrix(m.T.values), m.columns.astype(str).values, m.index.astype(str).values, ann


def load_droplet():
    ann = pd.read_csv(T / "annotations_droplets.csv")
    ann = ann[ann.tissue == "Lung"]
    mats, cells, genes = [], [], None
    with zipfile.ZipFile(T / "droplet.zip") as z:
        for ch in ["10X_P7_8", "10X_P7_9", "10X_P8_12", "10X_P8_13"]:
            d = f"droplet/Lung-{ch}/"
            g = pd.read_csv(io.BytesIO(z.read(d + "genes.tsv")), sep="\t", header=None)[0].astype(str).values
            b = pd.read_csv(io.BytesIO(z.read(d + "barcodes.tsv")), header=None)[0].astype(str).str.replace("-1", "")
            x = scipy.io.mmread(io.BytesIO(z.read(d + "matrix.mtx"))).T.tocsr()
            if genes is None:
                genes = g
            elif not (genes == g).all():
                raise SystemExit("gene order differs between channels")
            mats.append(x)
            cells += [f"{ch}_{c}" for c in b]
    return sp.vstack(mats).tocsr(), np.array(cells), genes, ann


rows, gene_tabs = [], []
for assay, loader in [("FACS", load_facs), ("droplet", load_droplet)]:
    X, cells, genes, ann = loader()
    lab = pd.Series(cells).map(ann.set_index("cell").cell_ontology_class).values
    keep = pd.notna(lab)
    X, lab = X[keep], lab[keep]
    lib = np.asarray(X.sum(axis=1)).ravel()
    gi = int(np.flatnonzero(genes == "Cd38")[0])
    cd = np.asarray(X[:, gi].todense()).ravel()
    log(assay, "annotated lung cells", len(lab))
    for ct in sorted(set(lab)):
        s = lab == ct
        rows.append({"assay": assay, "cell_type": ct, "n_cells": int(s.sum()), "total": int(lib[s].sum()),
                     "Cd38": int(cd[s].sum()), "Cd38_pos": int((cd[s] > 0).sum()),
                     "Cd38_cpm": cpm(cd[s].sum(), lib[s].sum())})
    tab = pd.DataFrame({"gene": genes})
    for ct, name in [("type II pneumocyte", "at2"), ("endothelial cell", "endo")]:
        s = lab == ct
        tab[f"{assay}_{name}_counts"] = np.asarray(X[s].sum(axis=0)).ravel().astype(np.int64)
        tab[f"{assay}_{name}_total"] = int(lib[s].sum())
    gene_tabs.append(tab.set_index("gene"))
out = pd.DataFrame(rows).sort_values(["assay", "cell_type"])
out.to_csv(RES / "tm_lung_by_type.tsv", sep="\t", index=False, float_format="%.6g")
log(out.to_string())
pd.concat(gene_tabs, axis=1, join="inner").reset_index().to_csv(RES / "tm_lung_genes.tsv.gz", sep="\t", index=False)
