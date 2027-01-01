"""Folr1 in adult mouse lung cells of Tabula Muris (2018), Smart-seq2 (FACS) and 10x (droplet) counts.

Cell types are the consortium's annotations. Library size is the sum of gene counts per cell (ERCC spike-ins
excluded). Ager and Sftpc are the type 1 and type 2 markers; Cd38 is not used here.

Writes results/tm_lung_by_type.tsv: per assay x cell type, cells, total counts, Folr1, Sftpc, and Ager sums and
detection.
"""
import io
import zipfile

import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp

from common import IN, RES, cpm, log

T = IN / "tabula_muris"
GENES = ["Folr1", "Sftpc", "Ager"]


def summarise(counts, cells, genes, ann, assay):
    """counts: cells x genes CSR; cells: cell IDs matching ann.cell."""
    lib = np.asarray(counts.sum(1)).ravel()
    gi = {g: i for i, g in enumerate(genes)}
    df = pd.DataFrame({"cell": cells, "lib": lib})
    for g in GENES:
        df[g] = np.asarray(counts[:, gi[g]].todense()).ravel()
    df = df.merge(ann[["cell", "cell_ontology_class"]], on="cell", how="inner")
    log(assay, "annotated lung cells", len(df))
    out = []
    for ct, s in df.groupby("cell_ontology_class"):
        r = {"assay": assay, "cell_type": ct, "n_cells": len(s), "total": int(s.lib.sum())}
        for g in GENES:
            r[g] = int(s[g].sum())
            r[g + "_pos"] = int((s[g] > 0).sum())
            r[g + "_cpm"] = cpm(s[g].sum(), s.lib.sum())
        out.append(r)
    return out


rows = []
# ---- Smart-seq2: one genes x cells CSV for lung
ann = pd.read_csv(T / "annotations_FACS.csv")
ann = ann[ann.tissue == "Lung"]
with zipfile.ZipFile(T / "FACS.zip") as z:
    m = pd.read_csv(io.BytesIO(z.read("FACS/Lung-counts.csv")), index_col=0)
m = m[~m.index.astype(str).str.startswith("ERCC-")]
rows += summarise(sp.csr_matrix(m.T.values), m.columns.astype(str).values, m.index.astype(str).values, ann, "FACS")

# ---- 10x: four lung channels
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
rows += summarise(sp.vstack(mats).tocsr(), np.array(cells), genes, ann, "droplet")

out = pd.DataFrame(rows).sort_values(["assay", "cell_type"])
out.to_csv(RES / "tm_lung_by_type.tsv", sep="\t", index=False, float_format="%.6g")
log(out[["assay", "cell_type", "n_cells", "Folr1", "Folr1_pos", "Sftpc_cpm", "Ager_cpm"]].to_string())
