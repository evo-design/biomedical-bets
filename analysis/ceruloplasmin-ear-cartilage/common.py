"""Shared paths and helpers for analysis/ceruloplasmin-ear-cartilage."""
import gzip
import io
import sys
import tarfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import io as sio

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "ceruloplasmin-ear-cartilage"
DL = DATA / SLUG / "dl"
RES = HERE / "results"
FIG = HERE / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG
RES.mkdir(exist_ok=True)

# Cartilage-cell markers: a cell is "cartilage-class" when at least two are detected (>= 1 count each).
CART = ["ACAN", "COL2A1", "SOX9", "MATN3", "COL9A1", "COL9A2", "HAPLN1"]

# GSE301379 (rabbit and mouse ear pinna, 10x filtered matrices): library name -> GEO sample file
GSE301379 = {
    "R0a": "GSM9081861_Rabbit_0dpi_replicate_1_scRNA-seq.tar.gz",
    "R0b": "GSM9081860_Rabbit_0dpi_replicate_2_scRNA-seq.tar.gz",
    "R5": "GSM9081857_Rabbit_5dpi_scRNA-seq.tar.gz",
    "R10a": "GSM9081859_Rabbit_10dpi_replicate_1_scRNA-seq.tar.gz",
    "R10b": "GSM9081858_Rabbit_10dpi_replicate_2_scRNA-seq.tar.gz",
    "M0": "GSM9081856_Mouse_0dpi_ear_pinna_scRNA-seq.tar.gz",
    "M5": "GSM9081854_Mouse_5dpi_scRNA-seq.tar.gz",
    "M10": "GSM9081855_Mouse_10dpi_ear_pinna_scRNA-seq.tar.gz",
}


def read_10x_tar(path, suffixes=("matrix.mtx.gz", "features.tsv.gz"), prefix=None):
    """Read a 10x triplet from a tar archive without extracting it. Returns (cells x genes CSR, upper-case symbols).
    With prefix, the members are <prefix>_matrix.mtx.gz and <prefix>_genes.tsv.gz (GEO RAW tar layout)."""
    with tarfile.open(path) as tf:
        names = tf.getnames()
        if prefix is None:
            mtx = [n for n in names if n.endswith(suffixes[0])][0]
            feat = [n for n in names if n.endswith(suffixes[1])][0]
        else:
            mtx = [n for n in names if n.startswith(prefix + "_matrix")][0]
            feat = [n for n in names if n.startswith(prefix + "_genes") or n.startswith(prefix + "_features")][0]
        M = sio.mmread(io.BytesIO(gzip.decompress(tf.extractfile(mtx).read()))).tocsr().T.tocsr()
        f = pd.read_csv(io.BytesIO(gzip.decompress(tf.extractfile(feat).read())), sep="\t", header=None, na_filter=False)
    sym = f.iloc[:, 1].astype(str).str.upper().to_numpy()
    return M, sym


def gene_counts(X, sym, g):
    """Per-cell counts of gene symbol g (summing duplicate symbols); zeros if absent."""
    idx = np.where(sym == g)[0]
    if len(idx) == 0:
        return np.zeros(X.shape[0])
    return np.asarray(X[:, idx].sum(1)).ravel()


def qc_mask(X, sym, min_umi=0):
    """Cells with 300-6,500 detected genes, at most 20% mitochondrial counts (when MT- genes are annotated), and at
    least min_umi counts."""
    umi = np.asarray(X.sum(1)).ravel()
    ng = np.diff(X.indptr)
    keep = (ng >= 300) & (ng <= 6500) & (umi >= min_umi)
    mt = np.array([s.startswith("MT-") for s in sym])
    if mt.any():
        keep &= np.asarray(X[:, mt].sum(1)).ravel() / np.maximum(umi, 1) <= 0.20
    return keep, bool(mt.any())
