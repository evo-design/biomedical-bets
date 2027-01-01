"""Shared paths, marker genes, and helpers for analysis/cb1-fat-pericytes."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

A = Path(__file__).resolve().parent
sys.path.insert(0, str(A.parents[1] / "shared"))
from paths import REPO, DATA  # noqa: E402

SLUG = A.name
DL = DATA / SLUG                 # downloads (fetch_data.sh)
WORK = DL / "work"               # large intermediates (not in git)
RES = A / "results"              # small result tables read by numbers and figure scripts
FIG = A / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG
for d in (WORK, RES):
    d.mkdir(parents=True, exist_ok=True)

GENE = "CNR1"                    # the gene of this bet
MIN_NUCLEI = 25                  # a donor x depot x cell type unit (or pool x cell type) needs at least this many nuclei
OFFSET = 1.0                     # CPM pseudocount for log2 ratios

# Marker genes for typing nuclei in data sets without author labels (human symbols; mouse symbols below).
# Lineages that are not compared in the bet are typed too, so that their nuclei do not fall into the compared groups.
MARKERS_HS = {
    "adipocyte": ["ADIPOQ", "PLIN1", "PLIN4", "GPAM", "LEP", "TRARG1", "AQP7", "PDE3B", "ACACB", "LIPE"],
    "endothelial": ["PECAM1", "VWF", "CDH5", "EMCN", "FLT1", "PTPRB"],
    "mural": ["RGS5", "KCNJ8", "ABCC9", "NOTCH3", "MYH11", "HIGD1B"],
    "macrophage": ["MRC1", "F13A1", "CD163", "MS4A7", "LYVE1"],
    "ASPC": ["PDGFRA", "DCN", "PI16", "DPP4", "CD55", "MFAP5"],
    "LEC": ["PROX1", "MMRN1", "RELN", "CCL21"],
    "lymphocyte": ["CD247", "SKAP1", "CD3E", "IL7R", "MS4A1", "BANK1"],
    "mast": ["KIT", "CPA3", "TPSAB1", "MS4A2"],
    "mesothelium": ["MSLN", "UPK3B", "WT1", "KRT19"],
}
MOUSE_SYMBOL = {"CCL21": "Ccl21a", "TPSAB1": "Tpsb2"}
MARKERS_MM = {k: [MOUSE_SYMBOL.get(g, g[0] + g[1:].lower()) for g in v] for k, v in MARKERS_HS.items()}

# Typing rule: a nucleus takes the lineage whose markers hold the largest share of its marker reads, when that share is
# at least TYPE_SHARE, it leads the next lineage by at least TYPE_MARGIN, and the nucleus has at least TYPE_MIN_READS
# marker reads. Each lineage's reads are first divided by that lineage's mean marker reads per typed-looking nucleus
# (see type_nuclei), so that lineages with highly expressed markers do not dominate.
TYPE_SHARE, TYPE_MARGIN, TYPE_MIN_READS = 0.5, 0.25, 3
STRICT_SHARE, STRICT_MARGIN = 0.7, 0.5

# Marker genes of other lineages, used to estimate ambient contamination of a pseudobulk (genes a lineage should not
# express): the SoupX-style estimate is rho = reads on these genes / (library size x their share of the ambient profile).
NOT_EXPRESSED_HS = {
    "adipocyte": ["PTPRC", "VWF", "MRC1", "F13A1", "CD163", "PECAM1"],
    "endothelial": ["ADIPOQ", "PLIN1", "GPAM", "PTPRC", "MRC1", "F13A1"],
    "mural": ["ADIPOQ", "PLIN1", "GPAM", "PTPRC", "MRC1", "F13A1"],
    "macrophage": ["ADIPOQ", "PLIN1", "GPAM", "VWF", "PECAM1", "DCN"],
    "ASPC": ["ADIPOQ", "PLIN1", "GPAM", "PTPRC", "MRC1", "F13A1"],
}
NOT_EXPRESSED_MM = {k: [MOUSE_SYMBOL.get(g, g[0] + g[1:].lower()) for g in v] for k, v in NOT_EXPRESSED_HS.items()}


def type_nuclei(counts_by_lineage, share=TYPE_SHARE, margin=TYPE_MARGIN, min_reads=TYPE_MIN_READS):
    """Type nuclei from a (nuclei x lineages) DataFrame of summed marker reads.

    Reads of each lineage are scaled by the mean marker reads of that lineage among nuclei where it already holds most
    of the raw marker reads (one pass); a lineage with fewer than 20 such nuclei takes the median scale of the others,
    so that a rare lineage is not weighted up. Each nucleus is then assigned the lineage with the largest scaled share
    if the share and lead pass the thresholds. Returns a Series of labels ("unassigned" otherwise). Deterministic.
    """
    raw = counts_by_lineage.to_numpy(dtype=np.float64)
    top = raw.argmax(axis=1)
    tot = raw.sum(axis=1)
    scale = np.full(raw.shape[1], np.nan)
    for j in range(raw.shape[1]):
        k = (top == j) & (tot >= min_reads)
        if k.sum() >= 20:
            scale[j] = raw[k, j].mean()
    assert np.isfinite(scale).any(), "no lineage has 20 typed-looking nuclei"
    scale[~np.isfinite(scale)] = np.nanmedian(scale)
    x = raw / scale
    s = x / np.maximum(x.sum(axis=1, keepdims=True), 1e-12)
    order = np.argsort(-s, axis=1, kind="stable")
    first = s[np.arange(len(s)), order[:, 0]]
    second = s[np.arange(len(s)), order[:, 1]]
    ok = (tot >= min_reads) & (first >= share) & (first - second >= margin)
    lab = np.where(ok, np.array(counts_by_lineage.columns)[order[:, 0]], "unassigned")
    return pd.Series(lab, index=counts_by_lineage.index)


def read_mtx_stream(path, nrows_expected=None, chunksize=20_000_000):
    """Yield (row, col, value) int arrays (0-based) from a gzipped Matrix Market file, chunk by chunk."""
    import gzip
    with gzip.open(path, "rt") as f:
        nskip = 0
        for line in f:
            nskip += 1
            if not line.startswith("%"):
                nr, nc, nnz = map(int, line.split())
                break
    if nrows_expected is not None:
        assert nr == nrows_expected, (path, nr, nrows_expected)
    seen = 0
    for ch in pd.read_csv(path, sep=" ", header=None, skiprows=nskip, names=["r", "c", "v"],
                          dtype={"r": np.int64, "c": np.int64, "v": np.int64}, chunksize=chunksize, engine="c"):
        seen += len(ch)
        yield (nr, nc, nnz), ch["r"].to_numpy() - 1, ch["c"].to_numpy() - 1, ch["v"].to_numpy()
    assert seen == nnz, (path, seen, nnz)


def rho_and_corrected(c, lib, soup_frac, ne_idx):
    """SoupX-style upper-bound contamination fraction and ambient-corrected counts for one pseudobulk vector."""
    exp = lib * soup_frac[ne_idx].sum()
    rho = min(1.0, c[ne_idx].sum() / exp) if exp > 0 else np.nan
    return rho, np.maximum(0.0, c - rho * lib * soup_frac)


def wtsv(df, name, **kw):
    df.to_csv(RES / name, sep="\t", index=False, float_format="%.6g", **kw)

# Cell types compared with adipocytes in the Emont et al. data, and the direction the bet predicts:
# +1 = higher than adipocytes in human fat and lower in mouse fat; -1 = the reverse.
CONTRASTS = [("endothelial", +1), ("pericyte", +1)]
PRIMARY = "endothelial"
