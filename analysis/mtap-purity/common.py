"""Shared paths, gene models, cohort rules and helpers for analysis/mtap-purity."""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO, DATA, PUBLIC  # noqa: E402,F401

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
FIG = HERE / "figures"
SITE = REPO / "site" / "assets" / "figures" / "mtap-purity"
DL = DATA / "mtap-purity" / "dl"
INT = DATA / "mtap-purity" / "intermediate"
RES.mkdir(exist_ok=True)
INT.mkdir(parents=True, exist_ok=True)

# Transcripts used for exon-level ABSOLUTE calls (hg19, the coordinate system of the TCGA SNP6/ABSOLUTE segments).
TX = {"MTAP": "NM_002451.4", "CDKN2A": "NM_000077.5"}
MTAP_EXONS = [f"MTAP_e{i}" for i in range(1, 9)]

# RNA genes extracted per sample: the deleted pair, a housekeeping control and benign-cell markers.
MARKERS = {"AIF1": "myeloid", "CD68": "myeloid", "CD163": "myeloid", "PTPRC": "leukocyte", "COL1A1": "fibroblast",
           "COL1A2": "fibroblast", "DCN": "fibroblast", "PECAM1": "endothelial", "VWF": "endothelial"}
RNA_GENES = ["MTAP", "CDKN2A", "CDKN2B", "RPLP0"] + list(MARKERS)


def gene_models():
    """Return {gene: dict(exons=[(s, e)], centers=[...])} from the UCSC hg19 RefSeq Curated JSON (1-based)."""
    d = json.load(open(DL / "ucsc" / "hg19_ncbiRefSeqCurated_chr9_21-23Mb.json"))
    rows = {r["name"]: r for r in d["ncbiRefSeqCurated"]}
    out = {}
    for g, tx in TX.items():
        r = rows[tx]
        starts = [int(x) for x in r["exonStarts"].strip(",").split(",")]
        ends = [int(x) for x in r["exonEnds"].strip(",").split(",")]
        cs, ce = int(r["cdsStart"]), int(r["cdsEnd"])
        exons, centers = [], []
        for s, e in zip(starts, ends):
            exons.append((s + 1, e))
            a, b = max(s, cs), min(e, ce)
            if b > a:
                centers.append((a + 1 + b) // 2)
        out[g] = {"exons": exons, "centers": sorted(centers)}
    return out


def load_samples():
    """Primary tumours (barcode type 01), one per patient (first sample barcode), with derived MTAP classes.

    mtap_abs: ABSOLUTE total copy number at the eight MTAP coding-exon centres: "full" (0 at all eight), "partial"
    (0 at some), "none", or "na" (not all eight covered).
    """
    d = pd.read_csv(INT / "tcga_samples.tsv", sep="\t", low_memory=False, dtype={"sample_type": str})
    d = d[d["sample_type"] == "01"].sort_values("sample").drop_duplicates("patient").reset_index(drop=True)
    cn = d[[f"abscn_{c}" for c in MTAP_EXONS]]
    cov = cn.notna().all(axis=1)
    nzero = (cn == 0).sum(axis=1)
    d["mtap_abs"] = np.select([~cov, nzero == 8, nzero > 0], ["na", "full", "partial"], "none")
    return d


def h1_cohort(d):
    """The headline cohort: ABSOLUTE purity present, GISTIC MTAP -2 or 0, cancer types with >= 3 of each class."""
    x = d.dropna(subset=["rna_MTAP", "purity", "type"])
    x = x[x["gistic_MTAP"].isin([-2, 0])].copy()
    x["cls"] = np.where(x["gistic_MTAP"] == -2, "del", "neu")
    ct = pd.crosstab(x["type"], x["cls"])
    ok = sorted(ct[(ct["del"] >= 3) & (ct["neu"] >= 3)].index)
    x = x[x["type"].isin(ok)].reset_index(drop=True)
    x["p10"] = x["purity"] * 10
    x["isdel"] = (x["cls"] == "del").astype(int)
    return x


def wilson(k, n, z=1.959963984540054):
    """Wilson 95% interval for k successes out of n."""
    if n == 0:
        return (float("nan"), float("nan"))
    p = k / n
    den = 1 + z * z / n
    c = (p + z * z / (2 * n)) / den
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return (float(c - h), float(c + h))


def r(x, k=4):
    """Round a float for numbers.json (None for NaN)."""
    if x is None:
        return None
    x = float(x)
    if np.isnan(x):
        return None
    return round(x, k)
