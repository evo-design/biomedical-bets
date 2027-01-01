"""Shared settings and helpers for the granulocyte-factor-d analysis.

Percentile rank: within one cell type of one dataset, the rank of a gene's expression among all human-mouse one-to-one
orthologs measured in that dataset (average ranks for ties, so genes at zero share the mean rank of all zeros), as a
fraction from 0 to 1. Ranks are unit-free, which lets RNA-seq (CPM, TPM, RPKM) and microarray values be compared.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "granulocyte-factor-d"
IN = DATA / SLUG
WORK = IN / "work"
AN = REPO / "analysis" / SLUG
RES = AN / "results"
FIG = AN / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG
for p in (RES, WORK):
    p.mkdir(parents=True, exist_ok=True)

# genes reported per cell type: complement factor D and lineage markers that serve as positive controls
# (neutrophils CSF3R, monocytes CSF1R and CD14, eosinophils IL5RA and CCR3 (EPX and PRG2 mRNA falls as eosinophils mature), basophils CPA3 and HDC, T cells CD3E, B cells CD79A)
HUMAN_GENES = ["CFD", "CSF3R", "CSF1R", "CD14", "IL5RA", "CCR3", "EPX", "PRG2", "CPA3", "HDC", "CD3E", "CD79A"]
MOUSE_GENES = ["Cfd", "Csf3r", "Csf1r", "Cd14", "Il5ra", "Ccr3", "Epx", "Prg2", "Cpa3", "Hdc", "Cd3e", "Cd79a"]


def log(*a):
    print(*a, flush=True)


def orthologs():
    """One-to-one human-mouse orthologs (results/orthologs.tsv, written by 01_orthologs.py)."""
    return pd.read_csv(RES / "orthologs.tsv", sep="\t")


def pct_rank(table, universe):
    """Percentile ranks within each column of a genes x cell types table, among the universe genes it contains."""
    t = table[table.index.isin(universe)]
    t = t[~t.index.duplicated()]
    return t.rank(pct=True, method="average")


def long_rows(dataset, species, unit, values, ranks, genes, extra=None):
    """Rows (dataset, species, cell type, gene, value, unit, pct_rank) for the requested genes."""
    rows = []
    for g in genes:
        if g not in values.index:
            log(f"[{dataset}] gene {g} not measured")
            continue
        for ct in values.columns:
            r = ranks.at[g, ct] if g in ranks.index else np.nan
            row = dict(dataset=dataset, species=species, celltype=ct, gene=g, value=float(values.at[g, ct]),
                       unit=unit, pct_rank=float(r), n_universe=int(ranks.shape[0]))
            if extra is not None and ct in extra:
                row.update(extra[ct])
            rows.append(row)
    return rows
