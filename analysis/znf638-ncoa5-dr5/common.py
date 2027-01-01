"""Shared paths, gene lists and helpers for analysis/znf638-ncoa5-dr5."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA, PUBLIC  # noqa: E402

SLUG = "znf638-ncoa5-dr5"
DL = DATA / SLUG / "dl"
RES = HERE / "results"
FIG = HERE / "figures"
DEPMAP = PUBLIC / "data" / "depmap_24q4"
ORCS = PUBLIC / "data" / "biogrid_orcs" / "screens"
ORCS_RELEASE = "2.0.19"
BILLMANN_PMID = "42049019"   # Billmann et al. 2026, the HAP1 genetic interaction map, as its source ID in BioGRID ORCS
PERTURB = DL / "replogle2022" / "K562_gwps_normalized_bulk_01.h5ad"
PROT = DL / "ccle_prot" / "protein_quant_current_normalized.csv.gz"

PAIR = ["ZNF638", "NCOA5"]
DEATH = ["CFLAR", "TNFRSF10B", "CASP8"]          # c-FLIP, DR5, caspase-8
PATHWAY = ["TNFRSF10B", "CASP8", "CFLAR", "FADD"]  # left out when counting genes that share the pattern
# genes shown beside the pair: TRAIL itself, the SAFB-associated SLTM, HUSH subunits and the SAFB paralogs
COMPARE = ["ZNF638", "NCOA5", "TNFSF10", "SLTM", "PPHLN1", "TASOR", "MPHOSPH8", "MORC2", "SAFB", "SAFB2"]
CNS_LINEAGES = ["CNS/Brain", "Peripheral Nervous System"]
MIN_COVERAGE = 0.9   # genes scored in at least 90% of lines enter the pattern count
BOTTOM = 5           # DR5 and caspase-8 among a gene's five most negative partners
TOP = 10             # c-FLIP among its ten most positive partners


def symbols(cols):
    """'ZNF638 (27332)' -> 'ZNF638'."""
    return [str(c).split(" (")[0] for c in cols]


def pearson(a, b):
    """Pearson r and n over pairwise-complete values."""
    ok = ~(np.isnan(a) | np.isnan(b))
    return float(np.corrcoef(a[ok], b[ok])[0, 1]), int(ok.sum())


def lineage_residuals(M, lineage):
    """Each column minus its lineage mean (least squares on lineage indicators over the column's non-missing rows).
    Every row must have a lineage."""
    if lineage.isna().any():
        raise ValueError(f"{int(lineage.isna().sum())} rows without a lineage: {list(lineage.index[lineage.isna()])[:10]}")
    L = pd.get_dummies(lineage).astype(float).values
    out = {}
    for c in M.columns:
        y = M[c].values.astype(float)
        ok = ~np.isnan(y)
        X = L[ok][:, L[ok].sum(0) > 0]
        beta = np.linalg.lstsq(X, y[ok], rcond=None)[0]
        r = np.full(len(y), np.nan)
        r[ok] = y[ok] - X @ beta
        out[c] = r
    return pd.DataFrame(out, index=M.index)
