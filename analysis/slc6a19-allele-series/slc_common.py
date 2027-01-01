"""Shared definitions for analysis/slc6a19-allele-series: identifiers, the variant classifier and the pooling rule.

Consequences are classified from the HGVS of the canonical SLC6A19 transcript (ENST00000304460), because the
consequence field of the All of Us gene endpoint is the most severe consequence over all transcripts.
"""
import re
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, REPO  # noqa: E402,F401

SLUG = "slc6a19-allele-series"
AN = REPO / "analysis" / SLUG
DL = DATA / SLUG / "dl"
API = DL / "api"
RES = AN / "results"

GENE = "ENSG00000174358"          # SLC6A19
CANON = "ENST00000304460"         # canonical transcript
LEAD = "5-1212338-G-A"            # D173N, rs121434346 (GRCh38)
TAG = "5-1058272-G-A"             # rs111910553, intronic SLC12A7 (GRCh38)
AOU_PHENO = {"3019897": "rdw", "3016723": "creatinine"}
GB_PHENO = {"30070": "rdw", "30700": "creatinine", "30720": "cystatin_c"}

# Pool rule
MAX_AF = 0.01
MIN_AC = 20
PROTEIN = ("missense", "pLoF", "inframe")


def classify(hgvsc, hgvsp):
    """Class of a variant on the canonical transcript from its HGVS strings."""
    c, p = str(hgvsc or ""), str(hgvsp or "")
    if CANON not in c:
        return "noncanonical"
    if re.search(r"p\.[A-Z][a-z]{2}\d+(Ter|\*)", p) or "fs" in p or re.search(r"p\.Met1\?", p):
        return "pLoF"
    if re.search(r"c\.\d+[+-][12][ACGT]>", c):
        return "pLoF"
    m = re.search(r"p\.([A-Z][a-z]{2})\d+([A-Z][a-z]{2})$", p)
    if m and m.group(1) != m.group(2):
        return "missense"
    if re.search(r"p\.[A-Z][a-z]{2}\d+=", p):
        return "synonymous"
    if "del" in p or "ins" in p or "dup" in p:
        return "inframe"
    return "other"


def ivw(beta, se):
    """Inverse-variance weighted mean. SE is inflated by sqrt(Q/df) when Q/df > 1 (multiplicative random effects)."""
    b = np.asarray(beta, float)
    s = np.asarray(se, float)
    if len(b) < 2:
        raise ValueError("need at least two alleles to pool")
    w = 1 / s ** 2
    m = float(w @ b / w.sum())
    se_fixed = float(w.sum() ** -0.5)
    q = float(w @ (b - m) ** 2)
    k = len(b)
    se_r = se_fixed * max(1.0, np.sqrt(q / (k - 1)))
    return {"k": k, "mean": m, "se_fixed": se_fixed, "Q": q, "se": se_r, "max_weight_share": float(w.max() / w.sum())}
