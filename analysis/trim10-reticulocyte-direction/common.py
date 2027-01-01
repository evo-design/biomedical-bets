"""Shared constants and helpers for trim10-reticulocyte-direction."""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.stats import norm

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO, DATA  # noqa: E402,F401

SLUG = "trim10-reticulocyte-direction"
AN = Path(__file__).resolve().parent
RES = AN / "results"
DL = DATA / SLUG / "dl"
RES.mkdir(exist_ok=True)

ENS = "ENSG00000204613"
N_EXOMES = 394841             # UK Biobank exomes in Genebass (Karczewski et al. 2022)
STUDY_THRESHOLD = 2e-9        # significance threshold used by the paper's PheWAS query (and the portal's study-wide cut)

# UK Biobank field -> short name (Genebass continuous traits, inverse-normal transformed, both sexes)
TRAITS = {
    "30260": "mrv", "30250": "retic_count", "30240": "retic_pct", "30280": "irf", "30290": "hlsr_pct",
    "30300": "hlsr_count", "30040": "mcv", "30050": "mch", "30060": "mchc", "30010": "rbc", "30020": "hb",
    "30030": "hct", "30070": "rdw", "30270": "mscv", "30840": "bilirubin",
}
VA_TRAITS = {"30260": "mrv", "30250": "retic_count", "30240": "retic_pct", "30040": "mcv"}
FG = {"3027945": "retic_pct", "3024731": "mcv"}


def z_from(beta, p):
    """Signed z from a two-sided P value and the sign of beta."""
    return float(np.sign(beta) * norm.isf(float(p) / 2))


def ivw(beta, se):
    """Inverse-variance weighted mean: beta, se, z."""
    beta, se = np.asarray(beta, float), np.asarray(se, float)
    w = 1 / se ** 2
    b = float((w * beta).sum() / w.sum())
    s = float(1 / np.sqrt(w.sum()))
    return b, s, b / s


def load(name):
    return json.loads((DL / name).read_text())
