"""Shared constants and helpers for r3hdm4-reticulocytes."""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.stats import norm

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO, DATA  # noqa: E402,F401

SLUG = "r3hdm4-reticulocytes"
AN = Path(__file__).resolve().parent
RES = AN / "results"
DL = DATA / SLUG / "dl"
RES.mkdir(exist_ok=True)

GENES = {"R3HDM4": "ENSG00000198858", "ANK1": "ENSG00000029534", "SPTB": "ENSG00000070182"}
CONTROLS = ["ANK1", "SPTB"]   # hereditary spherocytosis genes, heterozygous truncating carriers have compensated hemolysis
N_EXOMES = 394841             # UK Biobank exomes in Genebass (Karczewski et al. 2022)

# UK Biobank field -> short name (Genebass continuous traits, inverse-normal transformed, both sexes)
TRAITS = {
    "30240": "retic_pct", "30250": "retic_count", "30280": "irf", "30290": "hlsr_pct", "30300": "hlsr_count",
    "30260": "mrv", "30270": "mscv", "30010": "rbc", "30020": "hb", "30030": "hct", "30040": "mcv", "30050": "mch",
    "30060": "mchc", "30070": "rdw", "30080": "plt", "30840": "bilirubin", "30660": "direct_bilirubin",
    "30750": "hba1c", "30740": "glucose",
}
# per-variant analyses (Genebass single-variant results)
VA_TRAITS = {"30240": "retic_pct", "30280": "irf", "30290": "hlsr_pct"}
FG_PHENO = "3027945"          # FinnGen R12 OMOP lab id, reticulocytes/100 erythrocytes
PROTEIN_ALTERING = {"missense_variant", "stop_gained", "frameshift_variant", "splice_acceptor_variant",
                    "splice_donor_variant", "start_lost", "stop_lost", "inframe_insertion", "inframe_deletion",
                    "protein_altering_variant"}
MAX_MAF = 0.01                # FinnGen rare-variant cap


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
