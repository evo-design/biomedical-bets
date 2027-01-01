"""Shared paths and helpers for analysis/sbno2-white-cells."""
import sys
from pathlib import Path

import numpy as np
from scipy.stats import norm

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "sbno2-white-cells"
DL = DATA / SLUG / "dl"          # downloads (fetch_data.sh)
GB = DL / "genebass"
FG = DL / "finngen"
RES = HERE / "results"           # small result tables
FIG = HERE / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG

GENE = "SBNO2"
ENSG = "ENSG00000064932"
# Genebass phenotype codes (UK Biobank fields), inverse-normal transformed, both sexes
TRAITS = {
    "30000": "White-cell count", "30140": "Neutrophil count", "30120": "Lymphocyte count", "30130": "Monocyte count",
    "30150": "Eosinophil count", "30160": "Basophil count", "30080": "Platelet count", "30010": "Red-cell count",
    "30020": "Haemoglobin", "30040": "Mean corpuscular volume", "30710": "C-reactive protein",
    "30200": "Neutrophil percentage", "30180": "Lymphocyte percentage", "30190": "Monocyte percentage",
}
VA_TRAITS = {"30000": "wbc", "30140": "neut", "30120": "lymph"}     # traits with single-variant tables
# FinnGen R12 OMOP lab ids
FG_TRAITS = {"3010813": "wbc", "3013650": "neut", "3019198": "lymph"}
# Protein-altering consequences kept from the FinnGen annotation (most severe consequence)
PROTEIN_ALTERING = {"missense_variant", "stop_gained", "frameshift_variant", "splice_acceptor_variant",
                    "splice_donor_variant", "start_lost", "stop_lost", "inframe_insertion", "inframe_deletion",
                    "protein_altering_variant"}
RARE_MAF = 0.01    # FinnGen variants with minor allele frequency below 1%
MIN_INFO = 0.8     # and imputation INFO of at least 0.8


def z_from_p(beta, p):
    """Signed z from a two-sided P value and the sign of beta."""
    return np.sign(beta) * norm.isf(np.asarray(p, dtype=float) / 2)


def ivw(beta, se):
    """Fixed-effect inverse-variance weighted mean: (beta, se, z)."""
    beta, se = np.asarray(beta, float), np.asarray(se, float)
    w = 1 / se ** 2
    b = float((w * beta).sum() / w.sum())
    s = float(1 / np.sqrt(w.sum()))
    return b, s, b / s


def write_tsv(df, path):
    """Write a table with 6 significant digits for floats."""
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, sep="\t", index=False, lineterminator="\n", float_format="%.6g")
    print(f"wrote {path.relative_to(REPO)} ({len(df)} rows)", flush=True)
