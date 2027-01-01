"""Shared paths and helpers for analysis/jaml-splice-neutrophils."""
import sys
from pathlib import Path

import numpy as np
from scipy.stats import norm

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "jaml-splice-neutrophils"
DL = DATA / SLUG / "dl"          # downloads (fetch_data.sh)
GB = DL / "genebass"
RES = HERE / "results"           # small result tables
FIG = HERE / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG

ENSG = "ENSG00000160593"          # JAML (AMICA1)
SPLICE = "11-118196822-C-G"       # rs141143931, c.1006-1G>C, acceptor of exon 9 (Genebass variant id, GRCh38)
R119H = "11-118210555-C-T"        # rs143034248, c.356G>A, p.Arg119His
FG_FS = "11-118194372-CA-C"       # rs776782688, c.1137del, p.Glu380LysfsTer81 (the allele FinnGen carries)
# Genebass phenotype codes (UK Biobank fields), inverse-normal transformed, both sexes
TRAITS = {
    "30140": "Neutrophil count", "30000": "White-cell count", "30120": "Lymphocyte count", "30130": "Monocyte count",
    "30150": "Eosinophil count", "30200": "Neutrophil percentage", "30180": "Lymphocyte percentage",
    "30190": "Monocyte percentage", "30080": "Platelet count", "30020": "Haemoglobin", "30710": "C-reactive protein",
}
VA_TRAITS = {"30140": "neut", "30000": "wbc"}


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
