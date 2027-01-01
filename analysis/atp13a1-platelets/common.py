"""Shared constants and helpers for analysis/atp13a1-platelets."""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

SLUG = "atp13a1-platelets"
DL = DATA / SLUG / "dl"
RES = HERE / "results"

GENE = "ATP13A1"
ENSG = "ENSG00000105726"
# Gene span (GRCh37, Ensembl) used for the +-1 Mb linkage window in the Pan-UKB files (which are on GRCh37).
CHR37, START37, END37 = "19", 19756007, 19774502
WINDOW = 1_000_000
# Genebass analysis identifiers (UK Biobank field codes; inverse-normal transformed, both sexes)
TRAITS = {
    "30080": "Platelet count", "30090": "Plateletcrit", "30100": "Mean platelet volume",
    "30110": "Platelet distribution width", "30010": "Red cell count", "30020": "Haemoglobin",
    "30040": "Mean corpuscular volume", "30000": "White cell count", "30140": "Neutrophil count",
    "30120": "Lymphocyte count", "30130": "Monocyte count", "30250": "Reticulocyte count", "21001": "Body mass index",
}
VA_TRAITS = ["30080", "30090", "30100"]          # traits with per-variant results (the PDW variant table returns HTTP 500)
BURDEN_WEIGHT = 25   # SAIGE-GENE+ burden weight for rare variants: beta per weighted allele x 25 = beta per allele
# Reference genes of dominant inherited macrothrombocytopenia (TUBB1; monoallelic Bernard-Soulier syndrome, GP1BA):
# positive controls for the burden test and a scale for the size of the ATP13A1 effect
REF_GENES = {"TUBB1": "ENSG00000101162", "GP1BA": "ENSG00000185245"}
LEAD_SNV = "rs45522544"     # ATP13A1 p.Glu556Lys (missense), GRCh37 19:19765499 C>T
DEL = "rs3841260"           # ATP13A1 3' UTR deletion, GRCh37 19:19756073 AGCC>A, GRCh38 19:19645264
DEL_GTEX = "chr19_19645264_AGCC_A_b38"
GTEX_GENCODE = "ENSG00000105726.16"


def analysis_id(code):
    return f"continuous-{code}-both_sexes--irnt"


def load_json(path):
    return json.loads(Path(path).read_text())


def z_from_p(beta, p):
    """Signed z from a two-sided P value and the sign of beta."""
    return np.sign(beta) * norm.isf(np.clip(np.asarray(p, float), 1e-300, 1) / 2)


def ivw(beta, se):
    beta, se = np.asarray(beta, float), np.asarray(se, float)
    w = 1 / se ** 2
    b = float((w * beta).sum() / w.sum())
    s = float(np.sqrt(1 / w.sum()))
    return b, s, b / s


def write_json(obj, path):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text(json.dumps(obj, indent=1, sort_keys=True) + "\n")


def phewas_rows(burden_set, ens=ENSG):
    """Genebass gene PheWAS rows for one gene and burden set as a DataFrame with an analysis key."""
    j = load_json(DL / "genebass" / f"phewas_{ens}_{burden_set}.json")
    df = pd.DataFrame(j["phewas"])
    if df.empty:
        raise RuntimeError(f"empty Genebass PheWAS for {ens} {burden_set}")
    df["key"] = (df.trait_type + "-" + df.phenocode.astype(str) + "-" + df.pheno_sex + "-" +
                 df.coding.fillna("").astype(str) + "-" + df.modifier.fillna("").astype(str))
    return df
