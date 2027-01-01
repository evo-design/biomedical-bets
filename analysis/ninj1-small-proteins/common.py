"""Shared paths, constants and loaders for analysis/ninj1-small-proteins."""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA, REPO  # noqa: E402,F401

SLUG = "ninj1-small-proteins"
D = DATA / SLUG
DL = D / "dl"
TABLES = D / "tables"
RES = HERE / "results"
FIG = HERE / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG
RES.mkdir(exist_ok=True)

XLSX = DL / "pietzner" / "41588_2026_2697_MOESM4_ESM.xlsx"
UNIPROT = DL / "uniprot" / "uniprot_human_sp.tsv.gz"
KORFF = DL / "korff2025" / "44321_2025_309_MOESM6_ESM.xlsx"
HGNC = DL / "hgnc" / "hgnc_complete_set.txt.gz"
OT = DL / "opentargets_26.12"

# The NINJ1 3'-UTR variant that the source study names as the proxy for its most pleiotropic trans-pQTL
# (chr9:93,122,219 A>G, GRCh38). Trans rows whose lead variant lies within 1 Mb of it form the NINJ1-locus set.
NINJ1_CHR, NINJ1_POS, WINDOW = "9", 93122219, 1_000_000
# Protein groups with at most this percentage of missing values (column missing.per.mac5, in percent) form the
# background of measured proteins.
MAX_MISSING_PCT = 30
# Window used for the UK Biobank Pharma Proteomics Project (Olink) credible sets at the same locus (GRCh38).
UKB_LO, UKB_HI = 92_900_000, 93_400_000
# Other trans clusters: trans rows binned by chromosome and 1 Mb; bins with at least this many protein groups.
MIN_CLUSTER = 7


def table(name):
    """A supplementary sheet written by 01_tables.py (all columns as strings)."""
    return pd.read_csv(TABLES / f"{name}.tsv", sep="\t", dtype=str, keep_default_na=False)


def num(df, cols):
    for c in cols:
        df[c] = pd.to_numeric(df[c].replace({"": np.nan, "NA": np.nan, ".": np.nan}))
    return df


def uniprot():
    """UniProt human Swiss-Prot entries indexed by accession, with canonical length and simple location flags."""
    up = pd.read_csv(UNIPROT, sep="\t", dtype=str, keep_default_na=False)
    up["Length"] = pd.to_numeric(up["Length"])
    up["cyto"] = up["Subcellular location [CC]"].str.contains("Cytoplasm")
    up["tm"] = up["Transmembrane"].str.len() > 0
    up["sig"] = up["Signal peptide"].str.len() > 0
    return up.set_index("Entry")


def write_json(obj, path):
    Path(path).write_text(json.dumps(obj, indent=1, sort_keys=False) + "\n")


def read_json(path):
    return json.loads(Path(path).read_text())
