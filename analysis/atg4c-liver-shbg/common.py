"""Shared paths, identifiers, loaders and statistics for analysis/atg4c-liver-shbg."""
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
DL = DATA / "atg4c-liver-shbg" / "dl"
GB = DL / "genebass"
FG = DL / "finngen"

GENE = "ATG4C"
ENSG = "ENSG00000125703"
PROT_LEN = 458          # ATG4C canonical protein (UniProt Q96DT6), residues
Z975 = stats.norm.isf(0.025)
GB_SIG = 6.7e-7         # Genebass exome-wide burden threshold (Karczewski et al. 2022)

# UK Biobank traits (Genebass, inverse-normal transformed) and their FinnGen Kanta laboratory counterparts (OMOP ids).
# Direction is the sign expected under the claim (+1 raised, -1 lowered in loss-of-function carriers).
TRAITS = [
    # key, label, Genebass analysis id, FinnGen lab id
    ("AST", "AST", "continuous-30650-both_sexes--irnt", "3013721"),
    ("ALP", "ALP", "continuous-30610-both_sexes--irnt", "3035995"),
    ("GGT", "GGT", "continuous-30730-both_sexes--irnt", "3026910"),
    ("ALT", "ALT", "continuous-30620-both_sexes--irnt", "3006923"),
    ("SHBG", "SHBG", "continuous-30830-both_sexes--irnt", "3004248"),
    ("testosterone", "Testosterone", "continuous-30850-both_sexes--irnt", "3017446"),
]
# Genebass single-variant results used for the allelic series
VA_TRAITS = {"AST": "continuous-30650-both_sexes--irnt", "SHBG": "continuous-30830-both_sexes--irnt",
             "ALP": "continuous-30610-both_sexes--irnt"}
# FinnGen R12 window covering the two ATG4C loss-of-function variants in FinnGen's LoF list (GRCh38)
FG_WINDOW = "1:62819215-62834058"


def load_json(path):
    d = json.load(open(path))
    if not d:
        raise RuntimeError(f"empty JSON in {path}")
    return d


def signed_z(beta, p):
    return np.sign(beta) * stats.norm.isf(np.clip(np.asarray(p, dtype=float), 1e-300, 1) / 2)


def phenotypes():
    return pd.DataFrame(load_json(GB / "phenotypes.json"))


def phewas():
    """Genebass gene PheWAS of ATG4C (pLoF burden), with analysis ids, descriptions, categories and n."""
    pw = pd.DataFrame(load_json(GB / f"phewas_{GENE}_pLoF.json")["phewas"])
    pw["analysis_id"] = (pw.trait_type + "-" + pw.phenocode + "-" + pw.pheno_sex + "-" + pw.coding.fillna("") + "-"
                         + pw.modifier.fillna(""))
    ph = phenotypes()
    pw = pw.merge(ph[["analysis_id", "description", "coding_description", "category", "n_cases", "n_controls"]],
                  on="analysis_id", how="left")
    pw["z"] = signed_z(pw.BETA_Burden.astype(float), pw.Pvalue_Burden.astype(float))
    return pw


def protein_pos(hgvsp, hgvsc):
    if isinstance(hgvsp, str) and "ENSP" in hgvsp:
        m = re.search(r"p\.[A-Za-z]{3}(\d+)", hgvsp)
        if m:
            return int(m.group(1))
    if isinstance(hgvsc, str):
        m = re.search(r"c\.(\d+)", hgvsc)
        if m:
            return int(np.ceil(int(m.group(1)) / 3))
    return np.nan


def ivw(beta, se):
    w = 1 / np.asarray(se, dtype=float) ** 2
    b = float((w * np.asarray(beta, dtype=float)).sum() / w.sum())
    return b, float(np.sqrt(1 / w.sum()))
