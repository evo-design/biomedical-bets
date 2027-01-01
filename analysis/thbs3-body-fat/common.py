"""Shared paths, identifiers, loaders and statistics for analysis/thbs3-body-fat."""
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
DL = DATA / "thbs3-body-fat" / "dl"
GB = DL / "genebass"
KOS = DL / "kosmicki" / "media-2.xlsx"

GENE = "THBS3"
ENSG = "ENSG00000169231"
PROT_LEN = 956          # THBS3 canonical protein (ENSP00000357362), residues
CANON_TX = "ENST00000368378"  # THBS3 canonical transcript (Ensembl), on which the protein residues are numbered
Z975 = stats.norm.isf(0.025)
GB_SIG = 6.7e-7         # Genebass exome-wide burden threshold (Karczewski et al. 2022)


def aid(code, sex):
    """Genebass analysis id of a custom continuous trait: code like 'BFPadjBMI', sex in both/female/male."""
    if sex == "both":
        return f"continuous-{code}_custom-both_sexes--custom"
    return f"continuous-{code}_{sex}_custom-{sex}s--custom"


# Variant-level allelic series: trait analysis ids
VA_TRAITS = {
    "BFPadjBMI_both": aid("BFPadjBMI", "both"),
    "BFPadjBMI_female": aid("BFPadjBMI", "female"),
    "FFMIadjBMI_female": aid("FFMIadjBMI", "female"),
}
# Gene-level traits compared across height genes (pLoF burden, all genes)
MANHATTAN = {
    "height": aid("height", "both"),
    "FFMIadjBMI_F": aid("FFMIadjBMI", "female"),
    "FFMIadjBMI": aid("FFMIadjBMI", "both"),
    "BFPadjBMI": aid("BFPadjBMI", "both"),
    "BFPadjBMI_F": aid("BFPadjBMI", "female"),
}


def load_json(path):
    d = json.load(open(path))
    if not d:
        raise RuntimeError(f"empty JSON in {path}")
    return d


def signed_z(beta, p):
    """Signed z from a two-sided P and the sign of beta."""
    return np.sign(beta) * stats.norm.isf(np.clip(np.asarray(p, dtype=float), 1e-300, 1) / 2)


def phenotypes():
    ph = pd.DataFrame(load_json(GB / "phenotypes.json"))
    return ph


def phewas(burden_set):
    """Genebass gene PheWAS of THBS3 for one burden set, with analysis ids, descriptions and n."""
    tag = burden_set.replace("|", "_")
    j = load_json(GB / f"phewas_{GENE}_{tag}.json")
    pw = pd.DataFrame(j["phewas"])
    if pw.empty:
        raise RuntimeError(f"empty PheWAS for {burden_set}")
    pw["analysis_id"] = (pw.trait_type + "-" + pw.phenocode + "-" + pw.pheno_sex + "-" + pw.coding.fillna("") + "-"
                         + pw.modifier.fillna(""))
    ph = phenotypes()
    pw = pw.merge(ph[["analysis_id", "description", "n_cases", "n_controls"]], on="analysis_id", how="left")
    pw["z"] = signed_z(pw.BETA_Burden.astype(float), pw.Pvalue_Burden.astype(float))
    pw["se"] = np.abs(pw.BETA_Burden) / np.abs(pw.z).replace(0, np.nan)
    return pw


def protein_pos(hgvsp, hgvsc):
    """Approximate residue of a pLoF variant: from p. notation, else from the c. position of a splice variant."""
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
    w = 1 / se ** 2
    b = (w * beta).sum() / w.sum()
    return b, np.sqrt(1 / w.sum())
