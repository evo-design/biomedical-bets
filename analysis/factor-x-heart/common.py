"""Shared settings for the factor-x-heart analysis: paths, gene identifiers, and small helpers."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "factor-x-heart"
IN = DATA / SLUG
AN = REPO / "analysis" / SLUG
RES = AN / "results"
RES.mkdir(parents=True, exist_ok=True)

# Human Ensembl gene IDs (GENCODE v26 in GTEx; the same stable IDs in the Cardoso-Moreira tables)
HUMAN = {"F10": "ENSG00000126218", "DCN": "ENSG00000011465", "PDGFRB": "ENSG00000113721", "MYH11": "ENSG00000133392",
         "TNNT2": "ENSG00000118194", "NPPA": "ENSG00000175206", "CDH5": "ENSG00000179776", "PTPRC": "ENSG00000081237",
         "CD68": "ENSG00000129226", "ALB": "ENSG00000163631", "APOA1": "ENSG00000118137", "F2": "ENSG00000180210",
         "HBB": "ENSG00000244734"}
# Markers used for the within-tissue correlation check, grouped by what they report
MARKER_GROUPS = {"Fibroblasts": ["DCN"], "Mural cells": ["PDGFRB", "MYH11"], "Cardiomyocytes": ["TNNT2"],
                 "Endothelium": ["CDH5"], "Leukocytes": ["PTPRC", "CD68"], "Liver": ["ALB", "APOA1", "F2"],
                 "Blood": ["HBB"]}

CM_SPECIES = {"human": "Human", "macaque": "Rhesus", "mouse": "Mouse", "rat": "Rat", "rabbit": "Rabbit",
              "opossum": "Opossum"}
ORTH_FILE = {"mouse": "hs_mmusculus.e75.tsv", "rat": "hs_rnorvegicus.e75.tsv", "macaque": "hs_mmulatta.e75.tsv",
             "rabbit": "hs_ocuniculus.e75.tsv", "opossum": "hs_mdomestica.e75.tsv"}

# GTEx tissue -> Tabula Muris Senis bulk organ, for the organ-breadth comparison
ORGAN_PAIRS = [("Heart - Left Ventricle", "Heart", "Heart (ventricle)"),
               ("Heart - Atrial Appendage", "Heart", "Heart (atrium)"),
               ("Skin - Not Sun Exposed (Suprapubic)", "Skin", "Skin"),
               ("Adipose - Subcutaneous", "SCAT", "Subcutaneous fat"),
               ("Muscle - Skeletal", "Limb_Muscle", "Skeletal muscle"),
               ("Lung", "Lung", "Lung"),
               ("Kidney - Cortex", "Kidney", "Kidney"),
               ("Spleen", "Spleen", "Spleen"),
               ("Brain - Cortex", "Brain", "Brain"),
               ("Small Intestine - Terminal Ileum", "Small_Intestine", "Small intestine"),
               ("Liver", "Liver", "Liver")]


def log(*a):
    print(*a, flush=True)


def fold(a, b):
    """Plain ratio a / b."""
    return float(a) / float(b)


def l2(a, b, pc=1.0):
    """log2((a + pc) / (b + pc))."""
    return float(np.log2((a + pc) / (b + pc)))


def read_orthologs():
    """Strict one-to-one human orthologs (Ensembl 75): {species: {human gene ID: species gene ID}}."""
    out = {}
    for sp, fn in ORTH_FILE.items():
        t = pd.read_csv(IN / "orthologs" / fn, sep="\t", dtype=str)
        t.columns = ["hs", "sym", "orth", "type", "pid"][:len(t.columns)]
        t = t[t["type"] == "ortholog_one2one"].dropna(subset=["orth"]).drop_duplicates(["hs", "orth"])
        t = t[~t.hs.duplicated(keep=False) & ~t.orth.duplicated(keep=False)]
        out[sp] = dict(zip(t.hs, t.orth))
    return out
