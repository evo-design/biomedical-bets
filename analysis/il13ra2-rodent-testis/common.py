"""Shared settings for the il13ra2-rodent-testis analysis: paths, gene identifiers, and small helpers."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "il13ra2-rodent-testis"
IN = DATA / SLUG
AN = REPO / "analysis" / SLUG
RES = AN / "results"
RES.mkdir(parents=True, exist_ok=True)

# Human Ensembl gene IDs (the same stable IDs in GTEx v8 and the Cardoso-Moreira tables). DDX4 marks germ cells.
HUMAN = {"IL13RA2": "ENSG00000123496", "DDX4": "ENSG00000152670"}
RODENT_SYMBOL = {"IL13RA2": "Il13ra2", "DDX4": "Ddx4"}

CM_SPECIES = {"human": "Human", "macaque": "Rhesus", "mouse": "Mouse", "rat": "Rat", "rabbit": "Rabbit",
              "opossum": "Opossum"}
ORTH_FILE = {"mouse": "hs_mmusculus.e75.tsv", "rat": "hs_rnorvegicus.e75.tsv", "macaque": "hs_mmulatta.e75.tsv",
             "rabbit": "hs_ocuniculus.e75.tsv", "opossum": "hs_mdomestica.e75.tsv"}
# Sexually mature stages of the Cardoso-Moreira testis series (opossum: the two oldest sampled stages, in days)
ADULT_TESTIS = {"human": {"youngAdult", "youngMidAge", "olderMidAge", "Senior"},
                "macaque": {"P3285", "P5475", "P8030"},
                "mouse": {"P63"}, "rat": {"P112"}, "rabbit": {"P84", "P186"}}


def prenatal(stage):
    """Cardoso-Moreira stage labels: human prenatal stages end in 'wpc', other species' start with 'e'."""
    return stage.endswith("wpc") or stage.startswith("e")


def log(*a):
    print(*a, flush=True)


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
