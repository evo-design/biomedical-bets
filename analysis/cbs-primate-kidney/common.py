"""Shared settings for the cbs-primate-kidney analysis: paths, gene identifiers, developmental stages and helpers."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "cbs-primate-kidney"
IN = DATA / SLUG
AN = REPO / "analysis" / SLUG
RES = AN / "results"
RES.mkdir(parents=True, exist_ok=True)

# Genes: CBS (the bet), CTH (the other transsulfuration enzyme), ALB (hepatocyte marker), and eight proximal-tubule
# markers (PT) used to ask whether a kidney sample's CBS level simply follows its proximal-tubule content.
# Ensembl gene identifiers of the one-to-one orthologs in Ensembl release 75 (the annotation era of the
# developmental atlas); every identifier is checked to be present in the atlas table it is used with. Opossum ALDOB
# has no one-to-one ortholog and is left out for opossum.
GENES = {
    "CBS": {"human": "ENSG00000160200", "macaque": "ENSMMUG00000009289", "mouse": "ENSMUSG00000024039",
            "rat": "ENSRNOG00000029528", "rabbit": "ENSOCUG00000017653", "opossum": "ENSMODG00000021028"},
    "CTH": {"human": "ENSG00000116761", "macaque": "ENSMMUG00000019326", "mouse": "ENSMUSG00000028179",
            "rat": "ENSRNOG00000010658", "rabbit": "ENSOCUG00000007526", "opossum": "ENSMODG00000000512"},
    "ALB": {"human": "ENSG00000163631", "macaque": "ENSMMUG00000003827", "mouse": "ENSMUSG00000029368",
            "rat": "ENSRNOG00000002911", "rabbit": "ENSOCUG00000016287", "opossum": "ENSMODG00000019164"},
    "LRP2": {"human": "ENSG00000081479", "macaque": "ENSMMUG00000017143", "mouse": "ENSMUSG00000027070",
             "rat": "ENSRNOG00000047711", "rabbit": "ENSOCUG00000011007", "opossum": "ENSMODG00000007996"},
    "SLC34A1": {"human": "ENSG00000131183", "macaque": "ENSMMUG00000019814", "mouse": "ENSMUSG00000021490",
                "rat": "ENSRNOG00000015262", "rabbit": "ENSOCUG00000002783", "opossum": "ENSMODG00000004483"},
    "SLC22A6": {"human": "ENSG00000197901", "macaque": "ENSMMUG00000016227", "mouse": "ENSMUSG00000024650",
                "rat": "ENSRNOG00000018215", "rabbit": "ENSOCUG00000025824", "opossum": "ENSMODG00000008309"},
    "SLC5A2": {"human": "ENSG00000140675", "macaque": "ENSMMUG00000000897", "mouse": "ENSMUSG00000030781",
               "rat": "ENSRNOG00000020039", "rabbit": "ENSOCUG00000021091", "opossum": "ENSMODG00000001258"},
    "HNF4A": {"human": "ENSG00000101076", "macaque": "ENSMMUG00000006464", "mouse": "ENSMUSG00000017950",
              "rat": "ENSRNOG00000008895", "rabbit": "ENSOCUG00000006841", "opossum": "ENSMODG00000016216"},
    "ALDOB": {"human": "ENSG00000136872", "macaque": "ENSMMUG00000023796", "mouse": "ENSMUSG00000028307",
              "rat": "ENSRNOG00000006807", "rabbit": "ENSOCUG00000014944"},
    "GATM": {"human": "ENSG00000171766", "macaque": "ENSMMUG00000005856", "mouse": "ENSMUSG00000027199",
             "rat": "ENSRNOG00000000168", "rabbit": "ENSOCUG00000014352", "opossum": "ENSMODG00000017640"},
    "MIOX": {"human": "ENSG00000100253", "macaque": "ENSMMUG00000009088", "mouse": "ENSMUSG00000022613",
             "rat": "ENSRNOG00000008694", "rabbit": "ENSOCUG00000028220", "opossum": "ENSMODG00000005863"},
}
PT = ["LRP2", "SLC34A1", "SLC22A6", "SLC5A2", "HNF4A", "ALDOB", "GATM", "MIOX"]
PT_MIN = 6          # at least this many proximal-tubule markers must be measured for a PT-scaled value
PSEUDO = 0.1        # added before taking logs of marker levels
SPECIES = ["human", "macaque", "rabbit", "opossum", "rat", "mouse"]

# Developmental atlas files (ArrayExpress E-MTAB-6814 and companions; RPKM tables from the authors' processing)
CM_FILES = {"human": "E-MTAB-6814/Human.RPKM.txt", "macaque": "E-MTAB-6813/Rhesus.RPKM.txt",
            "mouse": "E-MTAB-6798/Mouse.RPKM.txt", "rat": "E-MTAB-6811/Rat.RPKM.txt",
            "rabbit": "E-MTAB-6782/Rabbit.RPKM.txt", "opossum": "E-MTAB-6833/Opossum.RPKM.txt"}

# Adult (or oldest available) stages per species. Human kidney has no sample older than school age in the atlas,
# so the human kidney value uses the toddler and school-age samples; human liver uses teenager to senior.
ADULT = {
    ("human", "Kidney"): ["toddler", "school"],
    ("human", "Liver"): ["teenager", "youngAdult", "youngMidAge", "olderMidAge", "senior"],
    ("macaque", "Kidney"): ["P1095", "P3285", "P5475", "P8030"], ("macaque", "Liver"): ["P1095", "P3285", "P5475", "P8030"],
    ("mouse", "Kidney"): ["P63"], ("mouse", "Liver"): ["P63"],
    ("rat", "Kidney"): ["P42", "P112"], ("rat", "Liver"): ["P42", "P112"],
    ("rabbit", "Kidney"): ["P84", "P186"], ("rabbit", "Liver"): ["P84", "P186"],
    ("opossum", "Kidney"): ["164", "194"], ("opossum", "Liver"): ["164", "194"],
}

# Plotting position of each stage: days after conception (gestation lengths used: human 266, macaque 165,
# rabbit 31, rat 22, mouse 19.5, opossum 13.5 days; postnatal human stages at the middle of their age range).
GESTATION = {"human": 266, "macaque": 165, "rabbit": 31, "rat": 22, "mouse": 19.5, "opossum": 13.5}
HUMAN_POSTNATAL_YEARS = {"newborn": 0, "infant": 0.6, "toddler": 3, "school": 8, "teenager": 16, "youngAdult": 28,
                         "youngMidAge": 40, "olderMidAge": 50, "senior": 60}


def stage_days(species, stage):
    """Days after conception for an atlas stage label."""
    g = GESTATION[species]
    if species == "human":
        if stage.endswith("wpc"):
            return 7.0 * float(stage[:-3])
        return g + 365.25 * HUMAN_POSTNATAL_YEARS[stage]
    if species == "opossum":
        return float(stage)
    if stage.startswith("e"):
        return float(stage[1:])
    if stage.startswith("P"):
        return g + float(stage[1:])
    raise ValueError(f"unknown stage {species} {stage}")


def log(*a):
    print(*a, flush=True)


def pt_scale(values):
    """Geometric mean of the proximal-tubule markers present in a {gene: level} mapping (None if too few)."""
    v = [values[g] for g in PT if g in values and pd.notna(values[g])]
    if len(v) < PT_MIN:
        return None
    return float(np.exp(np.mean(np.log(np.asarray(v) + PSEUDO))))


def check_nonempty(df, what):
    if len(df) == 0:
        raise SystemExit(f"empty result: {what}")
    return df
