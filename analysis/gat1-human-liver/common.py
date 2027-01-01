"""Shared settings for the gat1-human-liver analysis: paths, gene identifiers, developmental stages and helpers."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "gat1-human-liver"
IN = DATA / SLUG
AN = REPO / "analysis" / SLUG
RES = AN / "results"
RES.mkdir(parents=True, exist_ok=True)

# Genes: SLC6A1 (GAT1, the bet); SLC6A13 (GAT2) and SLC6A12 (BGT1), the GABA transporters credited to rodent
# hepatocytes; ALB (hepatocyte marker); SNAP25 (neuronal marker, to check the brain samples).
# Ensembl gene identifiers of the one-to-one orthologs in Ensembl release 75 (the annotation era of the
# developmental series); every identifier is checked to be present in the table it is used with.
GENES = {
    "SLC6A1": {"human": "ENSG00000157103", "macaque": "ENSMMUG00000005917", "mouse": "ENSMUSG00000030310",
               "rat": "ENSRNOG00000006527", "rabbit": "ENSOCUG00000009458", "opossum": "ENSMODG00000005984"},
    "SLC6A13": {"human": "ENSG00000010379", "macaque": "ENSMMUG00000013726", "mouse": "ENSMUSG00000030108",
                "rat": "ENSRNOG00000012876", "rabbit": "ENSOCUG00000000003", "opossum": "ENSMODG00000018384"},
    "SLC6A12": {"human": "ENSG00000111181", "macaque": "ENSMMUG00000022068", "mouse": "ENSMUSG00000030109",
                "rat": "ENSRNOG00000013547", "rabbit": "ENSOCUG00000006745", "opossum": "ENSMODG00000018378"},
    "ALB": {"human": "ENSG00000163631", "macaque": "ENSMMUG00000003827", "mouse": "ENSMUSG00000029368",
            "rat": "ENSRNOG00000002911", "rabbit": "ENSOCUG00000016287", "opossum": "ENSMODG00000019164"},
    "SNAP25": {"human": "ENSG00000132639", "macaque": "ENSMMUG00000011064", "mouse": "ENSMUSG00000027273",
               "rat": "ENSRNOG00000006037", "rabbit": "ENSOCUG00000016119", "opossum": "ENSMODG00000004799"},
}
SPECIES = ["human", "macaque", "rabbit", "opossum", "rat", "mouse"]

CM_FILES = {"human": "E-MTAB-6814/Human.RPKM.txt", "macaque": "E-MTAB-6813/Rhesus.RPKM.txt",
            "mouse": "E-MTAB-6798/Mouse.RPKM.txt", "rat": "E-MTAB-6811/Rat.RPKM.txt",
            "rabbit": "E-MTAB-6782/Rabbit.RPKM.txt", "opossum": "E-MTAB-6833/Opossum.RPKM.txt"}

# Adult stages per species (the same stages are used for liver and brain).
ADULT = {"human": ["teenager", "youngAdult", "youngMidAge", "olderMidAge", "senior"],
         "macaque": ["P1095", "P3285", "P5475", "P8030"], "mouse": ["P63"], "rat": ["P42", "P112"],
         "rabbit": ["P84", "P186"], "opossum": ["164", "194"]}

# Plotting position of each stage: days after conception (gestation lengths used: human 266, macaque 165,
# rabbit 31, rat 22, mouse 19.5, opossum 13.5 days; postnatal human stages at the middle of their age range).
GESTATION = {"human": 266, "macaque": 165, "rabbit": 31, "rat": 22, "mouse": 19.5, "opossum": 13.5}
HUMAN_POSTNATAL_YEARS = {"newborn": 0, "infant": 0.6, "toddler": 3, "school": 8, "teenager": 16, "youngAdult": 28,
                         "youngMidAge": 40, "olderMidAge": 50, "senior": 60}


def stage_days(species, stage):
    """Days after conception for a developmental-series stage label."""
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


def check_nonempty(x, what):
    if len(x) == 0:
        raise SystemExit(f"empty result: {what}")
    return x
