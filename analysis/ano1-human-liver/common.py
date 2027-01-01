"""Shared settings for the ano1-human-liver analysis: paths, gene identifiers, developmental stages and helpers."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "ano1-human-liver"
IN = DATA / SLUG
AN = REPO / "analysis" / SLUG
RES = AN / "results"
RES.mkdir(parents=True, exist_ok=True)

# Genes: ANO1 (TMEM16A, the bet); CLCN2 (ClC-2, the other hepatocyte chloride channel; rat has no one-to-one
# ortholog in Ensembl 75 and is left out); ALB (hepatocyte marker).
# Ensembl gene identifiers of the one-to-one orthologs in Ensembl release 75 (the annotation era of the
# developmental series); every identifier is checked to be present in the table it is used with, and
# check_orthologs() checks them against the Ensembl 75 BioMart table downloaded by fetch_data.sh.
GENES = {
    "ANO1": {"human": "ENSG00000131620", "macaque": "ENSMMUG00000019734", "mouse": "ENSMUSG00000031075",
             "rat": "ENSRNOG00000020865", "rabbit": "ENSOCUG00000003227", "opossum": "ENSMODG00000019768"},
    "CLCN2": {"human": "ENSG00000114859", "macaque": "ENSMMUG00000007507", "mouse": "ENSMUSG00000022843",
              "rabbit": "ENSOCUG00000007065", "opossum": "ENSMODG00000002557"},
    "ALB": {"human": "ENSG00000163631", "macaque": "ENSMMUG00000003827", "mouse": "ENSMUSG00000029368",
            "rat": "ENSRNOG00000002911", "rabbit": "ENSOCUG00000016287", "opossum": "ENSMODG00000019164"},
}
SPECIES = ["human", "macaque", "rabbit", "opossum", "rat", "mouse"]

CM_FILES = {"human": "E-MTAB-6814/Human.RPKM.txt", "macaque": "E-MTAB-6813/Rhesus.RPKM.txt",
            "mouse": "E-MTAB-6798/Mouse.RPKM.txt", "rat": "E-MTAB-6811/Rat.RPKM.txt",
            "rabbit": "E-MTAB-6782/Rabbit.RPKM.txt", "opossum": "E-MTAB-6833/Opossum.RPKM.txt"}

# Adult stages per species (the same stages are used for every organ).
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


def check_orthologs():
    """Check GENES against the Ensembl release 75 BioMart one-to-one ortholog table that fetch_data.sh downloads."""
    import csv
    cols = {"macaque": "Macaque", "mouse": "Mouse", "rat": "Rat", "rabbit": "Rabbit", "opossum": "Opossum"}
    with open(IN / "ensembl75" / "orthologs_ANO1_CLCN2_ALB.tsv") as fh:
        rd = csv.reader(fh, delimiter="\t")
        header = next(rd)
        rows = [r for r in rd if r]
    one2one = {}
    for r in rows:
        human, sym = r[0], r[1]
        for i in range(2, len(header), 2):
            sp = [k for k, v in cols.items() if header[i].startswith(v)][0]
            if r[i] and r[i + 1] == "ortholog_one2one":
                one2one.setdefault((sym, sp), set()).add(r[i])
            one2one.setdefault(("human", sym), set()).add(human)
    for g, ids in GENES.items():
        if ids["human"] not in one2one.get(("human", g), set()):
            raise SystemExit(f"{g}: human identifier {ids['human']} not in the Ensembl 75 table")
        for sp in cols:
            have = one2one.get((g, sp), set())
            if sp in ids and have != {ids[sp]}:
                raise SystemExit(f"{g} {sp}: {ids[sp]} is not the one-to-one Ensembl 75 ortholog ({sorted(have)})")
            if sp not in ids and have:
                raise SystemExit(f"{g} {sp}: left out, but Ensembl 75 lists a one-to-one ortholog {sorted(have)}")
    log("gene identifiers match Ensembl 75 one-to-one orthologs")
