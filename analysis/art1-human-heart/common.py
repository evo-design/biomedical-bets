"""Shared settings for the art1-human-heart analysis: paths, gene identifiers, and small helpers."""
import json
import re
import sys
import tarfile
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "art1-human-heart"
IN = DATA / SLUG
AN = REPO / "analysis" / SLUG
RES = AN / "results"
RES.mkdir(parents=True, exist_ok=True)

HUMAN = {"ART1": "ENSG00000129744", "ART3": "ENSG00000156219", "TNNT2": "ENSG00000118194"}

# Bgee species, in the order used for tables and figures, with a plain label and a group
SPECIES = [
    ("Homo_sapiens", "Human", "Apes"), ("Pan_troglodytes", "Chimpanzee", "Apes"), ("Pan_paniscus", "Bonobo", "Apes"),
    ("Gorilla_gorilla", "Gorilla", "Apes"), ("Macaca_mulatta", "Rhesus macaque", "Monkeys"),
    ("Macaca_fascicularis", "Cynomolgus macaque", "Monkeys"), ("Macaca_nemestrina", "Pig-tailed macaque", "Monkeys"),
    ("Papio_anubis", "Baboon", "Monkeys"), ("Cercocebus_atys", "Sooty mangabey", "Monkeys"),
    ("Chlorocebus_sabaeus", "Green monkey", "Monkeys"), ("Callithrix_jacchus", "Marmoset", "Monkeys"),
    ("Microcebus_murinus", "Mouse lemur", "Monkeys"),
    ("Mus_musculus", "Mouse", "Rodents and rabbit"), ("Rattus_norvegicus", "Rat", "Rodents and rabbit"),
    ("Cavia_porcellus", "Guinea pig", "Rodents and rabbit"), ("Heterocephalus_glaber", "Naked mole-rat", "Rodents and rabbit"),
    ("Oryctolagus_cuniculus", "Rabbit", "Rodents and rabbit"),
    ("Canis_lupus_familiaris", "Dog", "Carnivores and hoofed mammals"), ("Felis_catus", "Cat", "Carnivores and hoofed mammals"),
    ("Equus_caballus", "Horse", "Carnivores and hoofed mammals"), ("Sus_scrofa", "Pig", "Carnivores and hoofed mammals"),
    ("Bos_taurus", "Cow", "Carnivores and hoofed mammals"), ("Ovis_aries", "Sheep", "Carnivores and hoofed mammals"),
    ("Capra_hircus", "Goat", "Carnivores and hoofed mammals"), ("Manis_javanica", "Pangolin", "Carnivores and hoofed mammals"),
    ("Monodelphis_domestica", "Opossum", "Marsupial and monotreme"),
    ("Ornithorhynchus_anatinus", "Platypus", "Marsupial and monotreme"),
]
LABEL = {s: l for s, l, _ in SPECIES}
GROUP = {s: g for s, _, g in SPECIES}

# Anatomical classes in Bgee annotations
HEART = re.compile(r"heart|cardiac|ventric|atri|auricle|myocard", re.I)
NOT_HEART = re.compile(r"valve|artery|aorta|vein|vessel|pericard|ventricular zone|subventricular|paraventricular|nucleus|"
                       r"atrium of|lateral ventricle|fourth ventricle|third ventricle", re.I)
MUSCLE = re.compile(r"skeletal muscle|muscle tissue|gastrocnemius|quadriceps|psoas|biceps|longissimus|semitendinosus|vastus|"
                    r"soleus|tibialis|limb muscle|muscle of|diaphragm|masseter|triceps", re.I)
NOT_MUSCLE = re.compile(r"smooth|cardiac|heart|myometr|stomach|intestin|bladder|esophag|uter|vascular|arrector", re.I)


def tissue_class(name):
    if HEART.search(name) and not NOT_HEART.search(name):
        return "heart"
    if MUSCLE.search(name) and not NOT_MUSCLE.search(name):
        return "skeletal_muscle"
    return ""


def log(*a):
    print(*a, flush=True)


def bgee_libraries(sp):
    """Bgee 16.0 library annotation table of a species."""
    with tarfile.open(IN / "bgee" / f"{sp}_RNA-Seq_experiments_libraries.tar.gz") as t:
        return pd.read_csv(t.extractfile(f"{sp}_RNA-Seq_libraries.tsv"), sep="\t", low_memory=False, dtype=str)


def ortholog_ids():
    """{gene id: (human gene symbol, homology type)} for ART1, ART3, and TNNT2 and their Ensembl orthologs."""
    ids = {v: (k, "human") for k, v in HUMAN.items()}
    for g in HUMAN:
        for h in json.load(open(IN / "ensembl" / f"homology_{g}.json"))["data"][0]["homologies"]:
            ids[h["target"]["id"] if "target" in h else h["id"]] = (g, h["type"])
    return ids
