"""PMCA4 share in adult heart RNA across mammals (Bgee v16 processed read counts).

Share per library = ATP2B4 reads / (ATP2B4 + ATP2B1 reads), with Ensembl orthologues; where a species has several
ATP2B4 orthologues (rabbit), their reads are summed. Only adult hearts are kept: libraries recorded at an embryonic,
fetal, neonatal, nursing, infant, juvenile, or sexually immature stage, or at an age below adulthood for the species
(ADULT_YEARS), are excluded; stages that do not give an age ("post-juvenile", "fully formed stage", "life cycle") are
kept. The same share on Bgee's TPM values
(length-scaled) is kept as a sensitivity column (share_tpm). Per
species and experiment the median over libraries is taken, and per species the median over experiments.
Writes results/bgee_experiments.tsv, results/bgee_species.tsv, and results/bgee_within_series.tsv.
"""
import re

import pandas as pd

from common import D, RES

COMMON = {"Homo_sapiens": "Human", "Pan_troglodytes": "Chimpanzee", "Gorilla_gorilla": "Gorilla",
          "Macaca_mulatta": "Rhesus macaque", "Macaca_fascicularis": "Cynomolgus macaque",
          "Macaca_nemestrina": "Pig-tailed macaque", "Papio_anubis": "Olive baboon", "Callithrix_jacchus": "Marmoset",
          "Bos_taurus": "Cow", "Equus_caballus": "Horse", "Canis_lupus_familiaris": "Dog", "Sus_scrofa": "Pig",
          "Oryctolagus_cuniculus": "Rabbit", "Cavia_porcellus": "Guinea pig", "Heterocephalus_glaber": "Naked mole-rat",
          "Rattus_norvegicus": "Rat", "Mus_musculus": "Mouse", "Monodelphis_domestica": "Opossum"}
GROUP = {"Human": "human", "Chimpanzee": "primate", "Gorilla": "primate", "Rhesus macaque": "primate",
         "Cynomolgus macaque": "primate", "Pig-tailed macaque": "primate", "Olive baboon": "primate",
         "Marmoset": "primate", "Cow": "large mammal", "Horse": "large mammal", "Dog": "large mammal",
         "Pig": "large mammal", "Rabbit": "rodent or rabbit", "Guinea pig": "rodent or rabbit",
         "Naked mole-rat": "rodent or rabbit", "Rat": "rodent or rabbit", "Mouse": "rodent or rabbit",
         "Opossum": "marsupial"}

d = pd.read_csv(D / "bgee" / "bgee_heart_long.tsv", sep="\t")
d["read_count"] = pd.to_numeric(d["read_count"], errors="coerce")
d["TPM"] = pd.to_numeric(d["TPM"], errors="coerce")
young = re.compile(r"embryo|fetal|foetal|carnegie|theiler|week post-fert|day 2\d and over embryonic|neonate|nursing|"
                   r"newborn|infant|1-day|tail bud|metamorph|(?<!post-)juvenile|sexually immature", re.I)
# age (years) from which a heart counts as adult, for the species whose stages give an age: humans 18; other species
# about the age of sexual maturity
ADULT_YEARS = {"Homo_sapiens": 18, "Pan_troglodytes": 8, "Gorilla_gorilla": 10, "Macaca_mulatta": 3, "Bos_taurus": 1,
               "Sus_scrofa": 0.5, "Monodelphis_domestica": 0.5, "Mus_musculus": 8 / 52, "Rattus_norvegicus": 8 / 52}
UNIT = {"year": 1.0, "month": 1 / 12, "week": 1 / 52}


def before_adult(species, stage):
    if young.search(str(stage)):
        return True
    m = re.match(r"(\d+)-(year|month|week)-old", str(stage))
    if not m:
        return False
    if species not in ADULT_YEARS:
        raise SystemExit(f"no adult age set for {species} (stage {stage})")
    return int(m.group(1)) * UNIT[m.group(2)] < ADULT_YEARS[species]


stages = d[["species", "stage"]].drop_duplicates()
stages["before_adult"] = [before_adult(a, b) for a, b in zip(stages.species, stages.stage)]
print("stages left out:", stages[stages.before_adult][["species", "stage"]].values.tolist())
d = d.merge(stages, on=["species", "stage"], how="left")
d = d[~d["before_adult"]]
w = d.groupby(["species", "experiment", "library", "gene"])["read_count"].sum().unstack("gene").reset_index()
w["share"] = w["ATP2B4"] / (w["ATP2B4"] + w["ATP2B1"])
# sensitivity: the same share on Bgee's TPM values, which are scaled for transcript length (read counts are not)
wt = d.groupby(["species", "experiment", "library", "gene"])["TPM"].sum().unstack("gene").reset_index()
wt["share_tpm"] = wt["ATP2B4"] / (wt["ATP2B4"] + wt["ATP2B1"])
w = w.merge(wt[["species", "experiment", "library", "share_tpm"]], on=["species", "experiment", "library"], how="left")
w["myh7_share"] = w["MYH7"] / (w["MYH7"] + w["MYH6"])
w = w.dropna(subset=["share"])
e = (w.groupby(["species", "experiment"])
     .agg(n_lib=("library", "nunique"), share=("share", "median"), share_tpm=("share_tpm", "median"),
          myh7_share=("myh7_share", "median"),
          ATP2B1_reads=("ATP2B1", "median"), ATP2B4_reads=("ATP2B4", "median")).reset_index())
e["name"] = e["species"].map(COMMON)
e.sort_values(["species", "experiment"]).to_csv(RES / "bgee_experiments.tsv", sep="\t", index=False, float_format="%.6g")
s = (e.groupby(["species", "name"])
     .agg(n_exp=("experiment", "nunique"), n_lib=("n_lib", "sum"), share=("share", "median"),
          share_tpm=("share_tpm", "median"),
          min_exp=("share", "min"), max_exp=("share", "max")).reset_index())
s["group"] = s["name"].map(GROUP)
s = s.sort_values("share", ascending=False)
s.to_csv(RES / "bgee_species.tsv", sep="\t", index=False, float_format="%.6g")
pairs = []
for exp, g in e.groupby("experiment"):
    sp = set(g["species"])
    if {"Homo_sapiens", "Mus_musculus"} <= sp:
        h = g[g.species == "Homo_sapiens"].iloc[0]
        m = g[g.species == "Mus_musculus"].iloc[0]
        pairs.append(dict(experiment=exp, human=h["share"], mouse=m["share"], human_lib=h["n_lib"], mouse_lib=m["n_lib"]))
P = pd.DataFrame(pairs).sort_values("experiment")
P.to_csv(RES / "bgee_within_series.tsv", sep="\t", index=False, float_format="%.6g")
print(s.round(3).to_string(index=False))
print(P.round(3).to_string(index=False))
