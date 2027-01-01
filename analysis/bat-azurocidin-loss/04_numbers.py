"""Collect every number shown on the bat-azurocidin-loss page into numbers.json.

Reads results/toga_assemblies.tsv and results/bat_rank.tsv (01_toga.py) and results/azu1_by_genome.tsv (03_locus.py).
"""
import json
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from tree import TREE, loss_branches, tips  # noqa: E402

RES = HERE / "results"
LOST = ("L", "UL")
n = {}

# TOGA
t = pd.read_csv(RES / "toga_assemblies.tsv", sep="\t", keep_default_na=False)
n["toga_assemblies"] = len(t)
bat_all = t[t.bat == 1]
n["bat_assemblies"] = len(bat_all)
n["bat_assemblies_azu1_intact"] = int((bat_all.AZU1 == "I").sum())
n["bat_assemblies_azu1_intact_species"] = sorted(bat_all[bat_all.AZU1 == "I"].species.unique())
hq = t[t.hq == 1]
bats, others = hq[hq.bat == 1], hq[hq.bat == 0]
n["hq_species"], n["hq_bats"], n["hq_others"] = len(hq), len(bats), len(others)
n["hq_bat_families"] = bats.family.nunique()
for g in ("AZU1", "PRTN3", "ELANE", "CFD", "PLPPR3"):
    n[f"hq_bats_{g}"] = bats[g].value_counts().to_dict()
    n[f"hq_bats_{g}_intact"] = int((bats[g] == "I").sum())
    n[f"hq_bats_{g}_lost"] = int(bats[g].isin(LOST).sum())
n["hq_bats_azu1_intact_species"] = sorted(bats[bats.AZU1 == "I"].species)
n["hq_others_azu1"] = others.AZU1.value_counts().to_dict()
n["hq_others_azu1_lost"] = int(others.AZU1.isin(LOST).sum())
n["hq_others_azu1_lost_pct"] = round(100 * n["hq_others_azu1_lost"] / len(others), 1)
lau = others[others.lineage.str.contains("Laurasiatheria")]
n["hq_laurasiatheria_nonbat"] = len(lau)
n["hq_laurasiatheria_nonbat_azu1_lost"] = int(lau.AZU1.isin(LOST).sum())
n["hq_laurasiatheria_nonbat_azu1_lost_pct"] = round(100 * n["hq_laurasiatheria_nonbat_azu1_lost"] / len(lau), 1)
CLADES = ["Rodentia", "Carnivora", "Lagomorpha", "Pholidota", "Eulipotyphla", "Primates", "Ruminantia",
          "Whippomorpha", "Perissodactyla", "Tylopoda", "Suina", "Afrotheria", "Xenarthra"]
n["hq_by_order"] = {}
for c in CLADES:
    s = others[others.order == c]
    n["hq_by_order"][c] = {"n": len(s), "lost": int(s.AZU1.isin(LOST).sum()), "intact": int((s.AZU1 == "I").sum())}
for sp, key in (("Canis lupus familiaris", "dog"), ("Felis catus", "cat")):
    s = hq[hq.species == sp]
    n[f"toga_{key}_azu1"] = s.AZU1.iloc[0] if len(s) else "absent from set"
dog_all = t[t.species == "Canis lupus familiaris"]
n["toga_dog_assemblies"] = len(dog_all)
n["toga_dog_assemblies_lost"] = int(dog_all.AZU1.isin(LOST).sum())
n["toga_dog_assemblies_prtn3_lost"] = int(dog_all.PRTN3.isin(LOST).sum())

r = pd.read_csv(RES / "bat_rank.tsv", sep="\t")
row = r[r.gene == "ENSG00000172232"].iloc[0]
n["rank_genes"] = len(r)
n["rank_azu1"] = int(row["rank"])
n["rank_azu1_bat_lost_share"] = round(float(row.bat_lost_share), 4)
n["rank_azu1_other_lost_share"] = round(float(row.other_lost_share), 4)
n["genes_bat_share_ge_azu1"] = int((r.bat_lost_share >= row.bat_lost_share - 1e-9).sum())

# raw genomes
g = pd.read_csv(RES / "azu1_by_genome.tsv", sep="\t", keep_default_na=False)
gb, gc = g[g.group == "bat"], g[g.group == "control"]
n["raw_bat_genomes"] = len(gb)
n["raw_bat_families"] = gb.family.nunique()
n["raw_bat_intact"] = int(gb.azu1_intact_anywhere.sum())
n["raw_bat_intact_species"] = sorted(gb[gb.azu1_intact_anywhere == 1].genome)
n["raw_bat_not_intact"] = int((gb.azu1_intact_anywhere == 0).sum())
n["raw_bat_evaluable"] = int(gb.evaluable.sum())
n["raw_bat_calls"] = gb[gb.evaluable == 1].call.value_counts().to_dict()
n["raw_bat_not_evaluable"] = sorted(gb[gb.evaluable == 0].genome)
n["raw_bat_slot_gap_bases"] = {x.genome: int(x.slot_N) for x in gb.itertuples() if x.evaluable and int(x.slot_N) > 0}
n["raw_control_intact"] = sorted(gc[gc.azu1_intact_anywhere == 1].genome)
n["raw_control_not_intact"] = sorted(gc[gc.azu1_intact_anywhere == 0].genome)
n["raw_by_genome"] = {x.genome: {"family": x.family, "group": x.group, "call": x.call, "evaluable": int(x.evaluable),
                                 "intact_anywhere": int(x.azu1_intact_anywhere), "slot_kb": x.slot_kb,
                                 "slot_gap_bases": x.slot_N, "azu1_codons": int(x.azu1_codons),
                                 "azu1_hsp_identity": x.azu1_hsp_identity, "azu1_in_slot": x.azu1_in_slot,
                                 "azu1_best": x.azu1_best, "elane": x.elane, "prtn3": x.prtn3, "note": x.note}
                      for x in g.itertuples()}


def parse(d):
    f = d.split()
    return {"coverage_pct": round(100 * float(f[1])), "identity_pct": round(100 * float(f[3])),
            "frameshifts": int(f[5]), "stops": int(f[7])} if d else None


n["raw_azu1_alignment"] = {x.genome: parse(x.azu1_in_slot or x.azu1_best) for x in g.itertuples()
                           if (x.azu1_in_slot or x.azu1_best)}
n["raw_bats_elane_found"] = int((gb.elane != "").sum())
n["raw_bats_prtn3_found"] = int((gb.prtn3 != "").sum())
n["raw_bats_elane_intact"] = int(sum(1 for d in gb.elane if d and parse(d)["frameshifts"] == 0 and parse(d)["stops"] == 0
                                     and parse(d)["coverage_pct"] >= 90))
n["raw_bats_prtn3_intact"] = int(sum(1 for d in gb.prtn3 if d and parse(d)["frameshifts"] == 0 and parse(d)["stops"] == 0
                                     and parse(d)["coverage_pct"] >= 90))
by_call = {}
for x in gb[gb.evaluable == 1].itertuples():
    by_call.setdefault(x.call, []).append(x.genome)
n["raw_bat_genomes_by_call"] = {k: sorted(v) for k, v in by_call.items()}

fam = dict(zip(gb.genome, gb.family))
YANGO = {"Emballonuridae", "Noctilionidae", "Mormoopidae", "Phyllostomidae", "Molossidae", "Miniopteridae",
         "Vespertilionidae"}
fb = gb[gb.family == "Pteropodidae"]
ob = gb[(gb.family != "Pteropodidae") & (gb.evaluable == 1)]
n["slot_kb_fruit_bats_min"], n["slot_kb_fruit_bats_max"] = float(fb.slot_kb.astype(float).min()), float(fb.slot_kb.astype(float).max())
n["slot_kb_other_bats_min"], n["slot_kb_other_bats_max"] = float(ob.slot_kb.astype(float).min()), float(ob.slot_kb.astype(float).max())
n["fruit_bat_genomes"] = len(fb)
n["fruit_bat_azu1_codons_max"] = int(fb.azu1_codons.max())
ya = gb[gb.family.isin(YANGO)]
n["yango_genomes"] = len(ya)
n["yango_families"] = ya.family.nunique()
n["yango_calls"] = ya.call.value_counts().to_dict()
n["yango_codons_min"], n["yango_codons_max"] = int(ya.azu1_codons.min()), int(ya.azu1_codons.max())
n["yango_hsp_identity_min"] = float(pd.to_numeric(ya.azu1_hsp_identity).min())
n["yango_hsp_identity_max"] = float(pd.to_numeric(ya.azu1_hsp_identity).max())
dis = gb[gb.call == "disrupted"]
n["disrupted_genomes"] = len(dis)
n["disrupted_families"] = sorted(dis.family.unique())
for x in gc.itertuples():
    n[f"control_slot_kb_{x.genome}"] = x.slot_kb
    n[f"control_codons_{x.genome}"] = int(x.azu1_codons)

# losses on the bat tree (no regain), from the genome-wide intact calls
intact = dict(zip(gb.genome, gb.azu1_intact_anywhere))
missing = set(tips(TREE)) ^ set(intact)
if missing:
    raise SystemExit(f"tree tips and bat genomes differ: {sorted(missing)}")
lb = loss_branches(TREE, intact)
n["min_losses"] = len(lb)


def name(x):
    return x if isinstance(x, str) else (x[0] or "+".join(name(c) for c in x[1]))


n["loss_branches"] = [name(x) for x in lb]

json.dump(n, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True, default=str)
print(json.dumps({k: v for k, v in n.items() if k != "raw_by_genome"}, indent=1, default=str))
