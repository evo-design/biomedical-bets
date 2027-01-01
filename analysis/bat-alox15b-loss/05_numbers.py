"""Collect every number shown on the page into numbers.json (display values computed here, from results/)."""
import json
import sys
from collections import Counter
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
LOST = ["L", "UL"]

t = pd.read_csv(RES / "toga_assemblies.tsv", sep="\t", keep_default_na=False)
hq = t[t.hq == 1]
bats, others = hq[hq.bat == 1], hq[hq.bat == 0]
allbats = t[t.bat == 1]
rank = pd.read_csv(RES / "bat_rank.tsv", sep="\t")
les = pd.read_csv(RES / "bat_alox15b_lesions.tsv", sep="\t")
slot = pd.read_csv(RES / "slot_by_genome.tsv", sep="\t", keep_default_na=False)
best = pd.read_csv(RES / "miniprot_best_hits.tsv", sep="\t")


def pct(x, d=1):
    return round(100 * x, d)


n = {}
# --- TOGA, high-quality placental set
n["toga_assemblies"] = len(t)
n["hq_species"] = len(hq)
n["hq_bats"] = len(bats)
n["hq_others"] = len(others)
n["hq_bat_families"] = bats.family.nunique()
c = Counter(bats.ALOX15B)
n["hq_bats_alox15b"] = dict(sorted(c.items()))
n["hq_bats_lost"] = int(bats.ALOX15B.isin(LOST).sum())
n["hq_bats_lost_pct"] = pct(n["hq_bats_lost"] / len(bats))
n["hq_bats_intact"] = int((bats.ALOX15B == "I").sum())
fam = bats.groupby("family").ALOX15B.apply(lambda s: s.isin(LOST).any())
n["hq_bat_families_with_loss"] = int(fam.sum())
n["hq_bat_family_without_loss"] = sorted(fam[~fam].index)
n["hq_others_lost"] = int(others.ALOX15B.isin(LOST).sum())
n["hq_others_lost_pct"] = pct(n["hq_others_lost"] / len(others))
n["hq_others_intact"] = int((others.ALOX15B == "I").sum())
n["hq_others_alox15b"] = dict(sorted(Counter(others.ALOX15B).items()))
lau = others[others.lineage.str.contains("Laurasiatheria")]
n["hq_laurasiatheria_nonbat"] = len(lau)
n["hq_laurasiatheria_nonbat_lost"] = int(lau.ALOX15B.isin(LOST).sum())
n["hq_laurasiatheria_nonbat_lost_pct"] = pct(n["hq_laurasiatheria_nonbat_lost"] / len(lau))
by_order = {}
for o, g in hq.groupby("order"):
    by_order[o] = {"n": len(g), "lost": int(g.ALOX15B.isin(LOST).sum()), "intact": int((g.ALOX15B == "I").sum())}
n["hq_by_order"] = by_order
for gname in ["ALOX15B", "ALOX15", "ALOX12", "ALOX5", "ALOX12B", "ALOXE3", "GUCY2D"]:
    n[f"hq_bats_{gname}_lost"] = int(bats[gname].isin(LOST).sum())
    n[f"hq_bats_{gname}_intact"] = int((bats[gname] == "I").sum())
# --- TOGA, every bat assembly
n["bat_assemblies"] = len(allbats)
n["bat_species"] = allbats.binomial.nunique()   # species = binomial (01_toga.py)
n["bat_families"] = allbats.family.nunique()
n["bat_assemblies_alox15b"] = dict(sorted(Counter(allbats.ALOX15B).items()))
n["bat_assemblies_intact"] = int((allbats.ALOX15B == "I").sum())
n["bat_assemblies_lost"] = int(allbats.ALOX15B.isin(LOST).sum())
# --- genome-wide ranking
r = rank.set_index("gene").loc["ENSG00000179593"]
n["rank_genes"] = len(rank)
n["rank_alox15b"] = int(r["rank"])
n["rank_alox15b_bat_lost_share"] = round(float(r.bat_lost_share), 4)
n["rank_alox15b_other_lost_share"] = round(float(r.other_lost_share), 4)
n["rank_genes_bat_ge90_other_le20"] = int(((rank.bat_lost_share >= 0.9) & (rank.other_lost_share <= 0.2)).sum())
# --- gibbons and great apes (all assemblies)
gib = t[t.dir.str.match(r"^(Hoolock|Hylobates|Nomascus|Symphalangus)_")]
n["gibbon_assemblies"] = len(gib)
n["gibbon_species"] = gib.binomial.nunique()
n["gibbon_genera"] = gib.dir.str.split("_").str[0].nunique()
n["gibbon_alox15b_lost"] = int(gib.ALOX15B.isin(LOST).sum())
n["gibbon_alox15b_L"] = int((gib.ALOX15B == "L").sum())
apes = hq[hq.dir.str.match(r"^(Pan|Gorilla|Pongo)_")]
n["great_ape_hq"] = len(apes)
n["great_ape_hq_intact"] = int((apes.ALOX15B == "I").sum())
bonobo = t[t.binomial == "Pan paniscus"]
n["bonobo_assemblies"] = len(bonobo)
n["bonobo_assemblies_intact"] = int((bonobo.ALOX15B == "I").sum())
n["bonobo_hq_call"] = apes[apes.binomial == "Pan paniscus"].ALOX15B.tolist()
for o in ["Xenarthra", "Tylopoda"]:
    g = hq[hq.order == o]
    n[f"hq_{o.lower()}"] = len(g)
    n[f"hq_{o.lower()}_lost"] = int(g.ALOX15B.isin(LOST).sum())
# --- TOGA lesions
n["lesion_species"] = len(les)
n["lesion_species_none_listed"] = int((les.n_unmasked_lesions == 0).sum())   # counted as without the exon 10 deletion
n["lesion_species_none_listed_pteropodidae"] = int(((les.n_unmasked_lesions == 0) & (les.family == "Pteropodidae")).sum())
n["exon10_deleted_species"] = int(les.exon10_deleted.sum())
for sub, g in les.groupby("suborder"):
    n[f"exon10_deleted_{sub}"] = int(g.exon10_deleted.sum())
    n[f"species_{sub}"] = len(g)
n["exon10_deleted_families"] = sorted(les[les.exon10_deleted == 1].family.unique())
n["exon10_deleted_n_families"] = len(n["exon10_deleted_families"])
n["exon10_deleted_by_family"] = {f: int(g.exon10_deleted.sum()) for f, g in les.groupby("family")}
n["exon10_deleted_yango_families"] = les[(les.exon10_deleted == 1) & (les.suborder == "Yangochiroptera")].family.nunique()
pter = les[les.family == "Pteropodidae"]
n["pteropodidae_species"] = len(pter)
n["pteropodidae_exon10_deleted"] = int(pter.exon10_deleted.sum())
# --- raw genomes
bs = slot[slot.group == "bat"]
ctl = slot[slot.group == "control"]
ev = bs[bs.evaluable == 1]
n["raw_bat_genomes"] = len(bs)
n["raw_bat_families"] = bs.family.nunique()
n["raw_bat_evaluable"] = len(ev)
n["raw_bat_evaluable_families"] = ev.family.nunique()
n["raw_bat_calls"] = dict(sorted(Counter(ev.call).items()))
n["raw_bat_empty"] = int((ev.call == "empty").sum())
n["raw_bat_remnant"] = int((ev.call == "remnant").sum())
n["raw_bat_intact"] = int((ev.call == "intact").sum())
n["raw_bat_not_evaluable"] = sorted(bs[bs.evaluable == 0].genome)
n["raw_bat_slot_kb_min"] = round(float(ev.slot_kb.astype(float).min()), 1)
n["raw_bat_slot_kb_max"] = round(float(ev.slot_kb.astype(float).max()), 1)
# overlap of the raw-genome bats with the bat species that have TOGA calls; matched on the TOGA binomial or on the
# genus_species of the TOGA folder name (the folder Megaderma_lyra holds the species listed as Lyroderma lyra)
toga_names = set(allbats.binomial) | set(allbats.dir.str.split("__").str[0].str.replace("_", " "))
in_toga = bs.genome.str.replace("_", " ").isin(toga_names)
n["raw_bats_in_toga"] = int(in_toga.sum())
n["raw_bats_in_toga_evaluable"] = int((in_toga & (bs.evaluable == 1)).sum())
n["raw_bats_not_in_toga"] = sorted(bs[~in_toga].genome)
n["bat_species_toga_only"] = int(allbats.binomial.nunique() - in_toga.sum())
n["raw_control_calls"] = {g: c for g, c in zip(ctl.genome, ctl.call)}
n["raw_control_slot_kb_min"] = round(float(ctl.slot_kb.astype(float).min()), 1)
n["raw_control_slot_kb_max"] = round(float(ctl.slot_kb.astype(float).max()), 1)
per = {}
for _, x in slot.iterrows():
    per[x.genome] = {"group": x.group, "family": x.family, "evaluable": int(x.evaluable), "call": x.call,
                     "slot_kb": (round(float(x.slot_kb), 1) if x.slot_kb != "" else None),
                     "alox15b_in_slot": x.alox15b_in_slot, "best_alox15b_at": x.best_alox15b_at, "note": x.note}
n["raw_by_genome"] = per
# ALOX15B-like sequence inside the slot (remnants, and the gapped Pteropus slot)
rem = {}
for _, x in slot[(slot.group == "bat") & (slot.n_alox15b_in_slot.astype(int) > 0)].iterrows():
    f = x.alox15b_in_slot.split()
    rem[x.genome] = {"coverage_pct": round(100 * float(f[1]), 1), "identity_pct": round(100 * float(f[3]), 0),
                     "frameshifts": int(f[5]), "stops": int(f[7]), "slot_gap_bases": int(x.slot_N)}
n["raw_alox15b_in_slot"] = rem
n["raw_gap_bases"] = {x.genome: int(x.slot_N) for _, x in slot.iterrows() if x.slot_N not in ("", "0", 0)}
b15 = best[(best["query"] == "LX15B")].set_index("genome")
ctl_id = {g: round(100 * float(b15.loc[g, "identity"]), 0) for g in ctl.genome}
n["raw_control_alox15b_identity_pct"] = ctl_id
n["raw_bats_best_alox15b_at_aloxe3"] = int((bs.best_alox15b_at == "ALOXE3").sum())
bb = b15.loc[bs.genome]
n["raw_bats_best_alox15b_identity_min_pct"] = round(100 * float(bb.identity.min()), 0)
n["raw_bats_best_alox15b_identity_max_pct"] = round(100 * float(bb.identity.max()), 0)
# ALOX12B: the flank alignment chosen in 04_slot.py (at a locus ALOX12B owns); ALOXE3: the best genome-wide alignment
a12 = bs[bs.alox12b_state == "intact"]
n["raw_bats_ALOX12B_intact"] = len(a12)
a12_id = a12.alox12b.str.split().str[3].astype(float)
n["raw_bats_ALOX12B_identity_min_pct"] = round(100 * float(a12_id.min()), 0) if len(a12) else None
n["raw_bats_ALOX12B_identity_max_pct"] = round(100 * float(a12_id.max()), 0) if len(a12) else None
n["raw_bats_ALOX12B_split"] = sorted(bs[bs.alox12b_state == "split"].genome)
n["raw_bats_ALOX12B_other"] = sorted(bs[~bs.alox12b_state.isin(["intact", "split"])].genome)
for q, name in [("LOXE3", "ALOXE3")]:
    x = best[(best["query"] == q) & (best.genome.isin(bs.genome))]
    ok = x[(x.coverage >= 0.9) & (x.frameshifts == 0) & (x.stops == 0)]
    n[f"raw_bats_{name}_intact"] = len(ok)
    n[f"raw_bats_{name}_identity_min_pct"] = round(100 * float(ok.identity.min()), 0) if len(ok) else None
    n[f"raw_bats_{name}_identity_max_pct"] = round(100 * float(ok.identity.max()), 0) if len(ok) else None

json.dump(n, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
json.dump(n, sys.stdout, indent=1, sort_keys=True)
print()
