"""Collect every number shown on the page into numbers.json (display values computed here, from results/ only)."""
import csv
import json
import sys
from collections import Counter
from pathlib import Path

import pandas as pd
from scipy.stats import fisher_exact

HERE = Path(__file__).resolve().parent

RES = HERE / "results"
LOST = ["L", "UL"]
ALKAL1 = "ENSG00000196711"

t = pd.read_csv(RES / "toga_assemblies.tsv", sep="\t", keep_default_na=False)
hq = t[t.hq == 1]
bats, others = hq[hq.bat == 1], hq[hq.bat == 0]
rank = pd.read_csv(RES / "bat_rank.tsv", sep="\t")
les = pd.read_csv(RES / "bat_alkal1_lesions.tsv", sep="\t")
shared = pd.read_csv(RES / "bat_alkal1_shared.tsv", sep="\t", keep_default_na=False)
slot = pd.read_csv(RES / "slot_by_genome.tsv", sep="\t", keep_default_na=False)
best = pd.read_csv(RES / "miniprot_best_hits.tsv", sep="\t")
tbn = pd.read_csv(RES / "slot_tblastn.tsv", sep="\t", keep_default_na=False).set_index("genome")


def pct(x, d=1):
    return round(100 * x, d)


def counts(s):
    return dict(sorted(Counter(s).items()))


n = {}
# --- TOGA, high-quality placental set
n["toga_assemblies"] = len(t)
n["toga_bat_assemblies"] = int((t.order == "Chiroptera").sum())   # assemblies whose mutation tables are read
n["hq_species"] = len(hq)
n["hq_bats"] = len(bats)
n["hq_others"] = len(others)
n["hq_bat_families"] = int(bats.family.nunique())
for g in ["ALKAL1", "ALKAL2", "ALK", "LTK", "ST18", "RB1CC1"]:
    n[f"hq_bats_{g}"] = counts(bats[g])
    n[f"hq_bats_{g}_lost"] = int(bats[g].isin(LOST).sum())
    n[f"hq_bats_{g}_intact"] = int((bats[g] == "I").sum())
fam = bats.groupby("family").ALKAL1.apply(lambda s: s.isin(LOST).all())
n["hq_bat_families_all_lost"] = int(fam.sum())
n["hq_others_ALKAL1"] = counts(others.ALKAL1)
n["hq_others_ALKAL1_lost"] = int(others.ALKAL1.isin(LOST).sum())
n["hq_others_ALKAL1_L"] = int((others.ALKAL1 == "L").sum())
n["hq_others_ALKAL1_lost_pct"] = pct(n["hq_others_ALKAL1_lost"] / len(others))
n["hq_others_ALKAL1_lost_species"] = sorted(others[others.ALKAL1.isin(LOST)].species)
tab = [[n["hq_bats_ALKAL1_lost"], len(bats) - n["hq_bats_ALKAL1_lost"]],
       [n["hq_others_ALKAL1_lost"], len(others) - n["hq_others_ALKAL1_lost"]]]
n["fisher_table"] = tab
n["fisher_p"] = float(f"{fisher_exact(tab)[1]:.2g}")
# --- genome-wide ranking (bat lost share minus other lost share)
r = rank.set_index("gene").loc[ALKAL1]
n["rank_genes"] = len(rank)
n["rank_alkal1"] = int(r["rank"])
n["rank_alkal1_bat_lost_share"] = round(float(r.bat_lost_share), 4)
n["rank_alkal1_other_lost_share"] = round(float(r.other_lost_share), 4)
n["rank_alkal1_difference"] = round(float(r.difference), 3)
n["rank_second_difference"] = round(float(rank.difference.iloc[1]), 3)
n["rank_second_gene"] = rank.gene.iloc[1]
n["genes_bat_ge97_other_le2"] = int(((rank.bat_lost_share >= 0.97) & (rank.other_lost_share <= 0.02)).sum())
n["genes_bat_ge80_other_le2"] = int(((rank.bat_lost_share >= 0.80) & (rank.other_lost_share <= 0.02)).sum())
n["genes_bat_all_lost"] = int((rank.bat_lost_share == 1).sum())
n["genes_bat_all_lost_other_le2"] = int(((rank.bat_lost_share == 1) & (rank.other_lost_share <= 0.02)).sum())
n["genes_bat_all_lost_other_gt2"] = n["genes_bat_all_lost"] - n["genes_bat_all_lost_other_le2"]
n["genes_bat_ge80_other_le2_list"] = sorted(rank[(rank.bat_lost_share >= 0.80) & (rank.other_lost_share <= 0.02)].gene)
# --- LTK and ALKAL1 by order (the receptor ALKAL1 prefers is lost in several orders that keep ALKAL1)
by_order = {}
for o, g in hq.groupby("order"):
    by_order[o] = {"n": len(g), "LTK_lost": int(g.LTK.isin(LOST).sum()), "ALKAL1_lost": int(g.ALKAL1.isin(LOST).sum()),
                   "ALKAL1_intact": int((g.ALKAL1 == "I").sum()), "ALK_intact": int((g.ALK == "I").sum())}
n["hq_by_order"] = by_order
ltk_orders = [o for o, v in by_order.items() if o != "Chiroptera" and v["n"] >= 2 and v["LTK_lost"] == v["n"]]
n["ltk_all_lost_orders"] = sorted(ltk_orders)
ltk_lost_nonbat = others[others.LTK.isin(LOST)]
n["nonbat_ltk_lost"] = len(ltk_lost_nonbat)
n["nonbat_ltk_lost_alkal1_intact"] = int((ltk_lost_nonbat.ALKAL1 == "I").sum())
n["nonbat_ltk_lost_alkal1_intact_pct"] = pct(n["nonbat_ltk_lost_alkal1_intact"] / len(ltk_lost_nonbat))
n["nonbat_ltk_lost_alkal1_lost"] = int(ltk_lost_nonbat.ALKAL1.isin(LOST).sum())
n["nonbat_alkal1_lost_all_lack_ltk"] = int(n["nonbat_ltk_lost_alkal1_lost"] == n["hq_others_ALKAL1_lost"])
n["ltk_all_lost_n_orders"] = len(ltk_orders)
n["ltk_all_lost_species"] = sum(by_order[o]["n"] for o in ltk_orders)
# --- TOGA lesions in the 34 bats (canonical transcript)
n["lesion_bats"] = len(les)
s96 = les[les.stop96 == 1]
n["stop96_bats"] = len(s96)
n["stop96_families"] = sorted(s96.family.unique())
n["stop96_n_families"] = len(n["stop96_families"])
n["stop96_suborders"] = sorted(s96.suborder.unique())
dele = les[les.all_deleted == 1]
n["deleted_bats"] = len(dele)
n["deleted_families"] = sorted(dele.family.unique())
n["deleted_n_families"] = len(n["deleted_families"])
n["deleted_by_family"] = {f: int(g.all_deleted.sum()) for f, g in les.groupby("family") if g.all_deleted.sum()}
n["deleted_suborders"] = sorted(dele.suborder.unique())
n["stop96_or_deleted_bats"] = int(((les.stop96 == 1) | (les.all_deleted == 1)).sum())
n["no_unmasked_bats"] = sorted(les[les.n_unmasked == 0].species)
n["no_unmasked_n"] = len(n["no_unmasked_bats"])
n["no_unmasked_deleted_n"] = int(((les.n_unmasked == 0) & (les.all_deleted == 1)).sum())
n["bat_suborders"] = counts(les.suborder)
top = shared.iloc[0]
n["shared_lesions_2plus_families"] = int((shared.n_families >= 2).sum())
# --- raw genomes (miniprot in the slot, plus tblastn of the slot)
# combined call for gap-free slots: intact (miniprot alignment covering >= 90% with no frameshift or stop); remnant
# (any ALKAL1 sequence otherwise, from miniprot or tblastn); none (neither finds ALKAL1 sequence in the slot)


def combined(x):
    if x.evaluable != 1:
        return "not evaluable"
    if x.call == "intact":
        return "intact"
    if x.call == "remnant" or int(tbn.loc[x.genome, "n_hsp"]) > 0:
        return "remnant"
    return "none"


slot["final"] = slot.apply(combined, axis=1)
slot.to_csv(RES / "slot_calls.tsv", sep="\t", index=False)
bs = slot[slot.group == "bat"]
ctl = slot[slot.group == "control"]
ev = bs[bs.evaluable == 1]
n["raw_genomes"] = len(slot)
n["raw_bat_genomes"] = len(bs)
n["raw_bat_families"] = int(bs.family.nunique())
n["raw_bat_evaluable"] = len(ev)
n["raw_bat_evaluable_families"] = int(ev.family.nunique())
n["raw_bat_calls"] = counts(ev.final)
for c in ["none", "remnant", "intact"]:
    g = ev[ev.final == c]
    n[f"raw_bat_{c}"] = len(g)
    n[f"raw_bat_{c}_genomes"] = sorted(g.genome)
    n[f"raw_bat_{c}_families"] = sorted(g.family.unique())
    n[f"raw_bat_{c}_n_families"] = int(g.family.nunique())
n["raw_bat_not_evaluable"] = {x.genome: x.note for _, x in bs[bs.evaluable == 0].iterrows()}
n["raw_control_calls"] = {g: c for g, c in zip(ctl.genome, ctl.final)}
per = {}
for _, x in slot.iterrows():
    t_ = tbn.loc[x.genome] if x.genome in tbn.index else None
    per[x.genome] = {"group": x.group, "family": x.family, "final": x.final, "miniprot_call": x.call,
                     "slot_kb": (round(float(x.slot_kb), 1) if x.slot_kb != "" else None),
                     "miniprot_in_slot": x.alkal1_in_slot, "note": x.note,
                     "tblastn_hsps": int(t_.n_hsp) if t_ is not None else None,
                     "tblastn_coverage_pct": round(100 * float(t_.coverage)) if t_ is not None else None,
                     "tblastn_exons": t_.exons_hit if t_ is not None else None,
                     "tblastn_stops_at": t_.stops_at_residue if t_ is not None else None}
n["raw_by_genome"] = per
rem = {}
for _, x in slot[(slot.group == "bat") & (slot.n_alkal1_in_slot.astype(int) > 0)].iterrows():
    f = x.alkal1_in_slot.split()
    rem[x.genome] = {"coverage_pct": round(100 * float(f[1]), 0), "identity_pct": round(100 * float(f[3]), 0),
                     "frameshifts": int(f[5]), "stops": int(f[7])}
n["raw_miniprot_in_slot"] = rem
s96 = [g for g in bs.genome if g in tbn.index and "96" in str(tbn.loc[g, "stops_at_residue"]).split(",")]
n["raw_stop96_genomes"] = sorted(s96)
n["raw_stop96_n"] = len(s96)
n["raw_stop96_families"] = sorted(bs[bs.genome.isin(s96)].family.unique())
# LTK is left out: in genomes that lost LTK, its best miniprot alignment falls on ALK (about 55% identity), so a
# best-hit call for LTK says nothing about LTK itself
for q, name in [("ALKL2", "ALKAL2"), ("ALK", "ALK")]:
    x = best[(best["query"] == q) & (best.genome.isin(bs.genome))]
    ok = x[(x.coverage >= 0.9) & (x.frameshifts == 0) & (x.stops == 0)]
    n[f"raw_bats_{name}_intact"] = len(ok)
    n[f"raw_bats_{name}_not_intact"] = sorted(set(bs.genome) - set(ok.genome))
    n[f"raw_bats_{name}_intact_evaluable"] = int(ok.genome.isin(ev.genome).sum())
x = best[(best["query"] == "ALKL1") & (best.genome.isin(ctl.genome))].set_index("genome")
n["raw_control_alkal1_identity_pct"] = {g: round(100 * float(x.loc[g, "identity"]), 0) for g in ctl.genome}
# --- gnomAD v4.1 (human), reduced by 04b_gnomad.py
g = pd.read_csv(RES / "gnomad_alkal1_constraint.tsv", sep="\t", dtype=str)
if len(g) != 1:
    raise SystemExit(f"expected one ALKAL1 constraint row, found {len(g)}")
g = g.iloc[0]
n["gnomad_transcript"] = g["transcript"]
n["gnomad_lof_obs"] = int(g["lof.obs"])
n["gnomad_lof_exp"] = round(float(g["lof.exp"]), 1)
n["gnomad_lof_oe"] = round(float(g["lof.oe"]), 2)
n["gnomad_loeuf"] = round(float(g["lof.oe_ci.upper"]), 3)
v = list(csv.DictReader(open(RES / "gnomad_alkal1_variants.tsv"), delimiter="\t"))
if not v:
    raise SystemExit("gnomAD variant table lists no variants")


def ac(x, k="ac"):
    return sum(int(x[f"{s}_{k}"]) for s in ("exome", "genome") if x[f"{s}_{k}"] != "")


hc = [x for x in v if x["lof"] == "HC"]
n["gnomad_variants"] = len(v)
n["gnomad_hc_plof_variants"] = len(hc)
n["gnomad_hc_plof_ac"] = sum(ac(x) for x in hc)
n["gnomad_hc_plof_hom"] = sum(ac(x, "hom") for x in hc)
n["gnomad_hc_plof_hom_variants"] = sorted(x["hgvsp"] for x in hc if ac(x, "hom"))
top = sorted(hc, key=lambda x: -ac(x))[0]
n["gnomad_top_plof"] = {"hgvsp": top["hgvsp"], "variant_id": top["variant_id"], "ac": ac(top),
                        "an_exome": int(top["exome_an"]) if top["exome_an"] != "" else None}
r96 = [x for x in hc if x["hgvsp"] == "p.Arg96Ter"]
if len(r96) != 1:
    raise SystemExit(f"expected one p.Arg96Ter row, found {len(r96)}")
n["gnomad_arg96ter_ac"] = ac(r96[0])
n["gnomad_arg96ter_share_of_plof_ac_pct"] = pct(n["gnomad_arg96ter_ac"] / n["gnomad_hc_plof_ac"], 0)

json.dump(n, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
json.dump(n, sys.stdout, indent=1, sort_keys=True)
print()
