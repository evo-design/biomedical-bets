"""Collect every value quoted on the page into numbers.json. Reads only results/."""
import csv
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
RES = HERE / "results"


def rd(name):
    return list(csv.DictReader(open(RES / name), delimiter="\t"))


N = {}
# TOGA calls per clade
cl = {}
for r in rd("toga_htra4_clades.tsv"):
    d = {k: int(r[k]) for k in ("n", "L", "UL", "I", "PI", "M", "PM", "PG", "absent")}
    d["L_UL"] = d["L"] + d["UL"]
    cl.setdefault(r["unit"], {})[r["clade"]] = d
bg_groups = ["Hippopotamidae", "Other Afrotheria", "Other Carnivora", "Other great apes", "Other placentals"]
bg = {k: sum(cl["species"][g][k] for g in bg_groups) for k in ("n", "L", "UL", "L_UL", "I")}
bg["frac_L"] = round(bg["L"] / bg["n"], 4)
bg["frac_L_UL"] = round(bg["L_UL"] / bg["n"], 4)
N["toga"] = {"species": cl["species"], "assemblies": cl["assembly"], "background_species": bg,
             "n_assemblies": sum(v["n"] for v in cl["assembly"].values())}

# shared TOGA lesions
les = rd("toga_htra4_lesions.tsv")
lz = {}
for c in ["Cetacea", "Pinnipedia", "Sirenia", "Proboscidea", "Pongo"]:
    x = [r for r in les if r["clade"] == c]
    top = max(x, key=lambda r: int(r["n_species"]))
    multi_family = [r for r in x if len(r["families"].split(",")) > 1]
    lz[c] = {"n_species_with_lesions": int(top["n_species_with_lesions"]), "top_lesion": top["lesion"],
             "top_n_species": int(top["n_species"]), "top_families": len(top["families"].split(",")),
             "top_suborders": len([s for s in top["suborders"].split(",") if s]),
             "n_lesions_shared_by_2plus_species": sum(int(r["n_species"]) >= 2 for r in x),
             "n_lesions_spanning_families": len(multi_family),
             "lesions_shared_by_2plus_species": sorted(r["lesion"] for r in x if int(r["n_species"]) >= 2)}
lz["Pongo"]["n_shared_both_species"] = sum(int(r["n_species"]) == 2 for r in les if r["clade"] == "Pongo")
sh = rd("toga_lesion_sharing.tsv")
lz["between_clades_shared_total"] = sum(int(r["n_shared"]) for r in sh)
lz["between_clades_shared"] = sorted(x for r in sh for x in r["shared"].split(";") if x)
lz["sirenia_proboscidea_shared"] = [int(r["n_shared"]) for r in sh if {r["clade_a"], r["clade_b"]} == {"Sirenia", "Proboscidea"}][0]
N["toga_lesions"] = lz

# raw assemblies
mp = {}
for r in rd("miniprot_htra4.tsv"):
    mp[r["genome"]] = {"group": r["group"], "slot_hit": int(r["slot_hit"]),
                       "q_from": int(r["q_from"]) if r["q_from"] else None, "q_to": int(r["q_to"]) if r["q_to"] else None,
                       "qlen": int(r["qlen"]) if r["qlen"] else None,
                       "identity": float(r["identity"]) if r["identity"] else None,
                       "n_frameshifts": int(r["n_frameshifts"] or 0), "n_stops": int(r["n_stops"] or 0),
                       "frameshifts": [int(x) for x in r["frameshifts"].split(",") if x],
                       "stops": [int(x) for x in r["stops"].split(",") if x], "best_hit_at": r["best_hit_at"],
                       "best_hit_identity": float(r["best_hit_identity"]) if r["best_hit_identity"] else None}
marine = [g for g, v in mp.items() if v["group"] in ("cetacean", "pinniped", "sirenian", "elephant")]
disrupted = [g for g in marine if mp[g]["n_frameshifts"] + mp[g]["n_stops"] > 0]
ctrl = [g for g, v in mp.items() if v["group"] in ("ape_control", "control")]
clean_ctrl = [g for g in ctrl if mp[g]["n_frameshifts"] + mp[g]["n_stops"] == 0 and mp[g]["q_from"] == 1 and mp[g]["q_to"] == mp[g]["qlen"]]
pongo = [g for g, v in mp.items() if v["group"] == "orangutan"]
shared_stops = sorted(set(mp[pongo[0]]["stops"]) & set(mp[pongo[1]]["stops"]))
shared_fs = sorted(set(mp[pongo[0]]["frameshifts"]) & set(mp[pongo[1]]["frameshifts"]))
N["miniprot"] = {"genomes": mp, "n_genomes": len(mp), "n_marine_elephant": len(marine), "n_marine_elephant_disrupted": len(disrupted),
                 "n_controls": len(ctrl), "n_controls_clean": len(clean_ctrl),
                 "pongo_shared_stops": shared_stops, "pongo_shared_frameshifts": shared_fs,
                 "n_best_hit_htra1": sum(v["best_hit_at"] == "HTRA1 locus" for v in mp.values())}

# context
ctx = rd("context.tsv")
N["hpa"] = {r["key"]: float(r["value"]) for r in ctx if r["source"] == "hpa_consensus_ntpm"}
N["gnomad"] = {r["key"]: (float(r["value"]) if r["key"] != "transcript" else r["value"]) for r in ctx if r["source"] == "gnomad_v4.1"}
N["refseq_pongo_pygmaeus"] = {r["key"]: int(r["value"]) for r in ctx if r["source"] == "refseq_XP_054353714.2"}
json.dump(N, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps({k: v for k, v in N.items() if k != "miniprot"}, indent=1, sort_keys=True))
