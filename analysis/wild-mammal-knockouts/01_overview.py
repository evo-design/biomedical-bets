"""One row per gene loss for the overview figure (Fig. 1), read from the fourteen parts' numbers.json.

For each part, the lineage, the gene, the drug or drug class it bears on, the TOGA calls in the lineage (lost or
uncertain loss), the kinds of inactivating lesions shared by several species or assemblies of the lineage (stop codon,
frameshift, deletion of exons or of part or all of the gene), the lineage genomes aligned directly with a broken copy
(and the number examined), and the number of separate losses that each part supports. The lesion columns show the
lineage-wide lesion types that each part uses as evidence. Every value is read from a part's numbers.json or results,
so the table cannot drift from the parts. A "|" in a label marks a line break in the figure. Rows are in page order.
The CXCL11 part reads the canid genomes directly and does not count TOGA calls, so its TOGA columns are left empty.

Output: results/overview.tsv
"""
import csv
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
RES.mkdir(exist_ok=True)


def N(part):
    return json.load(open(HERE / part / "numbers.json"))


def lost(d):
    """TOGA lost or uncertain loss in a {class: count} dict."""
    return d.get("L", 0) + d.get("UL", 0)


rows = []


def add(**kw):
    for k in ("stop", "fs", "deletion"):
        kw[k] = int(bool(kw[k]))
    rows.append(kw)


def tsv(path):
    return list(csv.DictReader(open(HERE / path), delimiter="\t"))


# 1. F11 in bats: the five families with lineage-wide lesions (fruit, horseshoe, roundleaf, vesper, free-tailed)
n = N("f11_bats")
fam = n["toga"]["per_family"]
loss_fams = ["Pteropodidae", "Rhinolophidae", "Hipposideridae", "Vespertilionidae", "Molossidae"]
clades = n["clades"]
add(part="f11_bats", group="clotting_lipids", gene="F11", protein="factor XI",
    lineage="Fruit, horseshoe, roundleaf,|vesper, and free-tailed bats", drug="Factor XI inhibitors|(anticoagulants)",
    toga_k=sum(lost(fam[f]) for f in loss_fams), toga_n=sum(fam[f]["n"] for f in loss_fams), toga_unit="assemblies",
    stop=any(c["mut"] == "STOP" for c in clades.values()),
    fs=any(c["mut"].startswith("FS") for c in clades.values()), deletion=False,
    direct_k=n["independent"]["n"] - n["independent"]["intact"], direct_n=n["independent"]["n"],
    losses_min=n["min_events_range"][0],
    losses_label=f"≥{n['min_events_range'][0]} (up to {n['min_events_range'][1]})")

# 2. ANGPTL3 in rousettine fruit bats
n = N("angptl3_rousettes")
sh = n["shared_lesions"]
a3 = [s for s in sh if s["gene"] == "ANGPTL3"]
add(part="angptl3_rousettes", group="clotting_lipids", gene="ANGPTL3", protein="ANGPTL3",
    lineage="Rousettine fruit bats", drug="Evinacumab and other|ANGPTL3 drugs",
    toga_k=lost(n["toga"]["ANGPTL3|Rousettinae"]), toga_n=n["toga"]["ANGPTL3|Rousettinae"]["n"], toga_unit="assemblies",
    stop=any(s["mut"] == "STOP" and s["n_carriers"] >= 2 for s in a3),
    fs=any(s["mut"].startswith("FS") and s["n_carriers"] >= 2 for s in a3),
    deletion=n["locus_summary"]["remnant_cov_pct_range"][1] < 50,          # three quarters of the gene missing
    direct_k=n["locus_summary"]["test_remnant"], direct_n=n["locus_summary"]["test_n"],
    losses_min=1, losses_label="1")

# 3. APOC3 in leaf-nosed bats
n = N("apoc3_leafnosed")
add(part="apoc3_leafnosed", group="clotting_lipids", gene="APOC3", protein="apoC-III",
    lineage="Leaf-nosed bats", drug="ApoC-III silencing drugs",
    toga_k=lost(n["toga"]["APOC3|Phyllostomidae"]), toga_n=n["toga"]["APOC3|Phyllostomidae"]["n"],
    toga_unit="assemblies", stop=n["toga_phyllostomid"]["codon19_stop_n"] >= 2, fs=False, deletion=False,
    direct_k=n["reads_summary"]["leaf_T"], direct_n=n["reads_summary"]["leaf_read"],
    losses_min=1, losses_label="1")

# 3b. APOC3 in camelids: one stop at codon 83 that removes the last residues of apoC-III (a truncation; the 20-codon
#     exon-3 gap is not counted as a deletion because a deletion and a splicing change are not distinguished)
n = N("apoc3_camelids")
t, g = n["toga"], n["genomes"]
add(part="apoc3_camelids", group="clotting_lipids", gene="APOC3", protein="apoC-III",
    lineage=f"Camelids (stop removes|the last {n['protein']['residues_removed_by_stop']} residues)",
    drug="ApoC-III silencing drugs",
    toga_k=t["camelid_ul"], toga_n=t["camelid_assemblies"], toga_unit="assemblies",
    stop=t["shared_type"] == "STOP" and t["shared_n"] >= 2, fs=t["camelid_frameshifts"] > 0, deletion=False,
    direct_k=g["stop_TAA"], direct_n=g["camelid_assemblies"], losses_min=1, losses_label="1")

# 4. NPC1L1 in rhinoceroses
n = N("npc1l1_rhinos")
t = n["toga"]
add(part="npc1l1_rhinos", group="clotting_lipids", gene="NPC1L1", protein="NPC1L1",
    lineage="Rhinoceroses (all four genera)", drug="Ezetimibe",
    toga_k=t["rhino_lost"], toga_n=t["rhino_assemblies"], toga_unit="assemblies",
    stop=len(t["shared_stop_codons"]) > 0, fs=len(t["shared_frameshift_codons"]) > 0, deletion=False,
    direct_k=n["genomes"]["rhino_with_shared_stops"], direct_n=n["genomes"]["rhino_assemblies"],
    losses_min=1, losses_label="1")

# 4b. ABCG8 in true seals: TOGA calls in the preferred assembly of each species; the shared net four-base deletion
n = N("abcg8_seals")
ts = [r for r in tsv("abcg8_seals/results/toga_calls.tsv") if r["group"] == "true seal" and r["preferred"] == "1"]
assert len(ts) == n["toga_seal_species"]
add(part="abcg8_seals", group="clotting_lipids", gene="ABCG8", protein="ABCG8",
    lineage=f"True seals ({n['seal_taxa']} taxa,|five tribes)", drug="Sitosterolemia gene;|ezetimibe pathway",
    toga_k=sum(r["ABCG8"] in ("L", "UL") for r in ts), toga_n=len(ts), toga_unit="species",
    stop=False, fs=n["seal_assemblies_77bp"] >= 2 and n["net_deletion_bp"] % 3 != 0, deletion=False,
    direct_k=n["seal_assemblies_77bp"], direct_n=n["seal_assemblies"], losses_min=1, losses_label="1")

# 5. MAP3K15 in camelids
n = N("map3k15_camelids")
t = n["toga"]
add(part="map3k15_camelids", group="metabolism", gene="MAP3K15", protein="MAP3K15",
    lineage="Camelids (camels, llamas,|and alpacas)", drug="Proposed diabetes target",
    toga_k=t["camelid_lost"], toga_n=t["camelid_assemblies"], toga_unit="assemblies",
    stop=t["shared_stops"] > 0, fs=t["shared_frameshifts"] > 0, deletion=False,
    direct_k=n["genomes"]["with_all_shared_stops"], direct_n=n["genomes"]["camelid_assemblies"],
    losses_min=1, losses_label="1")

# 6. NLRP3 in free-tailed bats (one ancestral loss plausible but not shown)
n = N("nlrp3_molossids")
t = n["toga"]
pairs = t["shared_pairs"]
mol = n["genomes"]["molossid"]
add(part="nlrp3_molossids", group="metabolism", gene="NLRP3", protein="NLRP3",
    lineage="Free-tailed bats", drug="NLRP3 inhibitors (in trials)",
    toga_k=t["molossid_lost"], toga_n=t["molossid_assemblies"], toga_unit="assemblies",
    stop=any("STOP" in p for p in pairs), fs=any("FS_" in p for p in pairs), deletion=any("Deleted exon" in p for p in pairs),
    direct_k=sum(1 for v in mol.values() if v["frameshifts"] + v["stops"] > 0), direct_n=len(mol),
    losses_min=1, losses_label="1 (plausible)")

# 7. ALKAL1 across bat families (history unresolved): the codon-96 stop shared by bats of four families and the
#    whole-gene deletions in three families (the lesions the part uses as evidence)
n = N("alkal1_bats")
shared = list(csv.DictReader(open(HERE / "alkal1_bats" / "results" / "bat_alkal1_shared.tsv"), delimiter="\t"))
stop96 = [r for r in shared if r["type"] == "STOP" and r["codon"] == "96"]
assert len(stop96) == 1 and int(stop96[0]["n_families"]) == 4, stop96
add(part="alkal1_bats", group="metabolism", gene="ALKAL1", protein="augmentor-β",
    lineage=f"Bats ({n['hq_bats']} species, {n['hq_bat_families']} families)",
    drug="Proposed augmentor-β antibodies",
    toga_k=n["hq_bats_ALKAL1_lost"], toga_n=n["hq_bats"], toga_unit="species",
    stop=int(stop96[0]["n_bats"]) >= 2, fs=False, deletion=n["deleted_bats"] > 0,
    direct_k=n["raw_bat_evaluable"] - n["raw_bat_intact"], direct_n=n["raw_bat_evaluable"],
    losses_min=0, losses_label="Unresolved")

# 7b. CXCL11 in canids: the codon-41 stop and the exon-3 four-base deletion (a frameshift), read directly from the
#     genome assemblies; TOGA calls were not counted for this part
n = N("cxcl11_canids")
le = n["lesions"]
add(part="cxcl11_canids", group="metabolism", gene="CXCL11", protein="CXCL11",
    lineage="Canids (dogs, wolves,|and foxes)", drug="CXCR3 blockers; dog|safety studies",
    toga_k="", toga_n="", toga_unit="not counted",
    stop=le["canid_assemblies_stop41"] >= 2, fs=le["canid_assemblies_exon3_del4"] >= 2, deletion=False,
    direct_k=le["canid_assemblies_stop41"], direct_n=le["canid_assemblies_readable"], losses_min=1, losses_label="1")

# 8. HTRA4: orangutans, one of at least five separate losses (whales, pinnipeds, sirenians, elephants, orangutans)
n = N("htra4_placentals")
sp = n["toga"]["species"]
five = ["Cetacea", "Pinnipedia", "Sirenia", "Proboscidea", "Pongo"]
# clade-wide: lost or uncertain in at least 80% of the species whose gene is not missing from the assembly
clade_wide = [c for c in five if sp[c]["L_UL"] / (sp[c]["n"] - sp[c]["M"] - sp[c]["PM"] - sp[c]["absent"]) >= 0.8]
assert len(clade_wide) == 5 and n["toga_lesions"]["sirenia_proboscidea_shared"] == 0, clade_wide
po = n["toga_lesions"]["Pongo"]["lesions_shared_by_2plus_species"]
orang = [g for g, v in n["miniprot"]["genomes"].items() if v["group"] == "orangutan"]
add(part="htra4_placentals", group="pregnancy", gene="HTRA4", protein="HtrA4",
    lineage="Orangutans; also whales, pinnipeds,|sirenians, and elephants", drug="Proposed preeclampsia target",
    toga_k=n["toga"]["assemblies"]["Pongo"]["L_UL"], toga_n=n["toga"]["assemblies"]["Pongo"]["n"], toga_unit="assemblies",
    stop=any(":STOP:" in x for x in po), fs=any(":FS_" in x for x in po), deletion=any("Deleted" in x for x in po),
    direct_k=sum(1 for g in orang if n["miniprot"]["genomes"][g]["n_frameshifts"] + n["miniprot"]["genomes"][g]["n_stops"] > 0),
    direct_n=len(orang), losses_min=len(clade_wide), losses_label=f"≥{len(clade_wide)}")

# 9. UBD (FAT10) in spiny mice
n = N("ubd_spiny")
add(part="ubd_spiny", group="regeneration", gene="UBD", protein="FAT10",
    lineage="Spiny mice (six species)", drug="Proposed kidney|antifibrotic target",
    toga_k=n["toga_acomys_L"], toga_n=n["toga_acomys_assemblies"], toga_unit="assemblies",
    stop=False, fs=False, deletion=n["n_deletion_species"] >= 2,     # the stop and frameshifts are each in one species
    direct_k=n["n_acomys"] - n["acomys_intact"], direct_n=n["n_acomys"],
    losses_min=1, losses_label="≥1")

# 10. FOLR2 (FRβ) in spiny mice
n = N("folr2_spiny")
add(part="folr2_spiny", group="regeneration", gene="FOLR2", protein="FRβ",
    lineage="Spiny mice (six species)", drug="FRβ-directed antifibrotic|compounds",
    toga_k=n["toga_acomys_folr2_L"], toga_n=n["toga_acomys_assemblies"], toga_unit="assemblies",
    stop=False, fs=n["folr2_fs_sites_all_acomys"] > 0, deletion=False,
    direct_k=n["folr2_acomys_all_disrupted"], direct_n=n["acomys_species"],
    losses_min=1, losses_label="1")

# 11. TNNI3K in spiny mice (three gerbils lost it separately)
n = N("tnni3k_spiny")
t = n["toga"]
add(part="tnni3k_spiny", group="regeneration", gene="TNNI3K", protein="TNNI3K",
    lineage="Spiny mice; also three gerbils", drug="Heart repair (more dividing|heart cells in knockout mice)",
    toga_k=t["spiny_lost_or_uncertain"], toga_n=t["spiny_assemblies"], toga_unit="assemblies",
    stop=False, fs=n["same_early_insertion"] >= 2, deletion=False,       # the codon-57 stop follows the shared insertion
    direct_k=n["species_per_group"]["spiny mouse"] - n["mouse"]["spiny_clean"],
    direct_n=n["species_per_group"]["spiny mouse"], losses_min=1, losses_label="≥1")

assert len(rows) == 14
cols = ["part", "group", "gene", "protein", "lineage", "drug", "toga_k", "toga_n", "toga_unit", "stop", "fs", "deletion",
        "direct_k", "direct_n", "losses_min", "losses_label"]
with open(RES / "overview.tsv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", lineterminator="\n")
    w.writeheader()
    for r in rows:
        w.writerow(r)
print(f"wrote {RES / 'overview.tsv'} ({len(rows)} rows)")
