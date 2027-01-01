"""Collect every number the page shows into numbers.json.

Lesion sites are compared in mouse protein coordinates (the miniprot query). Two lesions in different species count
as the same site when they are of the same kind (frameshift or premature stop) and lie within SITE_TOL residues of
each other, which absorbs the one- or two-residue jitter of where the aligner places an indel.

Inputs : results/loci.tsv, results/toga_summary.tsv, results/toga_focal.tsv, results/refseq_models.tsv
Output : numbers.json
"""
import json

import pandas as pd

from common import HERE, RES, assemblies

SITE_TOL = 2
ACOMYS = [a["label"] for a in assemblies() if a["group"] == "spiny mouse"]
GERBILS = [a["label"] for a in assemblies() if a["group"] == "gerbil"]
SPECIES = {a["label"]: a["species"] for a in assemblies()}


def positions(cell):
    if pd.isna(cell) or cell == "":
        return []
    return [int(float(x)) for x in str(cell).split(",")]


def clusters(pos_by_genome):
    """Group lesion positions across genomes into sites (single linkage within SITE_TOL)."""
    pts = sorted((p, g) for g, ps in pos_by_genome.items() for p in ps)
    sites = []
    for p, g in pts:
        if sites and p - sites[-1]["last"] <= SITE_TOL:
            sites[-1]["members"].add(g)
            sites[-1]["pos"].append(p)
            sites[-1]["last"] = p
        else:
            sites.append(dict(members={g}, pos=[p], last=p))
    return [dict(center=int(round(sum(s["pos"]) / len(s["pos"]))), lo=min(s["pos"]), hi=max(s["pos"]),
                 members=sorted(s["members"])) for s in sites]


def main():
    loci = pd.read_csv(RES / "loci.tsv", sep="\t")
    loci = loci[loci["query"].str.startswith("m_")].set_index(["genome", "gene"])
    n = {}

    def row(g, gene):
        return loci.loc[(g, gene)] if (g, gene) in loci.index else None

    def intact(g, gene):
        r = row(g, gene)
        return r is not None and bool(r["found"]) and r["qcov"] >= 0.95 and r["n_fs"] == 0 and r["n_stop"] == 0

    n["acomys_species"] = len(ACOMYS)
    n["n_assemblies"] = len(assemblies())
    n["folr2_mouse_len"] = int(loci.loc[("Mus_musculus", "FOLR2"), "qlen"])
    n["itgax_mouse_len"] = int(loci.loc[("Mus_musculus", "ITGAX"), "qlen"])
    n["gerbil_species"] = len(GERBILS)

    # FOLR2: shared frameshift sites across the six spiny mice
    fs = {g: positions(row(g, "FOLR2")["fs_pos"]) for g in ACOMYS}
    stops = {g: positions(row(g, "FOLR2")["stop_pos"]) for g in ACOMYS}
    sites = clusters(fs)
    all6 = [s for s in sites if len(s["members"]) == len(ACOMYS)]
    five = [s for s in sites if len(s["members"]) == len(ACOMYS) - 1]
    n["folr2_fs_sites_all_acomys"] = len(all6)
    n["folr2_fs_sites_all_acomys_pos"] = [s["center"] for s in all6]
    n["folr2_fs_sites_five_acomys"] = len(five)
    n["folr2_fs_sites_five_acomys_pos"] = [s["center"] for s in five]
    n["folr2_fs_sites_five_acomys_missing"] = [sorted(set(ACOMYS) - set(s["members"])) for s in five]
    n["folr2_acomys_fs_min"] = min(len(v) for v in fs.values())
    n["folr2_acomys_fs_max"] = max(len(v) for v in fs.values())
    n["folr2_acomys_lesions_min"] = min(len(fs[g]) + len(stops[g]) for g in ACOMYS)
    n["folr2_acomys_lesions_max"] = max(len(fs[g]) + len(stops[g]) for g in ACOMYS)
    n["folr2_acomys_all_disrupted"] = sum(1 for g in ACOMYS if not intact(g, "FOLR2"))
    n["folr2_per_species"] = {g: dict(fs=fs[g], stop=stops[g]) for g in ACOMYS}
    n["folr1_acomys_intact"] = sum(intact(g, "FOLR1") for g in ACOMYS)
    n["folr2_gerbil_intact"] = sum(intact(g, "FOLR2") for g in GERBILS)
    n["folr1_gerbil_intact"] = sum(intact(g, "FOLR1") for g in GERBILS)
    n["folr2_mouse_rat_intact"] = sum(intact(g, "FOLR2") for g in ["Mus_musculus", "Rattus_norvegicus"])
    # murine losses elsewhere: do their lesions fall on the spiny-mouse sites?
    shared_sites = [(s["lo"], s["hi"]) for s in all6 + five]
    for g in ["Mastomys_coucha", "Arvicanthis_niloticus"]:
        r = row(g, "FOLR2")
        p_fs, p_st = positions(r["fs_pos"]), positions(r["stop_pos"])
        on_site = [p for p in p_fs if any(lo - SITE_TOL <= p <= hi + SITE_TOL for lo, hi in shared_sites)]
        key = g.split("_")[0].lower()
        n[f"folr2_{key}_fs"] = len(p_fs)
        n[f"folr2_{key}_stop"] = len(p_st)
        n[f"folr2_{key}_fs_pos"] = p_fs
        n[f"folr2_{key}_fs_on_acomys_sites"] = len(on_site)

    # ITGAX: lesion sets per species
    itgax = {}
    for g in ACOMYS:
        r = row(g, "ITGAX")
        if r is None or not bool(r["found"]):
            itgax[g] = None
            continue
        itgax[g] = dict(fs=positions(r["fs_pos"]), stop=positions(r["stop_pos"]), qcov=float(r["qcov"]))
    resolved = {g: v for g, v in itgax.items() if v is not None}
    n["itgax_acomys_resolved"] = len(resolved)
    n["itgax_acomys_unresolved"] = sorted(g for g, v in itgax.items() if v is None)
    n["itgax_acomys_qcov_min"] = round(min(v["qcov"] for v in resolved.values()), 3)
    n["itgax_acomys_qcov_max"] = round(max(v["qcov"] for v in resolved.values()), 3)
    n["itgax_acomys_disrupted"] = sum(1 for v in resolved.values() if v["fs"] or v["stop"])
    fs_sites = clusters({g: v["fs"] for g, v in resolved.items()})
    shared = [s for s in fs_sites if len(s["members"]) >= 2]
    n["itgax_shared_fs_sites"] = len(shared)
    n["itgax_shared_fs_species"] = sorted({m for s in shared for m in s["members"]})
    groups = {}
    for s in shared:
        groups.setdefault(tuple(s["members"]), []).append(s["center"])
    n["itgax_shared_fs_groups"] = {"+".join(k): v for k, v in groups.items()}
    sharers = set(n["itgax_shared_fs_species"])
    others = [g for g in resolved if g not in sharers]
    n["itgax_private_species"] = others
    n["itgax_private"] = {g: resolved[g] for g in others}
    allpos = {g: resolved[g]["fs"] + resolved[g]["stop"] for g in resolved}
    n["itgax_sites_in_all_resolved"] = sum(1 for s in clusters(allpos) if len(s["members"]) == len(resolved))
    n["itgax_lesion_sets"] = (1 if shared else 0) + len([g for g in others if resolved[g]["fs"] or resolved[g]["stop"]])
    n["itgax_russatus_fs"] = len(resolved["Aco_russatus"]["fs"])
    n["itgax_russatus_stop"] = len(resolved["Aco_russatus"]["stop"])
    n["itgax_percivali_fs"] = len(resolved["Aco_percivali"]["fs"])
    n["itgax_percivali_stop"] = len(resolved["Aco_percivali"]["stop"])
    n["itgax_gerbil_intact"] = sum(intact(g, "ITGAX") for g in GERBILS)
    n["itgax_gerbil_single_fs"] = sorted(g for g in GERBILS if row(g, "ITGAX") is not None and bool(row(g, "ITGAX")["found"])
                                         and 0 < row(g, "ITGAX")["n_fs"] <= 2 and row(g, "ITGAX")["n_stop"] == 0)
    n["itgax_mouse_rat_intact"] = sum(intact(g, "ITGAX") for g in ["Mus_musculus", "Rattus_norvegicus"])
    n["itgam_acomys_intact"] = sum(intact(g, "ITGAM") for g in ACOMYS)
    n["itgam_acomys_found"] = sum(1 for g in ACOMYS if row(g, "ITGAM") is not None and bool(row(g, "ITGAM")["found"]))

    # P-selectin: full-length, lesion-free reading frames in some spiny mice
    n["selp_acomys_intact"] = sorted(g for g in ACOMYS if intact(g, "SELP"))
    n["selp_acomys_intact_n"] = len(n["selp_acomys_intact"])
    n["selp_acomys_single_fs"] = sorted(g for g in ACOMYS if row(g, "SELP")["n_fs"] == 1 and row(g, "SELP")["n_stop"] == 0)

    # TOGA (human reference)
    t = pd.read_csv(RES / "toga_summary.tsv", sep="\t", dtype=str).set_index("key")["value"].to_dict()
    for k in ["acomys_assemblies", "acomys_species", "acomys_folr2_L", "gerbil_assemblies", "gerbil_folr2_intact",
              "gerbil_itgax_intact", "murinae_species", "murinae_folr2_L_or_UL", "muroidea_other_species",
              "muroidea_other_folr2_L_or_UL", "genes_scored_all", "genes_lost_all_acomys_intact_mouse_rat"]:
        n[f"toga_{k}"] = int(t[k])
    for k in ["acomys_folr1_calls", "acomys_itgax_calls", "acomys_selp_calls", "murinae_folr2_lost_species"]:
        n[f"toga_{k}"] = t[k]
    calls = t["acomys_itgax_calls"].split(",")
    n["toga_acomys_itgax_L_or_UL"] = sum(c in ("L", "UL") for c in calls)
    n["toga_acomys_folr1_I"] = sum(c == "I" for c in t["acomys_folr1_calls"].split(","))
    n["toga_acomys_selp_UL"] = sum(c == "UL" for c in t["acomys_selp_calls"].split(","))
    # muroidea_other_* counts every non-spiny-mouse Muroidea species (murines included)
    n["toga_muroidea_species_total"] = n["toga_muroidea_other_species"] + n["toga_acomys_species"]
    tf = pd.read_csv(RES / "toga_focal.tsv", sep="\t")
    n["toga_muroidea_assemblies"] = int(tf["assembly"].nunique())

    # RefSeq annotation of the two annotated spiny-mouse assemblies
    rs = pd.read_csv(RES / "refseq_models.tsv", sep="\t")
    f2 = rs[rs["focal"] == "FOLR2"]
    n["refseq_folr2_pseudogene"] = int((f2["feature"] == "pseudogene").sum())
    n["refseq_folr2_models"] = int(len(f2))
    sp = rs[(rs["focal"] == "SELP") & (rs["species"] == "Aco_minous")]
    n["refseq_minous_selp_aa"] = sorted(int(x) for x in sp["aa"].dropna())
    n["refseq_minous_selp_low_quality"] = int(sp["low_quality"].astype(str).eq("True").sum())

    with open(HERE / "numbers.json", "w") as f:
        json.dump(n, f, indent=1, sort_keys=True, default=lambda o: o.item())
    for k, v in sorted(n.items()):
        print(k, v)


if __name__ == "__main__":
    main()
