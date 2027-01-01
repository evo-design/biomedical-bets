"""Collect every number shown on the page into numbers.json (rounding and derived values computed here).

Inputs : results/locus_summary.tsv, results/remnant_lesions.tsv, results/genome_status.tsv, results/refseq_models.tsv,
         results/toga_summary.tsv, results/toga_species.tsv, results/toga_ubd.tsv, results/ubd_structure.json
Output : numbers.json
"""
import json

import pandas as pd

from common import HERE, REGION_END, REGION_START, RES, assemblies, ubd_structure_saved


def fmt_int(x):
    return f"{int(x):,}"


def main():
    st = ubd_structure_saved()
    loc = pd.read_csv(RES / "locus_summary.tsv", sep="\t").set_index("genome")
    les = pd.read_csv(RES / "remnant_lesions.tsv", sep="\t")
    gst = pd.read_csv(RES / "genome_status.tsv", sep="\t").set_index("genome")
    ref = pd.read_csv(RES / "refseq_models.tsv", sep="\t").set_index("genome")
    tsum = pd.read_csv(RES / "toga_summary.tsv", sep="\t", dtype=str).set_index("key")["value"]
    tsp = pd.read_csv(RES / "toga_species.tsv", sep="\t")
    asm = assemblies()
    aco = [a["label"] for a in asm if a["group"] == "spiny mouse"]
    ctl = [a["label"] for a in asm if a["group"] != "spiny mouse"]
    ger = [a["label"] for a in asm if a["group"] == "gerbil"]
    mur = [a["label"] for a in asm if a["group"] == "murine"]
    N = {}
    (e1s, e1e), (e2s, e2e) = st["exons"]
    N["fat10_aa"] = st["aa"]
    N["exon1_codons"] = (e1e - st["cds_start"] + 1) // 3
    N["exon2_codons"] = st["aa"] - N["exon1_codons"]
    N["exon2_first_codon"] = N["exon1_codons"] + 1

    # intact reading frames
    N["n_acomys"] = len(aco)
    N["n_controls"] = len(ctl)
    N["n_gerbils"] = len(ger)
    N["n_murines"] = len(mur)
    N["acomys_intact"] = int(gst.loc[aco, "intact"].sum())
    full = (gst["m_Ubd_mp_qcov"] >= 0.8) & (gst["m_Ubd_mp_fs"] == 0) & (gst["m_Ubd_mp_stops"] == 0)
    N["controls_full_frame"] = int(full.loc[ctl].sum())
    N["gerbils_full_frame"] = int(full.loc[ger].sum())
    N["murines_full_frame"] = int(full.loc[mur].sum())
    for grp, labs in [("gerbil", ger), ("murine", mur)]:
        ids = 100 * gst.loc[labs, "m_Ubd_mp_identity"]
        N[f"{grp}_identity_min"] = round(float(ids.min()))
        N[f"{grp}_identity_max"] = round(float(ids.max()))
    mo = [g for g in mur if g != "Mus_musculus"]
    ids = 100 * gst.loc[mo, "m_Ubd_mp_identity"]
    N["murine_other_identity_min"] = round(float(ids.min()))
    N["murine_other_identity_max"] = round(float(ids.max()))
    N["n_genomes"] = len(asm)
    N["region_start_fmt"] = fmt_int(REGION_START)
    N["region_kb"] = round((REGION_END - REGION_START) / 1000, 1)
    N["cds2_bases"] = st["cds_end"] - e2s + 1
    idh = 100 * gst.loc[ctl, "h_UBD_mp_identity"]
    N["controls_human_identity_min"] = round(float(idh.min()))
    N["controls_human_identity_max"] = round(float(idh.max()))
    psam = les[les["genome"] == "Meriones_psammophilus"]
    assert len(psam) == 1, "expected one lesion in M. psammophilus"
    N["psammophilus_fs_codon"] = int(psam["codon"].iloc[0])
    N["psammophilus_fs_length"] = int(psam["length"].iloc[0])
    # best FAT10-like tblastn hit in the four deletion genomes (ubiquitin-like domains elsewhere in the genome)
    dele = [g for g in aco if pd.notna(loc.loc[g, "del_len"])]
    tb = pd.concat([gst.loc[dele, "m_Ubd_tb_best_pid"], gst.loc[dele, "h_UBD_tb_best_pid"]]).dropna()
    N["deletion_genomes_best_tblastn_pid_max"] = round(float(tb.max()))
    N["deletion_genomes_tblastn_at_locus"] = int(gst.loc[dele, ["m_Ubd_tb_at_locus", "h_UBD_tb_at_locus"]]
                                                 .fillna(False).astype(bool).any(axis=1).sum())

    # the shared deletion
    d = loc.loc[dele]
    N["n_deletion_species"] = len(dele)
    N["deletion_species"] = ", ".join(next(a["species"] for a in asm if a["label"] == g) for g in dele)
    for k in ["del_mouse_start", "del_mouse_end", "del_len", "genome_gap", "n_between"]:
        vals = d[k].astype(int).unique()
        assert len(vals) == 1, f"{k} differs between deletion genomes: {vals}"
    N["deletion_mouse_start"] = int(d["del_mouse_start"].iloc[0])
    N["deletion_mouse_end"] = int(d["del_mouse_end"].iloc[0])
    N["deletion_mouse_start_fmt"] = fmt_int(N["deletion_mouse_start"])
    N["deletion_mouse_end_fmt"] = fmt_int(N["deletion_mouse_end"])
    N["deletion_length"] = int(d["del_len"].iloc[0])
    N["deletion_length_fmt"] = fmt_int(N["deletion_length"])
    N["deletion_length_kb"] = round(N["deletion_length"] / 1000, 2)
    N["deletion_flank_distance"] = int(d["genome_gap"].iloc[0])
    N["deletion_n_between"] = int(d["n_between"].iloc[0])
    N["deletion_bp_into_intron"] = e2s - N["deletion_mouse_start"]
    N["deletion_bp_past_stop"] = N["deletion_mouse_end"] - st["cds_end"]
    N["deletion_starts_before_exon2"] = N["deletion_mouse_start"] < e2s
    N["deletion_ends_after_stop"] = N["deletion_mouse_end"] > st["cds_end"]

    # remnants
    for g, key in [("Aco_russatus", "russatus"), ("Aco_percivali", "percivali")]:
        N[f"{key}_identity"] = round(100 * float(gst.loc[g, "m_Ubd_mp_identity"]))
        x = les[les["genome"] == g].sort_values("codon")
        N[f"{key}_lesions"] = "; ".join(f"{r.kind} {r.length} nt at codon {r.codon} ({r.effect})" if r.kind != "stop"
                                        else f"stop at codon {r.codon}" for r in x.itertuples())
        N[f"{key}_frameshifts"] = int((x["effect"] == "frameshift").sum())
        N[f"{key}_stops"] = int((x["kind"] == "stop").sum())
    r_ = les[les["genome"] == "Aco_russatus"]
    p_ = les[les["genome"] == "Aco_percivali"]
    shared = set(zip(r_["kind"], r_["length"], r_["codon"])) & set(zip(p_["kind"], p_["length"], p_["codon"]))
    assert len(shared) == 1, f"expected one shared lesion, found {shared}"
    (sk, sl, sc), = shared
    N["shared_remnant_indel_length"] = int(sl)
    N["shared_remnant_indel_codon"] = int(sc)
    N["shared_remnant_indel_codon_end"] = int(sc + sl // 3 - 1)
    N["russatus_stop_codon"] = int(r_[r_["kind"] == "stop"]["codon"].iloc[0])
    rfs = r_[r_["effect"] == "frameshift"].iloc[0]
    N["russatus_fs_codon"], N["russatus_fs_length"] = int(rfs["codon"]), int(rfs["length"])
    pfs = p_[p_["effect"] == "frameshift"].iloc[0]
    N["percivali_fs_codon"], N["percivali_fs_length"] = int(pfs["codon"]), int(pfs["length"])
    pin = p_[(p_["effect"] == "in-frame") & (p_["codon"] != sc)].iloc[0]
    N["percivali_inframe2_codon"], N["percivali_inframe2_length"] = int(pin["codon"]), int(pin["length"])

    # Gabbr1 neighborhood
    same = gst["gabbr1_same_sequence"].astype(bool)
    found = gst["gabbr1_contig"].fillna("").astype(str).str.len() > 0
    N["controls_gabbr1_same_sequence"] = int(same.loc[ctl].sum())
    dist = gst.loc[ctl, "gabbr1_ubd_distance"] / 1000
    N["controls_gabbr1_kb_min"] = round(float(dist.min()))
    N["controls_gabbr1_kb_max"] = round(float(dist.max()))
    N["acomys_gabbr1_found"] = int(found.loc[aco].sum())
    N["acomys_gabbr1_other_sequence"] = int((found & ~same).loc[aco].sum())
    N["acomys_gabbr1_not_found"] = ", ".join(next(a["species"] for a in asm if a["label"] == g)
                                             for g in aco if not found.loc[g])

    # RefSeq models
    N["russatus_refseq_note"] = ref.loc["Aco_russatus", "note"]
    N["minous_refseq_fat10_pid"] = round(float(ref.loc["Aco_minous", "mouse_FAT10_pid"]))
    N["minous_refseq_fat10_alnlen"] = int(ref.loc["Aco_minous", "mouse_FAT10_alnlen"])
    N["minous_refseq_rps27a_pid"] = round(float(ref.loc["Aco_minous", "human_RPS27A_pid"]))
    N["minous_refseq_rps27a_alnlen"] = int(ref.loc["Aco_minous", "human_RPS27A_alnlen"])
    N["minous_refseq_length"] = int(ref.loc["Aco_minous", "length_aa"])
    N["minous_refseq_gabbr1_kb"] = round(abs(float(gst.loc["Aco_minous", "gabbr1_start"]) -
                                             float(ref.loc["Aco_minous", "end"])) / 1000)
    N["minous_refseq_same_sequence_as_gabbr1"] = ref.loc["Aco_minous", "contig"] == gst.loc["Aco_minous", "gabbr1_contig"]

    # TOGA
    ti = lambda k: int(tsum[k])  # noqa: E731
    N["toga_assemblies"] = ti("assemblies")
    N["toga_species"] = ti("species")
    N["toga_labels"] = ti("toga_labels")
    N["toga_acomys_assemblies"] = ti("acomys_assemblies")
    N["toga_acomys_species"] = ti("acomys_species")
    N["toga_acomys_L"] = ti("acomys_L")
    N["toga_species_lost_with_mutation"] = ti("species_lost_with_mutation")
    N["toga_assemblies_lost_with_mutation"] = ti("assemblies_lost_with_mutation")
    for o in ["Carnivora", "Primates", "Rodentia", "Chiroptera", "Ruminantia", "Whippomorpha", "Lagomorpha"]:
        k = f"species_lost_with_mutation_{o}"
        N[f"toga_lost_{o}"] = int(tsum[k]) if k in tsum.index else 0
        N[f"toga_species_{o}"] = ti(f"species_{o}")
    N["toga_muridae_other_species"] = ti("muridae_other_species")
    N["toga_muridae_other_intact"] = ti("muridae_other_intact_best")
    N["toga_muridae_other_any_L"] = ti("muridae_other_any_L")
    N["toga_gerbil_species"] = ti("gerbil_species")
    N["toga_gerbil_any_L"] = ti("gerbil_any_L")
    N["toga_rodent_other_species"] = ti("rodent_other_species")
    N["toga_rodent_other_lost_with_mutation"] = ti("rodent_other_lost_with_mutation")
    N["toga_rodent_other_any_L"] = ti("rodent_other_any_L")
    N["toga_muroidea_other_species"] = ti("muroidea_other_species")
    N["toga_muroidea_other_any_L"] = ti("muroidea_other_any_L")
    N["toga_muroidea_other_lost_with_mutation_species"] = tsum["muroidea_other_lost_with_mutation_species"]
    mu = tsp[tsp["muroidea"]]
    N["toga_muroidea_species"] = len(mu)
    oth = mu[~mu["species"].str.startswith("Acomys") & mu["any_L"]]
    N["toga_muroidea_other_L_species"] = ", ".join(sorted(oth["species"]))
    mur_o = tsp[(tsp["family"] == "Muridae") & ~tsp["species"].str.startswith("Acomys")]
    N["toga_muridae_other_not_intact"] = ", ".join(sorted(mur_o[~mur_o["call_best_n50"].isin(["I", "PI"])]["species"] + ":" +
                                                       mur_o[~mur_o["call_best_n50"].isin(["I", "PI"])]["call_best_n50"]))
    N["toga_min_species_per_group_in_fig"] = 5
    for sp in ["Felis_catus", "Canis_lupus_familiaris", "Oryctolagus_cuniculus", "Mus_musculus", "Rattus_norvegicus",
               "Heterocephalus_glaber"]:
        N[f"toga_calls_{sp}"] = tsum.get(f"calls_{sp}", "")
    cat = tsp[tsp["species"] == "Felis catus"]
    tub = pd.read_csv(RES / "toga_ubd.tsv", sep="\t")   # assembly level: the dog is a subspecies of Canis lupus
    dog = tub[tub["species"] == "Canis lupus familiaris"]
    N["toga_cat_lost_with_mutation"] = bool(cat["lost_with_mutation"].any())
    N["toga_dog_lost_with_mutation"] = bool(dog["lost_with_mutation"].any())
    N["toga_dog_any_L"] = bool((dog["ubd_call"] == "L").any())
    rab = tsp[tsp["species"] == "Oryctolagus cuniculus"]
    N["toga_rabbit_intact"] = bool(rab["any_intact"].any()) and not bool(rab["any_L"].any())

    json.dump(N, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
    print(json.dumps(N, indent=1, sort_keys=True))


if __name__ == "__main__":
    main()
