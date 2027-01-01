#!/usr/bin/env python3
"""Collect the values shown on the web page into numbers.json (from results/ written by 01_olfml1.py and 02_records.py)."""
import csv
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
O = json.loads((RES / "olfml1.json").read_text())
R = json.loads((RES / "records.json").read_text())
calls = list(csv.DictReader(open(RES / "strain_calls.tsv"), delimiter="\t"))

mm = [c for c in calls if c["genome"].startswith("mus_musculus")]          # 16 Mus musculus strain assemblies
fs = [c["label"] for c in mm if c["b6_frameshift"] == "yes"]
other = [c for c in calls if c["group"] in ("other Mus", "rat")]
assert all(c["b6_frameshift"] == "no" for c in other)
lens = {int(c["protein_len"]) for c in calls}
assert lens == {O["b6_protein_len"], O["s129_protein_len"]}, f"unexpected protein lengths {lens}"
fs1 = O["frameshift"]
a4 = R["acbd4"]
cd = R["olfml1_cdnas"]
uni = R["uniprot_mouse_olfml1"]

N = dict(
    # Olfml1 frameshift
    b6_protein_aa=O["b6_protein_len"], long_protein_aa=O["s129_protein_len"],
    long_cds_nt=O["s129_cds_len_with_stop"], b6_coding_exons=len(O["b6_coding_blocks"]),
    t_run_b6=fs1["b6_t_run"], t_run_long=fs1["s129_t_run"],
    insertion_grcm39=fs1["grcm39_run_start"], t_run_grcm39_end=fs1["grcm39_run_end"],
    insertion_cds_pos=fs1["b6_cds_pos"], insertion_codon=fs1["codon"],
    insertion_codon_last=(fs1["b6_cds_pos"] + fs1["b6_t_run"] - 2) // 3 + 1,
    shared_aa=O["shared_residues"], novel_aa=O["novel_residues"], lost_aa=O["lost_residues_vs_129"],
    rat_aa=O["rat_len"], rat_identity=O["rat_identity_129"],
    rat_identity_pct=round(100 * O["rat_identity_129"] / O["rat_len"], 1),
    human_aa=O["human_len"], human_identity=O["human_identity_129"],
    human_identity_pct=round(100 * O["human_identity_129"] / O["human_len"], 1),
    rat_genome_equals_uniprot=O["rat_genome_equals_uniprot"],
    signal_last=O["human_signal"][1], domain_first=O["human_domain"][0], domain_last=O["human_domain"][1],
    domain_len=O["domain_len"], domain_kept=O["domain_kept"], domain_lost=O["domain_lost"],
    domain_lost_pct=O["domain_lost_pct"], domain_kept_last=O["last_shared_human_pos"],
    q8bsh2_domain_last=O["uniprot_Q8BSH2_domain"][1],
    # genomes
    genomes_total=len(calls), genomes_mus=sum(1 for c in calls if c["group"] != "rat"), genomes_mm=len(mm), genomes_mm_nonref=len(mm) - 1, genomes_mm_frameshift=len(fs),
    genomes_mm_intact=len(mm) - len(fs), genomes_other=len(other),
    genomes_intact=len(calls) - len(fs),
    frameshift_genomes=", ".join(fs),
    genomes_other_coding_indels=sum(1 for c in calls if c["other_coding_indels"] != "none"),
    # Mouse Genomes Project
    mgp_strains=R["mgp_strains"],
    mgp_olfml1_b6like=R["mgp_b6like_n"]["Olfml1"],
    mgp_olfml1_intact=R["mgp_strains"] - R["mgp_b6like_n"]["Olfml1"],
    mgp_acbd4_b6like=R["mgp_b6like_n"]["Acbd4"], mgp_hyi_b6like=R["mgp_b6like_n"]["Hyi"],
    mgp_abhd1_b6like=R["mgp_b6like_n"]["Abhd1"],
    concordance_agree=R["olfml1_concordance"]["agree"], concordance_n=R["olfml1_concordance"]["n"],
    founders_olfml1=len(R["mgp_founders_b6like"]["Olfml1"]), founders_abhd1=len(R["mgp_founders_b6like"]["Abhd1"]),
    founders_acbd4=len(R["mgp_founders_b6like"]["Acbd4"]), founders_hyi=len(R["mgp_founders_b6like"]["Hyi"]),
    founders_total=8,
    hyi_129_b6like=sum(1 for s in R["mgp_b6like"]["Hyi"] if s.startswith("129")),
    abhd1_dba2_b6like="DBA_2J" in R["mgp_b6like"]["Abhd1"],
    # transcripts and annotation
    cdnas_b6j_t7=sum(1 for c in cd if c["strain"] == "C57BL/6J" and c["allele"] == f"T{fs1['b6_t_run']}"),
    cdnas_all_t7=sum(1 for c in cd if c["allele"] == f"T{fs1['b6_t_run']}"), cdnas_checked=len(cd),
    refseq_olfml1_aa=R["refseq"]["Olfml1"]["protein_len"],
    refseq_olfml1_flagged=bool(R["refseq"]["Olfml1"]["frameshift_note"]
                               or R["refseq"]["Olfml1"]["polymorphic_pseudogene_attribute"]),
    uniprot_mouse_entries=len(uni), uniprot_mouse_reviewed=sum(1 for u in uni if u["Reviewed"] == "reviewed"),
    uniprot_mouse_longest=max(int(u["Length"]) for u in uni),
    grcm39_longest_model=O["grcm39_longest_model"],
    grcm39_coding_models=len(O["grcm39_coding_models"]),
    mgi_olfml1_alleles=len(R["mgi_alleles"]["Olfml1"]), mgi_pheno_rows_olfml1=R["mgi_pheno_rows"]["Olfml1"],
    mgi_pheno_rows_acbd4=R["mgi_pheno_rows"]["Acbd4"],
    # other C57BL/6J lesions
    hyi_del_bp=R["mgp_sites"]["Hyi"][0]["indel_len"], abhd1_ins_bp=R["mgp_sites"]["Abhd1"][0]["indel_len"],
    acbd4_del_bp=R["mgp_sites"]["Acbd4"][0]["indel_len"], acbd4_lesion_grcm39=a4["lesion_start"],
    hyi_refseq=R["refseq"]["Hyi"]["accession"], abhd1_refseq=R["refseq"]["Abhd1"]["accession"],
    acbd4_skipped_exon_nt=a4["skipped_exon_len"], acbd4_b6_aa=a4["canonical_len"],
    acbd4_skipped_exon_models_n=len(a4["skipped_exon_models"]),
    acbd4_skipped_exon_models_nmd=a4["skipped_exon_model_biotype_counts"].get("nonsense_mediated_decay", 0),
    acbd4_fvb_aa=[c for c in a4["cdnas"] if c["accession"] == "BC048371"][0]["protein_len"],
    acbd4_b6j_cdna_aa=sorted(c["protein_len"] for c in a4["cdnas"] if c["strain"] == "C57BL/6J"),
    acbd4_b6j_cdnas_skip=sum(1 for c in a4["cdnas"] if c["strain"] == "C57BL/6J" and not c["has_121nt_exon"]),
    acbd4_ko_deletion_bp=a4["ko_deletion_len"], acbd4_ko_start=a4["ko_deletion"][0], acbd4_ko_end=a4["ko_deletion"][1],
    acbd4_ko_contains_skipped_exon=a4["ko_contains_skipped_exon"],
    acbd4_ko_canonical_exons_hit=len(a4["ko_overlaps_canonical_exons"]),
)
N["acbd4_aa_shorter"] = N["acbd4_fvb_aa"] - N["acbd4_b6_aa"]
(HERE / "numbers.json").write_text(json.dumps(N, indent=1) + "\n")
print(json.dumps(N, indent=1))
