#!/usr/bin/env python3
"""Collect the values shown on the web page into numbers.json (from results/ written by 01_locus.py and 02_records.py)."""
import csv
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
dele = json.loads((RES / "deletion.json").read_text())
rec = json.loads((RES / "records.json").read_text())
calls = list(csv.DictReader(open(RES / "strain_calls.tsv"), delimiter="\t"))

mus = [c for c in calls if c["group"] != "rat"]
deleted = [c["label"] for c in mus if c["call"] == "deleted"]
present = [c["label"] for c in mus if c["call"] == "present"]
lab = [c for c in mus if c["group"] == "classical"]
spret = [c for c in calls if c["genome"] == "mus_spretus"][0]
rat = [c for c in calls if c["genome"] == "rattus_norvegicus"][0]
founders = {"A/J", "C57BL/6J", "129S1/SvImJ", "NOD/ShiLtJ", "NZO/HlLtJ", "CAST/EiJ", "PWK/PhJ", "WSB/EiJ"}

N = dict(
    deletion_bp=dele["deletion_length"],
    deletion_grcm39_after=dele["deletion_after_grcm39"], deletion_grcm39_before=dele["deletion_before_grcm39"],
    deletion_129s1_start=dele["deletion_start_129s1"], deletion_129s1_end=dele["deletion_end_129s1"],
    deletion_intronic_bp=dele["segment_intronic_bases"], deletion_coding_bp=dele["segment_coding_bases"],
    exon9_coding_bp=dele["exon9_coding_bases"], exon9_coding_lost_pct=dele["exon9_coding_lost_pct"],
    exon9_coding_kept_bp=dele["exon9_coding_bases"] - dele["segment_coding_bases"],
    microhomology_bp=dele["microhomology_shift_right"] + dele["microhomology_shift_left"],
    b6_protein_aa=dele["b6_protein_length"], long_protein_aa=dele["q91_length"],
    tail_aa=dele["tail_residues"], tail_first=dele["b6_protein_length"] + 1, tail_last=dele["q91_length"],
    b6_cds_bases_past_exon8=dele["b6_cds_bases_past_exon8"], b6_intron_bases_read=dele["b6_cds_bases_past_exon8"] - 3,
    b6_canonical_exons=dele["b6_canonical_exons"],
    q91_vs_b6_mismatches=dele["q91_vs_b6_mismatches_1_384"],
    long_form_strains=sum(1 for c in mus if c["group"] in ("classical", "wild-derived") and c["call"] == "present"
                          and len(c["exon_peptide"].rstrip("*")) == dele["tail_residues"]),
    genomes_mus=len(mus), genomes_deleted=len(deleted), genomes_present=len(present),
    classical_strains=len(lab), classical_deleted=sum(1 for c in lab if c["call"] == "deleted"),
    founders_deleted=sorted(f for f in founders if f in deleted),
    founders_n=len(founders), founders_deleted_n=sum(1 for f in founders if f in deleted),
    deleted_genomes=deleted, present_genomes=present,
    spretus_exon_peptide=spret["exon_peptide"], spretus_stop_codon_index=spret["exon_peptide"].index("*") + 1,
    rat_segment_identity_pct=float(rat["segment_identity_pct"]),
    cast_identity_pct=float([c for c in calls if c["genome"] == "mus_musculus_casteij"][0]["segment_identity_pct"]),
    other_species_identity_max_pct=max(float(c["segment_identity_pct"]) for c in calls if c["group"] == "other Mus"),
    other_strain_assemblies=sum(1 for c in calls if c["genome"].startswith("mus_musculus_")),
    wild_identity_min_pct=min(float(c["segment_identity_pct"]) for c in mus if c["call"] == "present"),
    mgp_strains=rec["mgp_strains"], mgp_present=rec["mgp_present"], mgp_b6like=rec["mgp_b6like"],
    mgp_b6like_not_c57bl6=sum(1 for s in rec["mgp_b6like_strains"] if not s.startswith("C57BL_6")),
    mgp_b6like_pct=100 * rec["mgp_b6like"] / rec["mgp_strains"],
    mgp_concordance_n=rec["mgp_concordance_n"], mgp_concordance_agree=rec["mgp_concordance_agree"],
    mgp_129_present=[s for s, st in rec["mgp_129"] if st == "segment present"],
    mgi_background=rec["mgi_backgrounds"],
    cdna_bc028792_strain=rec["cdna"]["BC028792"]["strain"],
    cdna_bc028792_exon9_identical=rec["cdna"]["BC028792"]["exon9_bases_identical"],
    cdna_ay037763_strain=rec["cdna"]["AY037763"]["strain"],
    cdna_ay037763_exon9_identical=rec["cdna"]["AY037763"]["exon9_bases_identical"],
    uniprot_q91_strain=rec["uniprot_q91_strains"],
    human_aa=rec["human_len"], rat_aa=rec["rat_len"], rat_tail_first=rec["rat_len"] - dele["tail_residues"] + 1,
    human_pos_of_mouse_384=rec["human_pos_of_mouse_384"], human_tail_first=rec["human_tail_first"],
    human_after_384_first=rec["human_pos_of_mouse_384"] + 1,
    human_tail_last=rec["human_tail_last"], human_minus_b6_aa=rec["human_len"] - dele["b6_protein_length"],
    human_minus_long_aa=rec["human_len"] - dele["q91_length"],
    mouse_human_identity_pct=rec["mouse_human_identity_pct"],
    rs227648187_consequence=rec["rs227648187_consequence"],
    other_coding_models=rec["other_coding_models"], other_models_aa_min=rec["other_models_aa_min"],
    other_models_aa_max=rec["other_models_aa_max"],
    other_models_end_before_deletion=rec["other_models_end_before_deletion"],
    other_models_same_stop_as_canonical=len(rec["other_models_same_stop_as_canonical"]),
    other_models_other_stop=rec["other_coding_models"] - len(rec["other_models_same_stop_as_canonical"]),
    other_models_utr_over_deletion_site=len(rec["other_models_utr_over_deletion_site"]),
)
(HERE / "numbers.json").write_text(json.dumps(N, indent=1, sort_keys=True) + "\n")
print(json.dumps(N, indent=1, sort_keys=True))
