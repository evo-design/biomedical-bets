"""Write numbers.json (every number shown on the page) from results/*.tsv and the reference sequences and annotation
records copied to results/inputs/ by run_all.sh (so that `run_all.sh figures` reads only results/).

    python3 analysis/wild-mammal-knockouts/cxcl11_canids/04_numbers.py
"""
import json
import re
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from exonproj import readfa, tr  # noqa: E402

RES = HERE / "results"
D = RES / "inputs"   # copies of data/wild-mammal-knockouts/cxcl11_canids/{annot,ref}/ files, in the same subfolders
# human CXCL11 signal peptide and disulfide bonds, read from UniProt O14625 (fetched by 00_fetch_inputs.py)
UNI = json.load(open(D / "annot" / "uniprot_O14625.json"))
_sig = [f for f in UNI["features"] if f["type"] == "Signal"]
assert len(_sig) == 1 and _sig[0]["location"]["start"]["value"] == 1, _sig
SIGNAL_PEPTIDE = int(_sig[0]["location"]["end"]["value"])
DISULFIDES = sorted([int(f["location"]["start"]["value"]), int(f["location"]["end"]["value"])]
                    for f in UNI["features"] if f["type"] == "Disulfide bond")


def rd(name):
    return pd.read_csv(RES / name, sep="\t")


def r(x, k=4):
    return float(round(float(x), k))


N = {}

# ---------------------------------------------------------------- lesions across species
L = rd("lesions_by_assembly.tsv")
can = L[L.family == "Canidae"]
readable = can[can.label != "dog_canFam6"]
dogs = can[can.group == "dog"]
oth = L[L.group == "caniform"]
F = rd("lesions_by_family.tsv").set_index("family")
N["lesions"] = {
    "assemblies_total": int(len(L)),
    "canid_assemblies": int(len(can)), "canid_assemblies_readable": int(len(readable)),
    "canid_assemblies_stop41": int(readable.stop41.sum()),
    "canid_assemblies_exon3_del4": int(readable.exon3_del4.sum()),
    "other_canid_assemblies": int(len(can) - len(dogs)),
    "other_canid_species": int(F.loc["Canidae", "n_species"]) - 1,   # beyond Canis lupus (dog, wolf, dingo)
    "dog_assemblies": int(len(dogs)), "dog_assemblies_readable": int((dogs.label != "dog_canFam6").sum()),
    "dog_assemblies_stop41": int(dogs[dogs.label != "dog_canFam6"].stop41.sum()),
    "canfam6_codon41": L.set_index("label").loc["dog_canFam6", "codon41"],
    "jackal_exon3_len_diff": int(L.set_index("label").loc["jackal", "exon3_len_diff"]),
    "canid_species": int(F.loc["Canidae", "n_species"]), "canid_genera": int(F.loc["Canidae", "genera"]),
    "canid_species_stop41": int(F.loc["Canidae", "n_species_stop41"]),
    "canid_species_exon3_del4": int(F.loc["Canidae", "n_species_exon3_del4"]),
    "other_caniform_species": int(oth.species.str.split().str[:2].str.join(" ").nunique()),
    "other_caniform_families": int(oth.family.nunique()),
    "other_caniform_stop41": int(oth.stop41.sum()), "other_caniform_exon3_del4": int(oth.exon3_del4.sum()),
    "other_caniform_codon41_AAA": int((oth.codon41 == "AAA").sum()),
    "cat_codon41": L.set_index("label").loc["cat", "codon41"],
    "by_family": {fa: {"species": int(x.n_species), "stop41": int(x.n_species_stop41), "exon3_del4": int(x.n_species_exon3_del4)}
                  for fa, x in F.iterrows()},
}
M = rd("mouse_control.tsv").set_index("target")
b6 = M.loc["C57BL/6J (GRCm39)"]
N["mouse_control"] = {"b6j_exon1_deletion_nt": -int(str(b6.exon_len_diff).split(",")[0]),
                      "b6j_first_stop_codon": int(b6.first_stop_codon), "ref_codons": int(b6.ref_codons),
                      "s129_first_stop_codon": int(M.loc["129S1/SvImJ", "first_stop_codon"])}
rat = M[M.index.str.startswith("rat")].iloc[0]
N["rat"] = {"codon41": rat.name.split("codon 41 ")[1].rstrip(")"), "first_stop_codon": int(rat.first_stop_codon),
            "ref_codons": int(rat.ref_codons)}

# ---------------------------------------------------------------- human protein
h = list(readfa(D / "ref" / "human_CXCL11_cds.fna").values())[0]
hp = tr(h).rstrip("*")
assert h[120:123] == "AAA" and hp[40] == "K"
cys = [i + 1 for i, a in enumerate(hp) if a == "C" and i + 1 > SIGNAL_PEPTIDE]
if hp != UNI["sequence"]["value"]:
    raise SystemExit("ERROR: the translated human CXCL11 CDS differs from the UniProt O14625 sequence")
if sorted(c for b in DISULFIDES for c in b) != cys:
    raise SystemExit(f"ERROR: UniProt disulfide bonds {DISULFIDES} do not pair the mature cysteines {cys}")
mature = len(hp) - SIGNAL_PEPTIDE
kept = 40 - SIGNAL_PEPTIDE
N["protein"] = {"human_length": len(hp), "residues_before_stop": 40, "human_codon41": h[120:123], "signal_peptide": SIGNAL_PEPTIDE,
                "mature_length": mature, "mature_residues_kept": kept, "mature_residues_lost": mature - kept,
                "mature_fraction_lost": r((mature - kept) / mature), "mature_pct_lost": r(100 * (mature - kept) / mature, 0),
                "mature_cysteines": cys, "cysteines_kept": sum(c < 41 for c in cys), "cysteines_lost": sum(c > 41 for c in cys),
                "disulfide_bonds": DISULFIDES, "uniprot_entry_version": int(UNI["entryAudit"]["entryVersion"])}

# ---------------------------------------------------------------- Dog10K
S = rd("dog10k_summary.tsv").set_index("quantity")["value"]
st = rd("dog10k_start_codon.tsv").set_index("group")
N["dog10k"] = {
    "samples": int(S["n_samples"]), "breed_dogs": int(S["n_Breed_Dogs"]), "village_dogs": int(S["n_Village_Dogs"]),
    "mixed_other": int(S["n_Mixed/Other"]), "wolves": int(S["n_Wolf"]), "coyotes": int(S["n_Coyote"]),
    "dogs": int(S["n_Breed_Dogs"]) + int(S["n_Village_Dogs"]) + int(S["n_Mixed/Other"]),
    "window_bp": 30, "records_snp": int(S["records_within_30bp_snp"]), "records_indel": int(S["records_within_30bp_nonsnp"]),
    "codon41_pos": int(S["codon41_pos"]), "start_pos": int(S["start_pos"]), "start_snp_pos": int(st.pos.iloc[0]),
    # gene span queried by fetch_data.sh: human CXCL11 (RefSeq NM_005409) aligned to canFam4, UCSC xenoRefGene track
    "gene_records": int(S["gene_records"]), "gene_span_kb": r((39560358 - 39557776 + 1) / 1000, 1),
    "mask_interval": [int(S["mask_interval_start"]), int(S["mask_interval_end"])],
    "flank_upstream_bp": int(S["flank_upstream_distance_bp"]), "flank_downstream_bp": int(S["flank_downstream_distance_bp"]),
    "flank_called": [int(S["flank_upstream_called"]), int(S["flank_downstream_called"])],
    "flank_median_dp": [r(S["flank_upstream_median_dp"], 1), r(S["flank_downstream_median_dp"], 1)],
    "start_atg": {g: {"alt": int(x.alt_alleles), "an": int(x.allele_number), "freq": r(x.alt_frequency),
                      "pct": r(100 * x.alt_frequency, 1)} for g, x in st.iterrows()},
}

# ---------------------------------------------------------------- RNA
R = rd("rna_summary.tsv").set_index("state")
m0, m1 = R.loc["M0"], R.loc["M1"]
B = rd("rna_bypass.tsv")
ref_hap = B[B.deletion_haplotype == 0]
inframe = int(ref_hap[ref_hap.frame == "in_frame"].reads.sum())      # if every read carried the canFam4 exon 3
inframe_del = int(B[(B.deletion_haplotype == 1) & (B.frame == "in_frame")].reads.sum())   # if every read carried the deletion
# each junction read translated on the exon-3 haplotype it carries (03_rna.py); reads that end before the deletion site
# are unassigned, and those at a junction that is in frame on either haplotype are counted separately
inframe_own = int(B[B.frame == "in_frame"].reads_on_haplotype.sum())
per_j = B.groupby(["intron_start", "intron_end"]).agg(reads=("reads", "first"), assigned=("reads_on_haplotype", "sum"),
                                                      any_in=("frame", lambda f: bool((f == "in_frame").any())))
inframe_unassigned = int((per_j.reads - per_j.assigned)[per_j.any_in].sum())
junction_reads_assigned = int(per_j.assigned.sum())
junction_reads_deletion = int(B[B.deletion_haplotype == 1].reads_on_haplotype.sum())
inframe_ref_reads_deletion = int(B[(B.deletion_haplotype == 1) & B.set_index(["intron_start", "intron_end"]).index.isin(
    ref_hap[ref_hap.frame == "in_frame"].set_index(["intron_start", "intron_end"]).index)].reads_on_haplotype.sum())
J = rd("rna_junctions.tsv")
cross = int(m1.crossing_codon41)
# residues of exon 2 removed by a junction from the new donor to the exon-3 acceptor (codons 41 onward in exon 2)
ex2_end = int(J[(J.state == "M1") & (J.canonical == 1)].sort_values("intron_start").intron_start.iloc[1]) - 1
donor = int(J[J.from_codon41_donor == 1].intron_start.iloc[0])
lost = (ex2_end - donor + 1) // 3
assert (ex2_end - donor + 1) % 3 == 0
cat_p = tr(list(readfa(D / "ref" / "cat_CXCL11_cds.fna").values())[0])
N["rna"] = {
    "m0_reads": int(m0.reads_streamed), "m1_reads": int(m1.reads_streamed),
    "cxcl10_m0": int(m0.CXCL10_exon_reads), "cxcl10_m1": int(m1.CXCL10_exon_reads),
    "cxcl10_m0_per_million": r(m0.CXCL10_per_million, 2), "cxcl10_m1_per_million": r(m1.CXCL10_per_million, 2),
    "cxcl10_fold_per_million": r(m1.CXCL10_per_million / m0.CXCL10_per_million, 0),
    "cxcl11_m0": int(m0.CXCL11_exon_reads), "cxcl11_m1": int(m1.CXCL11_exon_reads),
    "cxcl11_m1_per_million": r(m1.CXCL11_per_million, 2),
    "ratio_cxcl11_cxcl10": r(m1.ratio_CXCL11_CXCL10_exons1to3), "ratio_cxcl11_cxcl10_pct": r(100 * m1.ratio_CXCL11_CXCL10_exons1to3, 2),
    "codon41_reads": int(m1.codon41_reads), "codon41_taa": int(m1.codon41_TAA), "codon41_sense": int(m1.codon41_sense),
    "codon41_other_stop": int(m1.codon41_other_stop),
    "start_reads": int(m1.start_reads), "start_aag": int(m1.start_AAG), "start_atg": int(m1.start_ATG),
    "crossing_codon41": cross, "donor_junction_reads": int(m1.donor41_junction_reads),
    "donor_pct": r(100 * m1.donor41_junction_reads / cross, 1),
    "inframe_reads": inframe, "inframe_pct": r(100 * inframe / cross, 1), "inframe_reads_deletion_haplotype": inframe_del,
    "inframe_reads_own_haplotype": inframe_own, "inframe_reads_unassigned": inframe_unassigned,
    "junction_reads_haplotype_assigned": junction_reads_assigned, "junction_reads_deletion_haplotype": junction_reads_deletion,
    "inframe_on_reference_reads_carrying_deletion": inframe_ref_reads_deletion,
    "outframe_or_outside_reads": int(m1.donor41_junction_reads) - inframe_own - inframe_unassigned,
    "readthrough_reads": int(m1.codon41_reads),
    "inframe_residues_lost": lost, "inframe_lost_cysteines": int(cat_p[40:40 + lost].count("C")),   # residues 41 to 40 + lost
    "exon3_reads": int(m1.exon3_reads), "exon3_reads_1bp_deletion": int(m1.exon3_top_indel_reads),
    "exon3_reads_with_indel": int(m1.exon3_reads_with_indel),
}

# ---------------------------------------------------------------- annotation records quoted on the page
# Ensembl dog CXCL11 transcript model (ROS_Cfam_1.0): biotype, exons in transcript order, and intron lengths.
ENS = json.load(open(D / "annot" / "ensembl_lookup_ENSCAFT00845052923.json"))
exs = sorted(((int(e["start"]), int(e["end"])) for e in ENS["Exon"]), reverse=ENS["strand"] == -1)
gseq = open(D / "annot" / "ensembl_genomic_ENSCAFT00845052923.txt").read().strip().upper()
assert len(gseq) == ENS["end"] - ENS["start"] + 1
intron_seqs = []   # in transcript orientation
for (a_start, a_end), (b_start, b_end) in zip(exs, exs[1:]):
    if ENS["strand"] == -1:
        intron_seqs.append(gseq[ENS["end"] - a_start + 1:ENS["end"] - b_end])
    else:
        intron_seqs.append(gseq[a_end + 1 - ENS["start"]:b_start - ENS["start"]])
introns = [len(x) for x in intron_seqs]
HOM = json.load(open(D / "annot" / "ensembl_homology_human.json"))["data"][0]["homologies"]
if len(HOM) != 1:
    raise SystemExit(f"ERROR: expected one human ortholog of the dog CXCL11 gene, found {len(HOM)}")
N["annotations"] = {"ensembl": {
    "transcript": ENS["id"], "assembly": ENS["assembly_name"], "biotype": ENS["biotype"], "n_exons": len(exs),
    "intron_lengths": introns, "introns_under_10bp": sorted(x for x in introns if x < 10),
    "short_intron_sequences": [x for x in intron_seqs if len(x) < 10],
    "taa_removed_as_intron": "TAA" in intron_seqs,
    "human_ortholog_type": HOM[0]["type"], "human_ortholog_gene": HOM[0]["target"]["id"]}}
# RefSeq protein models of dog and red fox CXCL11: record title and the corrected-stop note.
rs = {}
for acc in ("XP_091293922", "XP_025848815"):
    gp = open(D / "annot" / f"refseq_{acc}.gp").read()
    title = " ".join(re.search(r"^DEFINITION\s+(.*?)\n(?=\S)", gp, re.S | re.M).group(1).split())
    stops = re.search(r"corrected (\d+) genomic stop codon", gp)
    rs[acc] = {"title": title, "low_quality_title": title.startswith("LOW QUALITY PROTEIN"),
               "corrected_genomic_stop_codons": int(stops.group(1)) if stops else 0,
               "length_aa": int(re.search(r"^LOCUS\s+\S+\s+(\d+) aa", gp, re.M).group(1))}
N["annotations"]["refseq"] = rs

json.dump(N, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(N, indent=1, sort_keys=True))
