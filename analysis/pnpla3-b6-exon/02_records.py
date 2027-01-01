#!/usr/bin/env python3
"""Public records around the Pnpla3 last-exon deletion.

  - Mouse Genomes Project genotypes (EVA study PRJEB53906) at the deletion site: which of 52 strains carry the
    segment (an insertion relative to GRCm39) and which share the C57BL/6J state; concordance with 01_locus.py.
  - MGI genotype backgrounds of the published Pnpla3 knock-in alleles.
  - GenBank cDNAs behind the reviewed UniProt entry: strain labels and whether they contain the last exon.
  - Protein alignments that place the 29 C-terminal mouse residues on human PNPLA3.

Writes results/mgp_genotypes.tsv, results/mgi_backgrounds.tsv, results/records.json.
"""
import csv
import json
import re
import sys
from pathlib import Path

from Bio import Align
from Bio.Align import substitution_matrices

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
D = DATA / "pnpla3-b6-exon"
calls = {r["label"]: r for r in csv.DictReader(open(RES / "strain_calls.tsv"), delimiter="\t")}
dele = json.loads((RES / "deletion.json").read_text())

# --- Mouse Genomes Project -----------------------------------------------------------------------------------------
eva = json.loads((D / "eva" / "15_84071900-84072060.json").read_text())
recs = []
for r in eva["response"][0]["result"]:
    if r["reference"] == "" and len(r["alternate"]) >= 100:            # insertions of the segment relative to GRCm39
        for v in r["sourceEntries"].values():
            if v["studyId"] == "PRJEB53906":
                recs.append(dict(start=r["start"], alt=r["alternate"], samples=v["samplesData"]))
assert recs, "no Mouse Genomes Project insertion records at the site"
strains = sorted(set().union(*[set(x["samples"]) for x in recs]))
mgp = []
for s in strains:
    gts = [(x["samples"][s]["GT"], len(x["alt"])) for x in recs if s in x["samples"]]
    alt = [(g, n) for g, n in gts if "1" in g]
    if alt:
        state = "segment present"
    elif len(gts) == len(recs) and all(g in ("0/0", "0|0") for g, _ in gts):
        state = "C57BL/6J-like (deleted)"        # homozygous reference in every insertion record
    else:
        raise ValueError(f"{s}: no call or missing from an insertion record, cannot classify: {gts}")
    mgp.append(dict(strain=s, state=state, genotypes=";".join(f"{g}:{n}bp" for g, n in alt) or "0/0"))
with open(RES / "mgp_genotypes.tsv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=["strain", "state", "genotypes"], delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(mgp)
name = {"129S1/SvImJ": "129S1_SvImJ", "A/J": "A_J", "AKR/J": "AKR_J", "BALB/cJ": "BALB_cJ", "C3H/HeJ": "C3H_HeJ",
        "CBA/J": "CBA_J", "C57BL/6NJ": "C57BL_6NJ", "DBA/2J": "DBA_2J", "FVB/NJ": "FVB_NJ", "LP/J": "LP_J",
        "NOD/ShiLtJ": "NOD_ShiLtJ", "NZO/HlLtJ": "NZO_HlLtJ", "CAST/EiJ": "CAST_EiJ", "PWK/PhJ": "PWK_PhJ",
        "WSB/EiJ": "WSB_EiJ", "M. spretus (SPRET/EiJ)": "SPRET_EiJ"}
st = {m["strain"]: m["state"] for m in mgp}
conc = [(lab, calls[lab]["call"], st.get(n)) for lab, n in name.items() if n in st]
agree = sum(1 for _, c, m in conc if (c == "deleted") == m.startswith("C57BL/6J-like"))

# --- MGI knock-in backgrounds ------------------------------------------------------------------------------------------
bg = set()
for line in open(D / "mgi" / "MGI_PhenoGenoMP.rpt", errors="replace"):
    p = line.rstrip("\n").split("\t")
    if len(p) > 3 and "Pnpla3<" in p[1]:
        bg.add((p[0], p[2], p[4]))
with open(RES / "mgi_backgrounds.tsv", "w") as f:
    f.write("allelic_composition\tgenetic_background\tpubmed\n")
    for row in sorted(bg):
        f.write("\t".join(row) + "\n")

# --- GenBank cDNAs and UniProt ------------------------------------------------------------------------------------------
exon9 = dele["segment_seq"][dele["segment_intronic_bases"]:]          # the 81 coding bases lost in C57BL/6J
loc = Align.PairwiseAligner(mode="local", match_score=2, mismatch_score=-3, open_gap_score=-6, extend_gap_score=-1)
cdna = {}
for acc in ("AY037763", "BC028792"):
    gb = (D / "ncbi" / f"{acc}.gb").read_text()
    seq = re.sub(r"[\s\d/]", "", gb.split("\nORIGIN")[1]).upper()
    strain = re.search(r'/strain="([^"]+)"', gb)
    a = loc.align(exon9, seq)[0]
    n_al = sum(e - s for s, e in a.aligned[0])
    n_id = sum(1 for (q0, q1), (s0, s1) in zip(*a.aligned) for k in range(q1 - q0) if exon9[q0 + k] == seq[s0 + k])
    cdna[acc] = dict(strain=strain.group(1) if strain else "", length=len(seq), exon9_bases_aligned=int(n_al),
                     exon9_bases_identical=n_id)
q91 = (D / "uniprot" / "Q91WW7.txt").read_text()
q91_strains = re.findall(r"^RC   STRAIN=([^;]+);", q91, flags=re.M)


def useq(acc):
    txt = (D / "uniprot" / f"{acc}.txt").read_text()
    return re.sub(r"[\s\d/]", "", txt.split("\nSQ ")[1].split("\n", 1)[1])


mouse, human = useq("Q91WW7"), useq("Q9NST1")
rat = json.loads((D / "ensembl" / "prot_ENSRNOT00000015767.json").read_text())["seq"]
pa = Align.PairwiseAligner(mode="global", open_gap_score=-10, extend_gap_score=-0.5)
pa.substitution_matrix = substitution_matrices.load("BLOSUM62")


def posmap(a_seq, b_seq):
    """1-based residue map from a to b over aligned (non-gap) columns."""
    al = pa.align(a_seq, b_seq)[0]
    m = {}
    for (a0, a1), (b0, b1) in zip(*al.aligned):
        for k in range(a1 - a0):
            m[int(a0 + k + 1)] = int(b0 + k + 1)
    ident = sum(1 for i, j in m.items() if a_seq[i - 1] == b_seq[j - 1])
    return m, ident


mh, mh_id = posmap(mouse, human)
L6 = dele["b6_protein_length"]                    # last C57BL/6J residue (384 with the current models)
rh, _ = posmap(rat, human)
tail_h = [mh[i] for i in range(L6 + 1, len(mouse) + 1) if i in mh]
# sensitivity: the same alignment with free end gaps (EMBOSS needle default); mouse 384 -> human 406 holds either way,
# but the human span matched by the weakly similar tail moves
pa_free = Align.PairwiseAligner(mode="global", open_gap_score=-10, extend_gap_score=-0.5, end_gap_score=0)
pa_free.substitution_matrix = pa.substitution_matrix
al_free = pa_free.align(mouse, human)[0]
mh_free = {int(a0 + k + 1): int(b0 + k + 1) for (a0, a1), (b0, b1) in zip(*al_free.aligned) for k in range(a1 - a0)}
tail_free = [mh_free[i] for i in range(L6 + 1, len(mouse) + 1) if i in mh_free]
var = json.loads((D / "ensembl" / "var_rs227648187.json").read_text())
lx = json.loads((D / "ensembl" / "lookupx_mus_musculus.json").read_text())
others = [t for t in lx["Transcript"] if not t.get("is_canonical") and t["biotype"] == "protein_coding"]
other_max_cds_end = max(t["Translation"]["end"] for t in others)           # last coding base over the other models
canon = next(t for t in lx["Transcript"] if t.get("is_canonical"))
# models whose coding sequence stops where the canonical one does (same C-terminal tail), and models whose last
# (untranslated) exon runs past the deletion site
same_stop = [t["id"] for t in others if t["Translation"]["end"] == canon["Translation"]["end"]]
utr_over_site = [t["id"] for t in others
                 if max(e["end"] for e in t["Exon"]) >= dele["deletion_before_grcm39"]]
rec = dict(
    rs227648187_consequence=var["most_severe_consequence"], rs227648187_class=var["var_class"],
    rs227648187_location=[m["location"] for m in var["mappings"]],
    other_coding_models=len(others), other_models_aa_min=min(t["Translation"]["length"] for t in others),
    other_models_aa_max=max(t["Translation"]["length"] for t in others),
    other_models_max_cds_end=other_max_cds_end,
    other_models_end_before_deletion=other_max_cds_end < dele["deletion_before_grcm39"],
    other_models_same_stop_as_canonical=same_stop, other_models_utr_over_deletion_site=utr_over_site,
    mgp_strains=len(strains), mgp_records=len(recs),
    mgp_present=sum(1 for m in mgp if m["state"] == "segment present"),
    mgp_b6like=sum(1 for m in mgp if m["state"].startswith("C57BL/6J")),
    mgp_b6like_strains=sorted(m["strain"] for m in mgp if m["state"].startswith("C57BL/6J")),
    mgp_present_strains=sorted(m["strain"] for m in mgp if m["state"] == "segment present"),
    mgp_het=[m["strain"] for m in mgp if "0/1" in m["genotypes"]],
    mgp_129=sorted((m["strain"], m["state"]) for m in mgp if m["strain"].startswith("129")),
    mgp_concordance_n=len(conc), mgp_concordance_agree=agree,
    mgi_backgrounds=sorted({b for _, b, _ in bg}), mgi_alleles=sorted({a for a, _, _ in bg}),
    cdna=cdna, uniprot_q91_strains=q91_strains,
    mouse_len=len(mouse), human_len=len(human), rat_len=len(rat),
    mouse_human_identity_pct=100 * mh_id / len(human),
    human_pos_of_mouse_384=mh.get(L6), human_pos_of_mouse_385=mh.get(L6 + 1), human_pos_of_mouse_413=mh.get(len(mouse)),
    tail_aligned_to_human=len(tail_h), human_tail_first=min(tail_h) if tail_h else None,
    human_tail_last=max(tail_h) if tail_h else None,
    human_pos_of_rat_last=rh.get(len(rat)),
    tail_identical_to_human=sum(1 for i in range(L6 + 1, len(mouse) + 1) if i in mh and mouse[i - 1] == human[mh[i] - 1]),
    free_end_gaps=dict(human_pos_of_mouse_384=mh_free.get(L6), tail_aligned_to_human=len(tail_free),
                       human_tail_first=min(tail_free) if tail_free else None,
                       human_tail_last=max(tail_free) if tail_free else None,
                       tail_identical_to_human=sum(1 for i in range(L6 + 1, len(mouse) + 1)
                                                   if i in mh_free and mouse[i - 1] == human[mh_free[i] - 1])),
)
(RES / "records.json").write_text(json.dumps(rec, indent=1, sort_keys=True) + "\n")
print(json.dumps(rec, indent=1))
