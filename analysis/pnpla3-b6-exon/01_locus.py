#!/usr/bin/env python3
"""Find the Pnpla3 last-exon deletion and classify it in 19 mouse genomes and rat.

1. Rebuild the GRCm39 (C57BL/6J) canonical coding sequence of Pnpla3 from its Ensembl exons, translate it, and check
   it against the Ensembl protein (384 residues).
2. Align the C57BL/6J and 129S1/SvImJ sequences downstream of the last exon shared by both (exon 8) end to end and
   list the indels; the 104-bp gap is the deletion.
3. In 129S1, find the AG acceptor inside the deleted segment whose exon, spliced to the exon-8 donor, encodes the
   C-terminus of the reviewed UniProt protein Q91WW7, and record the intronic and coding parts of the segment.
4. In every genome, align the 129S1 region around the segment (local alignment) and call the segment present or
   deleted; where present, translate the exon from the aligned acceptor.

Writes results/deletion.json, results/strain_calls.tsv, and results/exon_seqs.fa.
"""
import json
import re
import sys
from pathlib import Path

from Bio import Align
from Bio.Seq import Seq

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
RES.mkdir(exist_ok=True)
ENS = DATA / "pnpla3-b6-exon" / "ensembl"
UNI = DATA / "pnpla3-b6-exon" / "uniprot"

GENOMES = {  # Ensembl species name -> (label, group)
    "mus_musculus": ("C57BL/6J", "classical"), "mus_musculus_c57bl6nj": ("C57BL/6NJ", "classical"),
    "mus_musculus_aj": ("A/J", "classical"), "mus_musculus_balbcj": ("BALB/cJ", "classical"),
    "mus_musculus_c3hhej": ("C3H/HeJ", "classical"), "mus_musculus_cbaj": ("CBA/J", "classical"),
    "mus_musculus_nodshiltj": ("NOD/ShiLtJ", "classical"), "mus_musculus_129s1svimj": ("129S1/SvImJ", "classical"),
    "mus_musculus_akrj": ("AKR/J", "classical"), "mus_musculus_dba2j": ("DBA/2J", "classical"),
    "mus_musculus_fvbnj": ("FVB/NJ", "classical"), "mus_musculus_lpj": ("LP/J", "classical"),
    "mus_musculus_nzohlltj": ("NZO/HlLtJ", "classical"), "mus_musculus_casteij": ("CAST/EiJ", "wild-derived"),
    "mus_musculus_pwkphj": ("PWK/PhJ", "wild-derived"), "mus_musculus_wsbeij": ("WSB/EiJ", "wild-derived"),
    "mus_spretus": ("M. spretus (SPRET/EiJ)", "other Mus"), "mus_caroli": ("M. caroli (CAROLI/EiJ)", "other Mus"),
    "mus_pahari": ("M. pahari (PAHARI/EiJ)", "other Mus"), "rattus_norvegicus": ("Rat", "rat"),
}


def region(g):
    """Gene region (+/- 5 kb) on the gene's strand, its assembly name, and the start coordinate."""
    lk = json.loads((ENS / f"lk_{g}.json").read_text())
    sq = json.loads((ENS / f"sq_{g}.json").read_text())
    _, asm, chrom, start, end, strand = sq["id"].split(":")
    seq = sq["seq"].upper()
    if lk["strand"] != 1:
        raise SystemExit(f"{g}: gene on the minus strand; this script assumes the plus strand")
    return seq, asm, chrom, int(start)


def uniprot_seq(acc):
    txt = (UNI / f"{acc}.txt").read_text()
    return re.sub(r"[\s\d/]", "", txt.split("\nSQ ")[1].split("\n", 1)[1])


# --- 1. C57BL/6J canonical coding sequence -------------------------------------------------------------------------
b6, b6_asm, b6_chr, b6_start = region("mus_musculus")
lx = json.loads((ENS / "lookupx_mus_musculus.json").read_text())
canon = [t for t in lx["Transcript"] if t.get("is_canonical")][0]
tl = canon["Translation"]
exons = sorted(canon["Exon"], key=lambda e: e["start"])
cds = "".join(b6[max(e["start"], tl["start"]) - b6_start: min(e["end"], tl["end"]) - b6_start + 1]
              for e in exons if e["end"] >= tl["start"] and e["start"] <= tl["end"])
b6_prot = str(Seq(cds).translate()).rstrip("*")
ens_prot = json.loads((ENS / "prot_ENSMUST00000045289.json").read_text())["seq"]
assert b6_prot == ens_prot, "rebuilt C57BL/6J protein differs from the Ensembl protein"
L6 = len(b6_prot)                                   # C57BL/6J protein length (384)
# exon 8 as used by the transcripts that splice it (the canonical model reads through its donor instead)
from collections import Counter  # noqa: E402
ends = Counter(e["end"] for t in lx["Transcript"] for e in t["Exon"]
               if e["start"] == exons[-1]["start"] and e["end"] < exons[-1]["end"])
ex8_end, ex8_end_n = ends.most_common(1)[0]          # the exon-8 donor used by most other GRCm39 models
b6_stop_in_intron = tl["end"] > ex8_end
b6_stop_codon = b6[tl["end"] - b6_start - 2: tl["end"] - b6_start + 1]
b6_donor = b6[ex8_end - b6_start + 1: ex8_end - b6_start + 3]

# --- 2. C57BL/6J vs 129S1 downstream of exon 8 ---------------------------------------------------------------------
s129, s129_asm, s129_chr, s129_start = region("mus_musculus_129s1svimj")
anchor = b6[ex8_end - b6_start - 39: ex8_end - b6_start + 1]          # last 40 nt of exon 8
i129 = s129.find(anchor)
assert i129 > 0 and s129.count(anchor) == 1, "exon-8 anchor not unique in 129S1"
i6 = ex8_end - b6_start - 39
w6 = b6[i6: i6 + 2500]
w1 = s129[i129: i129 + 2700]
glob = Align.PairwiseAligner(mode="global", match_score=2, mismatch_score=-3, open_gap_score=-8,
                             extend_gap_score=-0.5, end_gap_score=0)
aln = glob.align(w1, w6)[0]
gaps = []
co = aln.coordinates
for k in range(co.shape[1] - 1):
    t0, t1, q0, q1 = co[0][k], co[0][k + 1], co[1][k], co[1][k + 1]
    if t1 > t0 and q1 == q0 and q0 not in (0, len(w6)):
        gaps.append(dict(kind="absent_in_B6J", length=int(t1 - t0), pos129=int(i129 + t0), posB6=int(i6 + q0)))
    if q1 > q0 and t1 == t0 and t0 not in (0, len(w1)):
        gaps.append(dict(kind="absent_in_129S1", length=int(q1 - q0), pos129=int(i129 + t0), posB6=int(i6 + q0)))
big = [g for g in gaps if g["length"] >= 20]
assert len(big) == 1 and big[0]["kind"] == "absent_in_B6J", f"expected one large deletion in B6J, got {big}"
d = big[0]
seg = s129[d["pos129"]: d["pos129"] + d["length"]]
# microhomology: the same gap can be placed this many bases further 5' or 3'
shift_left = 0
while s129[d["pos129"] - 1 - shift_left] == s129[d["pos129"] + d["length"] - 1 - shift_left]:
    shift_left += 1
shift_right = 0
while s129[d["pos129"] + shift_right] == s129[d["pos129"] + d["length"] + shift_right]:
    shift_right += 1

# --- 3. 129S1 last exon ---------------------------------------------------------------------------------------------
q91 = uniprot_seq("Q91WW7")
e9q = uniprot_seq("E9QNZ9")
donor = s129.find(anchor) + 40                      # first intron base after exon 8 in 129S1
ex8_tail = None
hits = []
for m in re.finditer("AG", seg):
    acc = d["pos129"] + m.end()                     # first exon base after the AG
    for k in (0, 1, 2):                             # bases of the split codon left in exon 8
        if k:
            spliced = s129[donor - k: donor] + s129[acc: acc + 200]
        else:
            spliced = s129[acc: acc + 200]
        pep = str(Seq(spliced[: len(spliced) // 3 * 3]).translate()).split("*")[0]
        # the codon spanning the junction and everything after it must equal Q91WW7 from residue L6 (384) on
        if k and pep == q91[L6 - 1:]:
            hits.append((acc, k, pep))
assert len(hits) == 1, f"expected one acceptor reproducing the Q91WW7 C-terminus, got {hits}"
acc129, k_split, pep129 = hits[0]
intronic = acc129 - d["pos129"]                     # segment bases up to and including the AG
coding_total = 3 * len(pep129) + 3 - k_split        # exon-9 coding bases including the stop codon
coding_in_seg = d["length"] - intronic
tail = q91[L6:]                                     # residues 385-413

# --- 4. every genome --------------------------------------------------------------------------------------------------
loc = Align.PairwiseAligner(mode="local", match_score=2, mismatch_score=-3, open_gap_score=-6, extend_gap_score=-1)
qs, qe = d["pos129"] - 300, d["pos129"] + d["length"] + 300
query = s129[qs:qe]
seg_q = (300, 300 + d["length"])
acc_q = acc129 - qs
rows = []
seqs = {}
for g, (label, group) in GENOMES.items():
    s, asm, chrom, start = region(g)
    a = loc.align(query, s)[0]
    qmap = {}                                       # query index -> subject index for aligned bases
    for (q0, q1), (s0, s1) in zip(*a.aligned):
        for off in range(q1 - q0):
            qmap[q0 + off] = s0 + off
    n_seg = sum(1 for i in range(*seg_q) if i in qmap)
    n_id = sum(1 for i in range(*seg_q) if i in qmap and query[i] == s[qmap[i]])
    left = sum(1 for i in range(0, seg_q[0]) if i in qmap)
    right = sum(1 for i in range(seg_q[1], len(query)) if i in qmap)
    frac = n_seg / d["length"]
    if frac >= 0.9:
        call = "present"
    elif frac <= 0.1 and left >= 250 and right >= 250:
        call = "deleted"
    else:
        call = "unresolved"
    pep, acc_dinuc = "", ""
    if call == "present" and acc_q in qmap:
        sa = qmap[acc_q]
        acc_dinuc = s[sa - 2: sa]
        # the first (3 - k_split) bases complete the codon split across the junction; translate from the next base
        f0 = sa + (3 - k_split) % 3
        pep = str(Seq(s[f0: f0 + 120]).translate())
        pep = pep[: pep.index("*") + 1] if "*" in pep else pep
        seqs[g] = s[sa - 40: sa + coding_total]
    gpos = start + qmap[seg_q[0]] if seg_q[0] in qmap else ""
    rows.append(dict(genome=g, label=label, group=group, assembly=asm, call=call, segment_aligned=n_seg,
                     segment_identical=n_id, segment_identity_pct=round(100 * n_id / n_seg, 1) if n_seg else "",
                     flank_left_aligned=left, flank_right_aligned=right, acceptor=acc_dinuc, exon_peptide=pep,
                     segment_start=gpos))

import csv  # noqa: E402
with open(RES / "strain_calls.tsv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
with open(RES / "exon_seqs.fa", "w") as f:
    for g in sorted(seqs):
        f.write(f">{g}\n{seqs[g]}\n")

b6_gap_pos = b6_start + d["posB6"]                  # GRCm39 coordinate of the last base before the gap
out = dict(
    b6_assembly=b6_asm, b6_chrom=b6_chr, s129_assembly=s129_asm,
    b6_protein_length=len(b6_prot), b6_protein_cterm=b6_prot[-12:], b6_cds_end=tl["end"], exon8_end=ex8_end,
    b6_canonical_exons=len(canon["Exon"]),
    b6_stop_reads_into_intron=bool(b6_stop_in_intron), b6_cds_bases_past_exon8=int(tl["end"] - ex8_end),
    b6_stop_codon=b6_stop_codon, b6_exon8_donor=b6_donor, exon8_end_models=ex8_end_n,
    s129_exon8_donor=s129[donor: donor + 2],
    deletion_length=d["length"], deletion_after_grcm39=int(b6_gap_pos - 1), deletion_before_grcm39=int(b6_gap_pos),
    deletion_start_129s1=int(s129_start + d["pos129"]), deletion_end_129s1=int(s129_start + d["pos129"] + d["length"] - 1),
    microhomology_shift_left=shift_left, microhomology_shift_right=shift_right,
    other_gaps_ge20=len(big) - 1, small_gaps=[g for g in gaps if g["length"] < 20],
    segment_seq=seg, segment_intronic_bases=intronic, segment_intronic_seq=seg[:intronic],
    segment_coding_bases=coding_in_seg, exon9_coding_bases=coding_total, exon9_coding_lost_pct=100 * coding_in_seg / coding_total,
    split_codon_bases_in_exon8=k_split, acceptor_129s1=int(s129_start + acc129 - 2),
    q91_length=len(q91), e9qnz9_length=len(e9q), tail_residues=len(tail), tail_seq=tail,
    q91_first384_equals_b6=q91[:L6] == b6_prot, q91_vs_b6_mismatches_1_384=sum(a != b for a, b in zip(q91[:L6], b6_prot)),
    e9q_equals_ensembl_b6=e9q == b6_prot,
)
(RES / "deletion.json").write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
print(json.dumps({k: v for k, v in out.items() if k not in ("small_gaps",)}, indent=1))
for r in rows:
    print(r["label"], r["call"], r["segment_aligned"], r["segment_identity_pct"], r["acceptor"], r["exon_peptide"])
