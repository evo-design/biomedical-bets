"""Shared paths and coordinates for the ebf3-upstream-donor analysis.

Coordinates are GRCh38, 1-based, as Snaptron reports them. EBF3 and WT1 lie on the minus strand, so a junction's
start is its acceptor side (the downstream exon) and its end is the last intron base next to the donor.

EBF3 MANE Select transcript ENST00000440978 (NM_001375380.1), exon 8 = chr10:129873452-129873596.
  MANE (long) donor: junction end 129873451 = c.781+1; c.781+2 = 129873450.
  Upstream (short) donor, 27 nt into exon 8: junction end 129873478 (its +1 base); last exon base 129873479 = c.754.
  Both donors splice to the exon 9 acceptor, junction start 129867913.
  The short donor removes c.755-781 (27 nt), that is residues 252-260 (GTAPSYLEN), in frame.
Negative control: the constitutive EBF3 exon 7 donor, junction 129873597-129877767.
Positive control: WT1 exon 9 KTS donors (9 nt apart, both in frame), shared acceptor at junction start 32389180;
  +KTS (MANE) donor junction end 32391971, -KTS donor junction end 32391980.
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import REPO, DATA, PUBLIC  # noqa: E402

SLUG = "ebf3-upstream-donor"
OWN = DATA / SLUG
SNAP = OWN / "snaptron"
POP = OWN / "population"
STRUCT = OWN / "structure"
ANNOT = OWN / "annotation"
RES = HERE / "results"
FIG = HERE / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG

# locus name -> (Snaptron file stem, shared anchor (junction start), main junction end, alternative junction end)
LOCI = {
    "EBF3": dict(file="EBF3_acc129867913", anchor=129867913, main=129873451, alt=129873478),
    "EBF3_e7ctrl": dict(file="EBF3_acc129873597", anchor=129873597, main=129877767, alt=None),
    "WT1": dict(file="WT1_acc32389180", anchor=32389180, main=32391971, alt=32391980),
}
WINDOW = 30      # "local" junctions: same anchor, end within 30 nt of the main end
MIN_READS = 20   # a unit (donor x tissue, individual x part, or run) is informative with >= 20 local reads
# HDBR (ERP016243) organism parts outside the central nervous system, left out of the prenatal CNS summaries
HDBR_NON_CNS = ("stomach",)

MANE_TX = "ENST00000440978"
VARIANT_POS = {"c.781+1": 129873451, "c.781+2": 129873450}
SHORT_DONOR_POS = {"+1": 129873478, "+2": 129873477}
SEGMENT = (252, 260)   # residues removed by the upstream donor (MANE numbering)
