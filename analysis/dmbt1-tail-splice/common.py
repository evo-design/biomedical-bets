"""Shared paths and coordinates for the dmbt1-tail-splice analysis."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO, DATA  # noqa: E402

SLUG = "dmbt1-tail-splice"
A = REPO / "analysis" / SLUG
RES = A / "results"
FIG = A / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG
D = DATA / SLUG
RES.mkdir(parents=True, exist_ok=True)

# Human DMBT1 (GRCh38, plus strand). Snaptron junction coordinates are the first and last intron bases.
# incoming: the junction into the terminal coding exon (exon 122643122-122643394); tail: the terminal-exon donor
# (first intron base 122643395) joined to the acceptor of the candidate membrane-tail exon (first exon base 122645052).
HUMAN = dict(chrom="chr10", incoming=(122640450, 122643121), tail=(122643395, 122645051),
             gene_start=122560000, donor_max=122643403, acc_win=(122644900, 122645300),
             tx_end=122643740, down_max=122693740, donor=122643395)
# Mouse Dmbt1 (GRCm38/mm10 coordinates used by Snaptron srav1m): incoming junction from RefSeq NM_007769.3
MOUSE = dict(chrom="chr7", incoming=(131116987, 131119406), tail=(131119679, 131121068),
             gene_start=131032000, donor_max=131119683, acc_win=(131120900, 131121300),
             tx_end=131121628, down_max=131169684, donor=131119679)

HUMAN_COMPS = ["srav3h", "gtexv2", "tcgav2", "srav2", "gtex", "tcga", "encode1159"]
COMPS = HUMAN_COMPS + ["srav1m"]
COORD = {c: HUMAN for c in HUMAN_COMPS}
COORD["srav1m"] = MOUSE
LABEL = {"srav3h": "SRA (recount3)", "gtexv2": "GTEx v8 (recount3)", "tcgav2": "TCGA (recount3)",
         "srav2": "SRA (Rail-RNA)", "gtex": "GTEx v6 (Rail-RNA)", "tcga": "TCGA (Rail-RNA)",
         "encode1159": "ENCODE (recount3)", "srav1m": "Mouse SRA (recount3)"}
MIN_INCOMING = 100   # a run is informative with at least 100 reads on the incoming junction
