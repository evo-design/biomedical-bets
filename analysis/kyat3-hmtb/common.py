"""Shared paths and constants for analysis/kyat3-hmtb."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

DL = DATA / "kyat3-hmtb" / "dl"
RES = HERE / "results"
RES.mkdir(exist_ok=True)

# The common KYAT3 haplotype (GRCh38, chromosome 1). For each marker, the allele carried on the haplotype that raises
# plasma 2-hydroxy-4-(methylthio)butanoate (HMTB) in CLSA. rs2765527 is the CLSA lead and the anchor; the others are
# the lead or catalog markers of other studies, in near-complete linkage with it in Europeans (r2 0.97-0.98).
CHROM = "1"
ANCHOR = "rs2765527"
MARKERS = {  # rsid: (position, HMTB-raising allele, other allele)
    "rs2765527": (88960577, "T", "C"),
    "rs1409152": (88952720, "T", "C"),
    "rs3753683": (88961888, "C", "G"),
    "rs12144640": (88946689, "A", "G"),
    "rs3738055": (88961219, "A", "G"),
}
MARKER_ORDER = ["rs2765527", "rs1409152", "rs3753683", "rs12144640", "rs3738055"]
SNP_LO, SNP_HI = 88946689, 88961888          # every marker lies in this span
WIN_LO, WIN_HI = 88850000, 89050000          # locus window for the regional plot
GTEX_VARIANT = "chr1_88960577_T_C_b38"       # GTEx v8 id of rs2765527 (ref T, alt C)
KYAT3_GENCODE = "ENSG00000137944.17"
