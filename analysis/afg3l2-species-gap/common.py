"""Shared settings for analysis/afg3l2-species-gap."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA as _DATA, PUBLIC  # noqa: E402

DATA = _DATA / "afg3l2-species-gap"
WORK = DATA / "work"
ORCS = WORK / "orcs"          # screens extracted from the BioGRID ORCS archives by compute.sbatch
HG38 = PUBLIC / "hg38" / "hg38.fa"
RES = HERE / "results"
FIG = HERE / "figures"

GENE, PARALOG = "AFG3L2", "Afg3l1"
AFG3L1_MOUSE_ENTREZ = 114896   # mouse Afg3l1 has no human 1:1 partner (human AFG3L1P is a pseudogene)
AFG3L2_MOUSE_ENTREZ = 69597
THRESH = 0.5                   # a line "depends" on a gene if its scaled score is at least half the core-essential median

# Mouse screens (BioGRID ORCS id -> cell line, panel, score column, transform). Lawson et al. 2020 screened each line
# at two time points; the line value is the mean of the two scaled scores.
MOUSE = {
    1259: ("RenCa", "Lawson_mTKO", 1, None), 1260: ("RenCa", "Lawson_mTKO", 1, None),
    1261: ("4T1", "Lawson_mTKO", 1, None), 1262: ("4T1", "Lawson_mTKO", 1, None),
    1263: ("CT26", "Lawson_mTKO", 1, None), 1264: ("CT26", "Lawson_mTKO", 1, None),
    1265: ("EMT6", "Lawson_mTKO", 1, None), 1266: ("EMT6", "Lawson_mTKO", 1, None),
    1267: ("MC38-OVA", "Lawson_mTKO", 1, None), 1268: ("MC38-OVA", "Lawson_mTKO", 1, None),
    1269: ("B16", "Lawson_mTKO", 1, None), 1270: ("B16", "Lawson_mTKO", 1, None),
    2488: ("YUMM1.7", "Uijttewaal2024", 1, None),
    81: ("Ba/F3", "Wang2017", 1, None), 82: ("Ba/F3", "Wang2017", 1, None),
    578: ("JM8 ESC", "Tzelepis2016", 1, "neglog10"), 579: ("JM8 ESC", "Tzelepis2016", 1, "neglog10"),
    345: ("NIH/3T3", "Breslow2018", 2, None),
    2477: ("R1 ESC", "Ruan2023", 5, None),
    1483: ("Treg", "Loo2020", 3, None),
    2170: ("4T1", "Martin2021", 5, None),
    2176: ("CT26", "Martin2021", 2, None),
}
# Score type of the column used, as named in the ORCS 2.0.19 screen index (SCORE.<n>_TYPE); 01_screens.py stops if the
# index disagrees. Screens not listed (the Lawson mTKO, human TKO, and Vero screens) use BAGEL Bayes factors.
SCORE_TYPE = {2488: "Log2FC", 81: "CRISPR Score (CS)", 82: "CRISPR Score (CS)", 578: "MaGeCK Score",
              579: "MaGeCK Score", 345: "CasTLE Effect", 2477: "Log2FC", 1483: "Log2FC", 2170: "Log2FC",
              2176: "Log2FC"}
# Human Toronto KnockOut (TKO) library screens scored with BAGEL (Bayes factors), like the mouse mTKO screens.
HUMAN_TKO = {16: "HCT116", 17: "HeLa", 27: "143B", 28: "RPE1", 29: "DLD-1", 141: "HPAF-II", 142: "PaTu8988s",
             143: "AsPC-1", 2061: "Calu-3", 2062: "HEK293-AT", 2063: "HuH-7", 2064: "UM-UC-4",
             1857: "HEK293A", 1020: "G549NS", 1021: "G583NS", 1022: "G523NS", 1023: "G564NS", 1024: "G477NS",
             1025: "G432NS", 1026: "G440NS", 1027: "G472NS", 1028: "G510NS", 1029: "G361NS"}
NONCANCER_HUMAN = {"RPE1", "HEK293-AT", "HEK293A"}
VERO = 2065   # African green monkey Vero E6, TKOv3, Bayes factors (official symbols)

# hg38 loci for the genome check (1-based, inclusive)
LOCI = {"AFG3L1P": ("chr16", 89960001, 90010000), "AFG3L2": ("chr18", 12300001, 12400000)}
