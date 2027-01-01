"""Shared constants and paths for analysis/fignl1-nbn-mouse."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA as _DATA  # noqa: E402

DATA = _DATA / "fignl1-nbn-mouse"
WORK = DATA / "work"
ORCS = WORK / "orcs"
RES = HERE / "results"
FIG = HERE / "figures"

THRESH = 0.5  # scaled score >= 0.5 marks a fitness dependency (0 = nonessential, 1 = common essential)

# Genes tracked across all platforms (primary pair, MRN partners, RNase H controls, and Ku/AFG3L2 direction controls)
GENES = [
    "FIGNL1", "NBN", "RAD50", "MRE11", "FIRRM",
    "RNASEH2A", "RNASEH2B", "RNASEH2C", "RNASEH1",
    "XRCC5", "XRCC6", "AFG3L2",
]

MOUSE_SYMS = {
    "FIGNL1": "Fignl1", "NBN": "Nbn", "RAD50": "Rad50", "MRE11": "Mre11a",
    "FIRRM": "Firrm", "RNASEH2A": "Rnaseh2a", "RNASEH2B": "Rnaseh2b",
    "RNASEH2C": "Rnaseh2c", "RNASEH1": "Rnaseh1",
    "XRCC5": "Xrcc5", "XRCC6": "Xrcc6", "AFG3L2": "Afg3l2",
}

# Mouse CRISPR screens in BioGRID ORCS 2.0.19: screen_id -> (line, panel, score_col, is_last_timepoint, transform)
MOUSE_SCREENS = {
    1259: ("RenCa", "Lawson_mTKO", "SCORE.1", False, None),
    1260: ("RenCa", "Lawson_mTKO", "SCORE.1", True, None),
    1261: ("4T1", "Lawson_mTKO", "SCORE.1", False, None),
    1262: ("4T1", "Lawson_mTKO", "SCORE.1", True, None),
    1263: ("CT26", "Lawson_mTKO", "SCORE.1", False, None),
    1264: ("CT26", "Lawson_mTKO", "SCORE.1", True, None),
    1265: ("EMT6", "Lawson_mTKO", "SCORE.1", False, None),
    1266: ("EMT6", "Lawson_mTKO", "SCORE.1", True, None),
    1267: ("MC38-OVA", "Lawson_mTKO", "SCORE.1", False, None),
    1268: ("MC38-OVA", "Lawson_mTKO", "SCORE.1", True, None),
    1269: ("B16-MO4", "Lawson_mTKO", "SCORE.1", False, None),
    1270: ("B16-MO4", "Lawson_mTKO", "SCORE.1", True, None),
    81: ("Ba/F3", "Wang2017", "SCORE.1", True, None),
    82: ("Ba/F3", "Wang2017", "SCORE.1", True, None),
    83: ("Ba/F3", "Wang2017", "SCORE.1", True, None),
    84: ("Ba/F3", "Wang2017", "SCORE.1", True, None),
    578: ("JM8 ESC", "Tzelepis2016", "SCORE.1", True, "neglog10"),
    579: ("JM8 ESC", "Tzelepis2016", "SCORE.1", True, "neglog10"),
    345: ("NIH/3T3", "Breslow2018", "SCORE.2", True, None),
    2477: ("R1 ESC", "Ruan2023", "SCORE.5", True, None),
    1483: ("Treg", "Loo2020", "SCORE.3", True, None),
    2488: ("YUMM1.7", "Uijttewaal2024", "SCORE.1", True, None),
}

# Human Toronto KnockOut (TKO) BAGEL screens in BioGRID ORCS 2.0.19: screen_id -> (line, group)
# Five HEK293-derived screens (four HEK293A screens from Feng 2022, 1857-1860, and one HEK293-ACE2-TMPRSS2 screen from
# Chan 2022, 2062) are pooled as one line, "HEK293". RPE1 (hTERT-immortalized) and HEK293 (adenovirus-transformed)
# form the "noncancer" group.
HUMAN_TKO = {
    16: ("HCT116", "carcinoma_sarcoma"),
    17: ("HeLa", "carcinoma_sarcoma"),
    27: ("143B", "carcinoma_sarcoma"),
    28: ("RPE1", "noncancer"),
    29: ("DLD1", "carcinoma_sarcoma"),
    141: ("HPAF-II", "carcinoma_sarcoma"),
    142: ("PaTu8988s", "carcinoma_sarcoma"),
    143: ("AsPC-1", "carcinoma_sarcoma"),
    1020: ("G549NS", "GBM_NS"),
    1021: ("G583NS", "GBM_NS"),
    1022: ("G523NS", "GBM_NS"),
    1023: ("G564NS", "GBM_NS"),
    1024: ("G477NS", "GBM_NS"),
    1025: ("G432NS", "GBM_NS"),
    1026: ("G440NS", "GBM_NS"),
    1027: ("G472NS", "GBM_NS"),
    1028: ("G510NS", "GBM_NS"),
    1029: ("G361NS", "GBM_NS"),
    1030: ("HF7450", "GBM_NS"),
    1031: ("HF6562", "GBM_NS"),
    1857: ("HEK293", "noncancer"),
    1858: ("HEK293", "noncancer"),
    1859: ("HEK293", "noncancer"),
    1860: ("HEK293", "noncancer"),
    2061: ("Calu-3", "carcinoma_sarcoma"),
    2062: ("HEK293", "noncancer"),
    2063: ("HuH-7", "carcinoma_sarcoma"),
    2064: ("UM-UC-4", "carcinoma_sarcoma"),
}
