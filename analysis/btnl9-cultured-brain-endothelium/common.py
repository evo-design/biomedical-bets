"""Shared settings for the btnl9-cultured-brain-endothelium analysis: paths, gene panels, and small helpers."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "btnl9-cultured-brain-endothelium"
IN = DATA / SLUG
AN = REPO / "analysis" / SLUG
RES = AN / "results"
RES.mkdir(parents=True, exist_ok=True)

GENE = "BTNL9"
CONTROLS = ["ITGA10", "MGST2"]  # proteins that the cultured cells do make, as a detection control
# Comparison panels of published marker genes: capillary endothelium, blood-brain barrier, and pan-endothelial.
CAPILLARY = ["RGCC", "CA4", "RBP7", "CD36", "KDR", "FLT1", "AQP1", "CD300LG", "GPIHBP1", "FABP4"]
BBB = ["CLDN5", "MFSD2A", "SLC2A1", "SLC7A5", "SLC16A1", "LSR", "ABCB1", "ABCG2", "TFRC", "SLCO1A2", "SLC38A5",
       "ITM2A"]
PAN_EC = ["PECAM1", "CDH5", "VWF", "TIE1", "TEK", "ENG", "ICAM2", "ESAM"]
PANELS = {"capillary": CAPILLARY, "BBB": BBB, "pan_EC": PAN_EC}


def log(*a):
    print(*a, flush=True)


def write(df, name):
    df.to_csv(RES / name, sep="\t", index=False, float_format="%.6g", lineterminator="\n")
    log(f"wrote results/{name} ({len(df)} rows)")
