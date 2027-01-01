"""Shared paths and helpers for analysis/alk7-adipocyte-address."""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "alk7-adipocyte-address"
DL = DATA / SLUG            # downloads (fetch_data.sh) and large intermediates
INT = DL / "intermediate"   # written by 01_extract.py
RES = HERE / "results"      # small result tables
FIG = HERE / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG
for d in (INT, RES, FIG):
    d.mkdir(parents=True, exist_ok=True)

# Adipocyte clusters in HPA v26 are those whose cell type is "adipocytes" (six clusters in four tissues).
HPA_TARGET = "adipocytes"
HPA_PSEUDO = 10.0      # nCPM added to both sides of the HPA margin
EMONT_TARGET = "adipocyte"
EMONT_PSEUDO = 0.1     # CP10K added to both sides of the Emont margin
EMONT_MIN_NUCLEI = 100 # comparator cell types need at least this many nuclei
# Five adipocyte markers used to calibrate the ranking, and a leukocyte negative control.
CALIBRATORS = ["AQP7", "SLC7A10", "ADRB3", "CD36", "SLC2A4"]
NEGATIVE = "PTPRC"


def write_json(path, obj):
    """Write a JSON file with sorted keys and floats rounded to 6 significant digits."""
    def rnd(x):
        if isinstance(x, float):
            return float(f"{x:.6g}")
        if isinstance(x, dict):
            return {k: rnd(v) for k, v in x.items()}
        if isinstance(x, (list, tuple)):
            return [rnd(v) for v in x]
        return x
    Path(path).write_text(json.dumps(rnd(obj), indent=1, sort_keys=True) + "\n")


def write_tsv(df, path, index=False):
    df.to_csv(path, sep="\t", index=index, float_format="%.6g")
