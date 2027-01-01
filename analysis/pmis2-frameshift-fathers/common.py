"""Shared paths and helpers for analysis/pmis2-frameshift-fathers."""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "pmis2-frameshift-fathers"
DL = DATA / SLUG / "dl"
RES = HERE / "results"
FIG = HERE / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG

# PMIS2 c.69del (rs144944215): GRCh38 19-35586327-CT-C, GRCh37 19:36077229 CT>C; the deletion removes the T at
# 35586328 (GRCh38) after a run of seven C.
VARIANT38 = ("19", 35586327, "CT", "C")
VARIANT37 = ("19", 36077229, "CT", "C")
MU = (1.5, 1.77)  # assumed mean number of children fathered by men without the allele (range for the sterile model)


def write_tsv(df, name):
    RES.mkdir(parents=True, exist_ok=True)
    df.to_csv(RES / name, sep="\t", index=False, float_format="%.6g")


def load_json(p):
    with open(p) as fh:
        return json.load(fh)
