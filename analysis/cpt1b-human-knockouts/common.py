"""Shared paths and helpers for analysis/cpt1b-human-knockouts."""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "cpt1b-human-knockouts"
DL = DATA / SLUG / "dl"
RES = HERE / "results"
FIG = HERE / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG
MANE = "ENST00000312108"
VARIANTS = {"splice": "22-50574334-C-T", "stop": "22-50574555-C-A"}


def load(name):
    with open(DL / name) as f:
        return json.load(f)


def write_tsv(df, name):
    RES.mkdir(parents=True, exist_ok=True)
    p = RES / name
    df.to_csv(p, sep="\t", index=False)
    print(f"wrote {p} ({len(df)} rows)", flush=True)
