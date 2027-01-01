"""Shared paths and helpers for analysis/fbxw8-human-knockouts."""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "fbxw8-human-knockouts"
DL = DATA / SLUG / "dl"
RES = HERE / "results"
FIG = HERE / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG
VID = "12-117010390-CGT-C"     # FBXW8 c.1312_1313del, p.Val438GlnfsTer28 (GRCh38), rs371138207


def load(name):
    with open(DL / name) as f:
        return json.load(f)


def write_tsv(df, name):
    RES.mkdir(parents=True, exist_ok=True)
    p = RES / name
    df.to_csv(p, sep="\t", index=False)
    print(f"wrote {p} ({len(df)} rows)", flush=True)
