"""Paths and small helpers for analysis/aldh16a1-dera."""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "aldh16a1-dera"
A = REPO / "analysis" / SLUG
DL = DATA / SLUG / "dl"
PREP = DATA / SLUG / "prep"
RES = A / "results"
FIG = A / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG

PARTNER, CLIENT = "ALDH16A1", "DERA"     # the proposed limiting partner and the protein it may set
CONTROL = "HPRT1"                        # earlier proposed partner of ALDH16A1 (gout model)


def write_tsv(df, name):
    RES.mkdir(parents=True, exist_ok=True)
    df.to_csv(RES / name, sep="\t", index=False, float_format="%.6g")


def read_tsv(name):
    return pd.read_table(RES / name)


def dump_json(obj, path):
    path.write_text(json.dumps(obj, indent=1, sort_keys=True) + "\n")
