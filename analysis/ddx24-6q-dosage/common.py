"""Paths and small helpers for analysis/ddx24-6q-dosage."""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "ddx24-6q-dosage"
A = REPO / "analysis" / SLUG
DL = DATA / SLUG / "dl"
PREP = DATA / SLUG / "prep"
RES = A / "results"
FIG = A / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG

TARGET, ARM = "DDX24", "6q"              # the protein and the chromosome arm whose dosage it may follow
CANDIDATES = ["TSPYL1", "HDAC2"]         # the two 6q transcripts most tied to DDX24 protein


def write_tsv(df, name):
    RES.mkdir(parents=True, exist_ok=True)
    df.to_csv(RES / name, sep="\t", index=False, float_format="%.6g")


def read_tsv(name):
    return pd.read_table(RES / name)


def dump_json(obj, path):
    path.write_text(json.dumps(obj, indent=1, sort_keys=True) + "\n")
