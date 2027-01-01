"""Shared paths and helpers for analysis/angpt2-diabetes-artefact."""
import gzip
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "angpt2-diabetes-artefact"
DL = DATA / SLUG / "dl"          # downloads (fetch_data.sh)
RES = HERE / "results"           # small result tables
FIG = HERE / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG

LEAD = "8_9326154_A_G"           # rs4841133 (GRCh38); GRCh37 8:9,183,664
LEAD_RS = "rs4841133"
LEAD37 = 9183664


def write_tsv(df, path):
    """Write a table with integral float columns as integers and other floats with 6 significant digits."""
    df = df.copy()
    for c in df.columns:
        if df[c].dtype.kind == "f":
            v = df[c].dropna()
            if len(v) and (v == v.round()).all() and (v.abs() >= 1000).any():
                df[c] = df[c].astype("Int64")
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, sep="\t", index=False, lineterminator="\n", float_format="%.6g")
    print(f"wrote {path.relative_to(REPO)} ({len(df)} rows)", flush=True)


def ot_json(name):
    d = json.load(open(DL / "opentargets" / name))
    if d.get("errors"):
        raise RuntimeError(f"GraphQL errors in {name}: {d['errors']}")
    return d["data"]


def finngen(name):
    """FinnGen R12 region extract with its header ('#chrom' first column)."""
    import pandas as pd
    with gzip.open(DL / "finngen" / name, "rt") as f:
        df = pd.read_csv(f, sep="\t", dtype={"#chrom": str})
    df = df.rename(columns={"#chrom": "chrom"})
    if df.empty:
        raise RuntimeError(f"no rows in {name}")
    df["id"] = df["chrom"] + "_" + df["pos"].astype(str) + "_" + df["ref"] + "_" + df["alt"]
    return df


def gene_tss(symbol):
    g = json.load(open(DL / "ensembl" / f"gene_{symbol}.json"))
    return g["seq_region_name"], (g["end"] if g["strand"] == -1 else g["start"]), g["start"], g["end"], g["strand"]
