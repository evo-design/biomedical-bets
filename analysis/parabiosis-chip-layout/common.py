"""Shared paths and GEO readers for analysis/parabiosis-chip-layout."""
import gzip
import re
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA as _DATA  # noqa: E402

SLUG = "parabiosis-chip-layout"
DATA = _DATA / SLUG
GEO = DATA / "geo"
RRBS = DATA / "rrbs"
MEER = DATA / "meer" / "elife-40675-supp3-v2.xlsx"
RES = HERE / "results"
RES.mkdir(exist_ok=True)
P_SM = GEO / "GSE224361_series_matrix.txt.gz"
P_BETA = GEO / "GSE224361_ParabiosisGEObeta_updated.csv.gz"
M_SM = GEO / "GSE223748_series_matrix.txt.gz"
M_BETA = GEO / "GSE223748_datBetaNormalized.csv.gz"
R_SM = GEO / "GSE224442_series_matrix.txt.gz"
LONG = ["OldHet", "OldIso", "OldHetRec", "OldIsoRec", "YoungHet", "YoungIso", "YoungHetRec", "YoungIsoRec"]
SHORT = ["ST_OldHet", "ST_OldIso", "ST_YoungIso"]
ISO = ["YoungIso", "YoungIsoRec", "OldIso", "OldIsoRec"]


def read_sm(path):
    """Sample rows of a GEO series matrix (header lines only) and the series-matrix data table (list of rows)."""
    rows, table, in_table = {}, [], False
    with gzip.open(path, "rt", errors="replace") as fh:
        for line in fh:
            if line.startswith("!series_matrix_table_begin"):
                in_table = True
                continue
            if line.startswith("!series_matrix_table_end"):
                break
            if in_table:
                table.append(line.rstrip("\n").split("\t"))
                continue
            if line.startswith("!Sample_"):
                parts = line.rstrip("\n").split("\t")
                key, k, i = parts[0], parts[0], 1
                while k in rows:
                    i += 1
                    k = f"{key}_{i}"
                rows[k] = [p.strip('"') for p in parts[1:]]
    return pd.DataFrame(rows), table


def chars(df):
    """Characteristics columns ("key: value") of a series-matrix sample table as a key-by-sample frame."""
    out = pd.DataFrame(index=df.index)
    for c in [c for c in df.columns if c.startswith("!Sample_characteristics_ch1")]:
        keys = df[c].str.split(":", n=1).str[0].str.strip()
        for key in keys.dropna().unique():
            if key:
                m = keys == key
                out.loc[m, key] = df[c][m].str.split(":", n=1).str[1].str.strip()
    return out


def array_samples():
    """GSE224361 samples: GSM, tissue, mouse label, group, chronological age, Sentrix ID and chip (from IDAT names)."""
    pm, table = read_sm(P_SM)
    pc = chars(pm)
    idat = [c for c in pm.columns if c.startswith("!Sample_supplementary_file")]

    def sentrix(row):
        for c in idat:
            m = re.search(r"_(\d{10,12})_(R\d{2}C\d{2})_(Grn|Red)\.idat", row[c])
            if m:
                return m.group(1) + "_" + m.group(2)
        return None
    meta = pd.DataFrame({"gsm": pm["!Sample_geo_accession"], "tissue": pc["tissue"], "mouse": pc["mouse id"],
                         "chron_years": pc["age (years)"].astype(float)})
    meta["sentrix"] = pm.apply(sentrix, axis=1)
    meta["chip"] = meta.sentrix.str.split("_").str[0]
    meta["group"] = meta.mouse.str.replace(r"\d+$", "", regex=True)
    if meta.sentrix.isna().any():
        raise RuntimeError("Sentrix ID missing for some GSE224361 samples")
    return meta, table
