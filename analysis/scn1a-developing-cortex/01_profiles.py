"""Form donor-level RNA profiles from the Herring matrices and read the Jeffries donor profiles."""
import gzip
import io
from pathlib import Path
import re
import sys
import tarfile

import h5py
import numpy as np
import openpyxl
import pandas as pd
from scipy.sparse import csc_matrix

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA

RAW = DATA / HERE.name
OUT = HERE / "results"
OUT.mkdir(exist_ok=True)
CHANNELS = ["SCN1A", "SCN2A", "SCN8A"]


def donor_metadata():
    # RL2986 is labeled '1y_c' on GEO but was 261 days old per Table S1B.
    # Match by library, since the Individual column is numbered differently in S1C.
    w = openpyxl.load_workbook(RAW / "table1.xlsx", read_only=True)
    lots = {row[1]: row[13] for row in w["C"].values if row[1]}
    rows = {}
    for row in w["B"].values:
        if not isinstance(row[0], int) or not row[1] or str(row[3]).startswith("ga"):
            continue
        days = re.search(r"(\d+)d", str(row[3]))
        age = float(days.group(1)) / 365.25 if days else float(str(row[3]).split("y")[0])
        if age >= 18:
            continue
        for library in row[1].split(", "):
            rows[library] = dict(person=row[0], age=age, area=row[8], lot=lots.get(library, "NA"))
    return rows


def profiles(file):
    raw = io.BytesIO(gzip.decompress(file.read_bytes())) if file.suffix == ".gz" else file
    with h5py.File(raw) as h:
        g = h["matrix"]
        names = [n.decode() for n in g["features"]["name"][:]]
        m = csc_matrix((g["data"][:], g["indices"][:], g["indptr"][:]), shape=tuple(g["shape"][:]))
    symbols = ["SLC17A7", "SATB2", "NEUROD6", "GAD1", "GAD2", "LHX6", "CUX2", "TLE4", "PVALB", *CHANNELS]
    assert all(names.count(k) == 1 for k in symbols)
    counts = m[[names.index(k) for k in symbols]].toarray()
    df = pd.DataFrame(counts.T, columns=symbols)
    df["depth"] = np.asarray(m.sum(axis=0)).ravel()
    df["detected"] = (df.SCN1A > 0).astype(int)

    ex = df.SLC17A7 + df.SATB2 + df.NEUROD6
    inh = df.GAD1 + df.GAD2
    e, i = (ex >= 2) & (inh == 0), (inh >= 2) & (ex == 0)
    lx = i & (df.LHX6 > 0)
    groups = {
        "all": np.ones(len(df), bool),
        "ex": e,
        "lx": lx,
        "inh": i,
        "simple_ex": (df.SLC17A7 > 0) & (inh == 0),
        "simple_lx": (df.GAD1 > 0) & (df.SLC17A7 == 0) & (df.LHX6 > 0),
        "loose_ex": (ex > 0) & (inh == 0),
        "loose_lx": (inh > 0) & (ex == 0) & (df.LHX6 > 0),
        "cux2_ex": e & (df.CUX2 > 0) & (df.TLE4 == 0),
        "tle4_ex": e & (df.TLE4 > 0) & (df.CUX2 == 0),
        "deep_ex": e & (df.depth >= 2000),
        "deep_lx": lx & (df.depth >= 2000),
    }
    fields = ["depth", "detected", "PVALB", *CHANNELS]
    for name, keep in groups.items():
        yield dict(group=name, nuclei=int(keep.sum()), **df.loc[keep, fields].sum().to_dict())


def herring():
    samples = donor_metadata()
    records = []
    manifest = pd.read_table(HERE / "sources.tsv")
    files = [f for f in manifest.file if f.startswith("GSM")]
    assert {f.split("_")[1] for f in files} == set(samples)
    for f in files:
        sample = f.split("_")[1]
        for result in profiles(RAW / f):
            records.append(dict(library=sample, **samples[sample], **result))
    libraries = pd.DataFrame(records)
    libraries.to_csv(OUT / "libraries.tsv", sep="\t", index=False)
    # Sum the two libraries from the same two-year-old before depth normalization.
    grouped = libraries.groupby(["person", "age", "area", "group"], as_index=False)
    people = grouped.agg({key: "sum" for key in ["nuclei", "depth", "detected", "PVALB", *CHANNELS]})
    assert len(people.person.unique()) == 21
    for symbol in CHANNELS + ["PVALB"]:
        people[symbol] = people[symbol] * 1e6 / people.depth
    people.to_csv(OUT / "herring.tsv", sep="\t", index=False)


def jeffries():
    meta = openpyxl.load_workbook(RAW / "sample_information.xlsx", read_only=True)
    ages = {str(r[0]): float(r[2]) for r in list(meta.worksheets[0].values)[1:20] if float(r[2]) < 18}
    people = pd.DataFrame({"age": ages})
    with tarfile.open(RAW / "pfc.clean.cpm.tar.gz") as tar:
        for item in tar:
            if "_unlog." not in item.name:
                continue
            label = item.name.split("_unlog.")[1].removesuffix(".txt")
            if label not in {"ext", "inb", "inb-pv", "inb-sst", "L2-3", "L4", "L5-6", "L5-6-CC"}:
                continue
            matrix = pd.read_csv(tar.extractfile(item), sep="\t", index_col=0)
            assert np.allclose(matrix.sum(), 10000, atol=0.2)
            people[label] = matrix.loc["SCN1A", people.index]
    assert people.shape == (4, 9) and not people.isna().any().any()
    people.index.name = "case"
    people.sort_values("age").to_csv(OUT / "jeffries.tsv", sep="\t")


if __name__ == "__main__":
    herring()
    jeffries()
