"""Per-cell raw counts of selected genes, plus total counts, from a CZ CELLxGENE h5ad file.

    python3 analysis/fmo3-islet-stroma/01_extract_cxg.py <name>

<name> is islet48 (48-donor islet atlas), hpap (HPAP islets) or tms (Tabula Muris Senis pancreas, mouse). The matrix
is read in row chunks from raw/X (raw counts), so memory stays small. Writes DATA/fmo3-islet-stroma/work/cells_<name>.tsv.gz
with one row per cell: donor, cell type, tissue, disease, age, total counts and the counts of each selected gene.
"""
import re
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

DL = DATA / "fmo3-islet-stroma" / "dl" / "cxg"
WORK = DATA / "fmo3-islet-stroma" / "work"
FILES = {
    "islet48": "islet48_464a2c70-ebab-48c2-818d-be44c0a9c29e.h5ad",
    "hpap": "hpap_b984e7ba-cc0f-4fb4-a18d-af7f4aff55a7.h5ad",
    "tms": "tms_pancreas_ss2_5b9778d0-b584-4b40-a288-e9aec89f74e9.h5ad",
}
HUMAN = {"FMO1": "ENSG00000010932", "FMO2": "ENSG00000094963", "FMO3": "ENSG00000007933", "FMO5": "ENSG00000131781",
         "INS": "ENSG00000254647", "IAPP": "ENSG00000121351", "GCG": "ENSG00000115263", "SST": "ENSG00000157005",
         "GLP1R": "ENSG00000112164", "PDGFRB": "ENSG00000113721", "COL1A1": "ENSG00000108821", "DCN": "ENSG00000011465",
         "PECAM1": "ENSG00000261371"}
MOUSE = ["Fmo1", "Fmo3", "Fmo5", "Ins1", "Ins2", "Iapp", "Glp1r", "Pdgfrb", "Col1a1"]
OBS = ["donor_id", "cell_type", "tissue", "suspension_type", "development_stage", "disease", "sex"]


def col(node):
    """Decode an AnnData obs/var column (categorical or plain)."""
    if isinstance(node, h5py.Group):
        cats = node["categories"][:]
        cats = cats.astype(str) if cats.dtype.kind in "SO" else cats
        codes = node["codes"][:]
        out = np.array(cats, dtype=object)[np.clip(codes, 0, None)]
        out[codes < 0] = "NA"
        return out
    v = node[:]
    return v.astype(str) if v.dtype.kind in "SO" else v


def age_years(stage):
    m = re.match(r"^(\d+)-year-old", str(stage))
    return float(m.group(1)) if m else np.nan


def main(name):
    path = DL / FILES[name]
    with h5py.File(path, "r") as f:
        grp = f["raw"] if "raw" in f else f
        X = grp["X"]
        assert X.attrs["encoding-type"] == "csr_matrix", X.attrs["encoding-type"]
        var = grp["var"]
        ids = np.array([str(v).split(".")[0] for v in col(var["_index"])])
        names = np.array([str(v) for v in col(var["feature_name"])]) if "feature_name" in var else ids
        genes = {}
        if name == "tms":
            for g in MOUSE:
                hit = np.flatnonzero(names == g)
                if len(hit) != 1:
                    raise SystemExit(f"{name}: gene {g} matched {len(hit)} rows")
                genes[g] = int(hit[0])
        else:
            for g, e in HUMAN.items():
                hit = np.flatnonzero(ids == e)
                if len(hit) != 1:
                    print(f"WARNING {name}: {g} ({e}) matched {len(hit)} rows; column left out", flush=True)
                    continue
                genes[g] = int(hit[0])
        order = sorted(genes.items(), key=lambda kv: kv[1])
        want = np.array([v for _, v in order])
        gnames = [k for k, _ in order]
        indptr = X["indptr"][:]
        n = len(indptr) - 1
        res = np.zeros((n, len(want)))
        total = np.zeros(n)
        nonint = 0
        step = 10000
        for i in range(0, n, step):
            j = min(n, i + step)
            a, b = indptr[i], indptr[j]
            d = X["data"][a:b].astype(np.float64)
            ind = X["indices"][a:b]
            rows = np.repeat(np.arange(i, j), np.diff(indptr[i:j + 1]))
            nonint += int((d != np.floor(d)).sum())
            total[i:j] = np.bincount(rows - i, weights=d, minlength=j - i)
            m = np.isin(ind, want)
            if m.any():
                np.add.at(res, (rows[m], np.searchsorted(want, ind[m])), d[m])
        print(f"{name}: {n} cells, non-integer values in raw matrix: {nonint}", flush=True)
        obs = {c: col(f["obs"][c]) for c in OBS if c in f["obs"]}
    df = pd.DataFrame(obs)
    df["age_years"] = [age_years(s) for s in df["development_stage"]]
    df = df.drop(columns=["development_stage"])
    df["total"] = total
    for k, g in enumerate(gnames):
        df[g] = res[:, k]
    donors = sorted(df["donor_id"].unique())
    df["donor"] = df["donor_id"].map({d: f"D{k + 1:02d}" for k, d in enumerate(donors)})
    df = df.drop(columns=["donor_id"])
    WORK.mkdir(parents=True, exist_ok=True)
    df.to_csv(WORK / f"cells_{name}.tsv.gz", sep="\t", index=False, float_format="%.6g")
    print(df.groupby("cell_type")[gnames[:4]].sum().to_string(), flush=True)


if __name__ == "__main__":
    main(sys.argv[1])
