"""FMO3 and age in human islets: laser-captured islets of donors aged 1 to 81 years, and stellate cells and whole-islet
pseudobulk in the 48-donor islet single-cell data.

    python3 analysis/fmo3-age-rise/02_islets.py

Writes results/lcm_islets.tsv (one row per donor: age, FMO3), results/islet48_donors.tsv (per donor: age, pooled FMO3
CPM in stellate cells and in all islet cells), results/islet48_share.tsv (share of FMO3 counts by cell type) and results/islet_age_tests.tsv (Spearman correlations).
"""
import re
import sys
import warnings
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

warnings.filterwarnings("ignore", module="openpyxl")
A = Path(__file__).resolve().parent
R = A / "results"
R.mkdir(exist_ok=True)
DL = DATA / "fmo3-age-rise" / "dl"
FMO3 = "ENSG00000007933"
ADULT = 18  # adults: donors aged 18 years or more

# laser-captured islets (normalized expression; donor rows on top of the sheet)
x = pd.read_excel(DL / "plos" / "pone.0247888.s001.xlsx", header=None)
ids = x.iloc[0, 2:].astype(str).values
age = x.iloc[1, 2:].astype(float).values
group = x.iloc[4, 2:].astype(str).values
genes = x.iloc[6:, 0].astype(str).values
row = np.flatnonzero(genes == "FMO3")
assert len(row) == 1, "FMO3 row not found once in the islet table"
fmo3 = x.iloc[6 + row[0], 2:].astype(float).values
L = pd.DataFrame({"donor": [f"L{k + 1:02d}" for k in range(len(ids))], "age": age, "group": group, "FMO3": fmo3})
L = L.sort_values(["age", "donor"]).reset_index(drop=True)
L.to_csv(R / "lcm_islets.tsv", sep="\t", index=False, float_format="%.6g")


def col(node):
    if isinstance(node, h5py.Group):
        cats = node["categories"][:]
        cats = cats.astype(str) if cats.dtype.kind in "SO" else cats
        codes = node["codes"][:]
        out = np.array(cats, dtype=object)[np.clip(codes, 0, None)]
        out[codes < 0] = "NA"
        return out
    v = node[:]
    return v.astype(str) if v.dtype.kind in "SO" else v


# 48-donor islet single-cell data: FMO3 and total counts per cell from the raw matrix
with h5py.File(DL / "cxg" / "islet48_464a2c70-ebab-48c2-818d-be44c0a9c29e.h5ad", "r") as f:
    grp = f["raw"] if "raw" in f else f
    Xm = grp["X"]
    vid = np.array([str(v).split(".")[0] for v in col(grp["var"]["_index"])])
    gi = int(np.flatnonzero(vid == FMO3)[0])
    indptr = Xm["indptr"][:]
    n = len(indptr) - 1
    fm, tot = np.zeros(n), np.zeros(n)
    for i in range(0, n, 10000):
        j = min(n, i + 10000)
        a, b = indptr[i], indptr[j]
        d = Xm["data"][a:b].astype(np.float64)
        ind = Xm["indices"][a:b]
        rows = np.repeat(np.arange(i, j), np.diff(indptr[i:j + 1]))
        tot[i:j] = np.bincount(rows - i, weights=d, minlength=j - i)
        m = ind == gi
        np.add.at(fm, rows[m], d[m])
    obs = pd.DataFrame({c: col(f["obs"][c]) for c in ["donor_id", "cell_type", "development_stage", "disease"]})
obs["fmo3"], obs["total"] = fm, tot
obs["age"] = [float(re.match(r"^(\d+)-year-old", s).group(1)) if re.match(r"^(\d+)-year-old", s) else np.nan
              for s in obs["development_stage"]]
donors = sorted(obs["donor_id"].unique())
obs["donor"] = obs["donor_id"].map({d: f"D{k + 1:02d}" for k, d in enumerate(donors)})
rows = []
for dn, s in obs.groupby("donor"):
    st = s[s.cell_type == "pancreatic stellate cell"]
    rows.append(dict(donor=dn, age=s["age"].iloc[0], disease=s["disease"].iloc[0], n_cells=len(s), n_stellate=len(st),
                     stellate_cpm=st["fmo3"].sum() / st["total"].sum() * 1e6 if len(st) else np.nan,
                     islet_cpm=s["fmo3"].sum() / s["total"].sum() * 1e6))
D = pd.DataFrame(rows)
D.to_csv(R / "islet48_donors.tsv", sep="\t", index=False, float_format="%.6g")
share = obs.groupby("cell_type")["fmo3"].sum() / obs["fmo3"].sum()
share.rename("fmo3_share").to_csv(R / "islet48_share.tsv", sep="\t", float_format="%.6g")

tests = []
for label, a, b in [("lcm_all", L.age, L.FMO3), ("lcm_adults", L.age[L.age >= ADULT], L.FMO3[L.age >= ADULT]),
                    ("lcm_21plus", L.age[L.age >= 21], L.FMO3[L.age >= 21]),
                    ("islet48_stellate", D.age[D.n_stellate > 0], D.stellate_cpm[D.n_stellate > 0]),
                    ("islet48_pseudobulk", D.age, D.islet_cpm)]:
    r = spearmanr(a, b)
    tests.append(dict(test=label, n=len(a), age_min=float(np.min(a)), age_max=float(np.max(a)), rho=r.correlation,
                      p=r.pvalue))
pd.DataFrame(tests).to_csv(R / "islet_age_tests.tsv", sep="\t", index=False, float_format="%.6g")
print(pd.DataFrame(tests).to_string())
