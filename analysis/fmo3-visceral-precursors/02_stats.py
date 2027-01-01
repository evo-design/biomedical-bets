"""Precursor and adipocyte FMO3 within donors, and FMO3 by cell type, in adipose single-nucleus data.

    python3 analysis/fmo3-visceral-precursors/02_stats.py

Nuclei only (the subcutaneous cells of the Emont data are excluded). For each donor with at least MIN_N precursor and
MIN_N adipocyte nuclei in a depot, FMO3 is compared per million counts (pooled: summed FMO3 counts over summed counts
of all genes) and per nucleus (summed FMO3 counts over the number of nuclei), with two-sided sign tests.

Writes results/donor_pairs.tsv, results/sign_tests.tsv, results/celltypes.tsv and results/files.tsv (cells per file).
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import binomtest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

A = Path(__file__).resolve().parent
R = A / "results"
R.mkdir(exist_ok=True)
WORK = DATA / "fmo3-visceral-precursors" / "work"
MIN_N = 20  # minimum precursor and adipocyte nuclei per donor
SETS = [("emont_omental", "emont", "omental fat pad", "preadipocyte", "adipocyte"),
        ("laz_visceral", "laz_visceral", "visceral fat", "mesenchymal stem cell of adipose tissue",
         "adipocyte of omentum tissue"),
        ("emont_subcutaneous", "emont", "subcutaneous adipose tissue", "preadipocyte", "adipocyte"),
        ("laz_subcutaneous", "laz_subcutaneous", "subcutaneous adipose tissue", "mesenchymal stem cell of adipose tissue",
         "subcutaneous adipocyte")]
GENES = ["FMO3", "ADIPOQ", "PLIN1", "PDGFRA", "DCN", "MSLN"]

cells = {k: pd.read_csv(WORK / f"cells_{k}.tsv.gz", sep="\t", low_memory=False)
         for k in ["emont", "laz_visceral", "laz_subcutaneous"]}
pd.DataFrame({"file": list(cells), "rows": [len(v) for v in cells.values()],
              "donors": [v.donor.nunique() for v in cells.values()]}).to_csv(R / "files.tsv", sep="\t", index=False)
pairs, tests, types = [], [], []
for name, src, tissue, pre, adi in SETS:
    d = cells[src]
    d = d[(d.tissue == tissue) & (d.suspension_type == "nucleus")]
    assert len(d), name
    # FMO3 and markers by cell type over all donors
    g = d.groupby("cell_type")
    ct = pd.DataFrame({"nuclei": g.size(), "donors": g["donor"].nunique(), "total": g["total"].sum(),
                       "FMO3_pos": g["FMO3"].apply(lambda s: int((s > 0).sum()))})
    for gn in GENES:
        ct[gn + "_counts"] = g[gn].sum()
        ct[gn + "_cpm"] = ct[gn + "_counts"] / ct["total"] * 1e6
    ct["FMO3_per_nucleus"] = ct["FMO3_counts"] / ct["nuclei"]
    ct["FMO3_share"] = ct["FMO3_counts"] / ct["FMO3_counts"].sum()
    ct["umis_per_nucleus"] = ct["total"] / ct["nuclei"]
    ct.insert(0, "set", name)
    ct["role"] = ["precursor" if c == pre else "adipocyte" if c == adi else "other" for c in ct.index]
    types.append(ct.reset_index())
    # within-donor pairs
    agg = d.groupby(["donor", "cell_type"]).agg(n=("FMO3", "size"), fmo3=("FMO3", "sum"), total=("total", "sum"))
    P = agg.xs(pre, level="cell_type")
    Q = agg.xs(adi, level="cell_type")
    j = P.join(Q, lsuffix="_p", rsuffix="_a", how="inner")
    j["included"] = (j.n_p >= MIN_N) & (j.n_a >= MIN_N)
    j["cpm_p"], j["cpm_a"] = j.fmo3_p / j.total_p * 1e6, j.fmo3_a / j.total_a * 1e6
    j["pn_p"], j["pn_a"] = j.fmo3_p / j.n_p, j.fmo3_a / j.n_a
    j.insert(0, "set", name)
    pairs.append(j.reset_index())
    m = j[j.included]
    if len(m) == 0:
        raise SystemExit(f"no donor pairs in {name}")
    for den, x, y in [("per_million", m.cpm_p, m.cpm_a), ("per_nucleus", m.pn_p, m.pn_a)]:
        w, lo, t = int((x > y).sum()), int((x < y).sum()), int((x == y).sum())
        pooled_p = m.fmo3_p.sum() / (m.total_p.sum() / 1e6 if den == "per_million" else m.n_p.sum())
        pooled_a = m.fmo3_a.sum() / (m.total_a.sum() / 1e6 if den == "per_million" else m.n_a.sum())
        tests.append(dict(set=name, denominator=den, donors_in_depot=int(d.donor.nunique()), pairs=len(m),
                          precursor_higher=w, adipocyte_higher=lo, ties=t,
                          p=binomtest(w, w + lo).pvalue if w + lo else np.nan,
                          pooled_precursor=pooled_p, pooled_adipocyte=pooled_a, pooled_ratio=pooled_p / pooled_a,
                          umi_ratio_adipocyte_over_precursor=(m.total_a.sum() / m.n_a.sum())
                          / (m.total_p.sum() / m.n_p.sum()),
                          fmo3_counts_precursor=int(m.fmo3_p.sum()), fmo3_counts_adipocyte=int(m.fmo3_a.sum()),
                          nuclei_precursor=int(m.n_p.sum()), nuclei_adipocyte=int(m.n_a.sum())))

pd.concat(pairs).to_csv(R / "donor_pairs.tsv", sep="\t", index=False, float_format="%.6g")
T = pd.DataFrame(tests)
T.to_csv(R / "sign_tests.tsv", sep="\t", index=False, float_format="%.6g")
pd.concat(types).to_csv(R / "celltypes.tsv", sep="\t", index=False, float_format="%.6g")
pd.set_option("display.width", 250)
print(T.to_string())
