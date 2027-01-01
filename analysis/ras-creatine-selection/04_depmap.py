"""DepMap 24Q4 colorectal (Bowel lineage) models and CCLE metabolomics.

RAS = KRAS or NRAS hotspot call in OmicsSomaticMutationsMatrixHotspot. Spearman correlation of RAS status with the
Chronos gene effect of KRAS (positive control for the genotype call) and of SLC6A8, in all Bowel models with CRISPR
data and, as a check, in non-engineered models with one per patient. Pan-cancer: phosphocreatine (CCLE 2019) against
SLC6A8 RNA and against RAS status. Writes results/depmap_tests.json and results/depmap_bowel.tsv.
"""
import json
import sys
from pathlib import Path

import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

A = Path(__file__).resolve().parent
RES = A / "results"
RES.mkdir(exist_ok=True)
d = pd.read_csv(DATA / "ras-creatine-selection" / "intermediate" / "depmap_models.tsv", sep="\t", index_col=0)
d["RAS"] = ((d.hot_KRAS > 0) | (d.hot_NRAS > 0)).astype(float).where(d.hot_KRAS.notna())


def block(df):
    df = df.dropna(subset=["RAS", "ge_KRAS", "ge_SLC6A8"])
    out = {"n": int(len(df)), "n_ras": int(df.RAS.sum())}
    for g in ("ge_KRAS", "ge_SLC6A8", "ge_CKB"):
        rho, p = stats.spearmanr(df.RAS, df[g])
        se = 1 / (len(df) - 3) ** 0.5
        import numpy as np
        out[g] = {"rho": float(rho), "p": float(p), "lo": float(np.tanh(np.arctanh(rho) - 1.959964 * se)),
                  "hi": float(np.tanh(np.arctanh(rho) + 1.959964 * se)),
                  "median_ras": float(df.loc[df.RAS == 1, g].median()), "median_other": float(df.loc[df.RAS == 0, g].median())}
    out["slc6a8_below_m05_ras"] = int((df.loc[df.RAS == 1, "ge_SLC6A8"] < -0.5).sum())
    out["slc6a8_below_m05_other"] = int((df.loc[df.RAS == 0, "ge_SLC6A8"] < -0.5).sum())
    out["slc6a8_median_all"] = float(df.ge_SLC6A8.median())
    out["kras_below_m05_ras"] = int((df.loc[df.RAS == 1, "ge_KRAS"] < -0.5).sum())
    out["kras_below_m05_other"] = int((df.loc[df.RAS == 0, "ge_KRAS"] < -0.5).sum())
    return df, out


bowel = d[d.OncotreeLineage == "Bowel"]
b_all, r_all = block(bowel)
one = bowel[bowel.EngineeredModel.isna()].dropna(subset=["RAS", "ge_KRAS", "ge_SLC6A8"])
one = one.reset_index().drop_duplicates("PatientID").set_index("ModelID")
_, r_one = block(one)
_, r_pan = block(d)

m = d.dropna(subset=["phosphocreatine", "rna_SLC6A8", "RAS"])
pc = {"n": int(len(m))}
for x in ("rna_SLC6A8", "RAS", "rna_CKB"):
    rho, p = stats.spearmanr(m.phosphocreatine, m[x])
    pc[x] = {"rho": float(rho), "p": float(p)}
mb = m[m.OncotreeLineage == "Bowel"]
pc["bowel_n"] = int(len(mb))
pc["bowel_rna_SLC6A8"] = float(stats.spearmanr(mb.phosphocreatine, mb.rna_SLC6A8)[0])
pc["bowel_RAS"] = float(stats.spearmanr(mb.phosphocreatine, mb.RAS)[0])

# Two lines whose xenografts respond to SLC6A8 inhibition in the published preclinical work (HT29, HCT116).
named = {}
for nm in ("HT29_LARGE_INTESTINE", "HCT116_LARGE_INTESTINE"):
    row = d[d.CCLEName == nm]
    assert len(row) == 1, nm
    named[nm.split("_")[0]] = {"ge_SLC6A8": float(row.ge_SLC6A8.iloc[0]), "RAS": float(row.RAS.iloc[0])}

out = {"named_lines": named, "bowel_all": r_all, "bowel_one_per_patient": r_one, "pan_cancer": r_pan, "phosphocreatine": pc}
json.dump(out, open(RES / "depmap_tests.json", "w"), indent=1, sort_keys=True)
print(json.dumps(out, indent=1, sort_keys=True))
b_all[["PatientID", "RAS", "hot_BRAF", "ge_KRAS", "ge_SLC6A8", "ge_CKB"]].sort_index().to_csv(
    RES / "depmap_bowel.tsv", sep="\t", float_format="%.5f")
m[["OncotreeLineage", "RAS", "rna_SLC6A8", "phosphocreatine"]].sort_index().to_csv(
    RES / "phosphocreatine.tsv", sep="\t", float_format="%.5f")
