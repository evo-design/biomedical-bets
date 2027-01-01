"""Extract the DepMap 24Q4 and CCLE metabolomics columns used here into one small table (run through SLURM).

Writes DATA/ras-creatine-selection/intermediate/depmap_models.tsv: one row per model with lineage, patient, engineered
flag, KRAS/NRAS/BRAF hotspot calls, Chronos gene effects of KRAS, SLC6A8 and CKB, log2(TPM+1) of SLC6A8 and CKB, and
phosphocreatine and creatine (mean over replicate metabolomics profiles of a model).
"""
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

DL = DATA / "ras-creatine-selection" / "dl" / "depmap"
OUT = DATA / "ras-creatine-selection" / "intermediate"
OUT.mkdir(parents=True, exist_ok=True)


def wide(name, cols):
    """Read the first (ModelID) column and the named 'SYMBOL (Entrez)' columns; fail if any is missing."""
    head = pd.read_csv(DL / name, nrows=0).columns
    want = {c: c.split(" (")[0] for c in head if c.split(" (")[0] in cols}
    if len(want) != len(cols):
        raise SystemExit(f"{name}: missing {set(cols) - set(want.values())}")
    t = pd.read_csv(DL / name, usecols=[head[0]] + list(want), index_col=0).rename(columns=want)
    assert t.index.is_unique, name
    return t


model = pd.read_csv(DL / "Model.csv", usecols=["ModelID", "PatientID", "OncotreeLineage", "EngineeredModel",
                                                "CCLEName"]).set_index("ModelID")
hot = wide("OmicsSomaticMutationsMatrixHotspot.csv", ["KRAS", "NRAS", "BRAF"]).add_prefix("hot_")
ge = wide("CRISPRGeneEffect.csv", ["KRAS", "SLC6A8", "CKB"]).add_prefix("ge_")
ex = wide("OmicsExpressionProteinCodingGenesTPMLogp1.csv", ["SLC6A8", "CKB"]).add_prefix("rna_")
met = pd.read_csv(DL / "CCLE_metabolomics_20190502.csv")
met = met.groupby("DepMap_ID")[["phosphocreatine", "creatine"]].mean()

idx = sorted(set(hot.index) | set(ge.index) | set(ex.index) | set(met.index))
d = pd.DataFrame(index=pd.Index(idx, name="ModelID"))
d = d.join(model).join(hot).join(ge).join(ex).join(met)
d.to_csv(OUT / "depmap_models.tsv", sep="\t", float_format="%.8g")
print("models", len(d), "| with hotspot calls", d.hot_KRAS.notna().sum(), "| with gene effect", d.ge_KRAS.notna().sum(),
      "| with phosphocreatine", d.phosphocreatine.notna().sum(), flush=True)
