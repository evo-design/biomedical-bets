#!/usr/bin/env python3
"""Extract Human Protein Atlas v26 single-cell RNA and normal-tissue IHC for DLK1.

Writes:
  - results/hpa_sc_dlk1.tsv   (all 155 normal human cell types ranked by nCPM)
  - results/hpa_ihc_dlk1.tsv  (normal-tissue IHC levels and reliability)
"""
import sys
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

HPA = DATA / "dlk1-human-beta" / "hpa"
RES = HERE / "results"
RES.mkdir(parents=True, exist_ok=True)

with zipfile.ZipFile(HPA / "rna_single_cell_type.tsv.zip") as zf:
    sc = pd.read_csv(zf.open(zf.namelist()[0]), sep="\t")
sc_sub = sc[sc["Gene name"] == "DLK1"].copy()
sc_sub = sc_sub.sort_values(["nCPM", "Cell type"], ascending=[False, True]).reset_index(drop=True)
sc_sub["rank"] = np.arange(1, len(sc_sub) + 1)
sc_sub[["rank", "Gene", "Gene name", "Cell type", "nCPM"]].to_csv(RES / "hpa_sc_dlk1.tsv", sep="\t", index=False)

with zipfile.ZipFile(HPA / "normal_ihc_data.tsv.zip") as zf:
    ihc = pd.read_csv(zf.open(zf.namelist()[0]), sep="\t")
ihc_sub = ihc[ihc["Gene name"] == "DLK1"].copy()
ihc_sub = ihc_sub.sort_values(["Tissue", "Cell type", "Level"]).reset_index(drop=True)
ihc_sub.to_csv(RES / "hpa_ihc_dlk1.tsv", sep="\t", index=False)

print(sc_sub.head(15)[["rank", "Cell type", "nCPM"]].to_string(index=False))
print(ihc_sub[ihc_sub["Tissue"].str.contains("Pancreas|Adrenal|Ovary|Testis", case=False, na=False)].to_string(index=False))
