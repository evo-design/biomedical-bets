"""Human gene-burden associations of G6PC2 with glucose and HbA1c (Open Targets Platform 26.12, evidence_gene_burden).

Keeps every G6PC2 (ENSG00000152254) row whose trait names glucose or glycated hemoglobin, and writes
results/burden.tsv. The headline rows are the Regeneron UK Biobank exome burden tests (model M3.1: pLoF plus missense deleterious by all
five predictors, alternate-allele frequency at most 1%; the suffix .1 is a percentage)."""
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

RES = HERE / "results"
RES.mkdir(exist_ok=True)
gb = pd.read_parquet(DATA / "vole-g6pc2-loss" / "evidence_gene_burden.parquet")
s = gb[gb.targetId == "ENSG00000152254"].copy()
s = s[s.diseaseFromSource.astype(str).str.contains("glucose|HbA1c|Glycated|A1c", case=False)]
if s.empty:
    raise SystemExit("no G6PC2 glucose or HbA1c rows")
s["pValue"] = s.pValueMantissa * 10.0 ** s.pValueExponent
cols = ["projectId", "diseaseFromSource", "statisticalMethod", "beta", "pValueMantissa", "pValueExponent",
        "studySampleSize", "cohortId", "ancestry"]
s = s[cols].sort_values(["projectId", "diseaseFromSource", "statisticalMethod"])
s.to_csv(RES / "burden.tsv", sep="\t", index=False)
print(s.to_string(index=False))
