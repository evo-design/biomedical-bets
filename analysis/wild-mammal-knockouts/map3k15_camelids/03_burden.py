"""Human rare-variant burden associations of MAP3K15 from the Open Targets Platform 26.12 gene-burden evidence.

Reads DATA/wild-mammal-knockouts/map3k15_camelids/ot/evidence_gene_burden.parquet and disease.parquet and writes every MAP3K15
(ENSG00000180815) row, with the trait name, to results/burden_MAP3K15.tsv, sorted by P value. The rows come from the
UK Biobank exome analyses of Regeneron (masks M1.1: predicted loss-of-function variants; M3.1: loss-of-function plus
predicted deleterious missense variants, both at allele frequency below 1%), AstraZeneca, and Genebass.
"""
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "shared"))
from paths import DATA  # noqa: E402

D = DATA / "wild-mammal-knockouts" / "map3k15_camelids" / "ot"
GENE = "ENSG00000180815"
gb = pd.read_parquet(D / "evidence_gene_burden.parquet")
dis = pd.read_parquet(D / "disease.parquet", columns=["id", "name"]).rename(columns={"id": "diseaseId", "name": "trait"})
s = gb[gb.targetId == GENE].merge(dis, on="diseaseId", how="left")
if s.empty:
    raise SystemExit(f"no burden rows for {GENE}")
s["p"] = s.pValueMantissa * 10.0 ** s.pValueExponent
cols = ["projectId", "trait", "statisticalMethod", "beta", "betaConfidenceIntervalLower", "betaConfidenceIntervalUpper",
        "oddsRatio", "oddsRatioConfidenceIntervalLower", "oddsRatioConfidenceIntervalUpper", "pValueMantissa",
        "pValueExponent", "p", "studySampleSize", "studyCases", "studyCasesWithQualifyingVariants", "cohortId", "ancestry"]
s = s[cols].sort_values(["pValueExponent", "pValueMantissa", "projectId", "trait", "statisticalMethod"])
s.to_csv(HERE / "results" / "burden_MAP3K15.tsv", sep="\t", index=False)
print(s[["projectId", "trait", "statisticalMethod", "beta", "oddsRatio", "p"]].to_string(index=False))
