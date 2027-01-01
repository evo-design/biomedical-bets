"""Extract LDLR single-nucleotide missense variants from the ClinVar variant summary.

Input:  DATA/clinvar/variant_summary.txt.gz (NCBI FTP)
Output: results/clinvar_ldlr.tsv  one row per ClinVar variation (GRCh38 rows) on NM_000527.5 with a missense protein
        change, the aggregate classification, review status, origin, and a label:
        U = uncertain significance, C = conflicting, P = pathogenic or likely pathogenic, B = benign or likely benign.
        eligible = germline-type origin and a review status of criteria provided or higher.
"""
import gzip
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

SLUG = HERE.name
SRC = DATA / SLUG / "clinvar" / "variant_summary.txt.gz"
RES = HERE / "results"
RES.mkdir(exist_ok=True)

rows = []
with gzip.open(SRC, "rt", encoding="utf-8", errors="replace") as f:
    header = f.readline().lstrip("#").rstrip("\n").split("\t")
    ig = header.index("GeneSymbol")
    for line in f:
        if "\tLDLR\t" not in line:
            continue
        x = line.rstrip("\n").split("\t")
        if x[ig] == "LDLR":
            rows.append(x)
d = pd.DataFrame(rows, columns=header)
if d.empty:
    raise SystemExit(f"no LDLR rows found in {SRC}")
d = d[(d["Assembly"] == "GRCh38") & (d["Type"] == "single nucleotide variant")
      & d["Name"].str.startswith("NM_000527.5(LDLR):c.", na=False)].copy()
m = d["Name"].str.extract(r"\(p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})\)$")
d["ref"], d["pos"], d["alt"] = m[0], pd.to_numeric(m[1]), m[2]
d = d[d["ref"].notna() & (d["alt"] != "Ter") & (d["ref"] != d["alt"])].copy()
d["protein"] = "p." + d["ref"] + d["pos"].astype(int).astype(str) + d["alt"]
org = d["Origin"].str.lower()
rs = d["ReviewStatus"]
d["eligible"] = (org.str.contains("germline|inherited|maternal|paternal|de novo")
                 & (rs.str.startswith("criteria provided") | rs.str.startswith("reviewed by expert panel")
                    | rs.str.startswith("practice guideline")))
cs = d["ClinicalSignificance"]
d["label"] = np.select([cs == "Uncertain significance", cs.str.startswith("Conflicting"),
                        cs.isin(["Pathogenic", "Likely pathogenic", "Pathogenic/Likely pathogenic"]),
                        cs.isin(["Benign", "Likely benign", "Benign/Likely benign"])], ["U", "C", "P", "B"], "other")
keep = ["VariationID", "protein", "pos", "ClinicalSignificance", "label", "ReviewStatus", "Origin", "eligible",
        "NumberSubmitters", "PositionVCF", "ReferenceAlleleVCF", "AlternateAlleleVCF"]
d = d[keep].drop_duplicates("VariationID").sort_values(["pos", "protein", "VariationID"])
d.to_csv(RES / "clinvar_ldlr.tsv", sep="\t", index=False)
print(f"ClinVar LDLR missense SNVs: {len(d)} variations; eligible {int(d.eligible.sum())}; "
      f"labels {d[d.eligible].label.value_counts().to_dict()}")
