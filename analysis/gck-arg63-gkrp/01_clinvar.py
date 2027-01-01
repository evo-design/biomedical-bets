"""Extract human glucokinase (GCK) single-nucleotide variants from the ClinVar variant summary.

Input:  DATA/clinvar/variant_summary.txt.gz (NCBI FTP)
Output: results/clinvar_gck.tsv  one row per ClinVar variation (GRCh38 rows), NM_000162.5 single-nucleotide variants
        with a parsed protein change, the aggregate classification, review status, origin, and number of submitters.
"""
import gzip
import re
import sys
from pathlib import Path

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
        if "\tGCK\t" not in line:
            continue
        x = line.rstrip("\n").split("\t")
        if x[ig] == "GCK":
            rows.append(x)
d = pd.DataFrame(rows, columns=header)
if d.empty:
    raise SystemExit(f"no GCK rows found in {SRC}")
d = d[(d["Assembly"] == "GRCh38") & (d["Type"] == "single nucleotide variant")
      & d["Name"].str.startswith("NM_000162.5", na=False)].copy()
d["protein"] = "p." + d["Name"].str.extract(r"\(p\.([A-Z][a-z]{2}\d+(?:[A-Z][a-z]{2}|=|Ter))\)")[0]
d = d[d["protein"].notna() & (d["protein"] != "p.nan")]


def family(cs):
    c = str(cs).lower()
    if "conflicting" in c:
        return "conflicting"
    if "risk" in c and "uncertain" in c:
        return "uncertain_risk"
    if c.startswith("pathogenic") or c.startswith("likely pathogenic"):
        return "P/LP"
    if c.startswith("benign") or c.startswith("likely benign"):
        return "B/LB"
    if c == "uncertain significance":
        return "VUS"
    return "other"


d["class"] = d["ClinicalSignificance"].map(family)
d["germline"] = d["OriginSimple"].str.contains("germline", case=False, na=False)
d["criteria"] = d["ReviewStatus"].str.match(r"(criteria provided|reviewed by expert panel|practice guideline)", na=False)
keep = ["VariationID", "protein", "ClinicalSignificance", "class", "ReviewStatus", "NumberSubmitters",
        "OriginSimple", "germline", "criteria", "RS# (dbSNP)", "PhenotypeList"]
d = d[keep].drop_duplicates("VariationID").sort_values(["protein", "VariationID"])
d.to_csv(RES / "clinvar_gck.tsv", sep="\t", index=False)
print(f"ClinVar GCK NM_000162.5 SNVs with a protein change: {len(d)} variations, {d.protein.nunique()} proteins")
