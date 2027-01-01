"""Step 3: Pan-UK Biobank (European ancestry) type 2 diabetes (phecode 250.2) and HbA1c at rs4841133.

GRCh37 8:9,183,664 A>G is rs4841133 (8:9,326,154 on GRCh38). Effects are per G allele, as in FinnGen.

Writes results/panukbb.tsv
"""
import gzip
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402
from common import DL, LEAD37, LEAD_RS, RES, write_tsv  # noqa: E402

with gzip.open(DL / "panukb" / "phenotype_manifest.tsv.bgz", "rt") as f:
    man = pd.read_csv(f, sep="\t", dtype=str)
rows = []
for label, fn, ttype, code, modifier in [
        ("Type 2 diabetes (phecode 250.2)", "phecode-250.2_rs4841133.tsv.gz", "phecode", "250.2", None),
        ("HbA1c (rank-normalised)", "biomarkers-30750-irnt_rs4841133.tsv.gz", "biomarkers", "30750", "irnt")]:
    with gzip.open(DL / "panukb" / fn, "rt") as f:
        df = pd.read_csv(f, sep="\t", dtype={"chr": str})
    hit = df[(df["pos"] == LEAD37) & (df["ref"] == "A") & (df["alt"] == "G")]
    if len(hit) != 1:
        raise RuntimeError(f"{LEAD_RS} not found once in {fn}")
    h = hit.iloc[0]
    m = man[(man["trait_type"] == ttype) & (man["phenocode"] == code) & (man["pheno_sex"] == "both_sexes")]
    if modifier:
        m = m[m["modifier"] == modifier]
    if len(m) != 1:
        raise RuntimeError(f"manifest row for {ttype} {code} not unique")
    m = m.iloc[0]
    z = h["beta_EUR"] / h["se_EUR"]
    rows.append({"trait": label, "beta_G": h["beta_EUR"], "se": h["se_EUR"], "p": 10 ** -h["neglog10_pval_EUR"],
                 "p_from_z": 2 * stats.norm.sf(abs(z)), "af_G_EUR": h["af_controls_EUR"] if "af_controls_EUR" in h else h["af_EUR"],
                 "low_confidence": h["low_confidence_EUR"], "n_cases_EUR": int(m["n_cases_EUR"]),
                 "n_controls_EUR": int(m["n_controls_EUR"]) if isinstance(m["n_controls_EUR"], str) else pd.NA})
out = pd.DataFrame(rows)
write_tsv(out, RES / "panukbb.tsv")
print(out.to_string())
