"""Plasma protein levels (UK Biobank Pharma Proteomics Project, Olink; 47,745 people) at CMTM6 Thr91Ala and at the
reference variants, from the rows fetched by fetch_data.sh (GWAS Catalog harmonized files, GRCh38).

Output: results/plasma_effects.tsv, one row per (protein, variant): allele the effect is reported for, its frequency,
beta (SD units per allele), SE, p, z. Alleles follow ALIGN, the same alleles used in 01_orru.py and the BloodVariome
tables, so plasma and surface effects can be compared directly.
"""
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

DL = DATA / "cmtm6-cd27" / "dl" / "ukbppp"
OUT = HERE / "results"
OUT.mkdir(exist_ok=True)
COLS = ["chromosome", "base_pair_location", "effect_allele", "other_allele", "beta", "standard_error",
        "effect_allele_frequency", "p_value", "variant_id", "rsid", "rs_id", "n", "hm_coordinate_conversion", "hm_code"]
PROTEIN = {"GCST90468613": "CD274", "GCST90468615": "CD27", "GCST90468633": "CD40", "GCST90468638": "CD58"}
# variant: (allele to report effects for, other allele); same alleles as 01_orru.py
ALIGN = {"rs35574803": ("C", "T"), "rs4810485": ("T", "G"), "rs25680": ("A", "G"), "rs1801274": ("A", "G"),
         "rs34101571": ("A", "G")}

rows = []
for f in sorted(DL.glob("GCST*__rs*.tsv")):
    acc, rs = f.stem.split("__")
    d = pd.read_csv(f, sep="\t", header=None, names=COLS, dtype={"effect_allele": str, "other_allele": str})
    d = d[d.rsid == rs]
    ea, oa = ALIGN[rs]
    d = d[((d.effect_allele == ea) & (d.other_allele == oa)) | ((d.effect_allele == oa) & (d.other_allele == ea))]
    if len(d) != 1:
        raise RuntimeError(f"{f}: expected one {rs} {ea}/{oa} row, found {len(d)}")
    r = d.iloc[0]
    flip = r.effect_allele != ea
    beta = -r.beta if flip else r.beta
    rows.append(dict(protein=PROTEIN[acc], acc=acc, variant=rs, allele=ea,
                     allele_freq=round(1 - r.effect_allele_frequency if flip else r.effect_allele_frequency, 4),
                     n=int(r.n), beta=beta, se=r.standard_error, p=r.p_value, z=beta / r.standard_error))
res = pd.DataFrame(rows).sort_values(["variant", "protein"]).reset_index(drop=True)
res.to_csv(OUT / "plasma_effects.tsv", sep="\t", index=False, float_format="%.6g")
print(res.to_string())
