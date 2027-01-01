"""Shared helpers for analysis/adgrl2-flrt2: paths, loading summary-statistic windows, allele alignment."""
import glob
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "adgrl2-flrt2"
DL = DATA / SLUG / "dl"
RES = HERE / "results"
FIG = HERE / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG
REGIONS = pd.read_csv(HERE / "regions.tsv", sep="\t", dtype={"chrom": str})

# Variants (GRCh38) and the alleles whose effects are reported on the page.
V = {
    "rs3748770": ("1", 81800220, "A"),     # 714 bp upstream of ADGRL2; A raises FLRT2, lowers liver ADGRL2 mRNA
    "rs3811468": ("1", 81798632, "G"),     # GTEx liver lead, r2 1.0 with rs3748770; G pairs with rs3748770-A
    "rs1363490": ("5", 167394658, "C"),    # TENM2 intron
    "rs141826184": ("12", 57184132, "T"),  # LRP1 R1993W, rare
    "rs35872772": ("4", 61358200, "C"),    # ADGRL3 intron
    "rs7726117": ("5", 167379024, "C"),    # liver TENM2 chromatin and expression QTL (its A allele raises TENM2)
}


def load(acc, chrom):
    """All cached rows of one accession on one chromosome (windows concatenated, duplicates dropped)."""
    fs = sorted(glob.glob(str(DL / "rows" / f"{acc}__{chrom}_*.tsv")))
    if not fs:
        raise FileNotFoundError(f"no rows for {acc} chromosome {chrom}; run fetch_data.sh")
    d = pd.concat([pd.read_csv(f, sep="\t", dtype={"chromosome": str}, low_memory=False) for f in fs])
    d = d.drop_duplicates(subset=["chromosome", "base_pair_location", "effect_allele", "other_allele"])
    for c in ["beta", "standard_error", "effect_allele_frequency", "p_value"]:
        d[c] = pd.to_numeric(d[c], errors="coerce")
    d["z"] = d["beta"] / d["standard_error"]
    if "n" in d.columns:
        d["n"] = pd.to_numeric(d["n"], errors="coerce")
    return d.sort_values(["base_pair_location", "effect_allele", "other_allele"]).reset_index(drop=True)


def at(d, pos, allele):
    """The row at pos with its effect oriented to `allele` (dict), or None if the variant is absent."""
    r = d[d.base_pair_location == pos]
    for _, x in r.iterrows():
        if x.effect_allele == allele:
            s = 1
            eaf = x.effect_allele_frequency
        elif x.other_allele == allele:
            s = -1
            eaf = 1 - x.effect_allele_frequency
        else:
            continue
        n = x["n"] if "n" in x.index else np.nan
        return dict(beta=s * x.beta, se=x.standard_error, z=s * x.z, p=x.p_value, eaf=eaf, n=n)
    return None


def acc_of(cohort, protein, window=None):
    r = REGIONS[(REGIONS.cohort == cohort) & (REGIONS.protein == protein)]
    if window:
        r = r[r.role == window]
    accs = sorted(set(r.acc))
    if len(accs) != 1:
        raise KeyError(f"expected one accession for {cohort} {protein} {window}: {accs}")
    return accs[0]


def write_tsv(df, name):
    RES.mkdir(exist_ok=True)
    df.to_csv(RES / name, sep="\t", index=False, float_format="%.6g")


def read_json(path):
    with open(path) as f:
        return json.load(f)
