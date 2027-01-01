"""Shared helpers for analysis/scara5-tenascin: paths, loading summary-statistic windows, allele alignment, coloc."""
import glob
import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "scara5-tenascin"
DL = DATA / SLUG / "dl"
RES = HERE / "results"
FIG = HERE / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG
REGIONS = pd.read_csv(HERE / "regions.tsv", sep="\t", dtype={"chrom": str})

# Variants (GRCh38, chromosome 8). The allele given is the one that lowers plasma SCARA5 in UKB-PPP (for the four leads)
# or the allele whose effect the page reports.
V = {
    "rs2685412": ("8", 27953086, "G"),    # main signal, SCARA5 intron
    "rs1996775": ("8", 27957695, "C"),    # second signal
    "rs11783561": ("8", 27962498, "C"),   # third signal
    "rs77422482": ("8", 27851121, "C"),   # low-frequency signal (4%)
    "rs2726951": ("8", 27948266, "T"),    # SCARA5 cis lead in Open Targets, r2 0.97 with rs2685412
}
LEADS = ["rs2685412", "rs1996775", "rs11783561", "rs77422482"]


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


def labf(z, se, w=0.15):
    v = se ** 2
    r = w ** 2 / (w ** 2 + v)
    return 0.5 * (np.log(1 - r) + r * z ** 2)


def lse(x):
    m = np.max(x)
    return m + np.log(np.sum(np.exp(x - m)))


def coloc_abf(d1, d2, p1=1e-4, p2=1e-4, p12=5e-6):
    """Approximate Bayes factor colocalisation (Giambartolomei et al. 2014) of two traits on shared variants."""
    k = ["chromosome", "base_pair_location"]
    m = d1[k + ["effect_allele", "other_allele", "z", "standard_error"]].merge(
        d2[k + ["effect_allele", "other_allele", "z", "standard_error"]], on=k, suffixes=("_1", "_2"))
    same = (m.effect_allele_1 == m.effect_allele_2) & (m.other_allele_1 == m.other_allele_2)
    flip = (m.effect_allele_1 == m.other_allele_2) & (m.other_allele_1 == m.effect_allele_2)
    m = m[same | flip].dropna(subset=["z_1", "z_2", "standard_error_1", "standard_error_2"])
    m = m[(m.standard_error_1 > 0) & (m.standard_error_2 > 0)]
    l1, l2 = labf(m.z_1.values, m.standard_error_1.values), labf(m.z_2.values, m.standard_error_2.values)
    s1, s2, s12 = lse(l1), lse(l2), lse(l1 + l2)
    a3 = s1 + s2
    h = np.array([0.0, math.log(p1) + s1, math.log(p2) + s2,
                  math.log(p1) + math.log(p2) + a3 + math.log1p(-math.exp(s12 - a3)) if s12 < a3 else -np.inf,
                  math.log(p12) + s12])
    pp = np.exp(h - lse(h))
    return dict(nsnps=len(m), PP0=pp[0], PP1=pp[1], PP2=pp[2], PP3=pp[3], PP4=pp[4])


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
