"""Shared settings and loaders for cpz-sod3-tail (imported by the numbered scripts).

Positions are GRCh38. Effects are per copy of the named allele, in standard deviations of the protein level.
"""
import json
import re
import sys
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

SLUG = "cpz-sod3-tail"
HERE = Path(__file__).resolve().parent
RES = HERE / "results"
DL = DATA / SLUG / "dl"
REG = DL / "regions"
API = DL / "api"
OT = DL / "opentargets_26.12"
GWASCAT_ZIP = DL / "gwascat" / "gwas-catalog-associations_ontology-annotated-full.zip"
GWASCAT_STUDIES = DL / "gwascat" / "gwas-catalog-download-studies-v1.0.3.1.tsv"
MANE = DL / "ref" / "MANE.GRCh38.v1.5.summary.txt.gz"
HGNC = DL / "ref" / "hgnc_complete_set.txt.gz"

# The CPZ locus on chromosome 4 (CPZ spans chr4:8,592,660-8,619,759 in GENCODE v26; SOD3 lies at about 24.8 Mb)
CHROM = "4"
START, END = 8_400_000, 8_700_000
LEAD = 8_597_705            # rs3796735, intronic in CPZ; the T allele lowers plasma SOD3
LEAD_RS, LEAD_ALLELE = "rs3796735", "T"
S2_RS, S2_ALLELE = "rs3103067", "G"   # lead of the second curated SOD3 signal (8.51 Mb)
LOYA_PMID = "39789286"
WINDOW = 250_000

# Full summary statistics (GWAS Catalog harmonised files), read by remote tabix in chr4:8.40-8.70 Mb. Sample sizes are
# read from the GWAS Catalog study table (study_n) and, where a file has an n column, at each variant (variant_n).
SUMSTATS = {
    "GCST90470706": ("UKB-PPP plasma SOD3, Olink", "Loya 2025"),
    "GCST90453144": ("Danish children plasma SOD3, mass spectrometry", "Niu 2025"),
    "GCST90162499": ("Qatari plasma SOD3, SomaScan", "Thareja 2023"),
    "GCST90426436": ("CSF SOD3, SomaScan aptamer 5660-51", "Western 2024"),
    "GCST90427400": ("CSF SOD3, SomaScan aptamer 8463-2", "Western 2024"),
    "GCST90945048": ("CSF SOD3, Olink", "Western 2026"),
    "GCST90426728": ("CSF CPZ, SomaScan", "Western 2024"),
    "GCST90942032": ("CSF CPZ, Olink", "Western 2026"),
}
# Plasma CPZ, SomaScan (INTERVAL, Sun 2018): a plain-gzip harmonised file without an index, streamed once
SUN_CPZ = ("GCST90240599", "INTERVAL plasma CPZ, SomaScan", "Sun 2018",
           "http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90240001-GCST90241000/GCST90240599/"
           "harmonised/GCST90240599.h.tsv.gz")


def sumstats_url(acc):
    n = int(acc.replace("GCST", ""))
    lo = (n - 1) // 1000 * 1000 + 1
    return (f"http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST{lo:08d}-GCST{lo + 999:08d}/{acc}/"
            f"harmonised/{acc}.h.tsv.gz")


def load_region(acc):
    """Region rows of one harmonised file as a standard table: pos, ea, oa, beta, se, eaf, p, rsid, z, key."""
    f = REG / f"{acc}.tsv"
    d = pd.read_csv(f, sep="\t", dtype=str)
    if acc == SUN_CPZ[0]:   # older harmonised layout: the hm_ columns carry the GRCh38 harmonised values
        o = pd.DataFrame({"pos": d["hm_pos"], "ea": d["hm_effect_allele"], "oa": d["hm_other_allele"],
                          "beta": d["hm_beta"], "se": d["standard_error"], "eaf": d["hm_effect_allele_frequency"],
                          "p": d["p_value"], "rsid": d["hm_rsid"]})
    else:
        rs = d["rsid"] if "rsid" in d.columns else d.get("variant_id")
        o = pd.DataFrame({"pos": d["base_pair_location"], "ea": d["effect_allele"], "oa": d["other_allele"],
                          "beta": d["beta"], "se": d["standard_error"], "eaf": d["effect_allele_frequency"],
                          "p": d["p_value"], "rsid": rs})
    for c in ("pos",):
        o[c] = pd.to_numeric(o[c], errors="coerce")
    for c in ("beta", "se", "eaf", "p"):
        o[c] = pd.to_numeric(o[c], errors="coerce")
    o = o.dropna(subset=["pos", "beta", "se"])
    o = o[(o.se > 0) & o.ea.str.fullmatch(r"[ACGT]+") & o.oa.str.fullmatch(r"[ACGT]+")].copy()
    o["pos"] = o["pos"].astype(int)
    o["z"] = o["beta"] / o["se"]
    o["key"] = o["pos"].astype(str) + ":" + [":".join(sorted([a, b])) for a, b in zip(o.ea, o.oa)]
    o = o.sort_values(["pos", "key", "p"]).drop_duplicates("key").reset_index(drop=True)
    if len(o) < 100:
        raise RuntimeError(f"{acc}: only {len(o)} usable rows in {f}")
    return o


@lru_cache(maxsize=1)
def _study_table():
    return pd.read_csv(GWASCAT_STUDIES, sep="\t", dtype=str, usecols=["STUDY ACCESSION", "INITIAL SAMPLE SIZE"])


def study_n(acc):
    """Initial sample size of a GWAS Catalog study, from the downloaded study table."""
    s = _study_table()
    v = s.loc[s["STUDY ACCESSION"] == acc, "INITIAL SAMPLE SIZE"].unique()
    m = re.match(r"([\d,]+) ", v[0]) if len(v) == 1 else None
    if m is None:
        raise RuntimeError(f"{acc}: no single parsable initial sample size in the study table ({v})")
    return int(m.group(1).replace(",", ""))


def variant_n(acc, rsid):
    """Sample size at one variant in a harmonised region file, or None if the file has no n column."""
    d = pd.read_csv(REG / f"{acc}.tsv", sep="\t", dtype=str)
    if "n" not in d.columns:
        return None
    rs = d["rsid"] if "rsid" in d.columns else d.get("variant_id")
    v = pd.to_numeric(d.loc[rs == rsid, "n"], errors="coerce").dropna().unique()
    if len(v) != 1:
        raise RuntimeError(f"{acc} {rsid}: {len(v)} distinct n values")
    return int(v[0])


def at_allele(o, rsid, allele):
    """The row of rsid with beta and z expressed per copy of `allele` (raises if absent or the allele does not match)."""
    h = o[o.rsid == rsid]
    if len(h) != 1:
        raise RuntimeError(f"{rsid}: {len(h)} rows")
    h = h.iloc[0].copy()
    if h.ea == allele:
        return h
    if h.oa == allele:
        h["beta"], h["z"], h["eaf"] = -h.beta, -h.z, 1 - h.eaf
        h["ea"], h["oa"] = h.oa, h.ea
        return h
    raise RuntimeError(f"{rsid}: allele {allele} not in {h.ea}/{h.oa}")


def write_tsv(df, name):
    RES.mkdir(parents=True, exist_ok=True)
    df.to_csv(RES / name, sep="\t", index=False, float_format="%.6g", lineterminator="\n")


def read_tsv(name):
    return pd.read_csv(RES / name, sep="\t")


def load_json(path):
    return json.loads(Path(path).read_text())


def labf(b, se, sd=0.15):
    """Wakefield approximate log Bayes factor for one variant (prior effect SD 0.15)."""
    V = se ** 2
    W = sd ** 2
    r = W / (V + W)
    z = b / se
    return 0.5 * (np.log(1 - r) + r * z ** 2)


def logsum(x):
    m = np.max(x)
    return m + np.log(np.sum(np.exp(x - m)))


def coloc_abf(d1, d2, start, end, p1=1e-4, p2=1e-4, p12=1e-5):
    """Single-causal-variant colocalization (Giambartolomei et al. 2014 priors) on two region tables.

    Variants are matched on position and allele pair; d2 betas are flipped to d1's effect allele.
    Returns (posterior probabilities H0-H4, merged table with per-variant shared-causal probability).
    """
    m = d1.merge(d2, on="key", suffixes=("_1", "_2"))
    m = m[(m.pos_1 >= start) & (m.pos_1 <= end)].copy()
    flip = m.ea_1 != m.ea_2
    m.loc[flip, "beta_2"] = -m.loc[flip, "beta_2"]
    m["z_2"] = m.beta_2 / m.se_2
    l1, l2 = labf(m.beta_1.values, m.se_1.values), labf(m.beta_2.values, m.se_2.values)
    L1, L2, L12 = logsum(l1), logsum(l2), logsum(l1 + l2)
    a, b = L1 + L2, L12
    h3 = a + np.log1p(-np.exp(b - a)) if a > b else -np.inf
    lH = np.array([0.0, np.log(p1) + L1, np.log(p2) + L2, np.log(p1) + np.log(p2) + h3, np.log(p12) + L12])
    pp = np.exp(lH - logsum(lH))
    m["pp_shared"] = np.exp(l1 + l2 - L12)
    return pp, m.reset_index(drop=True)
