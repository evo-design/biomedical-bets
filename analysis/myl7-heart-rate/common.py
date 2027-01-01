"""Shared constants and loaders for analysis/myl7-heart-rate.

Every regional table is returned in one format, aligned to the allele stored in the file:
    chr, pos38 or pos19, ref, alt (alt = effect allele), beta, se, p, eaf (of alt), n, rsid
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA, PUBLIC  # noqa: E402

D = DATA / "myl7-heart-rate"
RES = HERE / "results"
WORK = D / "work"

# rs117678382, MYL7 p.Gly118Ser; T = Ser118 (minor allele). N99S = rs148474161, MYL7 p.Asn99Ser; C = Ser99.
G118S = dict(rsid="rs117678382", pos38=44139807, pos19=44179406, ref="C", alt="T")
N99S = dict(rsid="rs148474161", pos38=44140325, ref="T", alt="C")
HALF = 500000                      # half-width of the regional analysis (bp)
MAGIC_N = {"magic_fg": 200622, "magic_a1c": 146806}   # study sample sizes (Chen et al. 2021)
MAGIC_FILES = {"magic_fg": "34059833-GCST90002232-EFO_0004468.chr7region.tsv",
               "magic_a1c": "34059833-GCST90002244-EFO_0004541.chr7region.tsv"}


def fnum(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return float("nan")


def load_gwc(name):
    """GWAS Catalog harmonised (GWAS-SSF) regional extract, GRCh38."""
    d = pd.read_csv(D / "regions" / f"{name}.tsv", sep="\t", dtype=str)
    if d.empty:
        raise SystemExit(f"empty region file {name}")
    out = pd.DataFrame(dict(chr="7", pos38=d.base_pair_location.astype(int), ref=d.other_allele.str.upper(),
                            alt=d.effect_allele.str.upper(), beta=d.beta.map(fnum), se=d.standard_error.map(fnum),
                            p=d.p_value.map(fnum), eaf=d.effect_allele_frequency.map(fnum), n=d.n.map(fnum),
                            rsid=d.rsid))
    return out.reset_index(drop=True)


def load_panukb(name):
    """Pan-UK Biobank flat-file regional extract (GRCh37); European columns."""
    d = pd.read_csv(D / "regions" / f"{name}.tsv", sep="\t", dtype=str)
    if d.empty:
        raise SystemExit(f"empty region file {name}")
    lp = d.neglog10_pval_EUR.map(fnum)
    out = pd.DataFrame(dict(chr="7", pos19=d.pos.astype(int), ref=d.ref.str.upper(), alt=d.alt.str.upper(),
                            beta=d.beta_EUR.map(fnum), se=d.se_EUR.map(fnum), p=10 ** (-lp), eaf=d.af_EUR.map(fnum),
                            n=np.nan, rsid=""))
    return out.dropna(subset=["beta", "se"]).reset_index(drop=True)


def load_magic(name):
    """MAGIC 2021 European harmonised file, chr7 extract (GRCh38); n is the study N (no per-variant N in the file)."""
    d = pd.read_csv(D / "magic" / MAGIC_FILES[name], sep="\t", dtype={"hm_chrom": str}, na_values=["NA"])
    if d.empty:
        raise SystemExit(f"empty MAGIC extract {name}")
    d = d[(d.hm_chrom == "7") & d.hm_pos.between(G118S["pos38"] - HALF, G118S["pos38"] + HALF)]
    d = d.dropna(subset=["hm_beta", "standard_error"])
    out = pd.DataFrame(dict(chr="7", pos38=d.hm_pos.astype(int), ref=d.hm_other_allele, alt=d.hm_effect_allele,
                            beta=d.hm_beta, se=d.standard_error, p=d.p_value, eaf=d.hm_effect_allele_frequency,
                            n=MAGIC_N[name], rsid=d.hm_rsid))
    return out.reset_index(drop=True)


LOADERS = {
    "mvp_hr": lambda: load_gwc("mvp_hr_eur"), "mvp_glu": lambda: load_gwc("mvp_glu_eur"),
    "mvp_a1c": lambda: load_gwc("mvp_a1c_eur"), "mvp_hr_afr": lambda: load_gwc("mvp_hr_afr"),
    "mvp_hr_amr": lambda: load_gwc("mvp_hr_amr"), "ukb_pulse": lambda: load_panukb("ukb_pulse"),
    "ukb_glu": lambda: load_panukb("ukb_glu"), "ukb_a1c": lambda: load_panukb("ukb_a1c"),
    "magic_fg": lambda: load_magic("magic_fg"), "magic_a1c": lambda: load_magic("magic_a1c"),
}


def variant_row(df, v=G118S):
    """The row for variant v, re-signed to its alt allele. Raises if absent or if the alleles do not match."""
    if "pos38" in df.columns:
        x = df[df.pos38 == v["pos38"]]
    else:
        x = df[df.pos19 == v["pos19"]]
    x = x[((x.ref == v["ref"]) & (x.alt == v["alt"])) | ((x.ref == v["alt"]) & (x.alt == v["ref"]))]
    if len(x) != 1:
        raise SystemExit(f"{v['rsid']}: {len(x)} matching rows")
    r = x.iloc[0]
    s = 1 if r.alt == v["alt"] else -1
    return dict(beta=s * r.beta, se=r.se, p=r.p, eaf=r.eaf if s == 1 else 1 - r.eaf, n=r.n)


def ivw(b, se):
    b, se = np.asarray(b, float), np.asarray(se, float)
    ok = np.isfinite(b) & np.isfinite(se) & (se > 0)
    if ok.sum() == 0:
        return dict(n=0, beta=np.nan, se=np.nan, z=np.nan, p=np.nan)
    w = 1 / se[ok] ** 2
    bb = float((b[ok] * w).sum() / w.sum())
    s = float(w.sum() ** -0.5)
    return dict(n=int(ok.sum()), beta=bb, se=s, z=bb / s, p=float(2 * norm.sf(abs(bb / s))))


def load_json(path):
    with open(path) as f:
        return json.load(f)
