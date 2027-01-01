"""Shared loaders and statistics for vwa1-ibd (imported by the numbered scripts).

All positions are GRCh38 unless stated. Effects are aligned to the FinnGen ALT allele of each variant.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, PUBLIC  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
DL = DATA / "vwa1-ibd" / "dl"
API = DL / "api"
STUDIES = {"VWA1": "UKB_PPP_EUR_VWA1_Q6PCB0_OID21421_v1", "MXRA8": "UKB_PPP_EUR_MXRA8_Q9BRK3_OID30583_v1"}
# coloc priors (p1, p2, p12) and Wakefield prior SDs: IBD log-odds 0.2; marginal pQTL (SD units) 0.15
P1, P2, P12 = 1e-4, 1e-4, 5e-6
W_IBD, W_PQTL = 0.2 ** 2, 0.15 ** 2


# ---------------------------------------------------------------- loaders
def load_finngen():
    d = pd.read_csv(DL / "finngen" / "K11_IBD_STRICT_chr1_0.7-2.1Mb.tsv", sep="\t", dtype={"#chrom": str})
    d = d.rename(columns={"#chrom": "chrom"})
    d = d[["chrom", "pos", "ref", "alt", "rsids", "pval", "beta", "sebeta", "af_alt"]].copy()
    d["vid"] = "1_" + d.pos.astype(str) + "_" + d.ref + "_" + d.alt
    if len(d) < 5000:
        raise RuntimeError(f"FinnGen window has only {len(d)} rows")
    return d.reset_index(drop=True)


def _ssf(path, pos, ea, oa, b, se, p, eaf, extra=()):
    d = pd.read_csv(path, sep="\t", low_memory=False, dtype=str)
    cols = [pos, ea, oa, b, se, p, eaf] + list(extra)
    d = d[cols].copy()
    d.columns = ["pos", "ea", "oa", "b", "se", "p", "eaf"] + list(extra)
    d["b"] = pd.to_numeric(d.b, errors="coerce")
    d["se"] = pd.to_numeric(d.se, errors="coerce")
    d["p"] = pd.to_numeric(d.p, errors="coerce")
    d["eaf"] = pd.to_numeric(d.eaf, errors="coerce")
    d = d[d.b.notna() & d.se.notna() & d.pos.notna()].copy()
    d["pos"] = d.pos.astype(float).astype(int)
    d["ea"] = d.ea.str.upper()
    d["oa"] = d.oa.str.upper()
    if len(d) < 100:
        raise RuntimeError(f"{path} has only {len(d)} usable rows")
    return d.reset_index(drop=True)


def load_gwascat(name):
    """GWAS Catalog harmonised files. Loya (UKB-PPP), Shigesi and Liu use GWAS-SSF columns (base_pair_location is
    GRCh38 after harmonisation); Fenland and AGES use the older hm_* columns."""
    f = {"VWA1": "GCST90471061_VWA1.tsv", "MXRA8": "GCST90469968_MXRA8.tsv", "Shigesi": "GCST90558090_IBD.tsv",
         "Liu": "GCST90292538_IBD.tsv", "Fenland": "GCST90019464_VWA1_Fenland.tsv",
         "AGES": "GCST90089386_VWA1_AGES.tsv"}[name]
    path = DL / "gwascat" / f
    if name in ("Fenland", "AGES"):
        return _ssf(path, "hm_pos", "hm_effect_allele", "hm_other_allele", "hm_beta", "standard_error", "p_value",
                    "hm_effect_allele_frequency")
    extra = ("variant_id",) if name in ("VWA1", "MXRA8") else ()
    return _ssf(path, "base_pair_location", "effect_allele", "other_allele", "beta", "standard_error", "p_value",
                "effect_allele_frequency", extra)


def load_panukbb():
    """Pan-UKBB phecode 555 (GRCh37), European-ancestry columns, lifted to GRCh38 through the Loya file, whose
    variant_id carries the GRCh37 position of each harmonised GRCh38 row."""
    loya = load_gwascat("VWA1")
    p37 = loya.variant_id.str.split("_").str[1].astype(int)
    m = pd.DataFrame({"p37": p37, "pos38": loya.pos}).drop_duplicates("p37")
    if (m.groupby("p37").pos38.nunique() > 1).any():
        raise RuntimeError("ambiguous GRCh37 to GRCh38 map")
    pu = pd.read_csv(DL / "panukbb" / "phecode-555_chr1_0.6-2.1Mb.tsv", sep="\t", low_memory=False)
    pu = pu[pu.beta_EUR.notna() & pu.se_EUR.notna()].copy()
    pu = pu.merge(m, left_on="pos", right_on="p37", how="inner")
    out = pd.DataFrame({"pos": pu.pos38.astype(int), "ea": pu.alt.str.upper(), "oa": pu.ref.str.upper(),
                        "b": pu.beta_EUR.astype(float), "se": pu.se_EUR.astype(float),
                        "p": 10 ** (-pu.neglog10_pval_EUR.astype(float)), "eaf": pu.af_controls_EUR.astype(float),
                        "pos37": pu.pos.astype(int)})
    return out.reset_index(drop=True)


def align(d, fg):
    """Join a summary-statistics table d to FinnGen rows fg by position and alleles. Returns fg with columns
    b, se, p, eaf for the FinnGen ALT allele (sign flipped where d's effect allele is FinnGen REF). Unmatched rows
    are dropped; where d has several rows for one variant, the first is kept."""
    m = fg[["pos", "ref", "alt"]].reset_index().merge(d, on="pos", how="inner")
    same = (m.ea == m.alt) & (m.oa == m.ref)
    flip = (m.ea == m.ref) & (m.oa == m.alt)
    m = m[same | flip].copy()
    s = np.where(same[same | flip], 1.0, -1.0)
    m["b"] = m.b * s
    m["eaf"] = np.where(s > 0, m.eaf, 1 - m.eaf)
    m = m.drop_duplicates("index", keep="first").set_index("index")
    return m[["b", "se", "p", "eaf"]]


def lookup(d, pos, ref, alt):
    """Effect of the ALT allele at one variant; None if absent."""
    r = d[d.pos == pos]
    for _, x in r.iterrows():
        if x.ea == alt and x.oa == ref:
            return dict(b=x.b, se=x.se, p=x.p, eaf=x.eaf)
        if x.ea == ref and x.oa == alt:
            return dict(b=-x.b, se=x.se, p=x.p, eaf=(1 - x.eaf) if pd.notna(x.eaf) else np.nan)
    return None


_MARGINAL = {}


def per_allele(beta_sd, gene, vid):
    """Convert an Open Targets SuSiE-inf effect, which is per standard deviation of the genotype (|beta| x sqrt(N) is
    close to sqrt(2 logBF) whatever the allele frequency), to an effect per allele by dividing by sqrt(2 f (1 - f)),
    with f the allele frequency in the marginal UKB-PPP European file of the same protein (Loya et al. 2025)."""
    _, pos, ref, alt = vid.split("_")
    if gene not in _MARGINAL:
        _MARGINAL[gene] = load_gwascat(gene)
    q = lookup(_MARGINAL[gene], int(pos), ref, alt)
    if q is None or not np.isfinite(q["eaf"]):
        raise RuntimeError(f"no UKB-PPP allele frequency for {gene} {vid}")
    return beta_sd / np.sqrt(2 * q["eaf"] * (1 - q["eaf"])), q["eaf"]


# ---------------------------------------------------------------- Open Targets responses
def ot_credible_sets(gene):
    st = json.loads((API / f"ot_study_{gene}.json").read_text())["data"]["study"]
    rows = []
    for c in st["credibleSets"]["rows"]:
        rows.append(dict(gene=gene, studyLocusId=c["studyLocusId"], lead=c["variant"]["id"],
                         rsid=",".join(c["variant"]["rsIds"] or []), beta=c["beta"],
                         p=float(f"{c['pValueMantissa']}e{c['pValueExponent']}"), cs_index=c["credibleSetIndex"],
                         is_trans=c["isTransQtl"], method=c["finemappingMethod"], n=st["nSamples"]))
    return pd.DataFrame(rows).sort_values("p").reset_index(drop=True)


def ot_locus(gene, slid):
    d = json.loads((API / f"ot_locus_{gene}_{slid}.json").read_text())["data"]["credibleSet"]["locus"]["rows"]
    return pd.DataFrame([dict(vid=r["variant"]["id"], rsid=",".join(r["variant"]["rsIds"] or []), logBF=r["logBF"],
                              pbeta=r["beta"], pip=r["posteriorProbability"], in95=r["is95CredibleSet"],
                              in99=r["is99CredibleSet"]) for r in d])


# ---------------------------------------------------------------- statistics
def wakefield_lbf(b, se, W):
    V = np.asarray(se, float) ** 2
    z = np.asarray(b, float) / np.asarray(se, float)
    r = W / (V + W)
    return 0.5 * (np.log(1 - r) + r * z ** 2)


def lse(x):
    x = np.asarray(x, float)
    m = np.max(x)
    if not np.isfinite(m):
        return -np.inf
    return m + np.log(np.sum(np.exp(x - m)))


def coloc_pp(l1, l2, p1=P1, p2=P2, p12=P12):
    """coloc.abf posterior probabilities H0..H4 from per-variant log Bayes factors (entries of -inf are allowed in
    l1 for variants that carry no trait-1 evidence)."""
    s1, s2, s12 = lse(l1), lse(l2), lse(np.asarray(l1) + np.asarray(l2))
    a = s1 + s2
    lh = np.array([0.0, np.log(p1) + s1, np.log(p2) + s2,
                   np.log(p1) + np.log(p2) + a + np.log1p(-np.exp(s12 - a)), np.log(p12) + s12])
    return np.exp(lh - lse(lh))


def _clean(o):
    """Replace NaN by None (null) so that the file is standard JSON."""
    if isinstance(o, dict):
        return {k: _clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_clean(v) for v in o]
    if isinstance(o, (float, np.floating)) and np.isnan(o):
        return None
    return o


def write_json(obj, path):
    obj = _clean(obj)

    def conv(o):
        if isinstance(o, (np.floating,)):
            return float(o)
        if isinstance(o, (np.integer,)):
            return int(o)
        if isinstance(o, (np.bool_,)):
            return bool(o)
        raise TypeError(type(o))
    Path(path).write_text(json.dumps(obj, indent=1, sort_keys=True, default=conv) + "\n")
