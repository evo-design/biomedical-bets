"""DR4 and soluble CD21 (CR2) in four cohorts measured with other assays than Olink.

For each cohort: the strongest association in the extended MHC and in the CR2 cis window (CR2 +/- 1 Mb, a check that the
assay reads CR2), the effect of the DR4-tagging allele rs35118762-T (r = 1.00 with DRB1*04 in 1000 Genomes Europeans),
the mean effect over all SNPs with r^2 >= 0.6 with DR4, and the correlation across MHC SNPs between the CR2 z score
and the SNP's correlation with DR4 (if DR4 drives the signal, z should track r).

Cohorts (summary statistics): Fenland plasma SomaScan v4 (GRCh37, matched to 1000 Genomes by position and alleles);
plasma SomaScan 7k (Yang et al. 2025), cerebrospinal fluid SomaScan 7k (Western et al. 2024), and paediatric plasma
mass spectrometry (Niu et al. 2025) from GWAS Catalog harmonised files (GRCh38, matched by rsID and alleles).
Strand-ambiguous SNPs (A/T, C/G) are not aligned.

The Fenland look-up service returns only variants with P <= 0.05, so for Fenland only the tag effect and the leads are
used (no tag mean, no SNP-wide correlation, no per-SNP output).

Outputs: results/xplat_summary.tsv, results/xplat_snps.tsv.gz (per SNP: cohort, rsid, r with DR4, z for the alt allele),
         results/fenland_catalog_row.tsv (the GWAS Catalog's curated MHC row for Fenland CR2, and the same SNP in the
         look-up data)
"""
import gzip
import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

OWN = DATA / "dr4-soluble-cd21"
RES = HERE / "results"
TAG = "rs35118762"
R2_TAGS = 0.6
COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}
COHORTS = [  # key, label, platform, fluid, source
    ("fenland", "Fenland", "SomaScan v4", "plasma", "fenland"),
    ("yang", "Plasma SomaScan (Yang)", "SomaScan 7k", "plasma", "GCST90618558"),
    ("csf", "CSF SomaScan (Western)", "SomaScan 7k", "cerebrospinal fluid", "GCST90422736"),
    ("ms", "Paediatric plasma MS (Niu)", "mass spectrometry", "plasma", "GCST90453198"),
]

ref_all = pd.read_csv(RES / "dr4_tags_1000g.tsv.gz", sep="\t", dtype={"rsid": str})
ref = ref_all[~ref_all.apply(lambda r: COMP[r["ref"]] == r["alt"], axis=1)]  # drop strand-ambiguous SNPs
by_rs = ref.drop_duplicates("rsid", keep=False).set_index("rsid")
ref["key"] = ref["pos_grch37"].astype(str) + ":" + ref["ref"] + ":" + ref["alt"]
by_pos = ref.drop_duplicates("key", keep=False).set_index("key")
dr4_freq = json.load(open(RES / "dr4_freq.json"))["dr4_freq"]


def mlog10p(beta, se, p):
    """-log10 P from the reported P, or from beta/SE when P underflows to 0."""
    if p > 0:
        return -math.log10(p)
    z = abs(beta / se)
    return -(stats.norm.logsf(z) + math.log(2)) / math.log(10)


def load_fenland(region):
    d = pd.read_csv(OWN / "fenland" / f"fenland_cr2_{region}.tsv.gz", sep="\t", dtype=str)
    out = pd.DataFrame({
        "pos37": d["pos"].astype(int), "ea": d["Allele1"].str.upper(), "oa": d["Allele2"].str.upper(),
        "beta": d["Effect"].astype(float), "se": d["StdErr"].astype(float), "p": d["Pvalue"].astype(float),
        "eaf": d["Freq1"].astype(float), "n": d["TotalSampleSize"].astype(float), "rsid": d["rsid"]})
    return out


def load_gwascat(acc, region):
    d = pd.read_csv(OWN / "gwascat" / f"{acc}_{region}.tsv.gz", sep="\t", dtype=str)
    return pd.DataFrame({
        "ea": d["effect_allele"].str.upper(), "oa": d["other_allele"].str.upper(), "beta": d["beta"].astype(float),
        "se": d["standard_error"].astype(float), "p": d["p_value"].astype(float),
        "eaf": pd.to_numeric(d["effect_allele_frequency"], errors="coerce"), "n": pd.to_numeric(d["n"], errors="coerce"),
        "rsid": d["rsid"], "pos38": d["base_pair_location"].astype(int)})


def align(df, source):
    """Attach the 1000 Genomes reference row and orient z to the alt allele (sign) of that row."""
    if source == "fenland":
        k1 = df["pos37"].astype(str) + ":" + df["oa"] + ":" + df["ea"]  # effect allele = alt
        k2 = df["pos37"].astype(str) + ":" + df["ea"] + ":" + df["oa"]  # effect allele = ref
        s1, s2 = k1.isin(by_pos.index), k2.isin(by_pos.index)
        key = np.where(s1, k1, np.where(s2, k2, ""))
        sign = np.where(s1, 1.0, np.where(s2, -1.0, 0.0))
        m = df.assign(key=key, sign=sign)
        m = m[m["sign"] != 0].copy()
        refrows = by_pos.loc[m["key"]]
    else:
        m = df[df["rsid"].isin(by_rs.index)].copy()
        refrows = by_rs.loc[m["rsid"]]
        ref_a, alt_a = refrows["ref"].values, refrows["alt"].values
        ea, oa = m["ea"].values, m["oa"].values
        sign = np.where((ea == alt_a) & (oa == ref_a), 1.0, np.where((ea == ref_a) & (oa == alt_a), -1.0, 0.0))
        m["sign"] = sign
        keep = sign != 0
        m, refrows = m[keep].copy(), refrows[keep]
    m["ref_rsid"] = refrows.index if source != "fenland" else refrows["rsid"].values
    m["r_alt_dr4"] = refrows["r_alt_dr4"].values
    m["z_alt"] = m["sign"] * m["beta"] / m["se"]
    # z aligned to the allele positively correlated with DR4
    m["z_dr4"] = np.sign(m["r_alt_dr4"]) * m["z_alt"]
    return m


summary, snps = [], []
for key, label, platform, fluid, source in COHORTS:
    if source == "fenland":
        mhc, cis = load_fenland("mhc"), load_fenland("cis")
    else:
        mhc, cis = load_gwascat(source, "mhc"), load_gwascat(source, "cis")
    if mhc.empty or cis.empty:
        raise RuntimeError(f"empty input for {key}")
    for d in (mhc, cis):
        d["mlp"] = [mlog10p(b, s, p) for b, s, p in zip(d["beta"], d["se"], d["p"])]
    lead_m, lead_c = mhc.loc[mhc["mlp"].idxmax()], cis.loc[cis["mlp"].idxmax()]
    a = align(mhc, source)
    t = a[a["ref_rsid"] == TAG]
    if len(t) != 1:
        raise RuntimeError(f"{key}: tag {TAG} found {len(t)} times")
    t = t.iloc[0]
    # allele frequency of the DR4-tagging allele (rs35118762-T, the alt allele, r > 0) in the cohort
    tag_alt_is_effect = t["sign"] > 0
    f_tag = t["eaf"] if tag_alt_is_effect else 1 - t["eaf"]
    n_tag = t["n"]
    z_tag = t["z_dr4"]
    se_sd = 1 / math.sqrt(2 * f_tag * (1 - f_tag) * n_tag)
    good = a[a["r_alt_dr4"] ** 2 >= R2_TAGS]
    rr = stats.pearsonr(a["r_alt_dr4"], a["z_alt"])
    truncated = bool(mhc["p"].max() <= 0.05)
    if truncated:  # the Fenland look-up returns only P <= 0.05: tag means and SNP-wide correlations would be biased
        print(f"{key}: summary statistics truncated at P <= 0.05; tag mean and z-r correlation not computed")
        good, rr = good.iloc[0:0], (float("nan"), float("nan"))
    summary.append({
        "cohort": key, "label": label, "platform": platform, "fluid": fluid, "source": source,
        "n_mhc_snps": len(mhc), "n_aligned": len(a),
        "mhc_lead_rsid": lead_m["rsid"], "mhc_lead_mlog10p": lead_m["mlp"],
        # correlation of the MHC lead's 1000 Genomes alt allele with DR4 (any strand; NaN if not in the reference)
        "mhc_lead_r_dr4": float(ref_all.loc[ref_all["rsid"] == lead_m["rsid"], "r_alt_dr4"].iloc[0])
        if (ref_all["rsid"] == lead_m["rsid"]).sum() == 1 else float("nan"),
        "cis_lead_rsid": cis.loc[cis["mlp"].idxmax(), "rsid"], "cis_lead_mlog10p": lead_c["mlp"],
        "tag_beta_dr4": float(np.sign(t["r_alt_dr4"]) * t["sign"] * t["beta"]), "tag_se": float(t["se"]),
        "tag_z_dr4": float(z_tag), "tag_mlog10p": float(t["mlp"]), "tag_freq": float(f_tag), "tag_n": float(n_tag),
        "tag_r_dr4": float(t["r_alt_dr4"]),
        "sd_per_allele": float(z_tag * se_sd), "sd_ci_low": float((z_tag - 1.96) * se_sd),
        "sd_ci_high": float((z_tag + 1.96) * se_sd), "z2_over_n": float(z_tag ** 2 / n_tag),
        "truncated_p05": truncated,
        "n_tags_r2_06": len(good), "mean_z_tags": float(good["z_dr4"].mean()) if len(good) else float("nan"),
        "min_z_tags": float(good["z_dr4"].min()) if len(good) else float("nan"),
        "max_z_tags": float(good["z_dr4"].max()) if len(good) else float("nan"),
        "corr_z_vs_r": float(rr[0]), "corr_z_vs_r_p": float(rr[1]),
    })
    if not truncated:
        s = a[["ref_rsid", "r_alt_dr4", "z_alt"]].rename(columns={"ref_rsid": "rsid"}).assign(cohort=key)
        snps.append(s)

summ = pd.DataFrame(summary)
summ.to_csv(RES / "xplat_summary.tsv", sep="\t", index=False, float_format="%.6g", lineterminator="\n")
allsnps = pd.concat(snps).sort_values(["cohort", "rsid"])
with gzip.GzipFile(RES / "xplat_snps.tsv.gz", "wb", mtime=0) as gz:
    gz.write(allsnps.to_csv(sep="\t", index=False, float_format="%.5g", lineterminator="\n").encode())

# The curated GWAS Catalog row for Fenland CR2 in the MHC, and the same SNP in the look-up data
js = json.load(open(OWN / "gwascat" / "GCST90247168_associations.json"))
rows = js["_embedded"]["associations"]
cat = [r for r in rows if any(l.startswith("6:") for l in r["locations"])]
if len(cat) != 1:
    raise RuntimeError(f"expected one MHC row in the curated Fenland CR2 associations, found {len(cat)}")
cat = cat[0]
rs = cat["snp_allele"][0]["rs_id"]
fen = load_fenland("mhc")
fr = fen[fen["rsid"] == rs]
if len(fr) != 1:
    raise RuntimeError(f"{rs} not found once in the Fenland look-up data")
fr = fr.iloc[0]
eff_allele = cat["snp_allele"][0]["effect_allele"]
fb = fr["beta"] if fr["ea"] == eff_allele else -fr["beta"]
r_ref = ref_all[ref_all["rsid"] == rs]
pd.DataFrame([{
    "rsid": rs, "effect_allele": eff_allele, "catalog_beta": cat["beta"], "catalog_p": cat["p_value"],
    "catalog_location_grch38": cat["locations"][0], "catalog_mapped_genes": ",".join(cat["mapped_genes"]),
    "lookup_beta": fb, "lookup_se": fr["se"], "lookup_p": fr["p"], "lookup_eaf": fr["eaf"] if fr["ea"] == eff_allele else 1 - fr["eaf"],
    "lookup_n": fr["n"],
    # rs3997872 is A/T: its 1000 Genomes correlation is reported for the 1000 Genomes alt allele and is not strand-checked
    "kg_alt": r_ref["alt"].iloc[0] if len(r_ref) else "", "kg_r_alt_dr4": r_ref["r_alt_dr4"].iloc[0] if len(r_ref) else float("nan"),
    "kg_alt_af": r_ref["alt_af_eur"].iloc[0] if len(r_ref) else float("nan"),
}]).to_csv(RES / "fenland_catalog_row.tsv", sep="\t", index=False, float_format="%.6g", lineterminator="\n")
pd.set_option("display.width", 250)
print(summ.drop(columns=["label", "platform", "fluid", "source"]).T.to_string())
print(open(RES / "fenland_catalog_row.tsv").read())
