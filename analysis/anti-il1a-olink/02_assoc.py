"""Step 2: the DRB1*13:02 haplotype in antibody and protein summary statistics.

Reads the LD files of step 1, the DBDS anti-cytokine autoantibody GWAS (MHC rows), plasma IL-1 alpha and IL-1-family
protein GWAS from the GWAS Catalog (Olink, SomaScan and a bead immunoassay) and the HLA association tables of Krishna
et al. (2024). Writes:
  results/antibody_specificity.tsv  aligned z of the DRB1*13:02 tag in seven anti-cytokine autoantibody GWAS
  results/platform_tests.tsv        mean aligned z over DRB1*13:02 tags, per IL-1 alpha dataset, with the value
                                    expected if carriers had truly lower IL-1 alpha (depletion)
  results/il1_family_ukb.tsv        the same for 15 IL-1-family proteins in UK Biobank Olink data (and 3 in SCALLOP)
  results/cross_allele.tsv          11 DRB1 alleles: antibody z (DBDS) and protein z (UK Biobank Olink)
  results/mirror_scallop.tsv.gz     per-SNP aligned z, anti-IL-1 alpha (DBDS) and Olink IL-1 alpha (SCALLOP)
  results/haplotype_fits.tsv        single-marker fits of the MHC z-profiles (387 fully typed European samples)
  results/krishna_rows.tsv          IL-1 alpha rows of the Krishna et al. tables
  results/assoc_summary.json
"""
import sys
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (DL, LD, RES, EUR_TAG_R2, AFR_TAG_R2, PALINDROMIC, load_ld, load_gc, load_dbds, std_frame, align,  # noqa: E402
                    cis_min_p, dump)

OUT = {}
kg, R, names = load_ld("eur")
kg["r1302"] = R[:, names.index("DRB1*13:02")]
kg["r0604"] = R[:, names.index("DQB1*06:04")]
tags = kg[(kg["r1302"] ** 2 >= EUR_TAG_R2) & ~kg["pal"]].copy()
OUT["n_eur_tags"] = int(len(tags))
P_EUR = float(pd.read_json(RES / "ld_summary.json")["eur"]["freq_DRB1_1302"])

afr = pd.read_csv(LD / "afr_1302.tsv.gz", sep="\t")
afr["pal"] = [(a, b) in PALINDROMIC for a, b in zip(afr["ref"], afr["alt"])]
afr_tags = afr[(afr["r1302"] ** 2 >= AFR_TAG_R2) & ~afr["pal"] & afr["af"].between(0.01, 0.99)].copy()
P_AFR = float(pd.read_json(RES / "ld_summary.json")["afr"]["freq_DRB1_1302"])
OUT["n_afr_tags"] = int(len(afr_tags))
OUT["afr_max_r2"] = float((afr["r1302"] ** 2).max())

# ----------------------------------------------------------------------------- Krishna et al. 2024 (UKB-PPP Olink)
sys.path.insert(0, str(DL / "pylib" / "xlrd-2.0.1-py2.py3-none-any.whl"))
import xlrd  # noqa: E402

KZ = DL / "krishna" / "41467_2024_50583_MOESM4_ESM.zip"


def krishna_table(k):
    with zipfile.ZipFile(KZ) as z:
        book = xlrd.open_workbook(file_contents=z.read(f"Supplementary_tables/Supplementary_Data{k}.xls"))
    frames = []
    for sh in book.sheets():
        hdr_i = next((i for i in range(min(10, sh.nrows)) if "beta" in [str(v).strip() for v in sh.row_values(i)]), None)
        if hdr_i is None:
            continue
        hdr = [str(v).strip() for v in sh.row_values(hdr_i)]
        frames.append(pd.DataFrame([sh.row_values(i) for i in range(hdr_i + 1, sh.nrows)], columns=hdr))
    if not frames:
        raise ValueError(f"Supplementary Data {k}: no table with a beta column")
    return pd.concat(frames, ignore_index=True)


kr_rows = []
for k, label in [(1, "discovery (ST1)"), (11, "combined (ST11)"), (6, "European replication (ST6)"),
                 (8, "Central/South Asian (ST8)"), (2, "conditional (ST2)")]:
    t = krishna_table(k)
    t = t[t["gene"].astype(str).str.startswith("IL1A_")]
    if len(t) == 0:
        raise ValueError(f"no IL1A row in Supplementary Data {k}")
    for _, r in t.iterrows():
        kr_rows.append({"table": label, "variant": r["allele"], "conditioned_on": r.get("conditioned_on", ""),
                        "beta_std": float(r["beta"]), "minus_log10P": float(r["minus_log10P"]),
                        "var_explained": float(r["var_explained"]), "N": int(float(r["N"]))})
kr = pd.DataFrame(kr_rows)
kr.to_csv(RES / "krishna_rows.tsv", sep="\t", index=False, float_format="%.6g")
# Krishna's betas are standardized (correlation-scale) effects, not per-allele protein units: for each marginal row
# the squared beta equals the variance explained. Check it, since the per-allele effect below rests on it.
marg = kr[kr["conditioned_on"].fillna("").astype(str) == ""]
dev = float(((marg["beta_std"] ** 2 - marg["var_explained"]).abs() / marg["var_explained"]).max())
if dev > 1e-3:
    raise ValueError(f"Krishna beta squared differs from variance explained (max relative deviation {dev:.3g})")
OUT["krishna_beta_sq_vs_var_explained_max_rel_dev"] = dev
ve = kr.loc[(kr["table"] == "combined (ST11)") & (kr["variant"] == "HLA_DRB1_13_02"), "var_explained"]
if len(ve) != 1:
    raise ValueError("DRB1*13:02 row missing from Supplementary Data 11")
VE = float(ve.iloc[0])
BETA_SD = float(np.sqrt(VE / (2 * P_EUR * (1 - P_EUR))))   # per-allele effect in SD units implied by Krishna
OUT["beta_sd_per_allele"] = BETA_SD
OUT["var_explained_ST11"] = VE
# Krishna's IL-1-family leads (which proteins does DRB1*13:02 lead?)
st11 = krishna_table(11)
fam = ["IL1A", "IL1B", "IL1RN", "IL18", "IL18BP", "IL18R1", "IL18RAP", "IL1R1", "IL1R2", "IL1RAP", "IL1RL1", "IL1RL2",
       "IL33", "IL36A", "IL36G"]
st11 = st11[st11["gene_short"].isin(fam)]
OUT["krishna_ST11_IL1family_leads"] = {r["gene_short"]: r["allele"] for _, r in st11.sort_values("gene_short").iterrows()}
OUT["krishna_ST11_n_led_by_1302"] = int((st11["allele"] == "HLA_DRB1_13_02").sum())
# Supplementary Data 5 (omnibus tests of amino-acid positions) has no beta column; read it separately
with zipfile.ZipFile(KZ) as z:
    b5 = xlrd.open_workbook(file_contents=z.read("Supplementary_tables/Supplementary_Data5.xls"))
rows5 = []
for sh in b5.sheets():
    hdr_i = next((i for i in range(min(10, sh.nrows)) if "AApos" in [str(v).strip() for v in sh.row_values(i)]), None)
    if hdr_i is None:
        continue
    hdr = [str(v).strip() for v in sh.row_values(hdr_i)]
    rows5 += [dict(zip(hdr, sh.row_values(i))) for i in range(hdr_i + 1, sh.nrows)]
st5 = pd.DataFrame(rows5)
st5 = st5[st5["gene"].astype(str).str.startswith("IL1A_")].sort_values("conditional_round")
OUT["krishna_ST5_IL1A_positions"] = [{"position": r["AApos"], "round": int(float(r["conditional_round"])),
                                      "minus_log10P": float(r["omnibus_minus_log10P"])} for _, r in st5.iterrows()]

# ----------------------------------------------------------------------------- datasets
DATASETS = {  # name: (loader, N, platform, label); N is the study's initial sample size in the GWAS Catalog record
    # (checked against the REST API, 28 December 2026). Where the file has a per-SNP sample-size column, the mean of it
    # over the matched DRB1*13:02 tags replaces N in the expected z and the Stouffer weights (see the platform tests).
    "LOYA_IL1A": ("gc", 47745, "Olink", "UK Biobank"),
    "SCALLOP_IL1A": ("gc", 11788, "Olink", "SCALLOP"),
    "AGES_IL1A": ("ages", 5330, "SomaScan", "AGES"),
    "INTERVAL_IL1A": ("interval", 3301, "SomaScan", "INTERVAL"),
    "YANG_EUR_IL1A": ("yang", 2338, "SomaScan", "Knight ADRC"),
    "KORA_IL1A": ("kora", 997, "SomaScan", "KORA"),
    "THAREJA_IL1A": ("gc", 2935, "SomaScan", "Qatar Genome"),
    "CAKIR_IL1A_early": ("gc", 2227, "Bead immunoassay", "Pregnancy cohort"),
    "CAKIR_IL1A_mid": ("gc", 2098, "Bead immunoassay", "Pregnancy cohort (mid)"),
}
_cache = {}


def get(name):
    if name in _cache:
        return _cache[name]
    kind = DATASETS.get(name, ("gc",))[0]
    if name.startswith("DBDS_"):
        o = load_dbds(name[5:])
    elif kind == "gc":
        o = load_gc(name)
    elif kind in ("ages", "interval"):
        d = pd.read_csv(DL / "full" / f"{name}.region.tsv.gz", sep="\t", dtype={"chromosome": str})
        o = std_frame(d, p="p_value")
    elif kind == "yang":
        d = pd.read_csv(DL / "full" / "YANG_EUR_IL1A.region.tsv", sep="\t", dtype={"chromosome": str})
        o = std_frame(d, n="n", logp="neg_log_10_p_value")
    elif kind == "kora":
        d = pd.read_csv(DL / "full" / "KORA_IL1A.region.tsv", sep="\t", dtype={"chromosome": str})
        o = std_frame(d, z="z", n="neff", p="p_value")
    else:
        raise ValueError(name)
    m = align(o, kg)
    print(f"{name}: rows {len(o)}, matched MHC SNPs {len(m)}, build {m['build'].iloc[0]}", flush=True)
    _cache[name] = (o, m)
    return o, m


def zbar(m, N, p=P_EUR, tagset=None):
    """Mean z over DRB1*13:02 tags, signed so that negative means lower in carriers; expected z if the Krishna
    per-allele effect (in SD) applied: -beta_SD * sqrt(2pqN) * mean |r|."""
    t = m.merge((tags if tagset is None else tagset)[["row"]], on="row")
    if len(t) == 0:
        raise ValueError("no DRB1*13:02 tags matched")
    t = t.assign(z_al=t["z_alt"] * np.sign(t["r1302"]), r2=t["r1302"] ** 2).sort_values(["r2", "pos37"], ascending=[False, True])
    return {"n_tags": int(len(t)), "zbar": float(t["z_al"].mean()), "z_min": float(t["z_al"].min()),
            "z_max": float(t["z_al"].max()), "z_best_tag": float(t["z_al"].iloc[0]), "best_tag_pos37": int(t["pos37"].iloc[0]),
            "mean_abs_r": float(t["r1302"].abs().mean()), "N": N,
            "z_expected": float(-BETA_SD * np.sqrt(2 * p * (1 - p) * N) * t["r1302"].abs().mean())}


# ----------------------------------------------------------------------------- 1. antibody: seven DBDS traits at the tag
TRAITS = ["IL1a", "IL10", "IL6", "GMCSF", "IFNa", "IFNb", "IFNg"]
TRAIT_LABEL = {"IL1a": "IL-1\u03b1", "IL10": "IL-10", "IL6": "IL-6", "GMCSF": "GM-CSF", "IFNa": "IFN-\u03b1",
               "IFNb": "IFN-\u03b2", "IFNg": "IFN-\u03b3"}
_, mab = get("DBDS_IL1a")
t_ab = mab.merge(tags[["row", "pos37", "r1302"]].rename(columns={"pos37": "p37", "r1302": "r"}), on="row")
t_ab = t_ab.assign(z_al=t_ab["z_alt"] * np.sign(t_ab["r"]), r2=t_ab["r"] ** 2)
best = t_ab.sort_values(["r2", "z_al"], ascending=[False, False]).iloc[0]
# the tag used in every trait: rs7451882 (= rs114845666), GRCh38 6:32,612,915, r^2 1.00 with DRB1*13:02
TAG38 = 32612915
tag_row = kg.loc[kg["pos38"] == TAG38]
if len(tag_row) != 1:
    raise ValueError("tag SNP not in the 1000 Genomes extract")
tag_row = tag_row.iloc[0]
spec = []
for tr in TRAITS:
    _, m = get(f"DBDS_{tr}")
    h = m[m["row"] == tag_row["row"]]
    if len(h) != 1:
        raise ValueError(f"tag missing in DBDS {tr}")
    z = float(h["z_alt"].iloc[0] * np.sign(tag_row["r1302"]))
    mt = zbar(m, int(m["n"].max()))
    # N: largest per-SNP sample size among the matched MHC rows of the file; N_tag: the per-SNP sample size at the tag
    spec.append({"trait": tr, "label": TRAIT_LABEL[tr], "N": int(m["n"].max()), "N_tag": int(h["n"].iloc[0]), "z_tag": z,
                 "p_tag": float(2 * stats.norm.sf(abs(z))), "zbar_tags": mt["zbar"], "n_tags": mt["n_tags"],
                 "mhc_min_p": float(m["p"].min())})
spec = pd.DataFrame(spec)
spec.to_csv(RES / "antibody_specificity.tsv", sep="\t", index=False, float_format="%.6g")
OUT["tag"] = {"pos37": int(tag_row["pos37"]), "pos38": TAG38, "r2_1302": float(tag_row["r1302"] ** 2),
              "alt": tag_row["alt"], "ref": tag_row["ref"], "alt_freq_eur": float(tag_row["af"])}
lead = mab.loc[mab["p"].idxmin()]
OUT["dbds_il1a_lead"] = {"pos38": int(lead["pos"]), "p": float(lead["p"]), "z_abs": float(abs(lead["z"])),
                         "r_1302": float(kg.loc[kg["row"] == lead["row"], "r1302"].iloc[0])}
print(spec.to_string(), flush=True)

# ----------------------------------------------------------------------------- 2. platform tests
plat = []
for name, (kind, N, platform, label) in DATASETS.items():
    o, m = get(name)
    tn = m.merge(tags[["row"]], on="row")["n"]
    # analyzed sample size: mean per-SNP n at the tags when the file reports n, else the catalog N
    has_n = bool(len(tn)) and bool(tn.notna().all())
    N_used = int(round(float(tn.mean()))) if has_n else N
    r = zbar(m, N_used)
    r.update(cis_min_p(o, m["build"].iloc[0]))
    r.update({"dataset": name, "platform": platform, "label": label, "ancestry_tags": "EUR", "N_catalog": N,
              "N_source": "per-SNP n at tags" if has_n else "GWAS Catalog"})
    plat.append(r)
# continental African Olink cohort at African tags
o = load_gc("SOREMEKUN_IL1A")
om = o[o["chrom"] == "6"]
m = afr_tags.merge(om, left_on="pos38", right_on="pos")
same = (m["ea"] == m["alt"]) & (m["oa"] == m["ref"])
flip = (m["ea"] == m["ref"]) & (m["oa"] == m["alt"])
m = m[same | flip].copy()
m["z_al"] = np.where(m["ea"] == m["alt"], m["z"], -m["z"]) * np.sign(m["r1302"])
r = {"dataset": "SOREMEKUN_IL1A", "platform": "Olink", "label": "Uganda (African)", "ancestry_tags": "AFR",
     "n_tags": int(len(m)), "zbar": float(m["z_al"].mean()), "z_min": float(m["z_al"].min()), "z_max": float(m["z_al"].max()),
     "z_best_tag": float(m.sort_values(["r1302"], key=lambda s: -s ** 2)["z_al"].iloc[0]),
     "mean_abs_r": float(m["r1302"].abs().mean()), "N": 525, "N_catalog": 525, "N_source": "GWAS Catalog",
     "z_expected": float(-BETA_SD * np.sqrt(2 * P_AFR * (1 - P_AFR) * 525) * m["r1302"].abs().mean())}
r.update(cis_min_p(o, "38"))
plat.append(r)
plat = pd.DataFrame(plat)


def stouffer(keys):
    s = plat.set_index("dataset").loc[keys]
    w = np.sqrt(s["N"].astype(float))
    return {"z": float((w * s["zbar"]).sum() / np.sqrt((w ** 2).sum())),
            "z_expected": float((w * s["z_expected"]).sum() / np.sqrt((w ** 2).sum())), "cohorts": keys}


OUT["somascan_combined_eur"] = stouffer(["YANG_EUR_IL1A", "KORA_IL1A", "AGES_IL1A", "INTERVAL_IL1A"])
OUT["somascan_combined_all5"] = stouffer(["YANG_EUR_IL1A", "KORA_IL1A", "AGES_IL1A", "INTERVAL_IL1A", "THAREJA_IL1A"])
cols = ["dataset", "label", "platform", "ancestry_tags", "N", "N_catalog", "N_source", "n_tags", "zbar", "z_expected", "z_min", "z_max",
        "z_best_tag", "mean_abs_r", "n_cis", "cis_min_p"]
plat[cols].to_csv(RES / "platform_tests.tsv", sep="\t", index=False, float_format="%.6g")
print(plat[cols].to_string(), flush=True)

# ----------------------------------------------------------------------------- 3. specificity across the IL-1 family
fam_rows = []
for g in fam:
    o, m = get(f"LOYA_{g}")
    r = zbar(m, 47745)
    fam_rows.append({"cohort": "UK Biobank", "protein": g, "n_tags": r["n_tags"], "zbar": r["zbar"]})
for g in ["IL18", "IL18R1", "IL33"]:
    o, m = get(f"SCALLOP_{g}")
    r = zbar(m, 0)
    fam_rows.append({"cohort": "SCALLOP", "protein": g, "n_tags": r["n_tags"], "zbar": r["zbar"]})
fam_df = pd.DataFrame(fam_rows)
fam_df.to_csv(RES / "il1_family_ukb.tsv", sep="\t", index=False, float_format="%.6g")
print(fam_df.to_string(), flush=True)

# ----------------------------------------------------------------------------- 4. cross-allele test (11 DRB1 alleles)
_, mlo = get("LOYA_IL1A")
both = mab[["row", "z_alt"]].merge(mlo[["row", "z_alt"]], on="row", suffixes=("_ab", "_pr"))
both = both[~kg.loc[both["row"], "pal"].values]
# the two-field DRB1 alleles of the European panel whose best non-palindromic tag among the SNPs in both files reaches
# r2 >= 0.8 (11 of 19); the other eight (01:02, 04:01, 04:04, 04:07, 11:01, 11:04, 13:03, 14:54) peak at r2 0.26-0.76
ALLELES = ["DRB1*01:01", "DRB1*03:01", "DRB1*07:01", "DRB1*08:01", "DRB1*09:01", "DRB1*10:01", "DRB1*12:01",
           "DRB1*13:01", "DRB1*13:02", "DRB1*15:01", "DRB1*16:01"]
rows = []
for a in ALLELES:
    rr = R[both["row"].values, names.index(a)]
    bb = both.assign(r=rr, r2=rr ** 2).sort_values(["r2", "row"], ascending=[False, True])
    t = bb.iloc[0]
    s = np.sign(t["r"])
    rows.append({"allele": a, "best_tag_pos37": int(kg.loc[int(t["row"]), "pos37"]), "best_r2": float(t["r2"]),
                 "z_antibody": float(t["z_alt_ab"] * s), "z_il1a_ukb": float(t["z_alt_pr"] * s)})
ca = pd.DataFrame(rows)
ca.to_csv(RES / "cross_allele.tsv", sep="\t", index=False, float_format="%.6g")
ok = ca[ca["best_r2"] >= EUR_TAG_R2]
ok2 = ok[ok["allele"] != "DRB1*13:02"]
s1, s2 = stats.spearmanr(ok["z_antibody"], ok["z_il1a_ukb"]), stats.spearmanr(ok2["z_antibody"], ok2["z_il1a_ukb"])
OUT["cross_allele"] = {"n_alleles": int(len(ok)), "rho_with_1302": float(s1.statistic), "p_with": float(s1.pvalue),
                       "rho_without_1302": float(s2.statistic), "p_without": float(s2.pvalue),
                       "min_best_r2": float(ok["best_r2"].min())}
print(ca.to_string(), OUT["cross_allele"], flush=True)


# ----------------------------------------------------------------------------- 5. MHC-wide mirror (profile correlation)
def profile(name_pr):
    _, mp = get(name_pr)
    mm = mab[["row", "z_alt"]].merge(mp[["row", "z_alt"]], on="row", suffixes=("_ab", "_pr"))
    mm["r1302"] = kg.loc[mm["row"], "r1302"].values
    mm["r0604"] = kg.loc[mm["row"], "r0604"].values
    sig = mm[(mm["z_alt_ab"].abs() >= 4) | (mm["z_alt_pr"].abs() >= 4)]
    outh = mm[(mm["r1302"].abs() <= 0.1) & (mm["r0604"].abs() <= 0.1)]
    so = outh[(outh["z_alt_ab"].abs() >= 4) | (outh["z_alt_pr"].abs() >= 4)]
    res = {"n_all": int(len(mm)), "r_all": float(np.corrcoef(mm["z_alt_ab"], mm["z_alt_pr"])[0, 1]),
           "n_sig": int(len(sig)), "r_sig": float(np.corrcoef(sig["z_alt_ab"], sig["z_alt_pr"])[0, 1]),
           "n_sig_outside": int(len(so)), "r_sig_outside": float(np.corrcoef(so["z_alt_ab"], so["z_alt_pr"])[0, 1])}
    return mm, res


mm_sc, OUT["mirror_scallop"] = profile("SCALLOP_IL1A")
_, OUT["mirror_ukb"] = profile("LOYA_IL1A")
# control: the same profile correlation against the other six autoantibodies
OUT["mirror_scallop_other_antibodies"] = {}
_, msc = get("SCALLOP_IL1A")
for tr in TRAITS[1:]:
    _, m = get(f"DBDS_{tr}")
    mm = m[["row", "z_alt"]].merge(msc[["row", "z_alt"]], on="row", suffixes=("_ab", "_pr"))
    sig = mm[(mm["z_alt_ab"].abs() >= 4) | (mm["z_alt_pr"].abs() >= 4)]
    OUT["mirror_scallop_other_antibodies"][tr] = float(np.corrcoef(sig["z_alt_ab"], sig["z_alt_pr"])[0, 1])
mm_sc = mm_sc.merge(kg[["row", "pos37", "pos38"]], on="row").sort_values("pos37")
mm_sc[["pos37", "pos38", "z_alt_ab", "z_alt_pr", "r1302", "r0604"]].to_csv(
    RES / "mirror_scallop.tsv.gz", sep="\t", index=False, float_format="%.5g", compression={"method": "gzip", "mtime": 0})
print("mirror", OUT["mirror_scallop"], OUT["mirror_ukb"], OUT["mirror_scallop_other_antibodies"], flush=True)

# ----------------------------------------------------------------------------- 6. which allele? single-marker fits
kgt, Rt, nt = load_ld("eur_typed")
fit_rows = []
for name in ["DBDS_IL1a", "SCALLOP_IL1A", "LOYA_IL1A"]:
    _, m = get(name)
    mt = kgt.merge(m[["pos37", "pos38", "ref", "alt", "z_alt"]], on=["pos37", "pos38", "ref", "alt"])
    z = mt["z_alt"].values
    Rm = Rt[mt["row"].values, :]
    for j, k in enumerate(nt):
        r = Rm[:, j]
        if np.isnan(r).any():
            continue
        lam = (r @ z) / (r @ r)
        fit_rows.append({"trait": name, "marker": k, "lambda": float(lam),
                         "R2": float(1 - ((z - lam * r) ** 2).sum() / (z ** 2).sum()), "n_snps": int(len(z))})
fits = pd.DataFrame(fit_rows).sort_values(["trait", "R2"], ascending=[True, False])
fits["rank"] = fits.groupby("trait").cumcount() + 1
fits.to_csv(RES / "haplotype_fits.tsv", sep="\t", index=False, float_format="%.6g")
OUT["fits_top3"] = {t: g.head(3)[["marker", "R2", "lambda"]].to_dict("records") for t, g in fits.groupby("trait")}
print(OUT["fits_top3"], flush=True)

dump(OUT, RES / "assoc_summary.json")
print("done", flush=True)
