"""Step 2. Disease associations of the DRB1*13:02 and DRB1*13:01 tag SNPs in FinnGen release 12 and Pan-UK Biobank
(European ancestry), the two-cohort inverse-variance pooling, the DRB1*13:02 versus DRB1*13:01 contrast, and the
across-allele comparison of anti-IL-1alpha z with rheumatoid arthritis log odds ratio (with a sensitivity version
that enters DRB1*13:02 through rs7451882 in place of DQB1*06:04, its haplotype partner).

Reads results/allele_tags.tsv and results/dbds_snps.tsv from step 1. Writes results/finngen_snps.tsv,
results/panukb_snps.tsv, results/pooled.tsv, results/allele_ra.tsv and results/assoc_summary.json.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402
from common import DL, FINNGEN, PANUKB, RES, SNPS, TAG_R2, MIN_MARKER_FREQ, dump  # noqa: E402

# ---- FinnGen R12: rows at the three SNPs, beta oriented to the counted allele
man = pd.read_csv(DL / "finngen" / "finngen_R12_manifest.tsv", sep="\t").set_index("phenocode")
fg_tables = {}
for ep in FINNGEN:
    t = pd.read_csv(DL / "finngen" / f"{ep}.tsv.gz", sep="\t", dtype={"ref": str, "alt": str})
    t.columns = [c.lstrip("#") for c in t.columns]
    if t.empty:
        raise SystemExit(f"FinnGen {ep}: empty window")
    fg_tables[ep] = t


def fg_row(ep, pos38, a, b):
    t = fg_tables[ep]
    h = t[(t["pos"] == pos38) & (((t["ref"] == a) & (t["alt"] == b)) | ((t["ref"] == b) & (t["alt"] == a)))]
    return h


rows = []
for ep, name in FINNGEN.items():
    for rs, s in SNPS.items():
        h = fg_row(ep, s["pos38"], s["ref"], s["alt"])
        if len(h) != 1:
            raise SystemExit(f"FinnGen {ep} {rs}: {len(h)} rows")
        h = h.iloc[0]
        sgn = 1 if h["alt"] == s["alt"] else -1
        rows.append(dict(endpoint=ep, name=name, snp=rs, counted=s["alt"], n_cases=int(man.at[ep, "num_cases"]),
                         n_controls=int(man.at[ep, "num_controls"]), beta=sgn * h["beta"], se=h["sebeta"],
                         p=h["pval"], counted_freq=h["af_alt"] if sgn == 1 else 1 - h["af_alt"]))
fg = pd.DataFrame(rows)
fg.to_csv(RES / "finngen_snps.tsv", sep="\t", index=False, float_format="%.6g")

# ---- Pan-UK Biobank, European-ancestry columns
pm = pd.read_csv(DL / "panukb" / "phenotype_manifest.tsv.bgz", sep="\t", compression="gzip", dtype=str)
pm = pm[(pm["trait_type"] == "phecode") & (pm["pheno_sex"] == "both_sexes")].set_index("phenocode")
rows = []
for code, name in PANUKB.items():
    t = pd.read_csv(DL / "panukb" / f"phecode-{code}.tsv", sep="\t", dtype={"ref": str, "alt": str})
    for rs, s in SNPS.items():
        h = t[(t["pos"] == s["pos37"]) & (t["ref"] == s["ref"]) & (t["alt"] == s["alt"])]
        if len(h) != 1:
            raise SystemExit(f"Pan-UKB {code} {rs}: {len(h)} rows")
        h = h.iloc[0]
        rows.append(dict(phecode=code, name=name, snp=rs, counted=s["alt"], n_cases=int(float(pm.at[code, "n_cases_EUR"])),
                         n_controls=int(float(pm.at[code, "n_controls_EUR"])), beta=h["beta_EUR"], se=h["se_EUR"],
                         p=10 ** (-h["neglog10_pval_EUR"]), low_confidence=h["low_confidence_EUR"]))
pu = pd.DataFrame(rows)
pu.to_csv(RES / "panukb_snps.tsv", sep="\t", index=False, float_format="%.6g")


def get(df, col, key, snp):
    h = df[(df[col] == key) & (df["snp"] == snp)]
    if len(h) != 1:
        raise SystemExit(f"{key} {snp}: {len(h)} rows")
    return h.iloc[0]


# ---- fixed-effect inverse-variance pooling of the two cohorts, with the two-cohort heterogeneity test
PAIRS = [("Rheumatoid arthritis", "M13_RHEUMA", "714.1"), ("Ulcerative colitis", "K11_UC_STRICT2", "555.2"),
         ("Psoriasis", "L12_PSORIASIS", "696.4"), ("Gout", "M13_GOUT", "274.1"),
         ("Hidradenitis suppurativa", "L12_HIDRADENITISSUP", "705.3"), ("Pericarditis", "I9_PERICARD", "420.2"),
         ("Coronary heart disease", "I9_CHD", "411"), ("Myocardial infarction", "I9_MI_STRICT", "411.2")]
rows = []
for snp in ["rs7451882", "rs13207893", "rs116067873"]:
    for name, ep, code in PAIRS:
        a, b = get(fg, "endpoint", ep, snp), get(pu, "phecode", code, snp)
        w = np.array([a["se"] ** -2, b["se"] ** -2])
        beta = float((w * [a["beta"], b["beta"]]).sum() / w.sum())
        se = float(w.sum() ** -0.5)
        zh = (a["beta"] - b["beta"]) / np.hypot(a["se"], b["se"])
        rows.append(dict(snp=snp, name=name, finngen=ep, panukb=code, beta=beta, se=se, OR=np.exp(beta),
                         lo=np.exp(beta - 1.96 * se), hi=np.exp(beta + 1.96 * se), p=2 * stats.norm.sf(abs(beta / se)),
                         het_z=zh, het_p=2 * stats.norm.sf(abs(zh))))
pooled = pd.DataFrame(rows)
pooled.to_csv(RES / "pooled.tsv", sep="\t", index=False, float_format="%.6g")

# ---- DRB1*13:02 versus DRB1*13:01: antibody difference (SD per allele) against the rheumatoid arthritis difference
tags = pd.read_csv(RES / "allele_tags.tsv", sep="\t")
db = pd.read_csv(RES / "dbds_snps.tsv", sep="\t").set_index("snp")
t1301 = tags.set_index("allele").loc["DRB1*13:01"]
if t1301["tag"] != "rs116067873":
    raise SystemExit(f"unexpected DRB1*13:01 tag {t1301['tag']}")
# DBDS reports beta in SD of the normalized antibody level for its counted allele. The DRB1*13:02 tag has r = 1 and the
# DRB1*13:01 tag r = 0.99, so each tag's beta, oriented to the allele that marks the HLA allele, is the allele effect.
b1302 = float(db.at["rs7451882", "beta"])
z01 = float(db.at["rs116067873", "z"])
if not np.isclose(abs(z01), abs(t1301["aligned_z"]), rtol=1e-4):
    raise SystemExit("DRB1*13:01 tag: DBDS z does not match the aligned z")
b1301 = float(db.at["rs116067873", "beta"]) * float(np.sign(t1301["aligned_z"]) * np.sign(z01))
contrast = {"antibody_1302": b1302, "antibody_1301": b1301, "antibody_diff": b1302 - b1301}
for cohort, df, col, key in [("finngen", fg, "endpoint", "M13_RHEUMA"), ("panukb", pu, "phecode", "714.1")]:
    a, b = get(df, col, key, "rs7451882"), get(df, col, key, "rs116067873")
    diff = float(a["beta"] - b["beta"])
    se = float(np.hypot(a["se"], b["se"]))
    contrast[cohort] = {"ra_1302": float(a["beta"]), "se_1302": float(a["se"]), "p_1302": float(a["p"]),
                        "ra_1301": float(b["beta"]), "se_1301": float(b["se"]), "p_1301": float(b["p"]),
                        "diff": diff, "diff_se": se, "diff_lo": diff - 1.96 * se, "diff_hi": diff + 1.96 * se,
                        "per_sd": diff / contrast["antibody_diff"],
                        "per_sd_lo": (diff - 1.96 * se) / contrast["antibody_diff"]}
# The same contrast in FinnGen seropositive and seronegative rheumatoid arthritis (two-sided z test of the difference,
# treating the two estimates as independent).
for key, ep in [("finngen_seropos", "RHEUMA_SEROPOS_STRICT"), ("finngen_seroneg", "RHEUMA_SERONEG")]:
    a, b = get(fg, "endpoint", ep, "rs7451882"), get(fg, "endpoint", ep, "rs116067873")
    diff = float(a["beta"] - b["beta"])
    se = float(np.hypot(a["se"], b["se"]))
    contrast[key] = {"endpoint": ep, "ra_1302": float(a["beta"]), "se_1302": float(a["se"]), "p_1302": float(a["p"]),
                     "ra_1301": float(b["beta"]), "se_1301": float(b["se"]), "p_1301": float(b["p"]),
                     "diff": diff, "diff_se": se, "diff_lo": diff - 1.96 * se, "diff_hi": diff + 1.96 * se,
                     "diff_p": float(2 * stats.norm.sf(abs(diff / se)))}

# ---- across alleles: anti-IL-1alpha aligned z against FinnGen rheumatoid arthritis log OR at each allele's best tag.
# An allele enters if its best tag has r^2 >= 0.9, the 1000 Genomes and DBDS records of the tag carry the same SNP
# identifier, and the tag is present in FinnGen with the same allele pair. Alleles sharing a tag count once.
rows = []
for r in tags.itertuples(index=False):
    if r.r2 < TAG_R2 or r.freq < MIN_MARKER_FREQ:
        continue
    marking = r.alt if r.r > 0 else r.ref
    h = fg_row("M13_RHEUMA", r.pos38, r.ref, r.alt)
    if len(h) > 1:
        raise SystemExit(f"{r.allele}: {len(h)} FinnGen rows")
    rec = dict(allele=r.allele, tag=r.tag, pos38=r.pos38, r2=r.r2, aligned_z=r.aligned_z, same_id=bool(r.same_id),
               in_finngen=len(h) == 1, ra_beta=np.nan, ra_se=np.nan, ra_p=np.nan)
    if len(h) == 1:
        h = h.iloc[0]
        sgn = 1 if h["alt"] == marking else -1
        rec.update(ra_beta=sgn * h["beta"], ra_se=h["sebeta"], ra_p=h["pval"])
    rows.append(rec)
ar = pd.DataFrame(rows)
ar.to_csv(RES / "allele_ra.tsv", sep="\t", index=False, float_format="%.6g")
print(ar.to_string(index=False))


def across(sub):
    u = sub.drop_duplicates("tag")
    rho, prho = stats.spearmanr(u["aligned_z"], u["ra_beta"])
    r, pr = stats.pearsonr(u["aligned_z"], u["ra_beta"])
    return {"n_alleles": int(len(sub)), "n_tags": int(len(u)), "spearman": float(rho), "spearman_p": float(prho),
            "pearson": float(r), "pearson_p": float(pr), "alleles": sorted(sub["allele"])}


main = ar[ar["in_finngen"] & ar["same_id"]]
any_id = ar[ar["in_finngen"]]
dropped = ar[~(ar["in_finngen"] & ar["same_id"])]
print("left out:", dropped[["allele", "tag", "same_id", "in_finngen"]].to_string(index=False))
# Sensitivity: DRB1*13:02 has many SNPs tied at r^2 = 1; its first-ranked tag (argmax) is absent from FinnGen. Enter it
# through rs7451882 (r = 1.00, the DRB1*13:02 tag used for every other result), aligned to the marking G allele, in
# place of DQB1*06:04, which shares its haplotype (rs7451882 has r = 0.92 with DQB1*06:04), so that the haplotype
# counts once.
t1302 = tags.set_index("allele").loc["DRB1*13:02"]
if t1302["tag"] == "rs7451882" or bool(main["allele"].eq("DRB1*13:02").any()):
    raise SystemExit("DRB1*13:02 already enters the main comparison; the sensitivity row is not needed")
row1302 = pd.DataFrame([dict(allele="DRB1*13:02", tag="rs7451882", aligned_z=float(db.at["rs7451882", "z"]),
                             ra_beta=contrast["finngen"]["ra_1302"])])
summary = {"contrast": contrast, "across": across(main), "across_any_id": across(any_id),
           "across_1302_for_0604": across(pd.concat([main[main["allele"] != "DQB1*06:04"], row1302],
                                                    ignore_index=True)),
           "n_ties_1302": int(t1302["n_ties"]),
           "left_out": {a: ("not in FinnGen" if not f else "identifier differs") for a, f in
                        zip(dropped["allele"], dropped["in_finngen"])}}
dump(summary, RES / "assoc_summary.json")
print(fg.to_string(index=False)); print(pu.to_string(index=False)); print(pooled.to_string(index=False))
print(summary)
