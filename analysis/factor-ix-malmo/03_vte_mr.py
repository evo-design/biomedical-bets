"""Step 3: venous thromboembolism (VTE) at the two F9 signals, linkage between them, drug-target Mendelian
randomization (MR) with Olink factor IX as the exposure, and colocalization.

Outputs
  results/vte_finngen.tsv    FinnGen R12 VTE and pulmonary embolism at rs6048 (G) and rs12008759 (A)
  results/vte_published.tsv  published VTE meta-analyses whose credible set contains rs6048 (Open Targets 26.12)
  results/ld_r.tsv           signed haplotype correlation of rs6048-G with rs12008759-A, 1000 Genomes phase 3
  results/mr.tsv             Wald ratios, a two-variant generalized IVW estimate, and joint (conditional) estimates
  results/joint_pqtl.tsv     exploratory: conditional z of each variant given the other, FinnGen Olink and SomaScan
                             factor IX and FinnGen VTE (LD from 1000 Genomes Finnish women)
  results/coloc.tsv          approximate Bayes factor colocalization, FinnGen factor IX pQTLs with VTE and PE
  results/region.tsv         per-variant -log10 P in the F9 region for plotting

Methods
- Exposure: UK Biobank Pharma Proteomics Project Olink factor IX, marginal (reported) per-allele betas of the two
  credible-set leads (Open Targets 26.12). Outcome: FinnGen R12 I9_VTE log odds ratios for the same alleles.
- LD: haplotype correlation between rs6048-G and rs12008759-A from phased genotypes of 1000 Genomes phase 3 women
  (chrX genotypes of men are haploid and unphased in this release) in EUR, FIN, GBR and CEU (Ensembl REST).
- Joint (conditional) effects use the summary-statistic approximation of Yang et al. 2012 for two variants with equal
  sample size: z_joint = R^-1 z, se_joint = se * sqrt(diag(R^-1)), beta_joint = z_joint * se. Exposure LD is taken from
  a British or European panel and outcome LD from Finns or Europeans, as stated per row.
- Wald ratio beta_y / beta_x with second-order delta-method SE sqrt(se_y^2/beta_x^2 + beta_y^2 se_x^2/beta_x^4).
  Generalized IVW for correlated variants: Omega = S_y R S_y, beta = (b_x' Omega^-1 b_y) / (b_x' Omega^-1 b_x),
  se = sqrt(1 / (b_x' Omega^-1 b_x)).
- Activity instrument (exploratory, weak): rs6048-G on FIX clotting activity in the NEO study (results/assay_effects.tsv).
- Colocalization: Wakefield approximate Bayes factors with prior SD 0.15 (pQTL, SD units) and 0.2 (log odds ratio),
  coloc default priors p1 = p2 = 1e-4, p12 = 1e-5, variants matched on position and alleles in chrX 139.05-140.05 Mb.
"""
import json
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.special import logsumexp  # noqa: E402
from scipy.stats import norm  # noqa: E402
from common import DL, RES, RS2, RS6048, TAB, write_tsv  # noqa: E402


def p2(z):
    return 2 * norm.sf(abs(z))


def fg_read(ep):
    x = pd.read_csv(DL / "finngen" / f"finngen_R12_{ep}_F9region.tsv", sep="\t")
    x = x.rename(columns={"#chrom": "chrom"})
    return x


def pick(x, v, cols=("pos", "ref", "alt")):
    r = x[(x[cols[0]] == v["pos"]) & (x[cols[1]] == v["ref"]) & (x[cols[2]] == v["alt"])]
    if len(r) != 1:
        raise RuntimeError(f"{len(r)} rows for {v['rsid']}")
    return r.iloc[0]


# ------------------------------------------------------------------ FinnGen R12 VTE and PE
pheno = pd.read_csv(DL / "finngen" / "finngen_R12_pheno_n.tsv", sep="\t", encoding="utf-8-sig")
fg = {ep: fg_read(ep) for ep in ["I9_VTE", "I9_PULMEMB"]}
rows = []
for ep, x in fg.items():
    ph = pheno[pheno["phenocode"] == ep].iloc[0]
    for v in [RS6048, RS2]:
        r = pick(x, v)
        rows.append(dict(endpoint=ep, rsid=v["rsid"], allele=v["alt"], beta=r["beta"], se=r["sebeta"], p=r["pval"],
                         OR=math.exp(r["beta"]), OR_lo=math.exp(r["beta"] - 1.96 * r["sebeta"]),
                         OR_hi=math.exp(r["beta"] + 1.96 * r["sebeta"]), af=r["af_alt"], n_cases=int(ph["num_cases"]),
                         n_controls=int(ph["num_controls"])))
vf = pd.DataFrame(rows)
write_tsv(vf, RES / "vte_finngen.tsv")
print(vf.to_string(index=False))

# ------------------------------------------------------------------ published VTE meta-analyses (Open Targets)
oc = pd.read_csv(TAB / "ot_cs_at_f9_variants.tsv", sep="\t")
pub = oc[(oc["variantId"] == RS6048["vid"]) & (oc["studyType"] == "gwas") & (~oc["studyId"].str.startswith("FINNGEN"))
         & (oc["traitFromSource"].str.contains("thromboembolism|embolism|thrombosis", case=False))].copy()
if pub.empty:
    raise RuntimeError("no published VTE credible sets at rs6048")
pub["p"] = pub["pValueMantissa"] * 10.0 ** pub["pValueExponent"]
pub = pub[["studyId", "traitFromSource", "publicationFirstAuthor", "publicationDate", "pubmedId", "nCases",
           "nSamples", "reportedBeta", "reportedStandardError", "p", "pValueMantissa", "pValueExponent",
           "posteriorProbability", "leadVariantId"]].sort_values("studyId")
write_tsv(pub, RES / "vte_published.tsv")
print(pub.to_string(index=False))

# ------------------------------------------------------------------ LD from 1000 Genomes (Ensembl genotypes)
g1 = json.load(open(DL / "ensembl" / "genotypes_rs6048.json"))["genotypes"]
g2 = json.load(open(DL / "ensembl" / "genotypes_rs12008759.json"))["genotypes"]
G1 = {x["sample"]: x["genotype"].split("|") for x in g1 if "|" in x["genotype"]}
G2 = {x["sample"]: x["genotype"].split("|") for x in g2 if "|" in x["genotype"]}
ld = []
for pop in ["EUR", "FIN", "GBR", "CEU"]:
    inds = json.load(open(DL / "ensembl" / f"population_{pop}.json"))[0]["individuals"]
    S = sorted({i["name"] for i in inds} & set(G1) & set(G2))
    x = np.array([G1[s][k] == RS6048["alt"] for s in S for k in range(2)], float)
    y = np.array([G2[s][k] == RS2["alt"] for s in S for k in range(2)], float)
    r = float(np.corrcoef(x, y)[0, 1])
    ld.append(dict(population=pop, women=len(S), haplotypes=len(x), freq_rs6048_G=x.mean(), freq_rs12008759_A=y.mean(),
                   r=r, r2=r * r))
ld = pd.DataFrame(ld)
write_tsv(ld, RES / "ld_r.tsv")
print(ld.round(4).to_string(index=False))
RLD = dict(zip(ld["population"], ld["r"]))

# ------------------------------------------------------------------ MR
ot = pd.read_csv(TAB / "ot_ukbppp_f9_cs.tsv", sep="\t").drop_duplicates("variantId").set_index("variantId")
bx = np.array([ot.loc[RS6048["vid"], "reportedBeta"], ot.loc[RS2["vid"], "reportedBeta"]])
sx = np.array([ot.loc[RS6048["vid"], "reportedStandardError"], ot.loc[RS2["vid"], "reportedStandardError"]])
vte = vf[vf["endpoint"] == "I9_VTE"].set_index("rsid")
by = np.array([vte.loc[RS6048["rsid"], "beta"], vte.loc[RS2["rsid"], "beta"]])
sy = np.array([vte.loc[RS6048["rsid"], "se"], vte.loc[RS2["rsid"], "se"]])
mr = []


def wald(bxj, sxj, byj, syj):
    return byj / bxj, math.sqrt(syj ** 2 / bxj ** 2 + byj ** 2 * sxj ** 2 / bxj ** 4)


def rec(key, label, est, se, ld_x="", ld_y="", note="", bx_joint=float("nan")):
    mr.append(dict(key=key, analysis=label, ld_exposure=ld_x, ld_outcome=ld_y, beta=est, se=se, OR=math.exp(est),
                   OR_lo=math.exp(est - 1.96 * se), OR_hi=math.exp(est + 1.96 * se), p=p2(est / se), note=note,
                   exposure_joint_beta=bx_joint))


rec("wald_rs6048", "Wald ratio, rs6048 only", *wald(bx[0], sx[0], by[0], sy[0]))
rec("wald_rs12008759_marginal", "Wald ratio, rs12008759 only (marginal)", *wald(bx[1], sx[1], by[1], sy[1]),
    note="linkage with rs6048 not removed")
for tag, px, py in [("GBR_FIN", "GBR", "FIN"), ("EUR_EUR", "EUR", "EUR"), ("CEU_FIN", "CEU", "FIN")]:
    Rx = np.array([[1, RLD[px]], [RLD[px], 1]]); Ry = np.array([[1, RLD[py]], [RLD[py], 1]])
    zxj = np.linalg.solve(Rx, bx / sx); zyj = np.linalg.solve(Ry, by / sy)
    sxj = sx * np.sqrt(np.diag(np.linalg.inv(Rx))); syj = sy * np.sqrt(np.diag(np.linalg.inv(Ry)))
    bxj = zxj * sx; byj = zyj * sy
    rec(f"joint_rs6048_{tag}", "Wald ratio, rs6048 conditional on rs12008759",
        *wald(bxj[0], sxj[0], byj[0], syj[0]), px, py,
        note=f"joint exposure {bxj[0]:+.4f} (z {bxj[0] / sxj[0]:.2f}); joint outcome {byj[0]:+.4f} (z {byj[0] / syj[0]:.2f})",
        bx_joint=bxj[0])
    rec(f"cond_rs12008759_{tag}", "Wald ratio, rs12008759 conditional on rs6048 (rs6048 removed)",
        *wald(bxj[1], sxj[1], byj[1], syj[1]), px, py,
        note=f"joint exposure {bxj[1]:+.4f} (z {bxj[1] / sxj[1]:.2f}); joint outcome {byj[1]:+.4f} (z {byj[1] / syj[1]:.2f})",
        bx_joint=bxj[1])
    Om = np.outer(sy, sy) * Ry; Oi = np.linalg.inv(Om)
    den = bx @ Oi @ bx
    rec(f"ivw_{tag}", "Generalized IVW, both variants", (bx @ Oi @ by) / den, math.sqrt(1 / den), px, py)
ae = pd.read_csv(RES / "assay_effects.tsv", sep="\t")
neo = ae[ae["platform"] == "Clotting activity"].iloc[0]
e, s = wald(neo["beta"], neo["se"], by[0], sy[0])
rec("wald_rs6048_activity", "Wald ratio, rs6048 only, exposure FIX clotting activity (NEO)", e, s,
    note=f"exposure {neo['beta']:+.4f} SD, F {(neo['beta'] / neo['se']) ** 2:.2f} (weak instrument)")
mr = pd.DataFrame(mr)
write_tsv(mr, RES / "mr.tsv")
print(mr[["key", "OR", "OR_lo", "OR_hi", "p", "note"]].round(4).to_string(index=False))

# ------------------------------------------------------------------ exploratory: joint z on FinnGen protein assays
cols = ["CHR", "POS", "ID", "REF", "ALT", "ALT_FREQ", "BETA", "SE", "T_STAT", "P", "N"]
pq = {"Olink": "Olink_Batch1_F9", "SomaScan 4876-32": "SomaScan_Batch2_seq.4876.32",
      "SomaScan 5307-12": "SomaScan_Batch2_seq.5307.12"}
# Conditional z of each variant given the other: (R^-1 z)_j / sqrt((R^-1)_jj), i.e. (z1 - r z2) / sqrt(1 - r^2).
jz = []
R = np.array([[1, RLD["FIN"]], [RLD["FIN"], 1]])
Rinv_sd = np.sqrt(np.diag(np.linalg.inv(R)))
for lab, f in pq.items():
    x = pd.read_csv(DL / "finngen_pqtl" / f"{f}_F9region.tsv", sep="\t")
    r1 = pick(x, RS6048, ("POS", "REF", "ALT")); r2 = pick(x, RS2, ("POS", "REF", "ALT"))
    z = np.array([r1["BETA"] / r1["SE"], r2["BETA"] / r2["SE"]]); zj = np.linalg.solve(R, z) / Rinv_sd
    jz.append(dict(assay=lab, z_marg_rs6048=z[0], z_marg_rs12008759=z[1], z_joint_rs6048=zj[0],
                   z_joint_rs12008759=zj[1], p_joint_rs6048=p2(zj[0]), p_joint_rs12008759=p2(zj[1]),
                   beta_marg_rs6048=r1["BETA"], beta_marg_rs12008759=r2["BETA"], p_marg_rs12008759=r2["P"]))
zv = np.array([by[0] / sy[0], by[1] / sy[1]]); zvj = np.linalg.solve(R, zv) / Rinv_sd
jz.append(dict(assay="VTE (FinnGen R12)", z_marg_rs6048=zv[0], z_marg_rs12008759=zv[1], z_joint_rs6048=zvj[0],
               z_joint_rs12008759=zvj[1], p_joint_rs6048=p2(zvj[0]), p_joint_rs12008759=p2(zvj[1])))
jz = pd.DataFrame(jz)
write_tsv(jz, RES / "joint_pqtl.tsv")
print(jz.round(3).to_string(index=False))

# ------------------------------------------------------------------ colocalization (approximate Bayes factors)
LO, HI = 139_050_000, 140_050_000


def labf(beta, se, w):
    v = se ** 2; z = beta / se; r = w ** 2 / (w ** 2 + v)
    return 0.5 * np.log(1 - r) + 0.5 * r * z ** 2


def coloc(l1, l2, pr1=1e-4, pr2=1e-4, pr12=1e-5):
    lsum = l1 + l2
    lH1 = np.log(pr1) + logsumexp(l1); lH2 = np.log(pr2) + logsumexp(l2)
    a = logsumexp(l1) + logsumexp(l2)
    lH3 = np.log(pr1) + np.log(pr2) + a + np.log1p(-np.exp(min(0.0, logsumexp(lsum) - a)))
    lH4 = np.log(pr12) + logsumexp(lsum)
    v = np.array([0.0, lH1, lH2, lH3, lH4]); return np.exp(v - logsumexp(v))


co = []
for ep in ["I9_VTE", "I9_PULMEMB"]:
    g = fg[ep][(fg[ep]["pos"] >= LO) & (fg[ep]["pos"] <= HI)]
    for lab, f in pq.items():
        q = pd.read_csv(DL / "finngen_pqtl" / f"{f}_F9region.tsv", sep="\t")
        q = q[(q["POS"] >= LO) & (q["POS"] <= HI)].rename(columns={"POS": "pos", "REF": "ref", "ALT": "alt"})
        m = q.merge(g, on=["pos", "ref", "alt"])
        m = m[np.isfinite(m["BETA"]) & np.isfinite(m["beta"]) & (m["SE"] > 0) & (m["sebeta"] > 0)]
        l1 = labf(m["BETA"].values, m["SE"].values, 0.15); l2 = labf(m["beta"].values, m["sebeta"].values, 0.2)
        pp = coloc(l1, l2)
        snp = np.exp(l1 + l2 - logsumexp(l1 + l2)); top = np.argsort(-snp)[:3]
        co.append(dict(pqtl=lab, outcome=ep, n_variants=len(m), H0=pp[0], H1=pp[1], H2=pp[2], H3=pp[3], H4=pp[4],
                       top_shared=";".join(f"{m['pos'].iloc[i]}:{m['rsids'].iloc[i]}({snp[i]:.2f})" for i in top)))
co = pd.DataFrame(co)
write_tsv(co, RES / "coloc.tsv")
print(co.round(4).to_string(index=False))

# ------------------------------------------------------------------ regional association for plotting
PLO, PHI = 139_350_000, 139_750_000
reg = []
for lab, f in pq.items():
    q = pd.read_csv(DL / "finngen_pqtl" / f"{f}_F9region.tsv", sep="\t")
    q = q[(q["POS"] >= PLO) & (q["POS"] <= PHI) & (q["ALT_FREQ"].between(0.01, 0.99))]
    reg.append(pd.DataFrame(dict(track=lab, pos=q["POS"], ref=q["REF"], alt=q["ALT"], beta=q["BETA"],
                                 mlog10p=-np.log10(q["P"].astype(float)))))
for ep in ["I9_VTE"]:
    g = fg[ep][(fg[ep]["pos"] >= PLO) & (fg[ep]["pos"] <= PHI) & (fg[ep]["af_alt"].between(0.01, 0.99))]
    reg.append(pd.DataFrame(dict(track=f"VTE (FinnGen R12)", pos=g["pos"], ref=g["ref"], alt=g["alt"], beta=g["beta"],
                                 mlog10p=g["mlogp"])))
reg = pd.concat(reg).sort_values(["track", "pos", "ref", "alt"]).reset_index(drop=True)
write_tsv(reg, RES / "region.tsv")
