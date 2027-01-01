"""Step 2: the type 2 diabetes (T2D) association at the AOC3 (VAP-1) pQTL credible set led by rs650558, against the
neighbouring MLX-region T2D lead rs665268, in FinnGen R12 and Pan-UK Biobank; Open Targets colocalisation rows; and
the T2D association of the other AOC3 cis pQTL signals, before and after conditioning on rs665268.

Effects are for the FinnGen alternative allele (rs650558 T, rs665268 G). Two-variant conditional z statistics use the
summary-statistic approximation z1|2 = (z1 - r z2) / sqrt(1 - r^2), with r the signed correlation between the two
alleles in a reference panel; the conditional T2D effect is z1|2 times its standard error se1 / sqrt(1 - r^2). Wald
ratios divide the FinnGen T2D log odds ratio by the marginal UK Biobank Pharma Proteomics Project (UKB-PPP) pQTL
effect of the credible-set lead (Open Targets 'reportedBeta'), giving T2D log odds per SD higher VAP-1; both effects
are marginal, so they refer to the same instrument. Estimates over several signals are inverse-variance weighted with
the linkage among the signals (1000 Genomes Europeans) taken into account, and with multiplicative random effects.

Outputs (results/): locus.tsv, t2d_two_variants.tsv, ld.tsv, conditional.tsv, ot_coloc_t2d.tsv,
credible_sets.tsv, aoc3_signals.tsv, ld_signals.tsv, ivw.tsv, abf_coloc.tsv, region_t2d.tsv, region_pqtl.tsv.
"""
import json
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402
from common import DL, FG_T2D, LEAD, RES, TAB, TOP, UKBPPP_AOC3, write_tsv  # noqa: E402

ENS = DL / "ensembl"

# ------------------------------------------------------------------ inputs
fg = pd.read_csv(DL / "finngen" / "finngen_R12_T2D_chr17region.tsv", sep="\t", dtype={"#chrom": str})
fg = fg.rename(columns={"#chrom": "chrom"})
if fg.empty:
    raise RuntimeError("no FinnGen T2D rows")
fg["z"] = fg["beta"] / fg["sebeta"]
fg["key"] = fg["chrom"] + "_" + fg["pos"].astype(str) + "_" + fg["ref"] + "_" + fg["alt"]
fgk = fg.set_index("key")

pn = pd.read_csv(DL / "finngen" / "finngen_R12_pheno_n.tsv", sep="\t", encoding="utf-8-sig")
pn = pn[pn["phenocode"] == "T2D"].iloc[0]

pan = pd.read_csv(DL / "panukbb" / "phecode-250.2_chr17region.tsv", sep="\t", dtype={"chr": str}, na_values=["NA"])

sisu = json.load(open(DL / "finngen" / "ld_sisu42_rs665268.json"))["ld"]
sisu_r2 = {x["variation2"].replace(":", "_"): float(x["r2"]) for x in sisu}
if len(sisu_r2) < 1000:
    raise RuntimeError(f"only {len(sisu_r2)} SISu LD pairs")

cs = pd.read_csv(TAB / "ot_ukbppp_aoc3_cs.tsv", sep="\t", dtype={"chromosome": str})
t2dcs = pd.read_csv(TAB / "ot_finngen_t2d_chr17_cs.tsv", sep="\t", dtype={"chromosome": str})
coloc = pd.read_csv(TAB / "ot_coloc_aoc3_gwas.tsv", sep="\t")


def fg_at(v):
    k = f"{v['chrom']}_{v['pos']}_{v['ref']}_{v['alt']}"
    if k not in fgk.index:
        raise RuntimeError(f"FinnGen T2D: no row for {k}")
    return fgk.loc[k]


def pan_at(v):
    r = pan[(pan["pos"] == v["pos37"]) & (pan["ref"] == v["ref"]) & (pan["alt"] == v["alt"])]
    if len(r) != 1:
        raise RuntimeError(f"Pan-UKBB: {len(r)} rows for {v['rsid']}")
    return r.iloc[0]


def cond_z(z1, z2, r):
    return (z1 - r * z2) / math.sqrt(1 - r * r)


def p2(z):
    return 2 * stats.norm.sf(abs(z))


# ------------------------------------------------------------------ genes and positions
lk = {g: json.load(open(ENS / f"lookup_{g}.json")) for g in ("AOC3", "MLX")}
vep = {rs: json.load(open(ENS / f"vep_{rs}.json"))[0] for rs in ("rs650558", "rs665268", "rs33986943", "rs2229595")}
rows = []
for g, d in lk.items():
    rows.append(dict(feature=g, kind="gene", chrom=d["seq_region_name"], start=d["start"], end=d["end"],
                     strand=d["strand"], note=d.get("description", "").split(" [")[0]))
for rs, d in vep.items():
    tc = [t for t in d.get("transcript_consequences", []) if t.get("canonical") == 1
          and t.get("gene_symbol") in ("AOC3", "MLX")]
    aa = ";".join(sorted({f"{t['gene_symbol']} {t.get('amino_acids')} {t.get('protein_start')}" for t in tc
                          if t.get("amino_acids")}))
    rows.append(dict(feature=rs, kind="variant", chrom=d["seq_region_name"], start=d["start"], end=d["end"],
                     strand=np.nan, note=f"{d['most_severe_consequence']}; {aa}"))
locus = pd.DataFrame(rows)
in_mlx = lk["MLX"]["start"] <= LEAD["pos"] <= lk["MLX"]["end"]
if not in_mlx:
    raise RuntimeError("rs650558 is not inside MLX")
locus["dist_to_AOC3_start"] = locus["start"] - lk["AOC3"]["start"]
write_tsv(locus, RES / "locus.tsv")

# ------------------------------------------------------------------ T2D at the two variants
lf, tf = fg_at(LEAD), fg_at(TOP)
lp, tp = pan_at(LEAD), pan_at(TOP)
win = fg[(fg["pos"] >= LEAD["pos"] - 500000) & (fg["pos"] <= LEAD["pos"] + 500000)]
top_row = win.loc[win["mlogp"].idxmax()]
two = pd.DataFrame([
    dict(cohort="FinnGen R12", variant=v["rsid"], allele=v["alt"], beta=r["beta"], se=r["sebeta"], z=r["z"],
         p=r["pval"], af=r["af_alt"], n_cases=int(pn["num_cases"]), n_controls=int(pn["num_controls"]))
    for v, r in ((LEAD, lf), (TOP, tf))] + [
    dict(cohort="Pan-UKBB EUR phecode 250.2", variant=v["rsid"], allele=v["alt"], beta=r["beta_EUR"], se=r["se_EUR"],
         z=r["beta_EUR"] / r["se_EUR"], p=10 ** -r["neglog10_pval_EUR"], af=r["af_controls_EUR"], n_cases=np.nan,
         n_controls=np.nan)
    for v, r in ((LEAD, lp), (TOP, tp))])
two["or"] = np.exp(two["beta"])
two["region_top_500kb"] = f"{top_row['rsids']} ({top_row['chrom']}:{top_row['pos']})"
write_tsv(two, RES / "t2d_two_variants.tsv")

# ------------------------------------------------------------------ LD between rs650558 T and rs665268 G
ldr = []
for pop in ("FIN", "CEU", "GBR"):
    d = json.load(open(ENS / f"ld_rs650558_rs665268_{pop}.json"))
    if len(d) != 1:
        raise RuntimeError(f"Ensembl LD {pop}: {len(d)} records")
    ldr.append(dict(panel=f"1000 Genomes {pop} (Ensembl pairwise)", r2=float(d[0]["r2"]), d_prime=float(d[0]["d_prime"]),
                    n=np.nan))
ldr.append(dict(panel="FinnGen SISu v4.2", r2=sisu_r2[LEAD["vid"]], d_prime=np.nan, n=np.nan))


def genos(rs):
    d = json.load(open(ENS / f"genotypes_{rs}.json"))
    return {g["sample"]: g["genotype"] for g in d["genotypes"]}


def pop_ids(pop):
    return {i["name"] for i in json.load(open(ENS / f"population_{pop}.json"))[0]["individuals"]}


def dosage_r(rs1, a1, rs2, a2, pop):
    """Correlation of allele dosages (a1 of rs1, a2 of rs2) across the 1000 Genomes samples of a population."""
    g1, g2, ids = genos(rs1), genos(rs2), pop_ids(pop)
    x, y = [], []
    for s in sorted(ids):
        if s in g1 and s in g2:
            x.append(g1[s].replace("/", "|").split("|").count(a1))
            y.append(g2[s].replace("/", "|").split("|").count(a2))
    if len(x) < 50:
        raise RuntimeError(f"only {len(x)} {pop} samples for {rs1}, {rs2}")
    return float(np.corrcoef(x, y)[0, 1]), len(x)


for pop in ("FIN", "EUR"):
    r, n = dosage_r(LEAD["rsid"], LEAD["alt"], TOP["rsid"], TOP["alt"], pop)
    ldr.append(dict(panel=f"1000 Genomes {pop} (genotype dosages)", r2=r * r, d_prime=np.nan, n=n, r=r))
ld = pd.DataFrame(ldr)
ld["r"] = ld["r"].where(ld["r"].notna(), np.sqrt(ld["r2"]))   # D' = 1 and positive dosage r: T and G share haplotypes
if (ld["r"] <= 0).any():
    raise RuntimeError("negative LD between rs650558 T and rs665268 G")
ld["exp_abs_z_lead"] = ld["r"] * abs(tf["z"])
ld["obs_abs_z_lead"] = abs(lf["z"])
ld["exp_abs_z_top"] = ld["r"] * abs(lf["z"])
ld["obs_abs_z_top"] = abs(tf["z"])
write_tsv(ld, RES / "ld.tsv")
LDR = dict(zip(ld["panel"], ld["r"]))

# ------------------------------------------------------------------ conditional z (exploratory)
cz = []
for cohort, zl, zt, panels in (
        ("FinnGen R12", lf["z"], tf["z"], ["1000 Genomes FIN (Ensembl pairwise)", "FinnGen SISu v4.2"]),
        ("Pan-UKBB EUR phecode 250.2", lp["beta_EUR"] / lp["se_EUR"], tp["beta_EUR"] / tp["se_EUR"],
         ["1000 Genomes GBR (Ensembl pairwise)", "1000 Genomes CEU (Ensembl pairwise)"])):
    for pnl in panels:
        r = LDR[pnl]
        a, b = cond_z(zl, zt, r), cond_z(zt, zl, r)
        cz.append(dict(cohort=cohort, ld_panel=pnl, r=r, z_lead=zl, z_top=zt, z_lead_given_top=a, p_lead_given_top=p2(a),
                       z_top_given_lead=b, p_top_given_lead=p2(b)))
write_tsv(pd.DataFrame(cz), RES / "conditional.tsv")

# ------------------------------------------------------------------ credible sets
lead_cs = cs[cs["leadVariantId"] == LEAD["vid"]].sort_values("posteriorProbability", ascending=False)
fg_cs = t2dcs[t2dcs["variantId"].isin([LEAD["vid"], TOP["vid"]])]
crs = pd.concat([
    lead_cs.assign(set="UKB-PPP AOC3 pQTL, set led by rs650558"),
    fg_cs.assign(set="FinnGen R12 T2D, set containing rs650558 / rs665268")])
crs = crs[["set", "credibleSetId", "leadVariantId", "variantId", "posteriorProbability", "reportedBeta",
           "conditionalBeta", "pValueMantissa", "pValueExponent", "effectAlleleFrequency"]]
if TOP["vid"] in set(lead_cs["variantId"]):
    raise RuntimeError("rs665268 is in the pQTL credible set")
write_tsv(crs, RES / "credible_sets.tsv")

# ------------------------------------------------------------------ Open Targets colocalisation with glycaemic GWAS
gly = coloc[(coloc["aoc3LeadVariantId"] == LEAD["vid"])
            & coloc["traitFromSource"].str.contains(r"diabet|T2D|HbA1c|haemoglobin A1c|hemoglobin A1c|glycated|glucose",
                                                     case=False, regex=True, na=False)
            & ~coloc["traitFromSource"].str.contains(r"schizophrenia|type 1|psoriasis", case=False, regex=True,
                                                     na=False)].copy()
tr = gly["traitFromSource"].str.lower()
gly["trait_class"] = np.select(
    [tr.str.contains("medication|drugs"), tr.str.contains("hba1c|a1c|glycated"), tr.str.contains("glucose")],
    ["Diabetes medication", "HbA1c", "Glucose"], default="Diabetes")
gly = gly.sort_values("h4", ascending=False)
write_tsv(gly[["otherStudyId", "traitFromSource", "trait_class", "publicationFirstAuthor", "nCases", "otherLeadVariantId",
               "colocalisationMethod", "h3", "h4", "clpp", "betaRatioSignAverage"]], RES / "ot_coloc_t2d.tsv")

# ------------------------------------------------------------------ other AOC3 cis pQTL signals
lead_rows = cs[(cs["variantId"] == cs["leadVariantId"]) & (cs["chromosome"] == "17")].copy()
lead_rows["pos"] = lead_rows["variantId"].str.split("_").str[1].astype(int)
aoc3_start = lk["AOC3"]["start"]
lead_rows = lead_rows[(lead_rows["pos"] - aoc3_start).abs() <= 5_000_000]   # cis: lead within 5 Mb of AOC3
lead_rows["pq_log10p"] = np.log10(lead_rows["pValueMantissa"]) + lead_rows["pValueExponent"]
rs_by_vid = dict(zip(fg["key"], fg["rsids"].str.split(",").str[0]))
lead_beta = float(lead_rows.loc[lead_rows["variantId"] == LEAD["vid"], "reportedBeta"].iloc[0])
zt = tf["z"]
sig = []
for _, c in lead_rows.sort_values("pos").iterrows():
    vid = c["variantId"]
    ch, pos, ref, alt = vid.split("_")
    row = dict(variantId=vid, rsid=rs_by_vid.get(vid, ""), pos=int(pos), dist_to_AOC3=int(pos) - aoc3_start,
               in_AOC3=lk["AOC3"]["start"] <= int(pos) <= lk["AOC3"]["end"], pq_beta=c["reportedBeta"],
               pq_se=c["reportedStandardError"], pq_beta_finemapped=c["conditionalBeta"], pq_log10p=c["pq_log10p"],
               pip=c["posteriorProbability"])
    if vid == LEAD["vid"]:
        row.update(role="lead of the T2D-colocalising set")
    elif c["pq_log10p"] > -8:
        row.update(role="excluded (pQTL P > 1e-8)")
    elif vid not in fgk.index:
        print(f"WARNING: AOC3 pQTL set lead {vid} has no FinnGen T2D row; not used", flush=True)
        row.update(role="excluded (not in FinnGen)")
    else:
        row.update(role="other cis signal")
    if vid in fgk.index:
        f = fgk.loc[vid]
        bx = c["reportedBeta"]   # marginal pQTL effect, matching the marginal T2D effect
        row.update(t2d_beta=f["beta"], t2d_se=f["sebeta"], z_marg=f["z"],
                   wald_marg=f["beta"] / bx, wald_se=f["sebeta"] / abs(bx))
        r2 = sisu_r2.get(vid)
        if r2 is not None and row["role"] == "other cis signal":
            r_sign, n = dosage_r(TOP["rsid"], TOP["alt"], row["rsid"], alt, "EUR")
            r = math.copysign(math.sqrt(r2), r_sign)
            zc = cond_z(f["z"], zt, r)
            se_c = f["sebeta"] / math.sqrt(1 - r * r)   # SE of the T2D effect in the two-variant model
            row.update(sisu_r2=r2, r=r, n_sign=n, z_cond=zc, t2d_beta_cond=zc * se_c, t2d_se_cond=se_c,
                       wald_cond=zc * se_c / bx, wald_cond_se=se_c / abs(bx))
    sig.append(row)
sg = pd.DataFrame(sig)
write_tsv(sg, RES / "aoc3_signals.tsv")


# ------------------------------------------------------------------ linkage among the instruments
# Allele-dosage correlations in 1000 Genomes Europeans between the alternative alleles of the 22 other cis signals and
# rs665268. A signal with no copy of its allele in these samples is treated as unlinked to the others.
oth = sg[sg["role"] == "other cis signal"].reset_index(drop=True)
eur = pop_ids("EUR")
names = oth["rsid"].tolist() + [TOP["rsid"]]
alts = [v.split("_")[3] for v in oth["variantId"]] + [TOP["alt"]]
dz = {}
for rs, a in zip(names, alts):
    d = json.load(open(ENS / f"genotypes_{rs}.json"))
    if a not in d["mappings"][0]["allele_string"].split("/"):
        raise RuntimeError(f"{rs}: allele {a} not in Ensembl {d['mappings'][0]['allele_string']}")
    g = {x["sample"]: x["genotype"] for x in d["genotypes"]}
    dz[rs] = {s: g[s].replace("/", "|").split("|").count(a) for s in eur if s in g}
samples = sorted(set.intersection(*(set(v) for v in dz.values())))
if len(samples) < 400:
    raise RuntimeError(f"only {len(samples)} European samples genotyped at every instrument")
G = np.array([[dz[rs][s] for s in samples] for rs in names], dtype=float)
poly = G.std(axis=1) > 0
for rs in np.array(names)[~poly]:
    print(f"WARNING: {rs} has no copy of its allele in 1000 Genomes Europeans; treated as unlinked", flush=True)
R = np.eye(len(names))
R[np.ix_(poly, poly)] = np.corrcoef(G[poly])
write_tsv(pd.DataFrame(R, columns=names).assign(rsid=names)[["rsid"] + names], RES / "ld_signals.tsv")
t = len(names) - 1                         # index of rs665268
oth_ld = R[:t, :t]
rt = R[:t, t]
# partial correlation of two signals given rs665268, for the effects conditioned on rs665268
cond_ld = (oth_ld - np.outer(rt, rt)) / np.sqrt(np.outer(1 - rt ** 2, 1 - rt ** 2))
np.fill_diagonal(cond_ld, 1.0)


def ivw(bx, by, sey, rho):
    """Inverse-variance weighted ratio estimate of by on bx (generalised least squares with outcome covariance
    sey_j sey_k rho_jk; rho = identity for independent signals) and multiplicative random effects: the SE is scaled
    by sqrt(Q / df) when that exceeds 1."""
    bx, by, sey = (np.asarray(v, dtype=float) for v in (bx, by, sey))
    oi = np.linalg.inv(np.outer(sey, sey) * rho)
    info = float(bx @ oi @ bx)
    est = float(bx @ oi @ by) / info
    res = by - est * bx
    q = float(res @ oi @ res)
    df = len(bx) - 1
    se_fixed = 1 / math.sqrt(info)
    se = se_fixed * math.sqrt(max(1.0, q / df))
    return dict(n=len(bx), est=est, se=se, se_fixed=se_fixed, p=p2(est / se), q=q, df=df)


def loo(bx, by, sey, rho):
    """Range of the estimate when each signal in turn is left out."""
    e = [ivw(np.delete(bx, i), np.delete(by, i), np.delete(sey, i), np.delete(np.delete(rho, i, 0), i, 1))["est"]
         for i in range(len(bx))]
    return dict(loo_est_min=min(e), loo_est_max=max(e))


bx, by, sey = oth["pq_beta"].to_numpy(), oth["t2d_beta"].to_numpy(), oth["t2d_se"].to_numpy()
ci = np.flatnonzero(oth["wald_cond"].notna().to_numpy())
bxc, byc, seyc = bx[ci], oth["t2d_beta_cond"].to_numpy()[ci], oth["t2d_se_cond"].to_numpy()[ci]
lc = cond_ld[np.ix_(ci, ci)]
iv = [dict(analysis="marginal, other cis signals", **ivw(bx, by, sey, oth_ld), **loo(bx, by, sey, oth_ld)),
      dict(analysis="conditional on rs665268, signals covered by the SISu panel", **ivw(bxc, byc, seyc, lc),
           **loo(bxc, byc, seyc, lc)),
      dict(analysis="marginal, other cis signals, treated as unlinked",
           **ivw(bx, by, sey, np.eye(len(bx)))),
      dict(analysis="conditional on rs665268, treated as unlinked", **ivw(bxc, byc, seyc, np.eye(len(ci))))]
lw = lf["beta"] / lead_beta
iv.append(dict(analysis="lead rs650558 (Wald)", n=1, est=lw, se=lf["sebeta"] / abs(lead_beta), p=lf["pval"],
               q=np.nan, df=np.nan))
write_tsv(pd.DataFrame(iv), RES / "ivw.tsv")

# ------------------------------------------------------------------ approximate colocalisation over the full region
# pQTL side: the posterior inclusion probabilities of the rs650558 credible set; T2D side: Wakefield approximate
# Bayes factors (prior SD 0.2) for every FinnGen variant within 500 kb of rs650558. H4 is proportional to
# p12 * sum(PIP_k * BF_k) and H3 to p1 * p2 * (sum(BF) - sum(PIP_k * BF_k)), with p1 = p2 = 1e-4.
W = 0.2 ** 2
V = win["sebeta"] ** 2
rr = W / (V + W)
lbf = 0.5 * (np.log(1 - rr) + rr * win["z"] ** 2)
m = lbf.max()
bf = np.exp(lbf - m)
pip = dict(zip(lead_cs["variantId"], lead_cs["posteriorProbability"]))
wkey = win["key"].tolist()
shared = float(sum(pip.get(k, 0.0) * b for k, b in zip(wkey, bf)))
if shared == 0:
    raise RuntimeError("pQTL credible-set variants not found among FinnGen variants")
ab = []
for p12 in (1e-5, 5e-6):
    h4 = p12 * shared
    h3 = 1e-8 * (bf.sum() - shared)
    ab.append(dict(p12=p12, n_variants=len(win), H4=h4 / (h3 + h4), H3=h3 / (h3 + h4)))
write_tsv(pd.DataFrame(ab), RES / "abf_coloc.tsv")

# ------------------------------------------------------------------ figure tables
reg = fg[(fg["pos"] >= 42350000) & (fg["pos"] <= 42950000) & (fg["af_alt"].between(0.01, 0.99))].copy()
reg["sisu_r2_with_rs665268"] = reg["key"].map(sisu_r2)
write_tsv(reg[["pos", "ref", "alt", "rsids", "beta", "sebeta", "mlogp", "af_alt", "sisu_r2_with_rs665268"]],
          RES / "region_t2d.tsv")
write_tsv(sg[["variantId", "rsid", "pos", "pq_log10p", "pq_beta", "pq_beta_finemapped", "role", "in_AOC3"]],
          RES / "region_pqtl.tsv")
print("02_analysis: done", flush=True)
