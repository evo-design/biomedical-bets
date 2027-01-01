"""Collect every number shown on the page into numbers.json (from results/ only)."""
import json

import numpy as np
import pandas as pd

from common import HERE, RES

L = json.load(open(RES / "lookups.json"))
GL = json.load(open(RES / "gene_level.json"))
hr = pd.read_csv(RES / "g118s_heart_rate.tsv", sep="\t")
gl = pd.read_csv(RES / "g118s_glycaemic.tsv", sep="\t")
cond = pd.read_csv(RES / "conditional_glycaemic.tsv", sep="\t")
sig = pd.read_csv(RES / "gck_signals.tsv", sep="\t")
hrc = pd.read_csv(RES / "hr_conditional.tsv", sep="\t")
med = pd.read_csv(RES / "mediation.tsv", sep="\t")
medi = pd.read_csv(RES / "mediation_ivw.tsv", sep="\t")
col = pd.read_csv(RES / "coloc.tsv", sep="\t")
ldp = pd.read_csv(RES / "ld_partners.tsv", sep="\t")
st = pd.read_csv(RES / "gene_level_strata.tsv", sep="\t")
az = pd.read_csv(RES / "az_gene_level_pulse.tsv", sep="\t")
vl = pd.read_csv(RES / "variant_level_n99s_g118s.tsv", sep="\t")


def r(x, k=4):
    return None if x is None or (isinstance(x, float) and np.isnan(x)) else float(round(float(x), k))


def sig2(x):
    """p value to two significant figures (as shown on the page)."""
    return float(f"{float(x):.2g}")


def row(df, **kw):
    m = np.ones(len(df), bool)
    for k, v in kw.items():
        m &= (df[k] == v).values
    if m.sum() != 1:
        raise SystemExit(f"{kw}: {m.sum()} rows")
    return df[m].iloc[0]


N = {}
# ---------------------------------------------------------------- heart rate at G118S
hrd = {}
for x in hr.itertuples():
    key = f"{x.cohort} {x.ancestry}".replace(" ", "_").replace("(", "").replace(")", "")
    hrd[key] = dict(beta=r(x.beta, 5), se=r(x.se, 5), p=sig2(x.p), eaf=r(x.eaf, 5))
rep = L["replication"]
N["heart_rate"] = dict(
    by_cohort=hrd,
    pooled_replication=dict(beta=r(rep["pooled_ukb_aou"]["beta"], 3), se=r(rep["pooled_ukb_aou"]["se"], 4),
                            p=sig2(rep["pooled_ukb_aou"]["p"])),
    pooled_three=dict(beta=r(rep["pooled_all3"]["beta"], 3), p=sig2(rep["pooled_all3"]["p"]), het_p=r(rep["het_p_all3"], 2)),
    ukb_over_mvp=r(rep["ukb_over_mvp"], 2), aou_over_mvp=r(rep["aou_over_mvp"], 2),
    aou_one_sided_p_after_gc=sig2(L["aou_power"]["one_sided_p_after_gc"]), het_p_mvp_ukb=r(rep["het_p_mvp_ukb"], 3),
    ukb_power=r(rep["ukb_power_for_mvp_effect_two_sided_0p05"], 2),
    aou_power=r(L["aou_power"]["power_one_sided_0p05"], 3), aou_n=L["aou_power"]["n"],
    aou_one_sided_p=sig2(rep["aou_one_sided_p"]), aou_lambda_gc=r(L["aou_power"]["lambda_gc_exome"], 2),
    mvp_n=int(hr.n[0]),
    other_ancestry_power={k: r(v, 2) for k, v in L["other_ancestry_power"].items()},
    other_ancestry_power_max=r(max(L["other_ancestry_power"].values()), 2))
rh = L["rhythm"]
N["rhythm"] = dict(n_tests=rh["n_tests"], n_mvp=rh["n_mvp"], n_aou=rh["n_aou"], n_nominal=rh["n_nominal"],
                   n_positive=rh["n_positive"], n_negative=rh["n_negative"], min_p=sig2(rh["min_p"]),
                   min_p_phenotype=rh["min_p_phenotype"], min_p_cohort=rh["min_p_cohort"], min_p_log_or=r(rh["min_p_log_or"], 3))

# ---------------------------------------------------------------- the variant
v = L["vep_G118S"]
N["variant"] = dict(alphamissense=r(v["alphamissense"], 3), polyphen=r(v["polyphen"], 3), revel=r(v["revel"], 2),
                    cadd=v["cadd_phred"], sift=v["sift"], af_nfe=r(v["gnomad_exomes_nfe_af"], 4),
                    af_nfe_pct=r(100 * v["gnomad_exomes_nfe_af"], 2), carriers_per_1000_nfe=r(1000 * v["carrier_frequency_nfe"], 0),
                    carrier_pct_nfe=r(100 * v["carrier_frequency_nfe"], 1),
                    n99s_alphamissense=r(L["vep_N99S"]["alphamissense"], 3), n99s_revel=r(L["vep_N99S"]["revel"], 3))
fm = L["finemapping"]
N["finemapping"] = dict(G118S_pip=r(fm["G118S_pip"], 3), camk2b_pip=r(fm["camk2b_lead_pip"], 3), camk2b_p=sig2(fm["camk2b_p"]),
                        distance_kb=r(fm["distance_bp"] / 1000, 0), G118S_in_camk2b_set=fm["G118S_in_camk2b_set"])
N["locus"] = dict(G118S_to_GCK_kb=r(L["locus"]["G118S_to_GCK_gene_bp"] / 1000, 1), n_hr_genome_wide=len(L["region"]["hr_genome_wide"]),
                  glucose_lead=L["region"]["glucose_lead"][0], glucose_lead_p=sig2(L["region"]["glucose_lead"][2]),
                  MYL7_protein_length=L["locus"]["MYL7_protein_length"])

# ---------------------------------------------------------------- glucose
gld = {}
for x in gl.itertuples():
    gld[x.dataset] = dict(beta=r(x.beta, 4), se=r(x.se, 4), p=sig2(x.p))
mg = L["magic"]
N["glycaemic"] = dict(by_dataset=gld, magic_fg_power=r(mg["magic_fg"]["power_E_m0p047_one_sided"], 2),
                      magic_fg_beta_sd=r(mg["magic_fg"]["G118S_beta_SD"], 3), magic_fg_neff=r(mg["magic_fg"]["n_eff"], -3),
                      magic_control_beta=mg["magic_fg"]["control_rs4607517_A_beta"], magic_control_p=sig2(mg["magic_fg"]["control_rs4607517_A_p"]),
                      glucose_pooled_mvp_aou=r(L["glucose_effect_mvp_aou_pooled"]["beta"], 3))
cd = {}
for x in cond.itertuples():
    cd[x.dataset] = dict(n_signals=int(x.n_signals), z=r(x.G118S_z, 2), cond_z=r(x.G118S_cond_z, 2), cond_p=r(x.G118S_cond_p, 2),
                         z_expected_from_ld=r(x.G118S_z_expected_from_LD, 2), qc=r(x.qc_corr, 2))
r_gck = ldp[ldp.kind == "named"].set_index("rsid").r
N["conditional"] = dict(
    by_dataset=cd, cond_z_range=[r(cond.G118S_cond_z.min(), 2), r(cond.G118S_cond_z.max(), 2)],
    n_cond_p_below_0p05=int((cond.G118S_cond_p < 0.05).sum()), n_datasets=len(cond),
    r_G118S_gck_leads=[r(r_gck.min(), 3), r(r_gck[["rs1799884", "rs4607517", "rs2971669", "rs887687"]].max(), 3)],
    max_abs_r_any=r(ldp[ldp.kind == "max_abs_r"].r.iloc[0], 2), n_proxies_r2_gt_0p8=int(ldp[ldp.kind == "n_proxies_r2_gt_0.8"].r.iloc[0]),
    qc_r_gck_pair=r(ldp[ldp.kind == "qc_r_rs1799884_rs4607517"].r.iloc[0], 3),
    hr_mvp=dict(z=r(row(hrc, heart="mvp_hr", conditioned_on="mvp_glu").G118S_z, 2),
                cond_z=r(row(hrc, heart="mvp_hr", conditioned_on="mvp_glu").G118S_cond_z, 2),
                cond_p=sig2(row(hrc, heart="mvp_hr", conditioned_on="mvp_glu").G118S_cond_p)),
    hr_ukb=dict(z=r(row(hrc, heart="ukb_pulse", conditioned_on="ukb_glu").G118S_z, 2),
                cond_z=r(row(hrc, heart="ukb_pulse", conditioned_on="ukb_glu").G118S_cond_z, 2),
                cond_p=sig2(row(hrc, heart="ukb_pulse", conditioned_on="ukb_glu").G118S_cond_p)))
lead = row(med, glycaemic="mvp_glu", rsid="rs2971669")
mm = med[med.glycaemic == "mvp_glu"]
N["mediation"] = dict(
    ratio_mvp=r(row(medi, glycaemic="mvp_glu").G118S_ratio, 2), lead=dict(rsid="rs2971669", beta_glu=r(lead.beta_glu, 3),
                                                                          predicted=r(lead.predicted_hr, 3), observed=r(lead.beta_hr, 4),
                                                                          se=r(lead.se_hr, 4), obs_over_pred=r(lead.obs_over_pred, 3)),
    n_signals=len(mm), n_ci_excludes=int((~mm.ci_includes_pred).sum()),
    n_tests_all=len(med), n_ci_excludes_all=int((~med.ci_includes_pred).sum()),
    obs_over_pred_range=[r(med.obs_over_pred.min(), 2), r(med.obs_over_pred.max(), 2)],
    ratio_mvp_ci=[r(row(medi, glycaemic="mvp_glu").G118S_ratio_lo95, 2), r(row(medi, glycaemic="mvp_glu").G118S_ratio_hi95, 2)],
    lead_predicted_at_ratio_lo=r(lead.beta_glu * row(medi, glycaemic="mvp_glu").G118S_ratio_lo95, 3),
    ivw=dict(mvp_glu=r(row(medi, glycaemic="mvp_glu").ivw_ratio, 3), mvp_glu_se=r(row(medi, glycaemic="mvp_glu").ivw_se, 3),
             mvp_glu_ld=r(row(medi, glycaemic="mvp_glu").ivw_ld_ratio, 3), mvp_glu_ld_se=r(row(medi, glycaemic="mvp_glu").ivw_ld_se, 3),
             mvp_a1c=r(row(medi, glycaemic="mvp_a1c").ivw_ratio, 3), ukb_glu=r(row(medi, glycaemic="ukb_glu").ivw_ratio, 3),
             G118S_mvp_glu=r(row(medi, glycaemic="mvp_glu").G118S_ratio, 2), G118S_mvp_a1c=r(row(medi, glycaemic="mvp_a1c").G118S_ratio, 2),
             G118S_ukb_glu=r(row(medi, glycaemic="ukb_glu").G118S_ratio, 2)))
mv = col[(col.heart == "mvp_hr") & (~col.conditional)]
mvc = col[(col.heart == "mvp_hr") & (col.conditional)]
N["coloc"] = dict(n_runs=len(col), mvp_pp3_min=r(mv.PP3.min(), 4), mvp_pp3_max=r(mv.PP3.max(), 4), mvp_pp4_max=float(f"{mv.PP4.max():.2g}"),
                  mvp_cond_pp3_min=r(mvc.PP3.min(), 2), max_pp4_all=r(col.PP4.max(), 3),
                  ukb_pp2_range=[r(col[(col.heart == "ukb_pulse") & (~col.conditional)].PP2.min(), 2),
                                 r(col[(col.heart == "ukb_pulse") & (~col.conditional)].PP2.max(), 2)],
                  n_glycaemic=int(mv.glycaemic.nunique()))

# ---------------------------------------------------------------- gene level
sd = {}
for x in st.itertuples():
    if x.n > 0:
        sd[f"{x.source}|{x.stratum}"] = dict(n=int(x.n), beta=r(x.beta, 3), se=r(x.se, 3), p=sig2(x.p))
azd = {x.model: dict(beta=r(x.beta, 3), se=r(x.se, 3), p=sig2(x.p), carriers=int(x.carriers)) for x in az.itertuples() if x.in_public_file}
vld = {f"{x.variant}|{x.source}|{x.ancestry}": dict(beta=r(x.beta, 3), se=r(x.se, 3), p=sig2(x.p), af=float(f"{x.af:.2g}"))
       for x in vl.itertuples()}
f = GL["az_flexnonsynmtr"]
gbm = {m["mask"]: dict(burden_p=r(m["burden_p"], 2), skato_p=sig2(m["skato_p"]), n_variants=m["n_variants"]) for m in GL["genebass_masks"]}
N["gene_level"] = dict(strata=sd, az_models=azd, az_n_models=int(len(az)), az_n_public=int(az.in_public_file.sum()),
                       variant_level=vld,
                       az_flex=dict(n_variants=f["n_variants"], carriers=f["carriers"], n99s_carriers=f["n99s_carriers"],
                                    n99s_pct=r(100 * f["n99s_share"], 1), G118S_qualifies=f["G118S_qualifies"],
                                    other_carriers=f["carriers"] - f["n99s_carriers"], other_variants=f["n_variants"] - 1),
                       genebass_masks=gbm)

# Fig. 2A plots the All of Us missense and loss-of-function variants whose protein change gives a residue
aou = pd.read_csv(RES / "aou_eur_variants.tsv", sep="\t")
pa = aou[aou.stratum.isin(["missense_AF<1e-4", "missense_1e-4<=AF<1e-3", "missense_AF>=1e-3", "pLoF"])]
N["gene_level"]["fig2a_n_variants"] = int(len(pa))
N["gene_level"]["fig2a_n_with_residue"] = int(pa.hgvsp.astype(str).str.contains(r"p\.[A-Za-z]{3}\d+").sum())

with open(HERE / "numbers.json", "w") as fh:
    json.dump(N, fh, indent=1, sort_keys=True)
print(json.dumps(N, indent=1, sort_keys=True))
