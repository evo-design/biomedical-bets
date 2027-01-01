"""Step 5: collect every number shown on the page into numbers.json (reads results/ only)."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import json  # noqa: E402
import math  # noqa: E402

import pandas as pd  # noqa: E402

from common import DL, HERE, RES, RS4932922, RS8102710, ZNF675_ENSG  # noqa: E402


def r(x, n=3):
    return None if x is None or (isinstance(x, float) and math.isnan(x)) else round(float(x), n)


def sig(x, n=2):
    """Round to n significant digits."""
    if x == 0:
        return 0.0
    return round(float(x), -int(math.floor(math.log10(abs(x)))) + n - 1)


def pval(mant, exp):
    """P value from mantissa and exponent, kept as parts (values below 1e-300 do not fit a double)."""
    m = float(mant)
    e = int(exp)
    while m >= 10:
        m /= 10
        e += 1
    out = {"mantissa": r(m, 1), "exponent": e}
    if e > -300:
        out["value"] = float(f"{m:.1f}e{e}")
    return out


def pfloat(p):
    if p < 1e-300:   # stored at the floating-point floor in the source file
        return None
    e = int(math.floor(math.log10(p)))
    return {"mantissa": r(p / 10 ** e, 1), "exponent": e, "value": sig(p)}


N = {}
# ------------------------------------------------------------------ plasma CNDP1 pQTL at the two ZNF675 alleles
cs = pd.read_csv(RES / "ot_cndp1_credsets.tsv", sep="\t", dtype={"chromosome": str})
st = pd.read_csv(RES / "ot_cndp1_studies.tsv", sep="\t")
names = {"UKB_PPP_EUR_CNDP1_Q96KN2_OID20347_v1": "ukbppp", "GCST90860496": "koprulu", "GCST90246651": "pietzner",
         "GCST90137774": "katz"}
pq = {}
for sid, key in names.items():
    row = cs[(cs.studyId == sid) & (cs.leadVariantId == RS8102710)]
    if len(row) != 1:
        raise SystemExit(f"{sid}: expected one credible set led by rs8102710, found {len(row)}")
    x = row.iloc[0]
    pq[key] = dict(beta=r(x.lead_reportedBeta), beta2=r(x.lead_reportedBeta, 2), se=r(x.lead_reportedStandardError, 4),
                   lo=r(x.lead_reportedBeta - 1.96 * x.lead_reportedStandardError),
                   hi=r(x.lead_reportedBeta + 1.96 * x.lead_reportedStandardError),
                   p=pval(x.lead_pValueMantissa, x.lead_pValueExponent), pip=r(x.lead_posteriorProbability, 2),
                   n=int(st[st.studyId == sid].nSamples.iloc[0]))
row = cs[(cs.projectId == "UKB_PPP_EUR") & (cs.leadVariantId == RS4932922)].iloc[0]
pq["ukbppp_rs4932922"] = dict(beta=r(row.lead_reportedBeta), beta2=r(row.lead_reportedBeta, 2),
                              se=r(row.lead_reportedStandardError, 4),
                              lo=r(row.lead_reportedBeta - 1.96 * row.lead_reportedStandardError),
                              hi=r(row.lead_reportedBeta + 1.96 * row.lead_reportedStandardError),
                              p=pval(row.lead_pValueMantissa, row.lead_pValueExponent))
N["pqtl"] = pq
N["pqtl_n_studies_rs8102710"] = len(names)

# chr19 CNDP1 credible sets besides the ZNF675 alleles
c19 = cs[cs.chromosome == "19"].copy()
near = c19[(c19.pos > 22900000) & (c19.pos < 23450000)]
peri = c19[c19.pos > 27000000]
N["chr19_sets"] = dict(n_total=len(c19), n_znf675=int(((c19.pos > 23600000) & (c19.pos < 23800000)).sum()),
                       n_near=len(near), near_lo_mb=r(near.pos.min() / 1e6, 2), near_hi_mb=r(near.pos.max() / 1e6, 2),
                       near_min_p=pval(*near.sort_values(["lead_pValueExponent", "lead_pValueMantissa"]).iloc[0][
                           ["lead_pValueMantissa", "lead_pValueExponent"]]),
                       n_peri=len(peri), peri_lo_mb=r(peri.pos.min() / 1e6, 2), peri_hi_mb=r(peri.pos.max() / 1e6, 2),
                       n_studies_peri=int(peri.studyId.nunique()))
l2g = pd.read_csv(RES / "ot_l2g.tsv", sep="\t")
z = l2g[l2g.geneSymbol == "ZNF675"].score
o = l2g[l2g.geneSymbol != "ZNF675"].score
N["l2g"] = dict(znf675_min=r(z.min(), 2), znf675_max=r(z.max(), 2), other_max=r(o.max(), 2),
                znf681_max=r(l2g[l2g.geneSymbol == "ZNF681"].score.max(), 2), n_sets=int(l2g.credibleSetId.nunique()),
                n_sets_chr19_total=len(c19))
co = pd.read_csv(RES / "ot_coloc.tsv", sep="\t")
cz = co[co.geneSymbol == "ZNF675"]
per = cz.groupby("cndp1Set").agg(n=("h4", "size"), neg=("betaRatioSignAverage", lambda s: int((s < 0).sum())),
                                 nosign=("betaRatioSignAverage", lambda s: int(s.isna().sum())), h4min=("h4", "min"))
N["coloc"] = dict(max_n=int(per.n.max()), min_n=int(per.n.min()),
                  all_signed_negative=bool((per.n - per.nosign == per.neg).all()), n_no_sign=int(per.nosign.sum()),
                  n_pos=int((cz.betaRatioSignAverage > 0).sum()),
                  n_cndp1_sets=len(per), h4_min=r(cz.h4.min(), 3),
                  n_other_kzfp_genes=int(co[co.geneSymbol.fillna("").str.match(r"^ZNF|^ZFP|^ZSCAN|^ZKSCAN")
                                            & (co.geneSymbol != "ZNF675")].geneSymbol.nunique()))

# ZNF675 QTL credible sets containing each allele
vs = pd.read_csv(RES / "ot_variant_sets.tsv", sep="\t")
q = vs[(vs.geneId == ZNF675_ENSG) & vs.studyType.isin(["eqtl", "sceqtl", "tuqtl"])]
for tag, v in (("rs8102710", RS8102710), ("rs4932922", RS4932922)):
    d = q[q.variantId == v]
    N[f"znf675_qtl_{tag}"] = dict(n=len(d), n_pos=int((d.reportedBeta > 0).sum()), n_neg=int((d.reportedBeta < 0).sum()),
                                  n_studies=int(d.projectId.nunique()),
                                  n_by_type={k: int(v) for k, v in d.studyType.value_counts().items()},
                                  top_study=str(d.projectId.value_counts().index[0]),
                                  n_top_study=int(d.projectId.value_counts().iloc[0]))

uc = pd.read_csv(RES / "ot_ukbppp_count.tsv", sep="\t")
pv = vs[(vs.variantId == RS8102710) & (vs.studyType == "pqtl")]
gw = vs[(vs.variantId == RS8102710) & (vs.studyType == "gwas")]
N["specificity"] = dict(ukbppp_studies=int(uc.n_studies.sum()), ukbppp_sets_with_rs8102710=len(pv),
                        ukbppp_genes=sorted(pv.geneSymbol.dropna().unique().tolist()),
                        gwas_sets_with_rs8102710=len(gw),
                        gwas_other_max_pip=r(gw[~gw.traitFromSource.str.contains("CNDP1|dipeptidase|carnosine", case=False)]
                                             .posteriorProbability.max(), 3))

# ------------------------------------------------------------------ allele look-ups and ratios
lk = pd.read_csv(RES / "allele_lookups.tsv", sep="\t")


def L(allele, trait):
    x = lk[(lk.allele == allele) & (lk.trait == trait)].iloc[0]
    return dict(beta=r(x.beta), beta4=r(x.beta, 4), se=r(x.se, 4), p=pfloat(x.p) if x.p > 0 else None, eaf=r(x.eaf, 2),
                n=None if pd.isna(x.n) else int(x.n), z=r(x.z, 2))


N["lookup"] = {f"{a.split('-')[0]}_{t}": L(a, t) for a in ("rs8102710-T", "rs4932922-A")
               for t in ("cndp1_plasma", "carnosine", "homocarnosine", "n_acetylcarnosine", "cndp1_csf")}
N["lookup"]["csf_cis_lead"] = L("CSF cis lead", "cndp1_csf")
N["lookup"]["csf_cis_lead"]["variant"] = lk[lk.allele == "CSF cis lead"].variant.iloc[0]
# expected CSF z score if the plasma effect held in CSF, from the unrounded look-ups
x_csf = lk[(lk.allele == "rs8102710-T") & (lk.trait == "cndp1_csf")].iloc[0]
x_pl = lk[(lk.allele == "rs8102710-T") & (lk.trait == "cndp1_plasma")].iloc[0]
N["csf_expected_z"] = r(x_pl.beta / x_csf.se, 1)

# LD between the two ZNF675 alleles (Ensembl REST, 1000 Genomes phase 3 EUR). With D' near 1 and r2 far below what
# "A always with T" would give, rs4932922-A sits only on haplotypes without rs8102710-T, so part of each marginal
# rs4932922-A effect is the absence of rs8102710-T: per A allele, T falls by fT / (1 - fA), and per T allele, A falls by
# fA / (1 - fT) (UKB-PPP allele frequencies). Solving the two marginal effects for additive per-allele effects gives the
# share of the marginal rs4932922-A effect that is carried by rs8102710-T.
ld = json.loads((DL / "ensembl" / "ld_rs8102710_rs4932922_EUR.json").read_text())[0]
x_pa = lk[(lk.allele == "rs4932922-A") & (lk.trait == "cndp1_plasma")].iloc[0]
fT, fA = float(x_pl.eaf), float(x_pa.eaf)
r2_never = (fA * fT) ** 2 / (fA * (1 - fA) * fT * (1 - fT))
r2_always = (fA * (1 - fT)) ** 2 / (fA * (1 - fA) * fT * (1 - fT))
if not (float(ld["d_prime"]) > 0.99 and abs(float(ld["r2"]) - r2_never) < abs(float(ld["r2"]) - r2_always)):
    raise SystemExit(f"unexpected LD pattern between the ZNF675 alleles: {ld}")
pT, pA = fT / (1 - fA), fA / (1 - fT)


def a_shadow_pct(bt_marg, ba_marg):
    ba = (ba_marg + pT * bt_marg) / (1 - pT * pA)  # rs4932922-A effect with rs8102710-T held fixed
    return 100 * (1 - ba / ba_marg), ba


x_ua = lk[(lk.allele == "rs4932922-A") & (lk.trait == "carnosine")].iloc[0]
x_ut = lk[(lk.allele == "rs8102710-T") & (lk.trait == "carnosine")].iloc[0]
# urine effects are per allele on log2-transformed, dilution-normalized metabolite levels (Schlosser et al. 2023)
N["urine_carnosine_pct_rise_rs8102710"] = round(100 * (2 ** x_ut.beta - 1))
sh_cn1, ba_cn1 = a_shadow_pct(x_pl.beta, x_pa.beta)
sh_ur, ba_ur = a_shadow_pct(x_ut.beta, x_ua.beta)
N["ld"] = dict(r2=r(float(ld["r2"]), 2), d_prime=r(float(ld["d_prime"]), 2), population=ld["population_name"],
               t_drop_per_a=r(pT, 3), a_drop_per_t=r(pA, 3),
               shadow_pct_cn1=round(sh_cn1), shadow_pct_urine_carnosine=round(sh_ur),
               rs4932922_conditional_cn1=r(ba_cn1), rs4932922_conditional_urine=r(ba_ur),
               rs4932922_conditional_ratio=r(ba_ur / ba_cn1, 2))
us = pd.read_csv(RES / "ot_urine_studies.tsv", sep="\t").set_index("studyId").nSamples
N["urine_n"] = {"carnosine": int(us["GCST90264901"]), "homocarnosine": int(us["GCST90265347"]),
                "n_acetylcarnosine": int(us["GCST90265558"])}
st_all = pd.read_csv(RES / "ot_cndp1_studies.tsv", sep="\t")
N["csf_n_study"] = int(st_all[st_all.studyId == "GCST90944972"].nSamples.iloc[0])

ra = pd.read_csv(RES / "ratios.tsv", sep="\t")
sm = pd.read_csv(RES / "ratio_summary.tsv", sep="\t")
rat = {}
for _, x in sm.iterrows():
    rat[x.outcome] = dict(
        n_cis=int(x.n_cis), primary=x.primary, primary_eaf=r(x.primary_eaf, 2), primary_z=r(x.primary_z_y, 2),
        primary_pred_z=r(x.primary_pred_z, 2),
        cis=dict(R=r(x.R_cis), se=r(x.se_cis), lo=r(x.lo_cis), hi=r(x.hi_cis), p=pfloat(x.p_cis)),
        ivw=dict(R=r(x.R_ivw), se=r(x.se_ivw), lo=r(x.lo_ivw), hi=r(x.hi_ivw)),
        Q=r(x.Q, 1), Q_df=int(x.Q_df), Q_p=r(x.Q_p, 3), cis_min=r(x.cis_min, 2), cis_max=r(x.cis_max, 2),
        # multiplicative random effects: the fixed-effect standard error scaled by sqrt(Q/df) when Q/df exceeds 1
        ivw_re=dict(se=r(x.se_ivw * max(1.0, x.Q / x.Q_df) ** 0.5),
                    lo=r(x.R_ivw - 1.959964 * x.se_ivw * max(1.0, x.Q / x.Q_df) ** 0.5),
                    hi=r(x.R_ivw + 1.959964 * x.se_ivw * max(1.0, x.Q / x.Q_df) ** 0.5)),
        rs8102710=dict(R=r(x.R_r1), se=r(x.se_r1), lo=r(x.lo_r1), hi=r(x.hi_r1), in_cis_ci=bool(x.r1_in_cis_ci),
                       in_ivw_ci=bool(x.r1_in_ivw_ci), over_cis=r(x.r1_over_cis, 2), over_ivw=r(x.r1_over_ivw, 2),
                       het_p_cis=r(x.r1_het_p_cis, 3), het_p_ivw=r(x.r1_het_p_ivw, 2)),
        rs4932922=dict(R=r(x.R_r2), se=r(x.se_r2), lo=r(x.lo_r2), hi=r(x.hi_r2), in_cis_ci=bool(x.r2_in_cis_ci),
                       in_ivw_ci=bool(x.r2_in_ivw_ci)))
    rat[x.outcome]["cis_leads"] = {v: dict(R=r(y.R), lo=r(y.lo), hi=r(y.hi), R2=r(y.R, 2))
                                   for v, y in ra[(ra.outcome == x.outcome) & (ra.set == "cis") & ra.R.notna()]
                                   .set_index("variant").iterrows()}
N["ratio"] = rat
c = ra[(ra.outcome == "carnosine") & (ra.set == "cis") & ra.R.notna()]
N["cis_leads_ukbppp"] = int((ra[ra.outcome == "carnosine"].set == "cis").sum())
N["cis_leads_used"] = len(c)
N["primary_bx"] = r(c.sort_values("p_x").bx.iloc[0])

# ------------------------------------------------------------------ GTEx
g = pd.read_csv(RES / "gtex_eqtl.tsv", sep="\t")


def G(gene, tissue, allele):
    x = g[(g.gene == gene) & (g.tissue == tissue) & (g.allele == allele)].iloc[0]
    return dict(nes=r(x.nes, 3), nes2=r(x.nes, 2), se=r(x.se, 3), p=pfloat(x.p), n=int(x.n), beta_sd=r(x.beta_sd, 2),
                lo_sd=r(x.beta_sd - 1.96 * x.se_sd, 2), hi_sd=r(x.beta_sd + 1.96 * x.se_sd, 2))


N["gtex"] = dict(znf675_liver_rs8102710=G("ZNF675", "Liver", "rs8102710"),
                 znf675_liver_rs4932922=G("ZNF675", "Liver", "rs4932922"),
                 cndp1_liver_rs8102710=G("CNDP1", "Liver", "rs8102710"),
                 cndp1_liver_rs4932922=G("CNDP1", "Liver", "rs4932922"),
                 cndp1_liver_cislead=G("CNDP1", "Liver", "cislead"))
bz = g[(g.gene == "ZNF675") & g.brain]
bc = g[(g.gene == "CNDP1") & g.brain]
N["gtex"]["brain"] = dict(n_tissues=len(bz), znf675_nes_min=r(bz.nes.min(), 2), znf675_nes_max=r(bz.nes.max(), 2),
                          znf675_n_nominal=int((bz.p < 0.05).sum()), cndp1_min_p=r(bc.p.min(), 2),
                          cndp1_n_nominal=int((bc.p < 0.05).sum()))
N["gtex"]["cislead_plasma_beta"] = N["primary_bx"]

# ------------------------------------------------------------------ ChIP-exo
kc = pd.read_csv(RES / "kzfp_cndp1_counts.tsv", sep="\t")
ks = pd.read_csv(RES / "kzfp_cndp1_sites.tsv", sep="\t")
u = kc[kc.used]
zr = u[u.kzfp == "ZNF675"].iloc[0]
zs = ks[ks.kzfp == "ZNF675"].sort_values("rel_tss")
vs_ = ks[ks.kzfp == "ZNF765"].sort_values("rel_tss")
oth = ks[~ks.kzfp.isin(["ZNF675"])]
N["chipexo"] = dict(
    n_kzfp=len(u), n_ge1=int((u.cndp1_peaks >= 1).sum()), n_ge2=int((u.cndp1_peaks >= 2).sum()),
    frac_ge1=r((u.cndp1_peaks >= 1).mean(), 3), frac_ge2=r((u.cndp1_peaks >= 2).mean(), 3),
    znf675_n_peaks=int(zr.n_peaks), znf675_gene_rate_ge2=r(zr.gene_rate_ge2, 3), znf675_gene_rate_ge1=r(zr.gene_rate_ge1, 3),
    znf675_sites=[dict(rel_kb=r(x.rel_tss / 1000, 1), score=round(float(x.score)), pct=r(x.score_pct, 1),
                       repeat=x.repeat.split("/")[0]) for x in zs.itertuples()],
    znf765_sites=[dict(rel_kb=r(x.rel_tss / 1000, 1), score=round(float(x.score)), pct=r(x.score_pct, 1))
                  for x in vs_.itertuples()],
    n_other_top10=int(oth.top10.sum()), other_max_pct=r(oth.score_pct.max(), 1),
    best_pct={k: r(ks[ks.kzfp == k].score_pct.max(), 1) for k in ("ZNF460", "ZNF534")},
    znf534_gene_rate_ge1=r(u[u.kzfp == "ZNF534"].gene_rate_ge1.iloc[0], 2),
    znf534_offset_kb=r((ks[(ks.kzfp == "ZNF534")].rel_tss.sub(zs.rel_tss.iloc[0]).abs().min()) / 1000, 1),
    znf534_near_score=round(float(ks[ks.kzfp == "ZNF534"].score.max())),
    znf681_peaks=int(u[u.kzfp == "ZNF681"].cndp1_peaks.iloc[0]), znf730_peaks=int(u[u.kzfp == "ZNF730"].cndp1_peaks.iloc[0]),
    median_gene_rate_ge2=r(u.gene_rate_ge2.median(), 3), window_kb=50, n_genes=int(u.n_genes.iloc[0]))

# ------------------------------------------------------------------ species
sp = pd.read_csv(RES / "species.tsv", sep="\t")
N["species"] = dict(znf675_mouse=int(sp[sp.gene == "ZNF675"].n_mouse_orthologs.iloc[0]),
                    cndp1_mouse=int(sp[sp.gene == "CNDP1"].n_mouse_orthologs.iloc[0]),
                    cndp1_pct_id=int(sp[sp.gene == "CNDP1"].pct_id.iloc[0]),
                    ensembl_release=int(sp.ensembl_release.iloc[0]))

(HERE / "numbers.json").write_text(json.dumps(N, indent=1, sort_keys=True) + "\n")
print(json.dumps(N, indent=1, sort_keys=True)[:6000])
