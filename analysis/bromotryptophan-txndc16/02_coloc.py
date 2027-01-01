"""Step 02: does 6-bromotryptophan share a causal variant with the expression of any gene at either locus?

Approximate Bayes factor colocalisation (Giambartolomei et al. 2014; Wakefield log ABF, single causal variant per
trait) of CLSA plasma 6-bromotryptophan against eQTL Catalogue gene-expression summary statistics for all 49 GTEx v8
tissues, for every gene with eQTL records in the window, over the variants the two files share (same position and
alleles) within +-250 kb of the lead variant (rs117463339 on chromosome 14, rs146532334 on chromosome 22). Priors
p1 = p2 = 1e-4, p12 = 1e-5; prior effect SD 0.15 for both traits. Sensitivity: +-500 kb, and p12 = 5e-6.

Also writes per-variant data for the whole-blood scatter plots and the top eQTL variants of ERO1A and TXNDC16 with
their 6-bromotryptophan association and their LD with rs117463339.

Writes results/coloc_all.tsv, results/coloc_sensitivity.tsv, results/scatter_blood.tsv, results/eqtl_leads_chr14.tsv
and results/numbers_02.json.
"""
import numpy as np
import pandas as pd
from scipy import stats
from scipy.special import logsumexp

from common import (BLOOD, DL, EIGHT, LEAD14, LEAD22, P1, P12, P2, PRIOR_SD, RESULTS, VARIANTS, WINDOW_COLOC,
                    WINDOW_FETCH, dump, gene_names, load_eqtl, load_gwas)


def log_abf(beta, se, sd=PRIOR_SD):
    v = se ** 2
    r = sd ** 2 / (v + sd ** 2)
    return 0.5 * np.log(1 - r) + 0.5 * r * (beta / se) ** 2


def coloc(l1, l2, p12=P12):
    s1, s2, s12 = logsumexp(l1), logsumexp(l2), logsumexp(l1 + l2)
    d = s12 - s1 - s2
    lh3 = s1 + s2 + np.log1p(-np.exp(d)) if d < 0 else -np.inf
    lh = np.array([0.0, np.log(P1) + s1, np.log(P2) + s2, np.log(P1) + np.log(P2) + lh3, np.log(p12) + s12])
    return np.exp(lh - logsumexp(lh))


names = gene_names()
paths = pd.read_csv(DL / "eqtlcat" / "tabix_ftp_paths.tsv", sep="\t", dtype=str)
paths = paths[(paths.study_label == "GTEx") & (paths.quant_method == "ge")].sort_values("dataset_id")
if len(paths) != 49:
    raise SystemExit(f"{len(paths)} GTEx datasets")
LOCI = {"14": LEAD14, "22": LEAD22}
gw = {c: load_gwas("clsa", c) for c in LOCI}
for c, rs in LOCI.items():
    g = gw[c]
    g = g.drop_duplicates(subset=["pos", "ea", "oa"])
    gw[c] = g

rows, sens, scat = [], [], []
for q, tissue, n in zip(paths.dataset_id, paths.sample_group, paths.sample_size.astype(int)):
    for c, rs in LOCI.items():
        lead = VARIANTS[rs]["pos"]
        e = load_eqtl(q, c).dropna(subset=["beta", "se"])
        e = e[e.se > 0]
        for gid, ge in e.groupby("gene_id"):
            m = ge.merge(gw[c], left_on="position", right_on="pos", suffixes=("_eq", "_gw"))
            same = (m.alt == m.ea) & (m.ref == m.oa)
            flip = (m.alt == m.oa) & (m.ref == m.ea)
            m = m[same | flip].copy()
            m["beta_eq_al"] = np.where(m.alt == m.ea, m.beta_eq, -m.beta_eq)   # eQTL effect aligned to GWAS allele
            m = m.drop_duplicates(subset=["position", "ref", "alt"]).sort_values("position")
            for win in (WINDOW_COLOC, WINDOW_FETCH):
                w = m[(m.position >= lead - win) & (m.position <= lead + win)]
                if len(w) < 50:
                    continue
                l1 = log_abf(w.beta_gw.values, w.se_gw.values)
                l2 = log_abf(w.beta_eq_al.values, w.se_eq.values)
                pp = coloc(l1, l2)
                rec = {"dataset": q, "tissue": tissue, "n_samples": n, "chrom": c, "gene_id": gid,
                       "gene": names.get(gid, gid), "window_kb": win // 1000, "n_variants": len(w),
                       "eqtl_min_p": float(w.pvalue.min()), "PP0": pp[0], "PP1": pp[1], "PP2": pp[2], "PP3": pp[3],
                       "PP4": pp[4]}
                if win == WINDOW_COLOC:
                    rows.append(rec)
                    pp5 = coloc(l1, l2, p12=5e-6)
                    sens.append({**{k: rec[k] for k in ("dataset", "tissue", "chrom", "gene_id", "gene")},
                                 "PP3_p12_5e-6": pp5[3], "PP4_p12_5e-6": pp5[4]})
                    if q == BLOOD and names.get(gid) in ("ERO1A", "TXNDC16", "FOXRED2"):
                        scat.append(pd.DataFrame({"gene": names[gid], "pos": w.position.values, "rsid": w.rsid_eq.values,
                                                  "gwas_z": w.z.values, "gwas_logp": w.logp.values,
                                                  "eqtl_z": (w.beta_eq_al / w.se_eq).values,
                                                  "eqtl_logp": -np.log10(w.pvalue.values)}))
                else:
                    sens.append({**{k: rec[k] for k in ("dataset", "tissue", "chrom", "gene_id", "gene")},
                                 "window500_PP3": pp[3], "window500_PP4": pp[4]})
co = pd.DataFrame(rows).sort_values(["chrom", "gene", "dataset"]).reset_index(drop=True)
co.to_csv(RESULTS / "coloc_all.tsv", sep="\t", index=False, float_format="%.5g")
# one row per tissue and Ensembl gene (two chromosome 22 gene IDs share the symbol ELFN2)
se = pd.DataFrame(sens).groupby(["dataset", "tissue", "chrom", "gene_id", "gene"], as_index=False).first()
se = se.sort_values(["chrom", "gene", "dataset"])
se.to_csv(RESULTS / "coloc_sensitivity.tsv", sep="\t", index=False, float_format="%.5g")
pd.concat(scat).sort_values(["gene", "pos"]).to_csv(RESULTS / "scatter_blood.tsv", sep="\t", index=False,
                                                    float_format="%.5g")

# ------------------------------------------------------------------ numbers
num = {"coloc_p12_sensitivity": 5e-6, "coloc_p1": P1, "coloc_p2": P2, "coloc_p12": P12, "coloc_prior_sd": PRIOR_SD, "coloc_window_kb": WINDOW_COLOC // 1000,
       "coloc_n_tissues": 49, "coloc_n_tissues_subset": len(EIGHT)}


def summary(gene, sub, tag):
    s = sub[sub.gene == gene]
    if s.empty:
        return
    b = s.loc[s.PP4.idxmax()]
    num[f"{tag}_{gene}_n_tissues"] = len(s)
    num[f"{tag}_{gene}_max_pp4"] = round(float(b.PP4), 3)
    num[f"{tag}_{gene}_max_pp4_tissue"] = b.tissue
    num[f"{tag}_{gene}_n_pp4_ge_0.8"] = int((s.PP4 >= 0.8).sum())
    num[f"{tag}_{gene}_n_pp3_ge_0.8"] = int((s.PP3 >= 0.8).sum())
    num[f"{tag}_{gene}_n_signal"] = int(((s.PP3 + s.PP4) >= 0.8).sum())   # tissues with an eQTL signal for the gene


for gene in ("ERO1A", "TXNDC16", "FOXRED2", "TXN2", "EIF3D", "APOL1"):
    summary(gene, co, "c49")
    summary(gene, co[co.dataset.isin(EIGHT)], "c8")
for gene in ("ERO1A", "TXNDC16", "FOXRED2"):
    b = co[(co.gene == gene) & (co.dataset == BLOOD)].iloc[0]
    num[f"blood_{gene}_pp3"] = round(float(b.PP3), 3)
    num[f"blood_{gene}_pp4"] = round(float(b.PP4), 4)
    num[f"blood_{gene}_pp4_sci"] = float(f"{b.PP4:.1g}")
    num[f"blood_{gene}_eqtl_min_p"] = float(f"{b.eqtl_min_p:.2g}")
    num[f"blood_{gene}_n_variants"] = int(b.n_variants)
t = co[(co.gene == "ERO1A") & (co.tissue == "thyroid")].iloc[0]
num["thyroid_ERO1A_pp3"] = round(float(t.PP3), 3)
num["thyroid_ERO1A_eqtl_min_p"] = float(f"{t.eqtl_min_p:.2g}")
sg = co[(co.gene == "ERO1A") & ((co.PP3 + co.PP4) >= 0.8)]
num["ero1a_signal_tissues"] = ", ".join(sorted(sg.tissue))
num["coloc_n_variants_min"] = int(co.n_variants.min())
num["coloc_n_variants_max"] = int(co.n_variants.max())
for c in LOCI:
    s = co[co.chrom == c]
    hit = sorted(s[s.PP4 >= 0.8].gene.unique())
    num[f"chr{c}_genes_tested"] = int(s.gene_id.nunique())
    num[f"chr{c}_genes_pp4_ge_0.8"] = ", ".join(hit) if hit else "none"
    num[f"chr{c}_n_tests"] = len(s)
    num[f"chr{c}_max_pp4_other_genes"] = round(float(s[~s.gene.isin(["FOXRED2"])].PP4.max()), 3)
# sensitivity
for gene in ("ERO1A", "FOXRED2", "TXNDC16"):
    s = se[se.gene == gene]
    num[f"sens500_{gene}_max_pp4"] = round(float(s.window500_PP4.max()), 3)
    num[f"sens500_{gene}_n_pp4_ge_0.8"] = int((s.window500_PP4 >= 0.8).sum())
    num[f"sensp12_{gene}_max_pp4"] = round(float(s["PP4_p12_5e-6"].max()), 3)
    num[f"sensp12_{gene}_n_pp4_ge_0.8"] = int((s["PP4_p12_5e-6"] >= 0.8).sum())
num["sens500_blood_ERO1A_pp3"] = round(float(se[(se.gene == "ERO1A") & (se.dataset == BLOOD)].window500_PP3.iloc[0]), 3)

# ------------------------------------------------------------------ top eQTL variants at chromosome 14
leads = pd.read_csv(DL / "ensembl" / "eqtl_leads_chr14.tsv", sep="\t")
ld = pd.read_csv(DL / "ensembl" / "ld_eqtl_leads.tsv", sep="\t").set_index("rsid")
ldc = pd.read_csv(DL / "ensembl" / "ld_eqtl_leads_common.tsv", sep="\t").set_index("rsid")
g14 = load_gwas("clsa", "14")
out = []
for r in leads.itertuples():
    pos = int(r.variant.split("_")[1])
    ref, alt = r.variant.split("_")[2], r.variant.split("_")[3]
    hit = g14[(g14.pos == pos) & (((g14.ea == alt) & (g14.oa == ref)) | ((g14.ea == ref) & (g14.oa == alt)))]
    z = float(hit.z.iloc[0] * (1 if hit.ea.iloc[0] == alt else -1)) if len(hit) == 1 else np.nan
    out.append({"dataset": r.dataset, "tissue": r.tissue, "gene": r.gene, "variant": r.variant, "rsid": r.rsid,
                "eqtl_p": r.eqtl_p, "eqtl_beta_alt": r.eqtl_beta_alt, "clsa_z_alt": z,
                "clsa_p": 2 * stats.norm.sf(abs(z)) if np.isfinite(z) else np.nan,
                # 6-BrTrp z for the allele that lowers the gene's expression
                "clsa_z_expr_lowering": z if r.eqtl_beta_alt < 0 else -z,
                "r2_with_lead": ld.loc[r.rsid, "r2_lead"], "r2_with_proxy": ld.loc[r.rsid, "r2_proxy"],
                "r2_with_common": ldc.loc[r.rsid, "r2_common"]})
el = pd.DataFrame(out).sort_values(["gene", "dataset"])
el.to_csv(RESULTS / "eqtl_leads_chr14.tsv", sep="\t", index=False, float_format="%.4g")
b = el[(el.gene == "ERO1A") & (el.dataset == BLOOD)].iloc[0]
num["blood_ERO1A_lead_rsid"] = b.rsid
num["blood_ERO1A_lead_pos"] = int(b.variant.split("_")[1])
num["blood_ERO1A_lead_eqtl_p"] = float(f"{b.eqtl_p:.2g}")
num["blood_ERO1A_lead_clsa_z"] = round(float(b.clsa_z_alt), 2)
num["blood_ERO1A_lead_clsa_p"] = float(f"{b.clsa_p:.2g}")
# Ensembl reports LD only for pairs with r2 >= 0.05; no record means r2 below 0.05
r2txt = lambda x: "below 0.05" if pd.isna(x) else round(float(x), 3)  # noqa: E731
num["ld_reporting_floor_r2"] = 0.05
num["blood_ERO1A_lead_r2_with_lead"] = r2txt(b.r2_with_lead)
num["blood_ERO1A_lead_r2_with_proxy"] = r2txt(b.r2_with_proxy)
num["blood_ERO1A_lead_dist_kb_from_lead"] = round(abs(int(b.variant.split("_")[1]) - VARIANTS[LEAD14]["pos"]) / 1000, 1)
e1 = el[el.gene == "ERO1A"]
num["ero1a_leads_n_tissues"] = len(e1)
num["ero1a_leads_max_r2_with_lead"] = r2txt(e1.r2_with_lead.max())
t1 = el[el.gene == "TXNDC16"]
num["txndc16_leads_n_tissues"] = len(t1)
num["txndc16_leads_n_r2_below_0.05"] = int(t1.r2_with_lead.isna().sum())
num["txndc16_leads_max_r2_with_lead"] = r2txt(t1.r2_with_lead.max())
num["txndc16_leads_n_distinct_variants"] = int(t1.rsid.nunique())
num["txndc16_leads_n_lowering_lowers_brtrp"] = int((t1.clsa_z_expr_lowering < 0).sum())
num["txndc16_leads_z_lowering_min"] = round(float(t1.clsa_z_expr_lowering.min()), 1)
num["txndc16_leads_z_lowering_max"] = round(float(t1.clsa_z_expr_lowering.max()), 1)
num["txndc16_leads_z_lowering_median"] = round(float(t1.clsa_z_expr_lowering.median()), 1)
num["txndc16_leads_r2_common_min"] = r2txt(t1.r2_with_common.min())
num["txndc16_leads_r2_common_max"] = r2txt(t1.r2_with_common.max())
num["txndc16_leads_eqtl_min_p"] = float(f"{t1.eqtl_p.min():.2g}")
num["txndc16_leads_n_eqtl_beta_negative"] = int((t1.eqtl_beta_alt < 0).sum())
num["ero1a_leads_max_abs_clsa_z"] = round(float(e1.clsa_z_alt.abs().max()), 2)
# the deletion and the TXNDC16 lead in the whole-blood ERO1A eQTL data (eQTL Catalogue processing)
s = pd.read_csv(RESULTS / "scatter_blood.tsv", sep="\t")
for rs, key in ((LEAD14, "lead"), ("rs145600547", "deletion"), ("rs74520652", "proxy")):
    v = s[(s.gene == "ERO1A") & (s.pos == VARIANTS[rs]["pos"])]
    if len(v) == 1:
        num[f"blood_ERO1A_eqtl_p_at_{key}"] = float(f"{10 ** -v.eqtl_logp.iloc[0]:.2g}")
    else:
        print(f"WARNING: {rs} not in the whole-blood ERO1A comparison ({len(v)} rows)")
dump(num, "numbers_02.json")
print(co[co.gene.isin(["ERO1A", "TXNDC16", "FOXRED2"]) & co.dataset.isin(EIGHT)][["gene", "tissue", "n_variants", "PP3", "PP4"]].to_string())
print({k: v for k, v in num.items() if k.startswith(("c49", "c8", "blood", "chr"))})
