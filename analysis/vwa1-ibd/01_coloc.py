"""Step 1: colocalisation of plasma VWA1 and MXRA8 cis-pQTL signals with FinnGen IBD at 1p36.33.

(a) Credible-set colocalisation: for every UKB-PPP cis credible set of VWA1 and MXRA8 (Open Targets SuSiE-inf
    log Bayes factors), coloc against FinnGen R12 K11_IBD_STRICT Wakefield Bayes factors (prior SD 0.2) within
    +/-500 kb of the set's lead, priors p1 = p2 = 1e-4, p12 = 5e-6. Variants outside the credible set carry no pQTL
    evidence (log BF = -inf); the alternative with log BF = 0 for them is also reported. Wald ratio at the shared
    variant with the highest SNP-level posterior. Open Targets SuSiE-inf effects are per standard deviation of the
    genotype; they are converted to per-allele effects with the UKB-PPP European allele frequency (common.per_allele).
(b) Marginal colocalisation: single-signal coloc of the marginal UKB-PPP pQTL statistics (Loya et al. 2025; prior
    SD 0.15) with FinnGen IBD over chr1:1.0-1.8 Mb.
(c) Regional concordance of pQTL and IBD z-scores among variants with marginal pQTL |z| > 5 (descriptive).
(d) The FinnGen IBD lead variant in the window, its membership in each credible set, and 1000 Genomes European LD.

Writes results/coloc_credible_sets.tsv, results/credible_set_variants.tsv, results/coloc_window_z.tsv,
results/finngen_window.tsv (every FinnGen variant in chr1:1.0-1.8 Mb, for the locus plot), results/locus_genes.tsv,
results/coloc.json and results/study_records.json (sample sizes from the FinnGen and Pan-UKBB manifests and the cached
GWAS Catalog and Open Targets study records, and the Open Targets release).
"""
import gzip
import json

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from common import (API, DL, P12, PUBLIC, RES, W_IBD, W_PQTL, align, coloc_pp, load_finngen, load_gwascat, ot_credible_sets,
                    ot_locus, per_allele, wakefield_lbf, write_json)

RES.mkdir(exist_ok=True)
fg = load_finngen()
fg["lbf"] = wakefield_lbf(fg.beta, fg.sebeta, W_IBD)
vid_idx = {v: i for i, v in enumerate(fg.vid)}
fg["vid_flip"] = "1_" + fg.pos.astype(str) + "_" + fg.alt + "_" + fg.ref
flip_idx = {v: i for i, v in enumerate(fg.vid_flip)}
out = {}

# ---------------------------------------------------------------- (a) credible-set colocalisation
rows = []
cs_all = pd.concat([ot_credible_sets("VWA1"), ot_credible_sets("MXRA8")], ignore_index=True)
cis = cs_all[(~cs_all.is_trans) & cs_all.lead.str.startswith("1_")].copy()
for c in cis.itertuples():
    lead_pos = int(c.lead.split("_")[1])
    loc = ot_locus(c.gene, c.studyLocusId)
    win = (fg.pos >= lead_pos - 500000) & (fg.pos <= lead_pos + 500000)
    idx = np.where(win)[0]
    l1 = np.full(len(fg), -np.inf)
    bq = np.full(len(fg), np.nan)
    matched = 0
    for v in loc.itertuples():
        if v.vid in vid_idx:
            i, s = vid_idx[v.vid], 1.0
        elif v.vid in flip_idx:
            i, s = flip_idx[v.vid], -1.0
        else:
            continue
        if not win.iloc[i]:
            continue
        l1[i] = v.logBF
        bq[i] = s * v.pbeta
        matched += 1
    # Open Targets effects are per standard deviation of the genotype; lead_beta and top_pqtl_beta are per allele
    lead_b, lead_eaf = per_allele(c.beta, c.gene, c.lead)
    rec = dict(gene=c.gene, studyLocusId=c.studyLocusId, lead=c.lead, lead_rsid=c.rsid, cs_index=c.cs_index,
               lead_p=c.p, lead_beta_sd=c.beta, lead_eaf=lead_eaf, lead_beta=lead_b, n_cs_variants=len(loc),
               n_matched=matched, n_window=len(idx))
    if matched == 0:
        rec.update(status="no credible-set variant in FinnGen")
        rows.append(rec)
        continue
    pp = coloc_pp(l1[idx], fg.lbf.values[idx])
    l1z = np.where(np.isfinite(l1[idx]), l1[idx], 0.0)
    pp0 = coloc_pp(l1z, fg.lbf.values[idx])
    snp = np.where(np.isfinite(l1[idx]), l1[idx] + fg.lbf.values[idx], -np.inf)
    j = idx[int(np.argmax(snp))]
    top_b, _ = per_allele(bq[j], c.gene, fg.vid[j])
    rec.update(status="ok", PP3=pp[3], PP4=pp[4], PP4_lbf0_outside=pp0[4], top=fg.vid[j], top_rsid=fg.rsids[j],
               top_fg_beta=fg.beta[j], top_fg_se=fg.sebeta[j], top_fg_p=fg.pval[j], top_pqtl_beta_sd=bq[j],
               top_pqtl_beta=top_b, wald=fg.beta[j] / top_b, wald_se=fg.sebeta[j] / abs(top_b))
    rows.append(rec)
cs = pd.DataFrame(rows).sort_values(["gene", "lead_p"]).reset_index(drop=True)
cs.to_csv(RES / "coloc_credible_sets.tsv", sep="\t", index=False, float_format="%.10g")
cv = pd.concat([ot_locus(c.gene, c.studyLocusId).assign(gene=c.gene, studyLocusId=c.studyLocusId, lead=c.lead)
                for c in cis.itertuples()], ignore_index=True)
cv["pos"] = cv.vid.str.split("_").str[1].astype(int)
cv.sort_values(["gene", "lead", "pos", "vid"]).to_csv(RES / "credible_set_variants.tsv", sep="\t", index=False,
                                                     float_format="%.6g")
ok = cs[cs.status == "ok"]
v_col = ok[ok.gene == "VWA1"].sort_values("PP4").iloc[-1]
m_col = ok[ok.gene == "MXRA8"].sort_values("PP4").iloc[-1]
vw = cs[cs.gene == "VWA1"].reset_index(drop=True)
out["cs"] = {
    "n_vwa1_cis_sets": int(len(vw)), "n_mxra8_cis_sets": int((cs.gene == "MXRA8").sum()),
    "n_vwa1_sets_all": int((cs_all.gene == "VWA1").sum()),
    "vwa1_sets_by_p": [dict(lead=r.lead, rsid=r.lead_rsid, p=r.lead_p, beta=r.lead_beta, cs_index=r.cs_index)
                       for r in vw.itertuples()],
    "vwa1_coloc": dict(lead=v_col.lead, rsid=v_col.lead_rsid, cs_index=int(v_col.cs_index), lead_p=v_col.lead_p,
                       lead_beta=v_col.lead_beta, PP4=v_col.PP4, PP3=v_col.PP3, PP4_lbf0=v_col.PP4_lbf0_outside,
                       top=v_col.top, top_rsid=v_col.top_rsid, fg_beta=v_col.top_fg_beta, fg_se=v_col.top_fg_se,
                       fg_p=v_col.top_fg_p, pqtl_beta=v_col.top_pqtl_beta, wald=v_col.wald, wald_se=v_col.wald_se,
                       n_cs_variants=int(v_col.n_cs_variants), n_matched=int(v_col.n_matched)),
    "mxra8_coloc": dict(lead=m_col.lead, rsid=m_col.lead_rsid, lead_p=m_col.lead_p, lead_beta=m_col.lead_beta,
                        PP4=m_col.PP4, PP3=m_col.PP3, PP4_lbf0=m_col.PP4_lbf0_outside, top=m_col.top,
                        top_rsid=m_col.top_rsid, fg_beta=m_col.top_fg_beta, fg_p=m_col.top_fg_p,
                        pqtl_beta=m_col.top_pqtl_beta, wald=m_col.wald, wald_se=m_col.wald_se,
                        n_cs_variants=int(m_col.n_cs_variants), n_matched=int(m_col.n_matched)),
    "vwa1_coloc_rank_by_p": int(vw.index[vw.lead == v_col.lead][0]) + 1,
}
print(cs[["gene", "lead", "lead_rsid", "lead_p", "lead_beta", "n_cs_variants", "n_matched", "status", "PP4",
          "PP4_lbf0_outside", "top_rsid", "wald"]].to_string())

# Open Targets' own colocalisation rows for the two sets against FinnGen R12 IBD (database values, for credit)
otc = {}
for g, slid in [("VWA1", v_col.studyLocusId), ("MXRA8", m_col.studyLocusId)]:
    d = json.loads((API / f"ot_coloc_{g}_{slid}.json").read_text())["data"]["credibleSet"]["colocalisation"]["rows"]
    hits = [r for r in d if r["otherStudyLocus"]["studyId"] == "FINNGEN_R12_K11_IBD_STRICT"]
    otc[g] = sorted([dict(method=r["colocalisationMethod"], h4=r["h4"], beta_ratio_sign=r["betaRatioSignAverage"])
                     for r in hits], key=lambda x: x["method"])
out["ot_coloc_rows_finngen_ibd"] = otc

# ---------------------------------------------------------------- (b) marginal colocalisation
reg = fg[(fg.pos >= 1000000) & (fg.pos <= 1800000)].copy()
reg[["pos", "ref", "alt", "rsids", "pval"]].sort_values(["pos", "ref", "alt"]).to_csv(
    RES / "finngen_window.tsv", sep="\t", index=False, float_format="%.6g")
marg = {}
zt = []
for g in ["VWA1", "MXRA8"]:
    q = align(load_gwascat(g), reg)
    m = reg.loc[q.index].join(q)
    l1 = wakefield_lbf(m.b, m.se, W_PQTL)
    l2 = wakefield_lbf(m.beta, m.sebeta, W_IBD)
    pp = coloc_pp(l1, l2)
    m = m.assign(z_pqtl=m.b / m.se, z_ibd=m.beta / m.sebeta)
    lead = m.loc[m.z_pqtl.abs().idxmax()]
    s = m[m.z_pqtl.abs() > 5]
    rho = spearmanr(s.z_pqtl, s.z_ibd).statistic
    marg[g] = dict(n_shared=int(len(m)), PP=[float(x) for x in pp], PP3=pp[3], PP4=pp[4], lead_rsid=lead.rsids,
                   lead_pos=int(lead.pos), lead_z=lead.z_pqtl, ibd_z_at_lead=lead.z_ibd, ibd_p_at_lead=lead.pval,
                   n_z5=int(len(s)), spearman_z5=rho, max_abs_ibd_z_z5=float(s.z_ibd.abs().max()))
    zt.append(m[["pos", "ref", "alt", "rsids", "b", "se", "z_pqtl", "beta", "sebeta", "z_ibd", "pval"]]
              .assign(protein=g))
out["marginal"] = marg
pd.concat(zt).sort_values(["protein", "pos", "ref", "alt"]).to_csv(RES / "coloc_window_z.tsv", sep="\t", index=False,
                                                                  float_format="%.6g")
print(json.dumps(marg, indent=1, default=float))

# ---------------------------------------------------------------- (d) the FinnGen IBD lead in the window
top = reg.sort_values("pval").iloc[0]
memb = {}
for g, slid in [("VWA1", v_col.studyLocusId), ("MXRA8", m_col.studyLocusId)]:
    loc = ot_locus(g, slid)
    hit = loc[loc.vid.isin([top.vid, top.vid_flip])]
    memb[g] = dict(in_locus=bool(len(hit)), pip=float(hit.pip.iloc[0]) if len(hit) else None,
                   in95=bool(hit.in95.iloc[0]) if len(hit) else False,
                   in99=bool(hit.in99.iloc[0]) if len(hit) else False,
                   n_in95=int(loc.in95.sum()), n_rows=int(len(loc)))
ld = {}
for a, b in [("rs61766198", "rs9730511"), ("rs61766198", "rs112301494"), ("rs112301494", "rs9730511")]:
    r = json.loads((API / f"ensembl_ld_{a}_{b}.json").read_text())
    ld[f"{a}_{b}"] = float(r[0]["r2"])
if top.rsids != "rs61766198" or m_col.top_rsid != "rs9730511" or v_col.top_rsid != "rs112301494":
    raise RuntimeError("variant identities differ from those whose LD was fetched; update 00_fetch_api.py")
out["finngen_lead"] = dict(rsid=top.rsids, pos=int(top.pos), vid=top.vid, beta=top.beta, p=top.pval,
                           membership=memb, ld_r2_eur=ld)
out["finngen_window_n"] = int(len(fg))
print(json.dumps(out["finngen_lead"], indent=1, default=float))

# genes for the locus map (GENCODE v44 protein-coding genes overlapping chr1:1.15-1.50 Mb)
gtf = PUBLIC / "raw" / "gencode_v44_annotation.gtf.gz"
g = pd.read_csv(gtf, sep="\t", comment="#", header=None, usecols=[0, 2, 3, 4, 6, 8],
                names=["chr", "feat", "start", "end", "strand", "attr"], dtype={0: str}, nrows=200000)
g = g[(g.chr == "chr1") & (g.feat == "gene") & g.attr.str.contains('gene_type "protein_coding"')]
g["gene"] = g.attr.str.extract(r'gene_name "([^"]+)"', expand=False)
g = g[(g.end >= 1150000) & (g.start <= 1500000)][["gene", "start", "end", "strand"]].sort_values("start")
g.to_csv(RES / "locus_genes.tsv", sep="\t", index=False)
out["p12_prior"] = P12
write_json(out, RES / "coloc.json")

# (e) sample sizes and release labels of the inputs, from the downloaded manifests and cached study records, so that
# numbers.json can be rebuilt from results/ alone
man = pd.read_csv(DL / "finngen" / "finngen_R12_manifest.tsv", sep="\t").set_index("phenocode")
with gzip.open(DL / "panukbb" / "phenotype_manifest.tsv.bgz", "rt") as f:
    pm = pd.read_csv(f, sep="\t", dtype=str)
row = pm[(pm.trait_type == "phecode") & (pm.phenocode == "555")]
if len(row) != 1:
    raise RuntimeError(f"Pan-UKBB manifest has {len(row)} rows for phecode 555")
row = row.iloc[0]
meta = json.loads((API / "ot_meta.json").read_text())["data"]["meta"]["dataVersion"]
rec = dict(finngen_ibd_cases=int(man.loc["K11_IBD_STRICT", "num_cases"]),
           finngen_ibd_controls=int(man.loc["K11_IBD_STRICT", "num_controls"]),
           panukbb_555_cases_eur=int(row.n_cases_EUR), panukbb_555_controls_eur=int(row.n_controls_EUR),
           panukbb_555_description=row.description,
           gwascat_sample={g: json.loads((API / f"gwascat_study_{g}.json").read_text())["initial_sample_size"]
                           for g in ["GCST90471061", "GCST90558090", "GCST90292538", "GCST90019464", "GCST90089386"]},
           ukbppp_vwa1_n_ot=json.loads((API / "ot_study_VWA1.json").read_text())["data"]["study"]["nSamples"],
           ot_release=f"{meta['year']}.{meta['month']}")
write_json(rec, RES / "study_records.json")
print("01_coloc.py done")
