"""Colocalization of TGFA expression QTLs (eQTL Catalogue release 8) with FinnGen R12 osteoarthritis GWAS.

Inputs: eQTL Catalogue cis summary statistics for TGFA (+-250 kb around rs3771501) from 126 bulk datasets, and
FinnGen R12 summary statistics for the same region (hip, knee, and any arthrosis). Both give betas for the ALT allele
on GRCh38; variants are matched on chr:pos:ref:alt (allele-swapped matches have the GWAS beta negated).
Method: single-causal-variant approximate Bayes factor colocalization (Wakefield ABF; coloc defaults p1 = p2 = 1e-4,
p12 = 1e-5; prior SD 0.15 for normalized expression and 0.2 for case-control log odds ratios). Direction = sign of
(QTL beta x GWAS beta) at the variant with the highest shared posterior; -1 means the TGFA-raising allele lowers
disease risk. Lead-variant effects (rs3771501 and others) are recorded for every dataset.
Outputs: results/coloc.tsv (one row per QTL trait), results/leads.tsv, results/coloc_sanity.json, and the Figure 2A
inputs results/fig2_locus.tsv (P values of the three locus tracks) and results/tgfa_gene.json (the TGFA gene span).
"""
import json

import numpy as np
import pandas as pd

from common import BRAIN_RE, FINNGEN, IN, LEADS, RES, TGFA, log


def labf(beta, se, W):
    V = se ** 2
    z2 = (beta / se) ** 2
    r = W ** 2 / (W ** 2 + V)
    return 0.5 * (np.log(1 - r) + r * z2)


def logsum(x):
    m = np.max(x)
    return m + np.log(np.sum(np.exp(x - m)))


def logdiff(a, b):
    m = max(a, b)
    return m + np.log(np.exp(a - m) - np.exp(b - m))


def coloc(l1, l2, p1=1e-4, p2=1e-4, p12=1e-5):
    ls1, ls2, ls12 = logsum(l1), logsum(l2), logsum(l1 + l2)
    lh = np.array([0.0, np.log(p1) + ls1, np.log(p2) + ls2,
                   np.log(p1) + np.log(p2) + logdiff(ls1 + ls2, ls12), np.log(p12) + ls12])
    pp = np.exp(lh - logsum(lh))
    snp_pp4 = np.exp((l1 + l2) - ls12)
    return pp, snp_pp4


def load_gwas(ph):
    g = pd.read_csv(IN / "finngen" / f"finngen_R12_{ph}_TGFA.tsv.gz", sep="\t")
    g = g.rename(columns={"#chrom": "chrom"})
    g["key"] = g.chrom.astype(str) + ":" + g.pos.astype(str) + ":" + g.ref + ":" + g.alt
    g["key_sw"] = g.chrom.astype(str) + ":" + g.pos.astype(str) + ":" + g.alt + ":" + g.ref
    return g


q = pd.read_csv(IN / "eqtlcat" / "eqtlcat_TGFA.tsv.gz", sep="\t", low_memory=False)
q = q[q.gene_id == TGFA].copy()
# locus tracks for Figure 2A (all TGFA rows, before the beta/se filter below) and the TGFA gene span
tracks = [("finngen_hip", load_gwas("M13_ARTHTROSIS_COX").rename(columns={"pos": "position", "pval": "pvalue"})),
          ("rosmap_brain", q[(q.study_label == "ROSMAP") & (q.quant_method == "ge")]),
          ("gtex_testis", q[(q.study_label == "GTEx_v10") & (q.sample_group == "testis") & (q.quant_method == "ge")])]
pd.concat([t[["position", "pvalue"]].assign(track=k) for k, t in tracks])[["track", "position", "pvalue"]].to_csv(
    RES / "fig2_locus.tsv", sep="\t", index=False)
gene_span = json.loads((IN / "ensembl" / "TGFA_lookup.json").read_text())
(RES / "tgfa_gene.json").write_text(json.dumps({k: gene_span[k] for k in ["id", "assembly_name", "seq_region_name",
                                                                          "start", "end", "strand"]}, indent=1))
q["key"] = q.chromosome.astype(str) + ":" + q.position.astype(str) + ":" + q.ref + ":" + q.alt
q = q.dropna(subset=["beta", "se"])
q = q[q.se > 0]
log("QTL rows", len(q), "datasets", q.dataset_id.nunique(), "traits", q.molecular_trait_id.nunique())
if q.dataset_id.nunique() == 0:
    raise SystemExit("no TGFA QTL rows")

gw = {ph: load_gwas(ph) for ph in FINNGEN}
sanity = {}
g1, g2 = gw["M13_ARTHTROSIS_COX"], gw["M13_ARTHROSIS_KNEE"]
m = g1.merge(g2[["key", "beta", "sebeta"]], on="key", suffixes=("_1", "_2"))
pp, _ = coloc(labf(m.beta_1.values, m.sebeta_1.values, 0.2), labf(m.beta_2.values, m.sebeta_2.values, 0.2))
sanity["hip_vs_knee"] = dict(nsnp=len(m), pp=[float(v) for v in pp])
for ph, g in gw.items():
    i = g.pval.idxmin()
    r = g[g.key == LEADS["rs3771501"]].iloc[0]
    sanity[ph] = dict(lead=g.rsids[i], lead_key=g.key[i], lead_p=float(g.pval[i]), lead_beta_alt=float(g.beta[i]),
                      rs3771501_beta_alt=float(r.beta), rs3771501_se=float(r.sebeta), rs3771501_p=float(r.pval),
                      nsnp=len(g))
log(json.dumps(sanity, indent=1))

rows, lead_rows = [], []
for (ds, mt), s in q.groupby(["dataset_id", "molecular_trait_id"]):
    s = s.drop_duplicates("key")
    meta = s.iloc[0]
    rec = dict(dataset_id=ds, study=meta.study_label, group=meta.sample_group, tissue=meta.tissue_label,
               qm=meta.quant_method, n=meta.sample_size, trait=mt, nsnp_qtl=len(s), qtl_min_p=s.pvalue.min(),
               qtl_lead=s.loc[s.pvalue.idxmin(), "rsid"], qtl_lead_key=s.loc[s.pvalue.idxmin(), "key"])
    for rs, key in LEADS.items():
        h = s[s.key == key]
        if len(h):
            lead_rows.append(dict(dataset_id=ds, study=meta.study_label, group=meta.sample_group,
                                  tissue=meta.tissue_label, qm=meta.quant_method, n=meta.sample_size, trait=mt,
                                  rsid=rs, key=key, beta_alt=h.beta.iloc[0], se=h.se.iloc[0], p=h.pvalue.iloc[0],
                                  maf=h.maf.iloc[0]))
    for ph, g in gw.items():
        mm = s.merge(g[["key", "beta", "sebeta", "pval", "rsids"]], on="key", suffixes=("_q", "_g"))
        sw = s.merge(g[["key_sw", "beta", "sebeta", "pval", "rsids"]], left_on="key", right_on="key_sw",
                     suffixes=("_q", "_g"))
        if len(sw):
            sw["beta_g"] = -sw["beta_g"]
            mm = pd.concat([mm, sw.drop(columns=["key_sw"])], ignore_index=True)
        if len(mm) < 50:
            log("WARNING few shared variants", ds, mt, ph, len(mm))
            continue
        lq = labf(mm.beta_q.values, mm.se.values, 0.15)
        lg = labf(mm.beta_g.values, mm.sebeta.values, 0.2)
        pp, sp = coloc(lq, lg)
        top = int(np.argmax(sp))
        gl = int(np.argmin(mm.pval.values))
        rec.update({f"{ph}_nsnp": len(mm), f"{ph}_PP4": pp[4], f"{ph}_PP3": pp[3],
                    f"{ph}_topsnp": mm.rsids.iloc[top], f"{ph}_topsnp_pp": sp[top],
                    f"{ph}_dir_top": np.sign(mm.beta_q.iloc[top] * mm.beta_g.iloc[top]),
                    f"{ph}_dir_gwaslead": np.sign(mm.beta_q.iloc[gl] * mm.beta_g.iloc[gl]),
                    f"{ph}_qtlp_at_gwaslead": mm.pvalue.iloc[gl]})
    rows.append(rec)

R = pd.DataFrame(rows)
R["brain"] = R.tissue.astype(str).str.contains(BRAIN_RE)
L = pd.DataFrame(lead_rows)
L["beta_risk"] = -L.beta_alt  # TGFA effect of the osteoarthritis risk (reference) allele
R.to_csv(RES / "coloc.tsv", sep="\t", index=False)
L.to_csv(RES / "leads.tsv", sep="\t", index=False)
(RES / "coloc_sanity.json").write_text(json.dumps(sanity, indent=1))
log("wrote", len(R), "QTL traits and", len(L), "lead rows")
