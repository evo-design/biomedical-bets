"""Step 2. Does the VTN or COL6A1 variant change the protein, or only the SomaScan reading of it?

Input: Suhre et al. 2025 ST9, in which the strongest deCODE SomaScan cis-pQTLs (Icelandic plasma) were looked up in
plasma mass spectrometry (Tarkin cohort, about 1,257 people). Mass spectrometry counts peptides of the protein, so a
variant that changes the amount of protein should move both platforms in the same direction; a variant that changes
only how the SomaScan reagent binds moves SomaScan alone.

Also a second plasma source for the genetic share: the deCODE plasma partial correlation, sqrt(variance explained)
with the sign of the deCODE beta aligned to the Puerta allele, replaces the WashU plasma value.
"""
import numpy as np
import pandas as pd

from common import COHORTS, RES, suhre_st9, write_tsv

d = suhre_st9()
print("ST9 rows", len(d))
# n_big_st9: cis-pQTLs explaining at least half of their protein's variance before the same-SNP and allele filters
write_tsv(pd.DataFrame([dict(n_st9=len(d), n_big_st9=int((d["variance expl (var.)"] >= 0.5).sum()))]), "st9_count.tsv")
x = d[(d["Proxy.R2"] == "same SNP") & d["Tarkin.PROTanno.BETA"].notna()].copy()


def align(r):
    if r["Tarkin.Eff"] == r["Amin"]:
        return r["Tarkin.PROTanno.BETA"]
    if r["Tarkin.Eff"] == r["Amaj"]:
        return -r["Tarkin.PROTanno.BETA"]
    return np.nan


x["ms_beta"] = x.apply(align, axis=1)           # mass spectrometry effect per copy of the deCODE minor allele
x = x[x.ms_beta.notna()].copy()
x["ratio"] = x.BETA.abs() / x.ms_beta.abs()
x["same_sign"] = np.sign(x.BETA) == np.sign(x.ms_beta)
x["ms_replicated"] = (x["Tarkin.PROTanno.P"] < 0.05) & x.same_sign
q = x.ratio.quantile([0.05, 0.5, 0.95])
print(f"calibration rows (same SNP, alleles aligned, MS protein beta present): {len(x)}; ratio quantiles {q.round(2).to_dict()}")
out = x[["Rank", "SeqId", "gene", "variant", "Amin", "Amaj", "MAF (%)", "BETA", "variance expl (var.)", "Tarkin.Eff",
         "ms_beta", "Tarkin.PROTanno.SE", "Tarkin.PROTanno.P", "ratio", "same_sign", "ms_replicated", "Tarkin.PepScore",
         "mostSevereConsequence"]].sort_values("Rank")
write_tsv(out, "ms_vs_somascan.tsv")

rows = []
for g in ["VTN", "COL6A1"]:
    r = x[x.gene == g]
    if len(r) != 1:
        raise ValueError(f"{g}: expected one ST9 row, found {len(r)}")
    r = r.iloc[0]
    rows.append(dict(gene=g, variant=r.variant, allele=r.Amin, soma_beta=r.BETA, var_expl=r["variance expl (var.)"],
                     ms_beta=r.ms_beta, ms_se=r["Tarkin.PROTanno.SE"], ms_p=r["Tarkin.PROTanno.P"], ratio=r.ratio,
                     ratio_pct=100 * (x.ratio < r.ratio).mean(), consequence=r.mostSevereConsequence,
                     pepscore=r["Tarkin.PepScore"], ms_n=r["Tarkin.PROTanno.N"],
                     # peptide-level meta-analysis in the same table, aligned to the same allele as ms_beta
                     pep_beta=np.sign(r.ms_beta * r["Tarkin.PROTanno.BETA"]) * pd.to_numeric(r["Tarkin.meta.beta"]),
                     pep_se=pd.to_numeric(r["Tarkin.meta.se"]), pep_p=pd.to_numeric(r["Tarkin.meta.pval"]),
                     pep_support=pd.to_numeric(r["Tarkin.PepScore.support"]), pep_n=pd.to_numeric(r["Tarkin.Kpep"])))
vc = pd.DataFrame(rows)
print(vc.round(4).to_string(index=False))
write_tsv(vc, "vtn_col6a1_ms.tsv")

big = x[x["variance expl (var.)"] >= 0.5].sort_values("Rank")
print("deCODE cis-pQTLs explaining >= 50% of variance:")
print(big[["Rank", "gene", "variant", "BETA", "variance expl (var.)", "ms_beta", "Tarkin.PROTanno.P", "ms_replicated",
           "mostSevereConsequence"]].to_string(index=False))
write_tsv(big[["Rank", "gene", "variant", "BETA", "variance expl (var.)", "ms_beta", "Tarkin.PROTanno.P", "ms_replicated",
               "mostSevereConsequence"]], "ms_big_cis.tsv")

# ---------------------------------------------------------------- genetic share with deCODE plasma
share = pd.read_csv(RES / "vtn_col6a1_share.tsv", sep="\t")
am = pd.read_csv(RES / "assays_matched.tsv", sep="\t", dtype={"SeqId": str})
rep = []
for g in ["VTN", "COL6A1"]:
    s = x[x.gene == g].iloc[0]
    a = am[am.gene == g].iloc[0]
    if a.RSID != s.variant:
        raise ValueError(f"{g}: Puerta lead {a.RSID} differs from deCODE lead {s.variant}")
    sign = np.sign(s.BETA) * (1 if a.A1 == s.Amin else -1 if a.A1 == s.Amaj else np.nan)
    r_pl = sign * np.sqrt(s["variance expl (var.)"])
    for c in COHORTS:
        o = share[(share.gene == g) & (share.cohort == c)].iloc[0]
        rg = o.r_csf * r_pl
        rep.append(dict(gene=g, cohort=c, r_obs=o.r_obs, r_csf=o.r_csf, r_plasma_decode=r_pl, r_g=rg, share=rg / o.r_obs))
rep = pd.DataFrame(rep)
print(rep.round(4).to_string(index=False))
write_tsv(rep, "vtn_col6a1_share_decode.tsv")
