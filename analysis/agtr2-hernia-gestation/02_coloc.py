#!/usr/bin/env python3
"""Approximate Bayes factor colocalization (Wakefield ABF with the single-causal-variant model of coloc.abf;
Giambartolomei et al. 2014) between GTEx v8 eQTLs (eQTL Catalogue full summary statistics, uterus and adrenal gland)
and FinnGen R12 endpoints in the window chrX:115.9-116.2 Mb (GRCh38). Priors p1 = p2 = 1e-4, p12 = 1e-5 (coloc
defaults). Prior effect-size variance W = 0.15^2 for eQTLs (normalized expression) and 0.2^2 for case-control log odds
ratios. Variants are matched on position and alleles.
Controls: eQTLs of the other genes measured in the window against the same endpoints (low PP.H4 expected if the signal
is specific to AGTR2), and uterus against adrenal AGTR2 eQTLs (high PP.H4 expected: one signal in two tissues). The
hernia-against-prolonged-pregnancy pair is descriptive, because the two FinnGen analyses share control individuals.
Output: results/coloc_abf.tsv."""
import numpy as np
import pandas as pd
from scipy.special import logsumexp

from common import AGTR2, COLOC_TRAITS, DL, EQ_COLS, EQ_STUDIES, GENE_SYMBOL, RES, WIN

W_EQ, W_CC = 0.15 ** 2, 0.2 ** 2

eq = {}
for t, q in EQ_STUDIES.items():
    d = pd.read_csv(DL / "gtex" / f"eqcat_{q}_region.tsv", sep="\t", header=None, names=EQ_COLS)
    eq[t] = d[(d.position >= WIN[0]) & (d.position <= WIN[1])]
fg = {}
for ph in COLOC_TRAITS:
    d = pd.read_csv(DL / "finngen" / f"{ph}.region.tsv", sep="\t").rename(
        columns={"#chrom": "chrom", "pos": "position", "sebeta": "se", "pval": "pvalue"})
    fg[ph] = d[(d.position >= WIN[0]) & (d.position <= WIN[1])][["position", "ref", "alt", "beta", "se", "pvalue"]]


def labf(beta, se, w):
    v = se ** 2
    r = w / (w + v)
    z = beta / se
    return 0.5 * (np.log(1 - r) + r * z ** 2)


def coloc(l1, l2, p1=1e-4, p2=1e-4, p12=1e-5):
    s1, s2, s12 = logsumexp(l1), logsumexp(l2), logsumexp(l1 + l2)
    h3 = (np.log(p1) + np.log(p2) + s1 + s2 + np.log1p(-np.exp(s12 - (s1 + s2)))) if s12 < s1 + s2 else -np.inf
    lh = np.array([0.0, np.log(p1) + s1, np.log(p2) + s2, h3, np.log(p12) + s12])
    return np.exp(lh - logsumexp(lh))


rows = []


def run(kind, name1, d1, w1, name2, d2, w2):
    m = d1.merge(d2, on=["position", "ref", "alt"], suffixes=("_1", "_2"))
    m = m.dropna(subset=["beta_1", "se_1", "beta_2", "se_2"])
    m = m[(m.se_1 > 0) & (m.se_2 > 0)]
    if len(m) < 50:
        print(f"WARNING: only {len(m)} shared variants for {name1} x {name2}")
    l1, l2 = labf(m.beta_1.values, m.se_1.values, w1), labf(m.beta_2.values, m.se_2.values, w2)
    pp = coloc(l1, l2)
    snp = np.exp((l1 + l2) - logsumexp(l1 + l2))
    top = m.iloc[int(np.argmax(snp))]
    rows.append({"kind": kind, "trait1": name1, "trait2": name2, "n_snps": len(m), "PP_H0": pp[0], "PP_H1": pp[1],
                 "PP_H2": pp[2], "PP_H3": pp[3], "PP_H4": pp[4], "top_shared_pos": int(top.position),
                 "top_shared_alleles": f"{top.ref}>{top.alt}", "top_snp_pp": float(snp.max()),
                 "sign_product_top": int(np.sign(top.beta_1) * np.sign(top.beta_2))})


for tis, e in eq.items():
    for gid, d in sorted(e.groupby("gene_id"), key=lambda kv: kv[0]):
        d = d.drop_duplicates(["position", "ref", "alt"])[["position", "ref", "alt", "beta", "se"]]
        kind = "AGTR2 eQTL" if gid == AGTR2 else "other gene eQTL"
        for ph in COLOC_TRAITS:
            run(kind, f"{tis}:{GENE_SYMBOL.get(gid, gid)}", d, W_EQ, ph, fg[ph][["position", "ref", "alt", "beta", "se"]], W_CC)
u = eq["uterus"][eq["uterus"].gene_id == AGTR2].drop_duplicates(["position", "ref", "alt"])
a = eq["adrenal"][eq["adrenal"].gene_id == AGTR2].drop_duplicates(["position", "ref", "alt"])
run("positive control", "uterus:AGTR2", u[["position", "ref", "alt", "beta", "se"]], W_EQ,
    "adrenal:AGTR2", a[["position", "ref", "alt", "beta", "se"]], W_EQ)
run("trait pair", "K11_HERING", fg["K11_HERING"][["position", "ref", "alt", "beta", "se"]], W_CC,
    "O15_PREG_PROLONGED", fg["O15_PREG_PROLONGED"][["position", "ref", "alt", "beta", "se"]], W_CC)
res = pd.DataFrame(rows).sort_values(["kind", "trait1", "trait2"]).reset_index(drop=True)
res.to_csv(RES / "coloc_abf.tsv", sep="\t", index=False, float_format="%.6g")
pd.set_option("display.width", 200)
print(res[["kind", "trait1", "trait2", "n_snps", "PP_H3", "PP_H4", "top_shared_pos", "sign_product_top"]].to_string())
