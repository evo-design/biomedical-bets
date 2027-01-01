"""Step 07 (Figure 3). The three phosphofructokinase-1 isoforms in the HAP1 genetic interaction map (Billmann et al.
2026) and in the K562 drug screens of To et al. 2019 (both from BioGRID ORCS 2.0.19).

HAP1 map: 222 query-knockout lines, each screened genome-wide. SCORE.1 is the quantitative genetic interaction score
(qGI), SCORE.2 its FDR and SCORE.3 the log2 fold change of the gene's guides in that background. A negative call is
qGI < -0.3 and FDR < 0.1 (the source authors' threshold). Queries are classed by MitoCarta3.0 membership of the query
gene's Entrez ID (read from the screen's condition name): the ten OXPHOS-related queries, 22 other mitochondrial
queries and 190 non-mitochondrial queries, as in step 01. Library genes are the ENTREZ_GENE rows of the screen files,
as in step 01 (17,687 per query; see common.py on TAFAZZIN).

For PFKP, PFKL and PFKM (and GOT1 and PGP for context) this step computes
- qGI, FDR and rank among all scored library genes in the two complex I queries (NDUFA2, FOXRED1);
- each gene's distribution over the 190 non-mitochondrial queries (5th percentile, minimum, negative-call count);
- negative calls in the ten OXPHOS-related queries, with a one-sided Fisher test against the non-mitochondrial ones;
- knockout cost: median log2 fold change relative to the median gene over the non-mitochondrial queries;
- dZ scores in five K562 inhibitor screens of To et al. 2019 and their percentile among genes.

Outputs (results/): pfk_hap1.json; pfk_hap1_by_query.tsv (qGI and FDR of the five genes in every query);
pfk_hap1_ci_qgi.tsv (qGI of every library gene in the two complex I queries).
"""
import numpy as np
import pandas as pd
from scipy.stats import hypergeom

from common import CIQ, CVQ, OXQ, OXQ_CLASS, RES, billmann_queries, dump, mitocarta, orcs_screen
from common import PFK_GENES as GENES
from common import TO2019_OXPHOS as TO2019

CUT_QGI, CUT_FDR = 0.3, 0.1

# ------------------------------------------------------------------ load the 222 query screens
Q = billmann_queries()
qg, qf, ql, syms = {}, {}, {}, {}
for _, r in Q.iterrows():
    d = orcs_screen(r.SCREEN_ID)
    qg[r.qsym], qf[r.qsym], ql[r.qsym] = d["SCORE.1"], d["SCORE.2"], d["SCORE.3"]
    for e_, s_ in d.OFFICIAL_SYMBOL.items():
        syms.setdefault(e_, s_)
QG, QF, QL = pd.DataFrame(qg), pd.DataFrame(qf), pd.DataFrame(ql)
print("queries", QG.shape[1], "library genes", QG.shape[0])
qent = dict(zip(Q.qsym, Q.qent))
for q in OXQ:
    if q not in QG.columns:
        raise RuntimeError(f"OXPHOS-related query {q} missing")
for g, e in GENES.items():
    if e not in QG.index:
        raise RuntimeError(f"{g} ({e}) not in the HAP1 screens")
    if syms[e] != g:
        raise RuntimeError(f"Entrez {e} is {syms[e]} in the screens, expected {g}")
if qent.get("TAFAZZIN") != 6901:
    raise RuntimeError("TAFAZZIN query not mapped to Entrez 6901")

mc = mitocarta()
mito_ent = set(mc.entrez.dropna().astype(int))
mito_q = sorted(q for q in QG.columns if qent[q] in mito_ent)
null_q = sorted(q for q in QG.columns if q not in mito_q)
other_mito_q = sorted(set(mito_q) - set(OXQ))
if not set(OXQ) <= set(mito_q):
    raise RuntimeError("an OXPHOS-related query is not in MitoCarta3.0")
if "TAFAZZIN" not in mito_q:
    raise RuntimeError("TAFAZZIN query not classed as mitochondrial")
print("mito", len(mito_q), "OXPHOS", len(OXQ), "other mito", len(other_mito_q), "non-mito", len(null_q))

NEG = (QG < -CUT_QGI) & (QF < CUT_FDR)
D = QL - QL.median(axis=0)          # fitness of each gene's knockout in each background, relative to the median gene


def onesided_p(k1, n1, k0, n0):
    """One-sided Fisher (hypergeometric) p for k1/n1 calls in the test set against k0/n0 in the reference set."""
    return float(hypergeom.sf(k1 - 1, n1 + n0, k1 + k0, n1))


out = {"n_queries": int(QG.shape[1]), "n_mito_queries": len(mito_q), "n_oxphos_queries": len(OXQ),
       "n_other_mito_queries": len(other_mito_q), "n_nonmito_queries": len(null_q),
       "n_library_genes": int(QG.shape[0]), "cut_qgi": CUT_QGI, "cut_fdr": CUT_FDR}
for q in CIQ + CVQ:
    out[f"n_scored_{q}"] = int(QG[q].notna().sum())

# ------------------------------------------------------------------ per gene
for g, e in GENES.items():
    r = {}
    for q in OXQ:
        col = QG[q].dropna()
        r[f"qgi_{q}"] = float(QG.at[e, q])
        r[f"fdr_{q}"] = float(QF.at[e, q])
        r[f"call_{q}"] = bool(NEG.at[e, q])
        r[f"rank_{q}"] = int((col < QG.at[e, q]).sum() + 1)
        r[f"n_{q}"] = int(len(col))
    nm = QG.loc[e, null_q].dropna()
    r["nonmito_n"] = int(len(nm))
    r["nonmito_p5"] = float(nm.quantile(0.05))
    r["nonmito_min"] = float(nm.min())
    r["nonmito_min_query"] = str(nm.idxmin())
    r["nonmito_median"] = float(nm.median())
    r["nonmito_k_neg"] = int(NEG.loc[e, null_q].sum())
    r["ci_below_nonmito_min"] = bool(all(QG.at[e, q] < nm.min() for q in CIQ))
    r["ci_below_nonmito_p5"] = bool(all(QG.at[e, q] < nm.quantile(0.05) for q in CIQ))
    r["oxphos_k_neg"] = int(NEG.loc[e, OXQ].sum())
    r["oxphos_called"] = [q for q in OXQ if bool(NEG.at[e, q])]
    r["oxphos_p_onesided"] = onesided_p(r["oxphos_k_neg"], len(OXQ), r["nonmito_k_neg"], len(null_q))
    r["other_mito_k_neg"] = int(NEG.loc[e, other_mito_q].sum())
    r["other_mito_called"] = [q for q in other_mito_q if bool(NEG.at[e, q])]
    r["d_baseline_median_nonmito"] = float(D.loc[e, null_q].median())
    r["d_baseline_pct_among_genes"] = float((D[null_q].median(axis=1) < r["d_baseline_median_nonmito"]).mean())
    r["d_ci"] = {q: float(D.at[e, q]) for q in CIQ}
    out[g] = r
    print(g, {k: r[k] for k in ("qgi_NDUFA2", "qgi_FOXRED1", "rank_NDUFA2", "rank_FOXRED1", "nonmito_p5",
                                "nonmito_min", "oxphos_k_neg", "nonmito_k_neg", "d_baseline_median_nonmito")})

# genes ranked above PFKP in each complex I query, and genes in the top 6 of both
top = {}
for q in CIQ:
    col = QG[q].dropna().sort_values()
    top[q] = [syms[int(x)] for x in col.index[:10]]
both6 = sorted(set(QG[CIQ[0]].dropna().sort_values().index[:6]) & set(QG[CIQ[1]].dropna().sort_values().index[:6]))
out["top10_by_query"] = top
out["top6_in_both_ci"] = sorted(syms[int(x)] for x in both6)
# how often does any gene's complex I values fall below its own non-mitochondrial minimum? (all scored genes)
nmmin = QG[null_q].min(axis=1)
below = (QG[CIQ[0]] < nmmin) & (QG[CIQ[1]] < nmmin) & NEG[CIQ[0]] & NEG[CIQ[1]]
out["n_genes_ci_both_called_and_below_own_nonmito_min"] = int(below.sum())
out["genes_ci_both_called_and_below_own_nonmito_min"] = sorted(syms[int(x)] for x in below.index[below])
print("top10", top)
print("both CI called and below own non-mito minimum:", out["n_genes_ci_both_called_and_below_own_nonmito_min"],
      out["genes_ci_both_called_and_below_own_nonmito_min"][:30])

# per-query table of the five genes; complex I qGI for all genes
rows = []
for g, e in GENES.items():
    for q in QG.columns:
        cls = "oxphos" if q in OXQ else ("other_mito" if q in mito_q else "nonmito")
        rows.append({"gene": g, "query": q, "query_entrez": qent[q], "class": cls, "lesion": OXQ_CLASS.get(q, ""),
                     "qGI": QG.at[e, q], "FDR": QF.at[e, q], "neg_call": bool(NEG.at[e, q])})
pd.DataFrame(rows).sort_values(["gene", "class", "query"]).to_csv(RES / "pfk_hap1_by_query.tsv", sep="\t",
                                                                  index=False, float_format="%.6g")
ci = QG[CIQ].dropna(how="all").copy()
ci.insert(0, "symbol", [syms[int(x)] for x in ci.index])
ci.index.name = "entrez"
ci.sort_index().to_csv(RES / "pfk_hap1_ci_qgi.tsv", sep="\t", float_format="%.4g")

# ------------------------------------------------------------------ K562 drug screens of To et al. 2019
k562 = {}
for sid, drug in TO2019.items():
    d = orcs_screen(sid)
    s = d["SCORE.1"].dropna()
    k562[drug] = {"screen": sid, "n_genes": int(len(s))}
    for g in ("PFKP", "PFKL", "PFKM"):
        e = GENES[g]
        k562[drug][g] = {"dZ": float(s.at[e]), "pct": float((s < s.at[e]).mean())} if e in s.index else None
out["k562_to2019"] = k562
print("K562", {k: {g: (v[g]["dZ"] if v[g] else None) for g in ("PFKP", "PFKL", "PFKM")} for k, v in k562.items()})
dump(out, "pfk_hap1.json")
print("done")
