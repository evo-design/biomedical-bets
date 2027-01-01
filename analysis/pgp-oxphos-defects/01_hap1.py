"""Step 01. PGP in the HAP1 genetic interaction map (Billmann et al. 2026; 222 query-knockout screens in BioGRID ORCS).

For each library gene and each query knockout, the screens give a quantitative genetic interaction score (qGI,
SCORE.1), its FDR (SCORE.2) and the log2 fold change of the gene's guides in the query background (SCORE.3). A
negative call is qGI < -0.3 and FDR < 0.1, the authors' threshold. The ten queries in genes of the respiratory chain,
ATP synthase, CoQ synthesis and mitochondrial DNA and RNA are compared with the 190 queries in genes outside
MitoCarta3.0 (the remaining 22 mitochondrial queries are set aside).

Outputs (results/): hap1.json, hap1_queries.tsv (per query: PGP, GOT1 and PFKP scores), hap1_gene_stats.tsv
(per gene: OXPHOS and non-mitochondrial call counts, Fisher p, baseline fitness).
"""
import numpy as np
import pandas as pd
from scipy.stats import hypergeom, mannwhitneyu

from common import GENES, OXQ, OXQ_CLASS, RES, billmann_queries, dump, mitocarta, mitopathways, orcs_screen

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
print("queries", QG.shape[1], "genes", QG.shape[0])
qent = dict(zip(Q.qsym, Q.qent))

mc = mitocarta()
mito_ent = set(mc.entrez.dropna().astype(int))
for q in OXQ:
    if q not in QG.columns:
        raise RuntimeError(f"OXPHOS query {q} missing")
mito_q = sorted(q for q in QG.columns if qent[q] in mito_ent)
null_q = sorted(q for q in QG.columns if q not in mito_q)
other_mito_q = sorted(set(mito_q) - set(OXQ))
if not set(OXQ) <= set(mito_q):
    raise RuntimeError("an OXPHOS query is not in MitoCarta3.0")
print("mito", len(mito_q), "OXPHOS", len(OXQ), "other mito", len(other_mito_q), "non-mito", len(null_q))

# rule-based alternative set: queries in MitoCarta pathways OXPHOS, Coenzyme_Q_metabolism or Mitochondrial_central_dogma
pw = mitopathways()
rule_syms = set(pw["OXPHOS"]) | set(pw["Coenzyme_Q_metabolism"]) | set(pw["Mitochondrial_central_dogma"])
ent2mc = dict(zip(mc.entrez.dropna().astype(int), mc.symbol[mc.entrez.notna()]))
RULEQ = sorted(q for q in mito_q if ent2mc.get(qent[q]) in rule_syms)

NEG = (QG < -CUT_QGI) & (QF < CUT_FDR)
POS = (QG > CUT_QGI) & (QF < CUT_FDR)
D = QL - QL.median(axis=0)          # fitness of the gene's knockout in each background, relative to the median gene


def onesided_p(k1, n1, k0, n0):
    """One-sided Fisher (hypergeometric) p for k1/n1 calls in the test set against k0/n0 in the reference set."""
    return float(hypergeom.sf(k1 - 1, n1 + n0, k1 + k0, n1))


def gene_calls(e, test_q, ref_q):
    g = QG.loc[e]
    k1, n1 = int(NEG.loc[e, test_q].sum()), int(g[test_q].notna().sum())
    k0, n0 = int(NEG.loc[e, ref_q].sum()), int(g[ref_q].notna().sum())
    return {"k_test": k1, "n_test": n1, "k_ref": k0, "n_ref": n0, "p_onesided": onesided_p(k1, n1, k0, n0),
            "called": [q for q in test_q if bool(NEG.at[e, q])]}


out = {"n_queries": int(QG.shape[1]), "n_mito_queries": len(mito_q), "n_oxphos_queries": len(OXQ),
       "n_other_mito_queries": len(other_mito_q), "n_nonmito_queries": len(null_q), "n_library_genes": int(QG.shape[0]),
       "other_mito_queries": other_mito_q, "rule_queries": RULEQ, "cut_qgi": CUT_QGI, "cut_fdr": CUT_FDR}

rows = []
for g, e in GENES.items():
    if e not in QG.index:
        continue
    r = gene_calls(e, OXQ, null_q)
    r["qgi_oxphos"] = {q: round(float(QG.at[e, q]), 3) for q in OXQ}
    r["fdr_oxphos"] = {q: float(QF.at[e, q]) for q in OXQ}
    r["d_oxphos"] = {q: round(float(D.at[e, q]), 3) for q in OXQ}
    r["d_called_min"] = round(float(min(D.at[e, q] for q in r["called"])), 3) if r["called"] else None
    r["d_called_max"] = round(float(max(D.at[e, q] for q in r["called"])), 3) if r["called"] else None
    r["d_baseline_median_nonmito"] = round(float(D.loc[e, null_q].median()), 3)
    r["neg_rate_nonmito"] = r["k_ref"] / r["n_ref"]
    r["pos_calls_nonmito"] = int(POS.loc[e, null_q].sum())
    scored = QG.loc[e].notna()
    r["any_call_rate_all"] = float((NEG.loc[e] | POS.loc[e])[scored].mean())
    r["n_scored_all"] = int(scored.sum())
    r["other_mito"] = gene_calls(e, other_mito_q, null_q)
    r["rule_set"] = gene_calls(e, RULEQ, null_q)
    out[g] = r
    for q in QG.columns:
        rows.append({"query": q, "query_entrez": qent[q],
                     "class": "oxphos" if q in OXQ else ("other_mito" if q in mito_q else "nonmito"),
                     "lesion": OXQ_CLASS.get(q, ""), "gene": g, "qGI": QG.at[e, q], "FDR": QF.at[e, q],
                     "LFC": QL.at[e, q], "d": D.at[e, q], "neg_call": bool(NEG.at[e, q]), "pos_call": bool(POS.at[e, q])})
    print(g, {k: r[k] for k in ("k_test", "n_test", "k_ref", "n_ref", "p_onesided", "called")})
pd.DataFrame(rows).sort_values(["gene", "class", "query"]).to_csv(RES / "hap1_queries.tsv", sep="\t", index=False,
                                                                  float_format="%.6g")

# PGP is itself one of the non-mitochondrial queries; sensitivity without its self-pair
e = GENES["PGP"]
null_noself = [q for q in null_q if q != "PGP"]
out["PGP"]["no_self_query"] = gene_calls(e, OXQ, null_noself)
out["PGP"]["self_query_qgi"] = None if pd.isna(QG.at[e, "PGP"]) else round(float(QG.at[e, "PGP"]), 3)

# ------------------------------------------------------------------ genome-wide: where does PGP rank?
both = OXQ + null_q
full = QG[both].notna().all(axis=1)
G = pd.DataFrame({"k_ox": NEG.loc[full, OXQ].sum(axis=1).astype(int),
                  "k_null": NEG.loc[full, null_q].sum(axis=1).astype(int)})
G["neg_rate_nonmito"] = G.k_null / len(null_q)
G["p_onesided"] = hypergeom.sf(G.k_ox - 1, len(both), G.k_ox + G.k_null, len(OXQ))
G["d_baseline"] = D.loc[full, null_q].median(axis=1)
G = G.sort_index()
G.index.name = "entrez"
G.to_csv(RES / "hap1_gene_stats.tsv", sep="\t", float_format="%.6g")
n = len(G)
gw = {"n_genes_all_queries": n, "frac_genes_ge8_of_10": float((G.k_ox >= 8).mean()),
      "n_genes_ge8_of_10": int((G.k_ox >= 8).sum())}
for g in ("PGP", "GOT1", "PFKP"):
    e = GENES[g]
    gw[g] = {"rank_by_p": int((G.p_onesided < G.at[e, "p_onesided"]).sum() + 1),
             "n_ties": int((G.p_onesided == G.at[e, "p_onesided"]).sum()),
             "pct_by_p": float((G.p_onesided < G.at[e, "p_onesided"]).mean()),
             "neg_rate_pct_among_genes": float((G.neg_rate_nonmito < G.at[e, "neg_rate_nonmito"]).mean())}
gw["genes_ge8_of_10"] = sorted(syms[int(x)] for x in G.index[G.k_ox >= 8])
top = G.sort_values(["p_onesided", "k_ox"], ascending=[True, False]).head(5)
gw["top5_by_p"] = [{"symbol": syms[int(e_)], "k_ox": int(top.at[e_, "k_ox"]), "k_null": int(top.at[e_, "k_null"]),
                    "p": float(top.at[e_, "p_onesided"])} for e_ in top.index]
# negative-call rate percentile of PGP among all genes scored in the non-mitochondrial queries (no completeness rule)
nr_all = (NEG[null_q].sum(axis=1) / QG[null_q].notna().sum(axis=1)).dropna()
gw["PGP"]["neg_rate_pct_among_all_scored"] = float((nr_all < out["PGP"]["neg_rate_nonmito"]).mean())
gw["n_genes_scored_nonmito"] = int(len(nr_all))

# frequency-matched genes: non-mitochondrial negative-call rate within a factor of 1.5 of PGP's
r0 = G.at[GENES["PGP"], "neg_rate_nonmito"]
m = G[(G.neg_rate_nonmito >= r0 / 1.5) & (G.neg_rate_nonmito <= r0 * 1.5)]
gw["freq_matched"] = {"lo": r0 / 1.5, "hi": r0 * 1.5, "n": int(len(m)), "n_ge8": int((m.k_ox >= 8).sum()),
                      "frac_ge8": float((m.k_ox >= 8).mean()), "median_k_ox": float(m.k_ox.median()),
                      "pgp_rank_by_p": int((m.p_onesided < G.at[GENES["PGP"], "p_onesided"]).sum() + 1),
                      "k_ox_counts": {int(k): int(v) for k, v in m.k_ox.value_counts().sort_index().items()}}
# baseline-fitness-matched genes: median d over non-mitochondrial queries within 0.25 of PGP's
d0 = G.at[GENES["PGP"], "d_baseline"]
m = G[(G.d_baseline - d0).abs() <= 0.25]
gw["d_matched"] = {"lo": d0 - 0.25, "hi": d0 + 0.25, "n": int(len(m)), "n_ge8": int((m.k_ox >= 8).sum()),
                   "frac_ge8": float((m.k_ox >= 8).mean()), "median_k_ox": float(m.k_ox.median()),
                   "pgp_rank_by_p": int((m.p_onesided < G.at[GENES["PGP"], "p_onesided"]).sum() + 1)}
out["genome_wide"] = gw
print("genome-wide", {k: v for k, v in gw.items() if k != "genes_ge8_of_10"})

# ------------------------------------------------------------------ which queries behave as complex I lesions?
# In a background that already lacks complex I, losing another complex I gene costs less than expected (positive
# qGI, masking). Test: complex I subunits and assembly factors (MitoCarta3.0) against all other genes, one-sided.
ci_syms = set(pw["CI_subunits"]) | set(pw["CI_assembly_factors"])
sym2ent = {v: int(k) for k, v in ent2mc.items()}
ci_ent = {sym2ent[x] for x in ci_syms if x in sym2ent}
ctrl = {}
for qq in OXQ + ["TMEM126A"]:
    v = QG[qq].dropna()
    inset = v.index.isin(ci_ent - {qent[qq]})
    ctrl[qq] = {"n_ci": int(inset.sum()), "median_ci": float(v[inset].median()), "median_rest": float(v[~inset].median()),
                "p_ci_higher": float(mannwhitneyu(v[inset], v[~inset], alternative="greater").pvalue)}
out["ci_masking_control"] = ctrl
print("complex I masking control", {k: round(v["p_ci_higher"], 4) for k, v in ctrl.items()})

# ------------------------------------------------------------------ are the OXPHOS backgrounds sicker overall?
negq = NEG.sum(axis=0)
out["query_neg_calls"] = {"median_oxphos": float(negq[OXQ].median()), "median_nonmito": float(negq[null_q].median()),
                          "per_oxphos_query": {q: int(negq[q]) for q in OXQ}}
gene_ox_rate = G.k_ox / len(OXQ)
out["query_neg_calls"]["mean_gene_rate_oxphos"] = float(gene_ox_rate.mean())
out["query_neg_calls"]["mean_gene_rate_nonmito"] = float(G.neg_rate_nonmito.mean())
dump(out, "hap1.json")
print("done")
