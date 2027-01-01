#!/usr/bin/env python3
"""Bulk analyses: paired pouch minus prepouch ileum changes of SLC13A1 and SLC10A2.

GSE65270 (Affymetrix HuGene 1.0 ST, GPL6244; RMA log2 values as deposited): every person with at least one pouch
and one prepouch ileum biopsy. Per person, samples at a site are averaged and the change is pouch minus ileum.
The relative change is (SLC13A1 change) minus (SLC10A2 change). Subsets by the deposited diagnosis:
FAP (familial adenomatous polyposis), NP (ulcerative colitis, no pouchitis), AP and CP (acute and chronic pouchitis),
CDL (Crohn's-like disease of the pouch).
Checks: individual and batch fixed effects; same-batch pairs; ileal identity and enterocyte markers (FABP6, VIL1);
SLC13A1 prepouch level against unannotated transcript clusters (array background); genome-wide rank among expressed
transcript clusters; healthy ileum-minus-colon range from GSE75214 controls (same platform), the fraction of that
range lost, and the rank of the SLC13A1 change among ileum-enriched genes.
GSE81266 (released ComBat log2 matrix, RNA-seq): replicate libraries averaged, pouch minus prepouch per patient and
visit, then averaged over visits per patient.
GTEx v8 median TPM for terminal ileum, transverse colon, and kidney cortex.
Writes results/gse65270_pairs.tsv, results/gse81266_pairs.tsv, results/gse81266_visits.tsv, results/ileum_enriched.tsv, results/p1_fraction.tsv,
results/n01.json.
"""
import re

import statsmodels.formula.api as smf

from common import *

N = {}
ann = gpl6244_symbols()
for g, p in PROBES.items():
    if ann.get(p) != g:
        raise ValueError(f"GPL6244 cluster {p} is annotated {ann.get(p)}, expected {g}")

# ---------------------------------------------------------------- GSE65270
m, X = read_series(GEO / "GSE65270_series_matrix.txt.gz")
m["site"] = m.source_name_ch1
if set(m.site) != {"pouch", "ileum"}:
    raise ValueError(f"unexpected sites {set(m.site)}")
if m.groupby("individual").diagnosis.nunique().max() != 1:
    raise ValueError("an individual has more than one diagnosis")
N["gse65270_samples"] = {"total": len(m), "pouch": int((m.site == "pouch").sum()), "ileum": int((m.site == "ileum").sum()),
                         "individuals": int(m.individual.nunique()), "batches": int(m.batch.nunique())}
# gene-level matrix: clusters with one symbol, median over clusters sharing a symbol
Xa = X.loc[X.index.isin(ann.index)]
G = Xa.groupby(ann.reindex(Xa.index).values).median()
for g, p in PROBES.items():   # the three named genes have one cluster each, so gene level equals cluster level
    if not np.allclose(G.loc[g].values, X.loc[p].values):
        raise ValueError(f"{g} gene-level values differ from cluster {p}")


def site_means(M):
    out = {}
    for s in ("pouch", "ileum"):
        ms = m[m.site == s]
        out[s] = M[ms.index].T.groupby(ms.individual.values).mean()
    return out


SM = site_means(G)
both = sorted(SM["pouch"].index.intersection(SM["ileum"].index), key=lambda s: int(s[3:]))
Dg = SM["pouch"].loc[both] - SM["ileum"].loc[both]                        # people x genes
dx = m.groupby("individual").diagnosis.first().reindex(both)
npool = m[m.individual.isin(both)].groupby(["individual", "site"]).size().unstack()
bp = m[m.site == "pouch"].groupby("individual").batch.agg(lambda v: frozenset(v))
bi = m[m.site == "ileum"].groupby("individual").batch.agg(lambda v: frozenset(v))
same = pd.Series({i: len(bp[i]) == 1 and bp[i] == bi[i] for i in both})
rel = Dg["SLC13A1"] - Dg["SLC10A2"]
N["gse65270_paired"] = {"n": len(both), "by_dx": dx.value_counts().sort_index().to_dict(),
                        "same_batch": int(same.sum()), "same_batch_by_dx": dx[same].value_counts().sort_index().to_dict(),
                        "people_with_gt1_pouch_sample": int((npool["pouch"] > 1).sum()),
                        "people_with_gt1_ileum_sample": int((npool["ileum"] > 1).sum())}
pairs = pd.DataFrame({"diagnosis": dx, "same_batch": same, "n_pouch": npool["pouch"], "n_ileum": npool["ileum"],
                      "ileum_SLC13A1": SM["ileum"].loc[both, "SLC13A1"], "pouch_SLC13A1": SM["pouch"].loc[both, "SLC13A1"],
                      "ileum_SLC10A2": SM["ileum"].loc[both, "SLC10A2"], "pouch_SLC10A2": SM["pouch"].loc[both, "SLC10A2"],
                      "d_SLC13A1": Dg["SLC13A1"], "d_SLC10A2": Dg["SLC10A2"], "d_FABP6": Dg["FABP6"], "d_VIL1": Dg["VIL1"],
                      "rel": rel})
pairs.index.name = "individual"
pairs.to_csv(RES / "gse65270_pairs.tsv", sep="\t", float_format="%.6f")

subsets = {"all": both, "FAP": dx[dx == "FAP"].index, "NP": dx[dx == "NP"].index,
           "noninflamed": dx[dx.isin(NONINFLAMED)].index, "inflamed": dx[dx.isin(INFLAMED)].index,
           "AP": dx[dx == "AP"].index, "CP": dx[dx == "CP"].index, "CDL": dx[dx == "CDL"].index,
           "same_batch": same[same].index, "different_batch": same[~same].index,
           "UC_all": dx[dx != "FAP"].index}
quant = {"rel": rel, "SLC13A1": Dg["SLC13A1"], "SLC10A2": Dg["SLC10A2"], "FABP6": Dg["FABP6"], "VIL1": Dg["VIL1"],
         "SLC13A1_minus_FABP6": Dg["SLC13A1"] - Dg["FABP6"], "SLC13A1_minus_VIL1": Dg["SLC13A1"] - Dg["VIL1"],
         "SLC10A2_minus_VIL1": Dg["SLC10A2"] - Dg["VIL1"]}
N["gse65270"] = {s: {q: sign_summary(v.loc[idx]) for q, v in quant.items()} for s, idx in subsets.items()}
# individual and batch fixed effects, sample level, all samples of the paired people
S = m[m.individual.isin(both)].copy()
for g in ["SLC13A1", "SLC10A2", "FABP6"]:
    S[g] = G.loc[g, S.index].values
S["rel"] = S.SLC13A1 - S.SLC10A2
S["pouch"] = (S.site == "pouch").astype(int)
S = S.reset_index(drop=True)
S.index = S.index.astype(object)
for c in ["individual", "batch", "diagnosis"]:
    S[c] = S[c].astype(object)
fe = {}
for sub, sel in [("all", S.diagnosis.notna()), ("noninflamed", S.diagnosis.isin(NONINFLAMED)),
                 ("inflamed", S.diagnosis.isin(INFLAMED))]:
    d = S[sel]
    for q in ["rel", "SLC13A1", "SLC10A2"]:
        for lab, f in [("indiv", f"{q} ~ pouch + C(individual)"), ("indiv_batch", f"{q} ~ pouch + C(individual) + C(batch)")]:
            r = smf.ols(f, data=d).fit()
            ci = r.conf_int().loc["pouch"].tolist()
            fe[f"{sub}_{q}_{lab}"] = {"coef": float(r.params["pouch"]), "p": float(r.pvalues["pouch"]), "ci95": ci,
                                      "n_samples": int(len(d))}
N["gse65270_fixed_effects"] = fe
N["gse65270_fe_samples"] = {"samples": int(len(S)), "batches": int(S.batch.nunique()),
                            "batches_with_both_sites": int((S.groupby("batch").site.nunique() == 2).sum())}

# array background: unannotated transcript clusters
unann = [p for p in gpl6244_unannotated() if p in X.index]
ile = m[m.site == "ileum"].index
bg_per_sample = X.loc[unann, ile].median()
ileum_gene_median = G[ile].median(axis=1)
N["background"] = {
    "n_unannotated_clusters": len(unann),
    "unannotated_median_ileum": float(bg_per_sample.median()),
    "SLC13A1_median_ileum": float(X.loc[PROBES["SLC13A1"], ile].median()),
    "SLC10A2_median_ileum": float(X.loc[PROBES["SLC10A2"], ile].median()),
    "FABP6_median_ileum": float(X.loc[PROBES["FABP6"], ile].median()),
    "SLC13A1_ileum_percentile_among_genes": float((ileum_gene_median < ileum_gene_median["SLC13A1"]).mean()),
    "SLC13A1_pouch_median": float(X.loc[PROBES["SLC13A1"], m[m.site == "pouch"].index].median()),
    "SLC13A1_ileum_samples_above_bg": int((X.loc[PROBES["SLC13A1"], ile] > bg_per_sample).sum()),
    "n_ileum_samples": int(len(ile)),
}

# genome-wide rank among expressed transcript clusters (unique symbol, mean prepouch log2 > 7), per subset
Xc = Xa
SMc = site_means(Xc)
Dc = SMc["pouch"].loc[both] - SMc["ileum"].loc[both]
expressed = SMc["ileum"].loc[both].mean() > 7
gw = {}
for sub in ["all", "FAP", "NP", "noninflamed"]:
    mu = Dc.loc[subsets[sub], expressed[expressed].index].mean()
    order = mu.sort_values()
    gw[sub] = {"n_expressed": int(expressed.sum()), "rank_SLC13A1": int(order.index.get_loc(PROBES["SLC13A1"]) + 1),
               "rank_SLC10A2": int(order.index.get_loc(PROBES["SLC10A2"]) + 1),
               "top5": [[ann[k], float(order[k])] for k in order.index[:5]]}
N["genomewide_expressed"] = gw

# ---------------------------------------------------------------- GSE75214 healthy ileum versus colon (same platform)
m3, X3 = read_series(GEO / "GSE75214_series_matrix.txt.gz")
X3a = X3.loc[X3.index.isin(ann.index)]
G3 = X3a.groupby(ann.reindex(X3a.index).values).median()
il3 = m3[(m3.disease == "control") & (m3.tissue == "ileum")].index
co3 = m3[(m3.disease == "control") & (m3.tissue == "colon")].index
N["gse75214"] = {"control_ileum": len(il3), "control_colon": len(co3)}
rng = (G3[il3].mean(axis=1) - G3[co3].mean(axis=1))
common_genes = rng.index.intersection(Dg.columns)
rng = rng[common_genes]
N["range_ileum_minus_colon"] = {g: float(rng[g]) for g in ["SLC13A1", "SLC10A2", "FABP6", "VIL1"]}

# fraction of range lost (primary check: threshold 1.5 for the SLC13A1/SLC10A2 ratio)
p1 = []
for sub in ["all", "FAP", "NP", "noninflamed", "inflamed"]:
    d = Dg.loc[subsets[sub], ["SLC13A1", "SLC10A2", "FABP6"]].mean()
    fr = -d / rng[["SLC13A1", "SLC10A2", "FABP6"]]
    p1.append({"subset": sub, "n": len(subsets[sub]), **{f"d_{g}": d[g] for g in d.index},
               **{f"frac_{g}": fr[g] for g in fr.index}, "ratio": fr["SLC13A1"] / fr["SLC10A2"]})
P1 = pd.DataFrame(p1)
P1.to_csv(RES / "p1_fraction.tsv", sep="\t", index=False, float_format="%.6f")
N["p1"] = {r["subset"]: {k: v for k, v in r.items() if k != "subset"} for r in p1}
fr13 = -pairs.d_SLC13A1 / rng["SLC13A1"]
fr10 = -pairs.d_SLC10A2 / rng["SLC10A2"]
N["p1_per_pair_larger_fraction_SLC13A1"] = {"all": int((fr13 > fr10).sum()),
                                            "noninflamed": int((fr13 > fr10)[subsets["noninflamed"]].sum())}

# ileum-enriched genes: rank of each gene's mean change (1 = most decreased)
E = pd.DataFrame({"ileum_minus_colon": rng})
for sub in ["noninflamed", "inflamed", "all"]:
    E[f"d_{sub}"] = Dg.loc[subsets[sub], common_genes].mean()
E = E[E.ileum_minus_colon > 1].copy()
for sub in ["noninflamed", "inflamed", "all"]:
    E[f"rank_{sub}"] = E[f"d_{sub}"].rank(method="min").astype(int)
b = np.polyfit(E.ileum_minus_colon, E.d_all, 1)
E["resid_all"] = E.d_all - np.polyval(b, E.ileum_minus_colon)
b2 = np.polyfit(E.ileum_minus_colon, E.d_noninflamed, 1)
E["resid_noninflamed"] = E.d_noninflamed - np.polyval(b2, E.ileum_minus_colon)
E.index.name = "gene"
E.sort_values("d_noninflamed").to_csv(RES / "ileum_enriched.tsv", sep="\t", float_format="%.6f")
enr = {"n": len(E), "n_gt3": int((E.ileum_minus_colon > 3).sum()),
       "fit_all": [float(b[0]), float(b[1])], "fit_noninflamed": [float(b2[0]), float(b2[1])],
       "resid_pct_all_SLC13A1": float(E.resid_all.rank(pct=True)["SLC13A1"]),
       "resid_pct_noninflamed_SLC13A1": float(E.resid_noninflamed.rank(pct=True)["SLC13A1"]),
       "spearman_range_change_all": float(stats.spearmanr(E.ileum_minus_colon, E.d_all)[0])}
for g in ["SLC13A1", "SLC10A2", "FABP6", "CUBN", "VIL1"]:
    if g in E.index:
        enr[g] = {k: float(E.loc[g, k]) for k in E.columns}
for sub in ["noninflamed", "inflamed", "all"]:
    enr[f"top5_{sub}"] = [[g, float(v)] for g, v in E[f"d_{sub}"].sort_values().head(5).items()]
N["ileum_enriched"] = enr

# ---------------------------------------------------------------- exploratory: genes that rise in diverted (unfed) ileum
# Table 3 of the diverted-ileum study (PMC5403975): top 100 up- and down-regulated genes in unfed versus fed ileum.
import re as _re
xml = open(D / "papers" / "PMC5403975.xml", encoding="utf-8").read()
i3 = xml.find("Top 100 Up- and Down-Regulated Genes in Unfed Small Intestine")
if i3 < 0:
    raise ValueError("PMC5403975: Table 3 not found")
tw = xml[xml.rfind("<table-wrap", 0, i3):xml.find("</table-wrap>", i3)]
wrows = []
for r in _re.findall(r"<tr>(.*?)</tr>", tw, _re.S):
    cells = [_re.sub(r"<[^>]+>", "", c).strip() for c in _re.findall(r"<t[dh][^>]*>(.*?)</t[dh]>", r, _re.S)]
    if cells and cells[0] != "Gene name":
        wrows.append((cells[0], float(cells[2]), cells[5]))
W = pd.DataFrame(wrows, columns=["gene", "logFC", "ensembl"])
if len(W) != 100:
    raise ValueError(f"PMC5403975 Table 3: expected 100 rows, parsed {len(W)}")
# one row is labelled PKIB but carries the description and Ensembl ID of SP8 (ENSG00000164651); it is dropped, and
# the two CDHR5 rows (two Ensembl IDs, both higher in unfed ileum) count once
W = W[W.ensembl != "ENSG00000164651"].drop_duplicates("gene")
gexpr = SM["ileum"].loc[both].mean() > 7
dni = Dg.loc[subsets["noninflamed"], gexpr[gexpr].index].mean()
up = [g for g in W[W.logFC > 0].gene if g in dni.index]
dn = [g for g in W[W.logFC < 0].gene if g in dni.index]
bottom100 = set(dni.sort_values().index[:100])
N["unfed_ileum_genes"] = {
    "n_table_rows": 100, "n_table_genes": len(W), "n_up_table": int((W.logFC > 0).sum()), "n_down_table": int((W.logFC < 0).sum()),
    "SLC13A1_logFC_unfed": float(W.set_index("gene").loc["SLC13A1", "logFC"]),
    "n_expressed_genes": int(len(dni)), "n_up_measured": len(up), "n_down_measured": len(dn),
    "median_change_up": float(dni[up].median()), "median_change_down": float(dni[dn].median()),
    "median_change_all": float(dni.median()),
    "n_up_in_bottom100": int(len(bottom100 & set(up))), "n_down_in_bottom100": int(len(bottom100 & set(dn))),
    "mwu_p_up_vs_rest": float(stats.mannwhitneyu(dni[up], dni.drop(up), alternative="two-sided").pvalue),
    "up_in_bottom100": sorted(bottom100 & set(up)),
}

# ---------------------------------------------------------------- GSE81266 (RNA-seq, released ComBat matrix)
m2, _ = read_series(GEO / "GSE81266_series_matrix.txt.gz", table=False)
C = pd.read_csv(GEO / "GSE81266_Pouch.combat.txt.gz", sep="\t")
genes81 = ["SLC13A1", "SLC10A2", "FABP6", "VIL1"]
C = C[C.Symbol.isin(genes81)]
if C.Symbol.duplicated().any() or len(C) != len(genes81):
    raise ValueError("GSE81266: expected one row per gene")
C = C.set_index("Symbol")
cols = [c for c in C.columns[3:]]
title2 = m2.reset_index().set_index("title")
base = {c: re.sub(r"b$", "", c) for c in cols}
missing = [c for c in cols if base[c] not in title2.index]
if missing:
    raise ValueError(f"GSE81266 matrix columns without metadata: {missing}")
T = C[cols].T.astype(float)
T["library"] = T.index
T["title"] = [base[c] for c in cols]
for k in ["patient", "diagnosis", "prognosis", "tissue", "biopsytime"]:
    T[k] = [title2.loc[base[c], k] for c in cols]
N["gse81266_libraries"] = {"columns": len(cols), "replicate_columns": int(sum(base[c] != c for c in cols)),
                           "by_tissue": T.tissue.value_counts().sort_index().to_dict()}
V = T[T.tissue.isin(["Ileal pouch", "Prepouch ileum"])].groupby(
    ["patient", "diagnosis", "prognosis", "biopsytime", "tissue"])[genes81].mean().unstack("tissue")
VD = (V.xs("Ileal pouch", axis=1, level=1) - V.xs("Prepouch ileum", axis=1, level=1)).dropna()
visits = VD.reset_index()
visits["rel"] = visits.SLC13A1 - visits.SLC10A2
visits.sort_values(["diagnosis", "patient", "biopsytime"]).to_csv(RES / "gse81266_visits.tsv", sep="\t", index=False, float_format="%.6f")
P81 = visits.groupby(["patient", "diagnosis", "prognosis"])[genes81 + ["rel"]].mean()
P81["n_visits"] = visits.groupby(["patient", "diagnosis", "prognosis"]).size()
P81 = P81.reset_index().sort_values(["diagnosis", "patient"])
P81.to_csv(RES / "gse81266_pairs.tsv", sep="\t", index=False, float_format="%.6f")
uc = P81[P81.diagnosis == "Ulcerative colitis"]
fap81 = P81[P81.diagnosis == "FAP"]
N["gse81266"] = {
    "UC": {q: sign_summary(uc[q]) for q in ["rel", "SLC13A1", "SLC10A2", "FABP6", "VIL1"]},
    "UC_prognosis_healthy": {q: sign_summary(uc[uc.prognosis == "Healthy"][q]) for q in ["rel", "SLC13A1", "SLC10A2"]},
    "UC_prognosis_pouchitis": {q: sign_summary(uc[uc.prognosis == "Pouchitis"][q]) for q in ["rel", "SLC13A1", "SLC10A2"]},
    "FAP": {"n": len(fap81), "rel": fap81.rel.tolist(), "down": int((fap81.rel < 0).sum())},
    "UC_visits": {"n_visit_pairs": int((visits.diagnosis == "Ulcerative colitis").sum()),
                  "rel": sign_summary(visits[visits.diagnosis == "Ulcerative colitis"].rel),
                  "by_time": {t: sign_summary(g.rel) for t, g in visits[visits.diagnosis == "Ulcerative colitis"].groupby("biopsytime")}},
    "UC_n_visits_per_patient": uc.n_visits.value_counts().sort_index().to_dict(),
}
# same, patient-pooled (all pouch samples against all prepouch samples)
W = T[T.tissue.isin(["Ileal pouch", "Prepouch ileum"])].groupby(["patient", "diagnosis", "tissue"])[genes81].mean().unstack("tissue")
WD = (W.xs("Ileal pouch", axis=1, level=1) - W.xs("Prepouch ileum", axis=1, level=1)).dropna().reset_index()
WD["rel"] = WD.SLC13A1 - WD.SLC10A2
N["gse81266"]["UC_patient_pooled"] = sign_summary(WD[WD.diagnosis == "Ulcerative colitis"].rel)

# ---------------------------------------------------------------- GTEx v8 medians
gt = pd.read_csv(D / "gtex" / "GTEx_v8_gene_median_tpm.gct.gz", sep="\t", skiprows=2)
gt = gt[gt.Description.isin(["SLC13A1", "SLC10A2", "FABP6"])].set_index("Description")
if len(gt) != 3:
    raise ValueError("GTEx: expected one row per gene")
N["gtex_tpm"] = {g: {"terminal_ileum": float(gt.loc[g, "Small Intestine - Terminal Ileum"]),
                     "transverse_colon": float(gt.loc[g, "Colon - Transverse"]),
                     "kidney_cortex": float(gt.loc[g, "Kidney - Cortex"])} for g in gt.index}

dump(N, RES / "n01.json")
for k in ["gse65270_paired", "background", "genomewide_expressed", "range_ileum_minus_colon", "p1", "gtex_tpm"]:
    print(k, json.dumps(clean(N[k]), default=float)[:900])
for s in ["all", "FAP", "NP", "noninflamed", "inflamed", "same_batch"]:
    r = N["gse65270"][s]
    print(s, {q: (r[q]["down"], r[q]["n"], round(r[q]["mean"], 3)) for q in ["rel", "SLC13A1", "SLC10A2", "FABP6", "VIL1", "SLC13A1_minus_VIL1"]})
print("FE", {k: (round(v["coef"], 3), f"{v['p']:.2e}") for k, v in fe.items() if "rel" in k})
print("enriched", {k: v for k, v in enr.items() if k in ("n", "resid_pct_all_SLC13A1", "SLC13A1", "SLC10A2", "FABP6", "CUBN", "top5_noninflamed")})
print("gse81266", json.dumps(clean({k: v for k, v in N["gse81266"].items() if k != "UC_visits"}), default=float)[:2000])
