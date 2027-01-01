#!/usr/bin/env python3
"""Step 01: every computation for the page, from BioGRID ORCS 2.0.19, Billmann et al. 2026 Data S1/S2/S17 and
MitoCarta3.0.

Reads the inputs fetched by fetch_data.sh; writes results/*.tsv and results/numbers_01.json.
Genes are keyed by the screen files' IDENTIFIER_ID (Entrez Gene ID for almost all rows; the placeholder that the
files use for TAFAZZIN is replaced by its Entrez Gene ID, see common.py); the few duplicated identifiers in a screen
(AMBIGUOUS rows) are averaged (qGI, log2 fold change) or take the smallest FDR. Query genes are keyed by the Entrez
Gene ID in the ORCS condition name.
"""
import json

import numpy as np
import pandas as pd

from common import (ARROYO_SCREEN, CV_QUERIES, DL, GENE, GENE_ID, RES, TO2019, WT_SCREEN, load_screen, mitocarta,
                    orcs_index, query_entrez)

RES.mkdir(exist_ok=True)
out = {}

# ---------------------------------------------------------------- inputs
idx = orcs_index()
bill = idx[idx["AUTHOR"].astype(str).str.startswith("Billmann M (2026)")].copy()
if len(bill) != 223:
    raise ValueError(f"expected 223 Billmann screens (222 queries + wild type), found {len(bill)}")
q = bill[bill["SCREEN_ID"] != WT_SCREEN].copy()
q["query"] = q["CONDITION_NAME"].str.extract(r"Mutation:\s*(\S+)")[0]
q["query_entrez"] = query_entrez(q["CONDITION_NAME"])
if q["query"].isna().any() or q["query"].duplicated().any():
    raise ValueError("query names missing or duplicated in the Billmann screens")
out["n_query_screens"] = len(q)

wt = load_screen(WT_SCREEN)
out["n_wt_rows"] = len(wt)
smf_min = wt.groupby("IDENTIFIER_ID")["SCORE.1"].mean()     # log2 fold change, minimal medium
smf_rich = wt.groupby("IDENTIFIER_ID")["SCORE.3"].mean()    # log2 fold change, rich medium
wt_hit = wt.groupby("IDENTIFIER_ID")["HIT"].agg(lambda s: (s == "YES").any())
sym = dict(zip(wt["IDENTIFIER_ID"], wt["OFFICIAL_SYMBOL"]))

# Data S1: medium, clone, virus batch and centroid signature of each query screen (non-redundant dataset)
s1 = pd.read_excel(DL / "billmann" / "File_S1.xlsx", sheet_name="Query and screen summary")
s1 = s1[s1["In NonRedundant Dataset"] == 1].copy()
if s1["Query Gene"].duplicated().any():
    raise ValueError("Data S1 non-redundant set has more than one screen per query")
s1 = s1.set_index("Query Gene")
missing = sorted(set(q["query"]) - set(s1.index))
if missing:
    raise ValueError(f"queries without a Data S1 non-redundant row: {missing}")
out["n_s1_nonredundant"] = int(len(s1))

# Data S2: HAP1 essential library genes
s2 = pd.read_excel(DL / "billmann" / "File_S2.xlsx", sheet_name="Library gene information")
ess_sym = set(s2.loc[s2["HAP1_essential gene"].notna(), "Library Gene"])
out["n_hap1_essential_s2"] = len(ess_sym)

mc = mitocarta()
mc_ids = set(mc["entrez"].dropna())
ci_ids = set(mc.loc[mc["pathways"].str.contains("Complex I >", regex=False), "entrez"].dropna())
out["n_mitocarta"] = len(mc)
out["n_mitocarta_complex_I"] = len(ci_ids)

QG, FD, LQ = {}, {}, {}
ndup = 0
for _, r in q.iterrows():
    d = load_screen(int(r["SCREEN_ID"]))
    ndup += int(d["IDENTIFIER_ID"].duplicated().sum())
    g = d.groupby("IDENTIFIER_ID").agg(qgi=("SCORE.1", "mean"), fdr=("SCORE.2", "min"), lfc=("SCORE.3", "mean"))
    QG[r["query"]], FD[r["query"]], LQ[r["query"]] = g["qgi"], g["fdr"], g["lfc"]
    for i, s in zip(d["IDENTIFIER_ID"], d["OFFICIAL_SYMBOL"]):
        sym.setdefault(i, s)
QG, FD, LQ = pd.DataFrame(QG), pd.DataFrame(FD), pd.DataFrame(LQ)
print(f"query matrix {QG.shape}; duplicated identifier rows averaged: {ndup}", flush=True)
out["n_genes_query_matrix"] = int(QG.shape[0])
out["n_duplicate_identifier_rows"] = ndup
id_of = {v: k for k, v in sym.items()}
qent = dict(zip(q["query"], q["query_entrez"]))
clash = {k: (v, id_of[k]) for k, v in qent.items() if k in id_of and id_of[k] != v}
if clash:
    raise ValueError(f"query Entrez IDs disagree with the screen identifiers: {clash}")
medium = s1.loc[QG.columns, "Media.type"]
if not set(medium) <= {"min", "rich"}:
    raise ValueError(f"unexpected media: {set(medium)}")

# ---------------------------------------------------------------- ACSF3 across the 222 query screens
L_min, L_rich = float(smf_min[GENE_ID]), float(smf_rich[GENE_ID])
out["acsf3_smf_min"], out["acsf3_smf_rich"] = L_min, L_rich
out["acsf3_wt_essential_hit"] = bool(wt_hit[GENE_ID])
out["acsf3_in_s2_essential"] = GENE in ess_sym
prof = pd.DataFrame({"query": QG.columns, "qgi": QG.loc[GENE_ID].values, "fdr": FD.loc[GENE_ID].values,
                     "lfc_in_query": LQ.loc[GENE_ID].values, "medium": medium.values})
prof["screen_id"] = prof["query"].map(dict(zip(q["query"], q["SCREEN_ID"].astype(int))))
prof["query_id"] = prof["query"].map(qent)
prof["query_mitocarta"] = prof["query_id"].isin(mc_ids)
prof["clone"] = prof["query"].map(s1["Cell Line ID"])
prof["virus_batch"] = prof["query"].map(s1["Virus Batch Number"])
prof["centroid"] = prof["query"].map(s1["Centroid Signature"]).fillna("")
prof["acsf3_smf"] = np.where(prof["medium"] == "rich", L_rich, L_min)
prof["query_smf"] = [float((smf_rich if m == "rich" else smf_min).get(i, np.nan)) for i, m in
                     zip(prof["query_id"], prof["medium"])]
# double-mutant fitness as defined by Billmann et al.: DMF = L + Q + qGI; suppression when DMF > min(L, Q)
prof["dmf"] = prof["acsf3_smf"] + prof["query_smf"] + prof["qgi"]
prof["less_fit_single"] = np.minimum(prof["acsf3_smf"], prof["query_smf"])
prof["over_suppression"] = (prof["qgi"] > prof["acsf3_smf"].abs()) & (prof["fdr"] < 0.05)
prof = prof.sort_values("qgi", ascending=False).reset_index(drop=True)
prof["rank_desc"] = np.arange(1, len(prof) + 1)
prof.to_csv(RES / "acsf3_profile.tsv", sep="\t", index=False, float_format="%.6g")

for qn in CV_QUERIES:
    r = prof[prof["query"] == qn].iloc[0]
    for k in ("qgi", "fdr", "lfc_in_query", "query_smf", "dmf", "less_fit_single", "rank_desc", "clone", "virus_batch"):
        v = r[k]
        out[f"cv_{qn}_{k}"] = int(v) if k in ("rank_desc", "clone", "virus_batch") else float(v)
    out[f"cv_{qn}_medium"] = r["medium"]
out["cv_n_virus_batches"] = int(prof.loc[prof["query"].isin(CV_QUERIES), "virus_batch"].nunique())
out["cv_n_clones"] = int(prof.loc[prof["query"].isin(CV_QUERIES), "clone"].nunique())
sig = prof[prof["fdr"] < 0.05]
out["acsf3_n_pos_fdr05"] = int((sig["qgi"] > 0).sum())
out["acsf3_n_neg_fdr05"] = int((sig["qgi"] < 0).sum())
out["acsf3_neg_fdr05_queries"] = sorted(sig.loc[sig["qgi"] < 0, "query"])
out["acsf3_pos_fdr05_queries"] = sorted(sig.loc[sig["qgi"] > 0, "query"])
out["acsf3_n_std_pos"] = int(((prof["qgi"] > 0.3) & (prof["fdr"] < 0.1)).sum())
out["over_suppression_all"] = sorted(prof.loc[prof["over_suppression"], "query"])
out["over_suppression_mitocarta"] = sorted(prof.loc[prof["over_suppression"] & prof["query_mitocarta"], "query"])
out["n_over_suppression_all"] = len(out["over_suppression_all"])
out["n_query_mitocarta"] = int(prof["query_mitocarta"].sum())
mito_other = prof[prof["query_mitocarta"] & ~prof["query"].isin(CV_QUERIES)]
out["n_mito_other_queries"] = len(mito_other)
out["acsf3_mito_other_mean_qgi"] = float(mito_other["qgi"].mean())
out["acsf3_mito_other_n_pos_fdr05"] = int(((mito_other["qgi"] > 0) & (mito_other["fdr"] < 0.05)).sum())
out["acsf3_top3_queries"] = prof["query"].head(3).tolist()
for qn in ("PC", "TMEM126A", "MPV17", "FOXRED1", "NDUFA2", "PTAR1", "TSC2", "ALG12"):
    r = prof[prof["query"] == qn].iloc[0]
    out[f"q_{qn}_qgi"], out[f"q_{qn}_fdr"], out[f"q_{qn}_lfc_in_query"] = float(r["qgi"]), float(r["fdr"]), float(r["lfc_in_query"])
    out[f"q_{qn}_rank_desc"] = int(r["rank_desc"])

# how often ACSF3 knockout is enriched outright in a query background, against genes of similar fitness cost
pos_n = (LQ > 0).sum(axis=1)
out["acsf3_n_bg_enriched"] = int(pos_n[GENE_ID])
sim = smf_min[(smf_min > -0.45) & (smf_min < -0.30)].index.intersection(LQ.index)
out["similar_fitness_n_genes"] = len(sim)
out["similar_fitness_bg_enriched_median"] = float(pos_n[sim].median())
out["acsf3_bg_enriched_pct_vs_similar"] = float((pos_n[sim] < pos_n[GENE_ID]).mean() * 100)
bg = pd.DataFrame({"symbol": [sym.get(i, i) for i in sim], "smf_min": smf_min[sim].values,
                   "n_backgrounds_enriched": pos_n[sim].values}, index=pd.Index(sim, name="identifier")).sort_index()
bg.to_csv(RES / "background_enrichment_similar_fitness.tsv", sep="\t", float_format="%.6g")

# ---------------------------------------------------------------- Data S17 rows (published suppression scores)
s17 = pd.read_excel(DL / "billmann" / "File_S17.xlsx", sheet_name="Suppression scores")
out["s17_n_rows"] = len(s17)
out["s17_n_suppression_gt0"] = int((s17["Suppression score"] > 0).sum())
out["s17_n_suppression_gt0p5"] = int((s17["Suppression score"] > 0.5).sum())   # the paper's 1,843 potential suppressions
a17 = s17[s17["Library_gene"] == GENE].sort_values("qGI_score", ascending=False)
a17[["Library_gene", "Query cell line", "Query_gene", "qGI_score", "FDR", "Library_SMF_minimal", "Library_SMF_rich",
     "Query_SMF_minimal", "Query_SMF_rich", "Suppression score"]].to_csv(RES / "acsf3_data_s17_rows.tsv", sep="\t",
                                                                          index=False, float_format="%.6g")
for qn in CV_QUERIES:
    r = a17[a17["Query_gene"] == qn].iloc[0]
    out[f"s17_{qn}_suppression_score"] = float(r["Suppression score"])
    out[f"s17_{qn}_qgi"] = float(r["qGI_score"])
    out[f"s17_{qn}_query_smf_rich"] = float(r["Query_SMF_rich"])
out["s17_acsf3_n_rows"] = len(a17)
# the deposited BioGRID ORCS qGI and FDR should equal the authors' table for every ACSF3 row
mq = a17.merge(prof[["query", "qgi", "fdr"]], left_on="Query_gene", right_on="query", how="left")
if mq["qgi"].isna().any():
    raise ValueError("an ACSF3 row of Data S17 has no matching BioGRID ORCS screen")
out["s17_vs_orcs_max_abs_qgi_diff"] = float((mq["qGI_score"] - mq["qgi"]).abs().max())
out["s17_vs_orcs_max_rel_fdr_diff"] = float(((mq["FDR"] - mq["fdr"]).abs() / mq["FDR"]).max())
if out["s17_vs_orcs_max_abs_qgi_diff"] > 0.001:
    raise ValueError(f"ORCS and Data S17 qGI disagree by {out['s17_vs_orcs_max_abs_qgi_diff']}")
out["s17_acsf3_n_suppression_gt0"] = int((a17["Suppression score"] > 0).sum())

# ---------------------------------------------------------------- Billmann centroid signatures (non-specific)
cent = {}
for name in ("Centroid 1 signature", "Centroid 2 signature"):
    mem = sorted(prof.loc[prof["centroid"] == name, "query"])
    cent[name] = mem
out["centroid1_members"], out["centroid2_members"] = cent["Centroid 1 signature"], cent["Centroid 2 signature"]
rows = []
for name, mem in cent.items():
    c = QG[mem].mean(axis=1)
    out[f"centroid{name[9]}_acsf3_pct"] = float(c.rank(pct=True)[GENE_ID] * 100)
    u = c.fillna(0) / np.linalg.norm(c.fillna(0))
    for qn in CV_QUERIES + ["PC", "TMEM126A", "MPV17"]:
        v = QG[qn].fillna(0)
        proj = float(u @ v)
        corr = v - u * proj
        rows.append({"centroid": name, "query": qn, "qgi_published": float(QG.loc[GENE_ID, qn]),
                     "qgi_corrected": float(corr[GENE_ID]), "cosine": proj / float(np.linalg.norm(v)),
                     "query_in_centroid": qn in mem})
cen = pd.DataFrame(rows)
cen.to_csv(RES / "centroid_correction.tsv", sep="\t", index=False, float_format="%.6g")
cvc = cen[cen["query"].isin(CV_QUERIES)]
out["centroid_cv_corrected_min"] = float(cvc["qgi_corrected"].min())
out["centroid_cv_corrected_max"] = float(cvc["qgi_corrected"].max())
out["centroid_cv_cosine_max"] = float(cvc["cosine"].abs().max())
out["centroid_cv_cosine_min"] = float(cvc["cosine"].abs().min())
for _, r in cen.iterrows():
    out[f"centroid{r['centroid'][9]}_{r['query']}_corrected"] = float(r["qgi_corrected"])
# sensitivity: a comparison screen that is a member of a centroid also contributes to that centroid's mean profile,
# so part of its own signal is removed; recompute its correction with the centroid built from the other members
for name, mem in cent.items():
    for qn in [m for m in ["PC", "TMEM126A", "MPV17"] if m in mem]:
        c = QG[[m for m in mem if m != qn]].mean(axis=1).fillna(0)
        u = c / np.linalg.norm(c)
        v = QG[qn].fillna(0)
        out[f"centroid{name[9]}_{qn}_corrected_self_excluded"] = float((v - u * float(u @ v))[GENE_ID])

# ---------------------------------------------------------------- specificity in the ATP5L screen
spec = {}
for qn in CV_QUERIES:
    c = pd.DataFrame({"qgi": QG[qn], "fdr": FD[qn], "lfc_in_query": LQ[qn]}).dropna(subset=["qgi"])
    c["symbol"] = [sym.get(i, i) for i in c.index]
    c["mitocarta"] = c.index.isin(mc_ids)
    c = c.sort_values("qgi", ascending=False)
    a = c.loc[GENE_ID, "qgi"]
    pos = c[(c["fdr"] < 0.05) & (c["qgi"] > 0)]
    ge = c[c["qgi"] >= a]
    spec[qn] = {"n_genes": len(c), "acsf3_rank": int((c["qgi"] > a).sum() + 1), "n_pos_fdr05": len(pos),
                "n_pos_fdr05_mitocarta": int(pos["mitocarta"].sum()), "genome_mitocarta_frac": float(c["mitocarta"].mean()),
                "n_ge_acsf3": len(ge), "n_ge_acsf3_mitocarta": int(ge["mitocarta"].sum())}
    for k, v in spec[qn].items():
        out[f"spec_{qn}_{k}"] = v
    if qn == "ATP5L":
        # respiratory chain (MitoCarta3.0 "OXPHOS") or mitochondrial RNA and translation ("Mitochondrial central dogma")
        pw = dict(zip(mc["entrez"], mc["pathways"]))
        oc = [("OXPHOS" in pw.get(i, "")) or ("Mitochondrial central dogma" in pw.get(i, "")) for i in ge.index]
        out["spec_ATP5L_n_ge_acsf3_oxphos_or_central_dogma"] = int(sum(oc))
        top = c.head(100).copy()
        top["rank"] = np.arange(1, 101)
        top.index.name = "identifier"
        top.to_csv(RES / "atp5l_top100.tsv", sep="\t", float_format="%.6g")
out["spec_ATP5L_pos_mitocarta_frac"] = spec["ATP5L"]["n_pos_fdr05_mitocarta"] / spec["ATP5L"]["n_pos_fdr05"]

# ---------------------------------------------------------------- tolerable suppressors: mean qGI over the three
# complex V screens among non-essential genes (Data S2) with mild wild-type fitness cost (minimal-medium LFC > -0.5)
m3 = QG[CV_QUERIES].mean(axis=1)
tol = pd.DataFrame({"mean_cv_qgi": m3, "smf_min": smf_min, "smf_rich": smf_rich}).dropna(subset=["mean_cv_qgi", "smf_min"])
tol["symbol"] = [sym.get(i, i) for i in tol.index]
tol["essential"] = tol["symbol"].isin(ess_sym)
tol["mitocarta"] = tol.index.isin(mc_ids)
for qn in CV_QUERIES:
    tol[f"qgi_{qn}"] = QG.loc[tol.index, qn]
    tol[f"fdr_{qn}"] = FD.loc[tol.index, qn]
mild = tol[(tol["smf_min"] > -0.5) & ~tol["essential"]].sort_values("mean_cv_qgi", ascending=False).copy()
mild["rank"] = np.arange(1, len(mild) + 1)
mild.index.name = "identifier"
out["mild_n_genes"] = len(mild)
out["mild_acsf3_rank"] = int(mild.loc[GENE_ID, "rank"])
out["mild_above_acsf3"] = mild[mild["rank"] < out["mild_acsf3_rank"]]["symbol"].tolist()
out["acsf3_mean_cv_qgi"] = float(m3[GENE_ID])
mild.head(40).to_csv(RES / "tolerable_suppressors_top40.tsv", sep="\t", float_format="%.6g")
tol.index.name = "identifier"
tol[["symbol", "mean_cv_qgi", "smf_min", "essential", "mitocarta"]].sort_index().to_csv(
    RES / "mean_cv_qgi_all_genes.tsv", sep="\t", float_format="%.5g")
# mild-fitness ranking with the rich-medium wild-type fitness (the complex V screens were run in rich medium)
mild_r = tol[(tol["smf_rich"] > -0.5) & ~tol["essential"]].sort_values("mean_cv_qgi", ascending=False)
out["mild_rich_n_genes"] = len(mild_r)
out["mild_rich_acsf3_rank"] = int((mild_r["mean_cv_qgi"] > m3[GENE_ID]).sum() + 1)

# ---------------------------------------------------------------- mechanism comparators in the complex V screens
comp = ["SDHA", "SDHB", "SDHC", "SDHD", "SDHAF2", "MCAT", "OXSM", "MECR", "MLYCD", "ACSF3", "TIMM21"]
crow = []
pct_all = m3.rank(pct=True) * 100
for g in comp:
    i = id_of.get(g)
    if i is None or i not in QG.index:
        print(f"WARNING comparator {g} not in the query screens", flush=True)
        continue
    rr = {"gene": g, "mean_cv_qgi": float(m3[i]), "pct_mean_cv_qgi": float(pct_all[i]),
          "smf_min": float(smf_min.get(i, np.nan)), "smf_rich": float(smf_rich.get(i, np.nan)),
          "essential": g in ess_sym}
    for qn in CV_QUERIES:
        rr[f"qgi_{qn}"], rr[f"fdr_{qn}"] = float(QG.loc[i, qn]), float(FD.loc[i, qn])
    crow.append(rr)
cmp_ = pd.DataFrame(crow)
cmp_.to_csv(RES / "mechanism_comparators.tsv", sep="\t", index=False, float_format="%.6g")
for _, r in cmp_.iterrows():
    out[f"cmp_{r['gene']}_mean_cv_qgi"] = float(r["mean_cv_qgi"])
    out[f"cmp_{r['gene']}_pct"] = float(r["pct_mean_cv_qgi"])
    for qn in CV_QUERIES:
        out[f"cmp_{r['gene']}_{qn}_qgi"] = float(r[f"qgi_{qn}"])
        out[f"cmp_{r['gene']}_{qn}_fdr"] = float(r[f"fdr_{qn}"])
out["n_genes_mean_cv"] = int(m3.notna().sum())

# ---------------------------------------------------------------- interaction-profile neighbours of ACSF3
a = QG.loc[GENE_ID]
ok = a.notna()
Qs = QG.loc[:, ok]
Qs = Qs[Qs.notna().sum(axis=1) >= 0.9 * ok.sum()]
Z = Qs.sub(Qs.mean(axis=1), axis=0)
za = Z.loc[GENE_ID]
r = (Z.mul(za, axis=1).sum(axis=1) / np.sqrt((Z ** 2).sum(axis=1) * (za ** 2).sum())).drop(GENE_ID)
r = r.sort_values(ascending=False)
nb = pd.DataFrame({"symbol": [sym.get(i, i) for i in r.index[:20]], "r": r.values[:20],
                   "mitocarta": r.index[:20].isin(mc_ids)})
nb.to_csv(RES / "profile_neighbours_top20.tsv", sep="\t", index=False, float_format="%.6g")
out["profile_n_genes"] = int(len(r))
out["profile_top3"] = nb["symbol"].head(3).tolist()
out["profile_top3_r"] = nb["r"].head(3).tolist()
out["profile_top10_n_mitocarta"] = int(nb["mitocarta"].head(10).sum())

# ---------------------------------------------------------------- K562 screens of To et al. 2019 (z scores)
trows = []
for sid, drug in TO2019.items():
    d = load_screen(sid)
    g = d.groupby("IDENTIFIER_ID")["SCORE.1"].mean().dropna()
    if GENE_ID not in g.index:
        raise ValueError(f"ACSF3 absent from To 2019 screen {sid}")
    z = float(g[GENE_ID])
    cz = g[g.index.isin(ci_ids)]
    trows.append({"screen_id": sid, "drug": drug, "acsf3_z": z, "acsf3_rank_desc": int((g > z).sum() + 1),
                  "n_genes": len(g), "acsf3_hit": "YES" in set(d.loc[d["IDENTIFIER_ID"] == GENE_ID, "HIT"]),
                  "ci_n": len(cz), "ci_median_z": float(cz.median()), "ci_n_z_gt2": int((cz > 2).sum()),
                  "ndufa9_z": float(g.get(id_of.get("NDUFA9"), np.nan))})
to = pd.DataFrame(trows)
to.to_csv(RES / "to2019_k562.tsv", sep="\t", index=False, float_format="%.6g")
o = to[to["drug"] == "Oligomycin"].iloc[0]
for k in ("acsf3_z", "acsf3_rank_desc", "n_genes", "ci_n", "ci_median_z", "ci_n_z_gt2", "ndufa9_z"):
    out[f"to_oligo_{k}"] = o[k].item() if hasattr(o[k], "item") else o[k]
out["to_oligo_acsf3_hit"] = bool(o["acsf3_hit"])
others = to[to["drug"] != "Oligomycin"]
out["to_other_acsf3_z_min"], out["to_other_acsf3_z_max"] = float(others["acsf3_z"].min()), float(others["acsf3_z"].max())
out["to_n_acsf3_hits"] = int(to["acsf3_hit"].sum())
out["to_threshold_hi"], out["to_threshold_lo"] = 4.8, -2.4   # BioGRID ORCS hit criteria for these screens

# ---------------------------------------------------------------- K562 galactose screen of Arroyo et al. 2016
ga = load_screen(ARROYO_SCREEN)
a3 = ga[ga["IDENTIFIER_ID"] == GENE_ID].iloc[0]
out["arroyo_acsf3_rank"] = float(a3["SCORE.1"])
out["arroyo_acsf3_p"] = float(a3["SCORE.2"])
out["arroyo_acsf3_fdr"] = float(a3["SCORE.3"])
out["arroyo_acsf3_hit"] = a3["HIT"] == "YES"
out["arroyo_n_unique_symbols"] = int(ga["OFFICIAL_SYMBOL"].nunique())
out["arroyo_n_hits"] = int((ga["HIT"] == "YES").sum())

(RES / "numbers_01.json").write_text(json.dumps(out, indent=1, sort_keys=True, default=str) + "\n")
print(json.dumps(out, indent=1, sort_keys=True, default=str))
