#!/usr/bin/env python3
"""Step 01: every computation for the page.

Inputs (fetched by fetch_data.sh): BioGRID ORCS 2.0.19 (the 222 query screens and the wild-type screen of Billmann et
al. 2026, plus the release's other human screens for a hit count), Billmann et al. 2026 Data S1, S4 and S17, and
DepMap 24Q4 Chronos gene effects. Writes results/*.tsv and results/numbers_01.json.

Genes are keyed by the screen files' IDENTIFIER_ID (Entrez Gene ID for almost all rows); the six identifiers listed
twice in every Billmann screen (AMBIGUOUS rows) are averaged (qGI, log2 fold change) or take the smaller FDR. The
TAFAZZIN placeholder identifier is replaced in common.load_screen; query genes are keyed by the Entrez Gene ID in their
screen's condition name.
Interaction calls follow the source paper: qGI > 0.3 or < -0.3; significance at FDR < 0.05 unless stated.
"""
import json

import numpy as np
import pandas as pd
from scipy import stats

import os

from common import (APOPTOSIS_NAMED, DEPMAP, DL, GENE, GPI_GENES, GPI_QUERIES, MECHANISM, OTHER_PIGO_ONLY, PMID,
                    PRO_APOPTOTIC, RES, S4_GPI_SCREENS, WT_FITNESS_GENES, WT_SCREEN, load_screen, orcs_index,
                    query_entrez, read_sheet, screen_path)

RES.mkdir(exist_ok=True)
out = {}
SEED = 20261225
STRONG = 0.6          # strong suppressor of PIGO loss: qGI >= 0.6 at FDR < 0.05 (about twice the paper's 0.3 cut-off)

# ---------------------------------------------------------------- BioGRID ORCS: the Billmann screens
idx = orcs_index()
bill = idx[idx["SOURCE_ID"].astype(str) == PMID].copy()
if len(bill) != 223:
    raise ValueError(f"expected 223 Billmann screens (222 queries + wild type), found {len(bill)}")
q = bill[bill["SCREEN_ID"] != WT_SCREEN].copy()
q["query"] = q["CONDITION_NAME"].str.extract(r"Mutation:\s*(\S+)")[0]
if q["query"].isna().any() or q["query"].duplicated().any() or len(q) != 222:
    raise ValueError("query names missing or duplicated in the Billmann screens")
q["query_entrez"] = query_entrez(q["CONDITION_NAME"])
sid_of = dict(zip(q["query"], q["SCREEN_ID"].astype(int)))
qent = dict(zip(q["query"], q["query_entrez"]))
out["n_query_screens"] = len(q)
for g in GPI_QUERIES:
    out[f"orcs_screen_{g}"] = sid_of[g]

wt = load_screen(WT_SCREEN)
smf_min = wt.groupby("IDENTIFIER_ID")["SCORE.1"].mean()     # wild-type log2 fold change, minimal medium
smf_rich = wt.groupby("IDENTIFIER_ID")["SCORE.3"].mean()    # wild-type log2 fold change, rich medium
sym = dict(zip(wt["IDENTIFIER_ID"], wt["OFFICIAL_SYMBOL"]))

QG, FD, LQ = {}, {}, {}
ndup = 0
dup_ids = set()
for qn, sid in sorted(sid_of.items()):
    d = load_screen(sid)
    ndup += int(d["IDENTIFIER_ID"].duplicated().sum())
    dup_ids |= set(d.loc[d["IDENTIFIER_ID"].duplicated(), "IDENTIFIER_ID"])
    g = d.groupby("IDENTIFIER_ID").agg(qgi=("SCORE.1", "mean"), fdr=("SCORE.2", "min"), lfc=("SCORE.3", "mean"))
    QG[qn], FD[qn], LQ[qn] = g["qgi"], g["fdr"], g["lfc"]
    for i, s in zip(d["IDENTIFIER_ID"], d["OFFICIAL_SYMBOL"]):
        sym.setdefault(i, s)
QG, FD, LQ = pd.DataFrame(QG), pd.DataFrame(FD), pd.DataFrame(LQ)
QG, FD, LQ = QG.sort_index(), FD.sort_index(), LQ.sort_index()
out["n_genes"] = int(QG.shape[0])
out["n_duplicate_identifier_rows"] = ndup
out["n_duplicated_identifiers"] = len(dup_ids)
print(f"query matrix {QG.shape}; duplicated identifier rows averaged: {ndup}", flush=True)
id_of, clash = {}, set()
for i, s_ in sorted(sym.items()):
    if s_ in id_of and id_of[s_] != i:
        clash.add(s_)
    id_of.setdefault(s_, i)
out["n_symbols_with_two_identifiers"] = len(clash)
bad = {k: (v, id_of[k]) for k, v in qent.items() if k in id_of and k not in clash and id_of[k] != v}
if bad:
    raise ValueError(f"query Entrez IDs in the condition names disagree with the screen identifiers: {bad}")
GID = id_of[GENE]
out["tmem39a_entrez"] = GID


def gid(s):
    if s not in id_of or s in clash:
        raise KeyError(f"gene {s} not in the Billmann screens, or listed under two identifiers")
    return id_of[s]


# Data S1: medium and clone of each query screen
s1 = read_sheet(DL / "billmann" / "File_S1.xlsx", "Query and screen summary")
s1nr = s1[pd.to_numeric(s1["In NonRedundant Dataset"]) == 1].copy()
if s1nr["Query Gene"].duplicated().any():
    raise ValueError("Data S1 non-redundant set has more than one screen per query")
s1nr = s1nr.set_index("Query Gene")
missing = sorted(set(q["query"]) - set(s1nr.index))
if missing:
    raise ValueError(f"queries without a Data S1 non-redundant row: {missing}")
medium = s1nr.loc[QG.columns, "Media.type"]
if not set(medium) <= {"min", "rich"}:
    raise ValueError(f"unexpected media: {set(medium)}")
s1gpi = s1[s1["Query Gene"].isin(GPI_QUERIES)].copy()
s1gpi[["Query Gene", "GIN_ID", "Media.type", "Cell Line ID", "Virus Batch Number", "Query Description",
       "In Complete Dataset", "In NonRedundant Dataset", "Pass QC"]].sort_values("GIN_ID").to_csv(
    RES / "gpi_query_screens_s1.tsv", sep="\t", index=False)
for g in GPI_QUERIES:
    out[f"medium_{g}"] = str(s1nr.loc[g, "Media.type"])
    out[f"allele_{g}"] = str(s1nr.loc[g, "Query Description"])
out["n_s1_screens_PIGT"] = int((s1["Query Gene"] == "PIGT").sum())
out["n_s1_screens_PIGO"] = int((s1["Query Gene"] == "PIGO").sum())


def query_fitness(qn):
    """Wild-type log2 fold change of the query gene in the medium of its screen, keyed by the Entrez Gene ID in the
    screen's condition name (NaN if that identifier is not in the wild-type screen)."""
    return float((smf_rich if medium[qn] == "rich" else smf_min).get(qent[qn], np.nan))


qfit = pd.Series({qn: query_fitness(qn) for qn in QG.columns})
out["n_queries_without_fitness"] = int(qfit.isna().sum())
out["queries_without_fitness"] = sorted(qfit.index[qfit.isna()])
print(f"WARNING: no wild-type fitness for {out['queries_without_fitness']} (query identifier not in the wild-type "
      f"screen)", flush=True)

# ---------------------------------------------------------------- TMEM39A across the 222 query screens
prof = pd.DataFrame({"query": QG.columns, "screen_id": [sid_of[c] for c in QG.columns], "medium": medium.values,
                     "qgi": QG.loc[GID].values, "fdr": FD.loc[GID].values, "lfc_in_query": LQ.loc[GID].values,
                     "query_fitness": qfit.values})
prof = prof.sort_values(["qgi", "query"], ascending=[False, True]).reset_index(drop=True)
prof["rank_desc"] = np.arange(1, len(prof) + 1)
prof.to_csv(RES / "tmem39a_profile.tsv", sep="\t", index=False, float_format="%.6g")
P = prof.set_index("query")
for g in GPI_QUERIES + ["PTAR1", "EIF4H"]:
    out[f"tmem39a_{g}_qgi"] = float(P.loc[g, "qgi"])
    out[f"tmem39a_{g}_fdr"] = float(P.loc[g, "fdr"])
    out[f"tmem39a_{g}_lfc_in_query"] = float(P.loc[g, "lfc_in_query"])
    out[f"tmem39a_{g}_query_rank"] = int(P.loc[g, "rank_desc"])
pos_std = prof[(prof["qgi"] > 0.3) & (prof["fdr"] < 0.05)]
neg_std = prof[(prof["qgi"] < -0.3) & (prof["fdr"] < 0.05)]
out["tmem39a_n_pos_std_fdr05"] = len(pos_std)
out["tmem39a_n_neg_std_fdr05"] = len(neg_std)
out["tmem39a_pos_std_fdr05_queries"] = sorted(pos_std["query"])
out["tmem39a_neg_std_fdr05_queries"] = sorted(neg_std["query"])
out["tmem39a_n_any_fdr05"] = int((prof["fdr"] < 0.05).sum())
out["tmem39a_any_fdr05_queries"] = sorted(prof.loc[prof["fdr"] < 0.05, "query"])
out["tmem39a_n_std_fdr01"] = int(((prof["qgi"].abs() > 0.3) & (prof["fdr"] < 0.1)).sum())
out["tmem39a_second_query"] = str(prof.loc[1, "query"])
out["tmem39a_second_qgi"] = float(prof.loc[1, "qgi"])
out["tmem39a_second_fdr"] = float(prof.loc[1, "fdr"])
out["tmem39a_pigo_over_second"] = out["tmem39a_PIGO_qgi"] / out["tmem39a_second_qgi"]

# wild-type fitness of TMEM39A
out["tmem39a_wt_lfc_min"] = float(smf_min[GID])
out["tmem39a_wt_lfc_rich"] = float(smf_rich[GID])
out["tmem39a_wt_hit"] = bool((wt.loc[wt["IDENTIFIER_ID"] == GID, "HIT"] == "YES").any())

# ---------------------------------------------------------------- the PIGO screen
po = pd.DataFrame({"qgi": QG["PIGO"], "fdr": FD["PIGO"], "lfc_in_pigo": LQ["PIGO"],
                   "qgi_PIGT": QG["PIGT"], "fdr_PIGT": FD["PIGT"], "qgi_PIGA": QG["PIGA"], "fdr_PIGA": FD["PIGA"],
                   "wt_lfc_min": smf_min.reindex(QG.index), "wt_lfc_rich": smf_rich.reindex(QG.index)})
po.insert(0, "symbol", [sym.get(i, i) for i in po.index])
po = po.dropna(subset=["qgi"])
out["pigo_n_genes_scored"] = len(po)
po = po.sort_values(["qgi", "symbol"], ascending=[False, True])
po["rank_desc"] = np.arange(1, len(po) + 1)
out["tmem39a_pigo_rank"] = int(po.loc[GID, "rank_desc"])
out["pigo_top1_symbol"] = str(po["symbol"].iloc[0])
out["pigo_top1_qgi"] = float(po["qgi"].iloc[0])
out["pigo_n_pos_std_fdr05"] = int(((po["qgi"] > 0.3) & (po["fdr"] < 0.05)).sum())
out["pigo_n_neg_std_fdr05"] = int(((po["qgi"] < -0.3) & (po["fdr"] < 0.05)).sum())
for qn in GPI_QUERIES + ["BCL2"]:
    out[f"{qn}_screen_n_std_fdr01"] = int(((QG[qn].abs() > 0.3) & (FD[qn] < 0.1)).sum())
    out[f"{qn}_screen_n_pos_std_fdr05"] = int(((QG[qn] > 0.3) & (FD[qn] < 0.05)).sum())
n_std_all = ((QG.abs() > 0.3) & (FD < 0.1)).sum()
out["median_screen_n_std_fdr01"] = float(n_std_all.median())
out["pigo_screen_rank_by_n_std"] = int((n_std_all > n_std_all["PIGO"]).sum() + 1)

follow = [GENE] + APOPTOSIS_NAMED + OTHER_PIGO_ONLY + GPI_GENES + MECHANISM + ["ROCK2", "DAPK3", "MAPK8", "MAP2K7"]
for g in follow:
    i = gid(g)
    for col in ("qgi", "fdr", "lfc_in_pigo", "qgi_PIGT", "fdr_PIGT", "qgi_PIGA", "fdr_PIGA", "wt_lfc_min"):
        out[f"pigo_{g}_{col}"] = float(po.loc[i, col])
    out[f"pigo_{g}_rank"] = int(po.loc[i, "rank_desc"])
po.head(60).to_csv(RES / "pigo_top60.tsv", sep="\t", float_format="%.6g", index_label="identifier")
po[["symbol", "qgi", "fdr", "qgi_PIGT", "fdr_PIGT", "qgi_PIGA", "fdr_PIGA", "rank_desc"]].to_csv(
    RES / "pigo_pigt_piga_all_genes.tsv", sep="\t", float_format="%.5g", index_label="identifier")

# ---------------------------------------------------------------- Data S17: double-mutant fitness, suppression
s17 = read_sheet(DL / "billmann" / "File_S17.xlsx", "Suppression scores")
for c in ("qGI_score", "FDR", "Library_SMF_minimal", "Library_SMF_rich", "Query_SMF_minimal", "Query_SMF_rich",
          "Suppression score"):
    s17[c] = pd.to_numeric(s17[c], errors="raise").astype(float)
out["s17_n_rows"] = len(s17)
out["s17_n_suppression_gt0p5"] = int((s17["Suppression score"] > 0.5).sum())
s17["medium"] = s17["Query cell line"].str.rsplit("_", n=1).str[1]
lib = np.where(s17["medium"] == "rich", s17["Library_SMF_rich"], s17["Library_SMF_minimal"])
qry = np.where(s17["medium"] == "rich", s17["Query_SMF_rich"], s17["Query_SMF_minimal"])
s17["DMF"] = lib + qry + s17["qGI_score"]
smin = np.minimum(lib, qry)
s17["S_recomputed"] = np.where((smin < -0.9) & (smin < s17["DMF"]), (s17["DMF"] - smin) / np.abs(smin), 0.0)
out["s17_max_abs_diff_recomputed"] = float((s17["S_recomputed"] - s17["Suppression score"]).abs().max())
if out["s17_max_abs_diff_recomputed"] > 1e-6:
    raise ValueError(f"suppression scores not reproduced: {out['s17_max_abs_diff_recomputed']}")
s17["lib_smf"], s17["query_smf"] = lib, qry
sp = s17[s17["Query_gene"] == "PIGO"].sort_values(["Suppression score", "Library_gene"], ascending=[False, True])
sp = sp.reset_index(drop=True)
sp["rank_by_S"] = np.arange(1, len(sp) + 1)
out["s17_pigo_n_rows"] = len(sp)
out["s17_pigo_n_gt0p5"] = int((sp["Suppression score"] > 0.5).sum())
sp[["Library_gene", "Query cell line", "qGI_score", "FDR", "lib_smf", "query_smf", "DMF", "Suppression score",
    "rank_by_S"]].to_csv(RES / "pigo_suppression_s17.tsv", sep="\t", index=False, float_format="%.6g")
for g in [GENE] + APOPTOSIS_NAMED + OTHER_PIGO_ONLY + ["ROCK2"]:
    r = sp[sp["Library_gene"] == g]
    if len(r) != 1:
        raise ValueError(f"Data S17: expected one PIGO row for {g}, found {len(r)}")
    r = r.iloc[0]
    out[f"s17_pigo_{g}_S"] = float(r["Suppression score"])
    out[f"s17_pigo_{g}_rank_by_S"] = int(r["rank_by_S"])
    out[f"s17_pigo_{g}_DMF"] = float(r["DMF"])
    out[f"s17_pigo_{g}_lib_smf"] = float(r["lib_smf"])
    out[f"s17_pigo_{g}_qgi"] = float(r["qGI_score"])
out["s17_pigo_query_smf"] = float(sp["query_smf"].iloc[0])
out["tmem39a_pigo_expected_dmf"] = out["s17_pigo_TMEM39A_lib_smf"] + out["s17_pigo_query_smf"]
diff = abs(out["s17_pigo_TMEM39A_qgi"] - out["tmem39a_PIGO_qgi"])
if diff > 0.001:
    raise ValueError(f"Data S17 and ORCS disagree on TMEM39A-PIGO qGI by {diff}")

# ---------------------------------------------------------------- Data S4: all screens of the GPI queries
s4cols = ["Gene.symbol"] + list(S4_GPI_SCREENS)
S4 = {}
for sheet in ("qGI_scores", "qGI_FDR", "queries_lfc"):
    df = read_sheet(DL / "billmann" / "File_S4.xlsx", sheet, keep=s4cols)
    df = df.set_index("Gene.symbol")
    df = df.apply(pd.to_numeric, errors="coerce").astype(float)
    S4[sheet] = df.groupby(level=0).mean() if sheet != "qGI_FDR" else df.groupby(level=0).min()
    print(f"Data S4 {sheet}: {df.shape}", flush=True)
s4 = pd.concat({k: v for k, v in S4.items()}, axis=1)
# integrity: the non-redundant GPI screens in Data S4 equal the ORCS deposit (the identifiers listed twice in ORCS,
# whose two rows are two different genes in Data S4, are left out of the comparison)
for col, qn in (("PIGO_123_min", "PIGO"), ("PIGA_330_rich", "PIGA"), ("PIGT_171_min", "PIGT")):
    keep_ids = [i for i in QG.index if i not in dup_ids]
    o = pd.Series(QG.loc[keep_ids, qn].values, index=[sym.get(i, i) for i in keep_ids]).groupby(level=0).mean()
    common = o.index.intersection(S4["qGI_scores"].index)
    dd = (o[common] - S4["qGI_scores"].loc[common, col]).abs()
    out[f"s4_vs_orcs_{qn}_n_common"] = int(dd.notna().sum())
    out[f"s4_vs_orcs_{qn}_max_abs_diff"] = float(dd.max())
    if dd.max() > 0.0015:
        raise ValueError(f"Data S4 {col} differs from ORCS {qn} by {dd.max()}")
rows = []
for col, label in S4_GPI_SCREENS.items():
    v = pd.DataFrame({"qgi": S4["qGI_scores"][col], "fdr": S4["qGI_FDR"][col], "lfc": S4["queries_lfc"][col]})
    v = v.dropna(subset=["qgi"]).sort_values("qgi", ascending=False)
    v["rank_desc"] = np.arange(1, len(v) + 1)
    out[f"s4_{col}_n_genes"] = len(v)
    out[f"s4_{col}_n_std_fdr01"] = int(((v["qgi"].abs() > 0.3) & (v["fdr"] < 0.1)).sum())
    for g in [GENE] + APOPTOSIS_NAMED + OTHER_PIGO_ONLY + GPI_GENES:
        if g not in v.index:
            raise KeyError(f"{g} not in Data S4 column {col}")
        r = v.loc[g]
        rows.append({"screen": col, "query": label, "gene": g, "qgi": r["qgi"], "fdr": r["fdr"],
                     "lfc_in_query": r["lfc"], "rank_desc": int(r["rank_desc"])})
        out[f"s4_{col}_{g}_qgi"] = float(r["qgi"])
        out[f"s4_{col}_{g}_fdr"] = float(r["fdr"])
gs4 = pd.DataFrame(rows)
gs4.to_csv(RES / "gpi_screens_selected_genes.tsv", sep="\t", index=False, float_format="%.6g")

# ---------------------------------------------------------------- strong PIGO suppressors split by PIGT response
strong = po[(po["qgi"] >= STRONG) & (po["fdr"] < 0.05)].copy()
strong["qgi_PIGT_rich"] = [float(S4["qGI_scores"]["PIGT_403_rich"].get(s, np.nan)) for s in strong["symbol"]]
strong["fdr_PIGT_rich"] = [float(S4["qGI_FDR"]["PIGT_403_rich"].get(s, np.nan)) for s in strong["symbol"]]
strong["pigt_suppressed"] = (strong["qgi_PIGT"] > 0.3) & (strong["fdr_PIGT"] < 0.05)
other_q = [c for c in QG.columns if c not in GPI_QUERIES]
out["n_non_gpi_screens"] = len(other_q)
strong["n_other_screens_fdr05"] = [int((FD.loc[i, other_q] < 0.05).sum()) for i in strong.index]
strong["n_other_screens_pos_std_fdr05"] = [int(((QG.loc[i, other_q] > 0.3) & (FD.loc[i, other_q] < 0.05)).sum())
                                           for i in strong.index]
strong.to_csv(RES / "pigo_strong_suppressors.tsv", sep="\t", float_format="%.6g", index_label="identifier")
out["strong_threshold"] = STRONG
out["n_strong_pigo"] = len(strong)
out["n_strong_pigo_also_pigt"] = int(strong["pigt_suppressed"].sum())
out["n_strong_pigo_only"] = int((~strong["pigt_suppressed"]).sum())
out["strong_pigo_also_pigt_symbols"] = sorted(strong.loc[strong["pigt_suppressed"], "symbol"])
out["strong_median_other_screens_fdr05"] = float(strong["n_other_screens_fdr05"].median())
out["tmem39a_other_screens_fdr05"] = int(strong.loc[GID, "n_other_screens_fdr05"])
out["strong_n_le_tmem39a_other"] = int((strong["n_other_screens_fdr05"] <= out["tmem39a_other_screens_fdr05"]).sum())
out["strong_symbols_le_tmem39a_other"] = sorted(strong.loc[strong["n_other_screens_fdr05"]
                                                           <= out["tmem39a_other_screens_fdr05"], "symbol"])

# promiscuity of the named suppressors across the 222 screens
prom = []
for g in [GENE] + APOPTOSIS_NAMED + OTHER_PIGO_ONLY + GPI_GENES + ["ROCK2", "DAPK3"]:
    i = gid(g)
    pos = (QG.loc[i] > 0.3) & (FD.loc[i] < 0.05)
    prom.append({"gene": g, "n_pos_std_fdr05": int(pos.sum()), "queries": ",".join(sorted(QG.columns[pos]))})
    out[f"n_pos_screens_{g}"] = int(pos.sum())
pd.DataFrame(prom).to_csv(RES / "suppressor_promiscuity.tsv", sep="\t", index=False)

# ---------------------------------------------------------------- pro-apoptotic gene set across the 222 screens
present = [g for g in PRO_APOPTOTIC if g in id_of and g not in clash and id_of[g] in QG.index]
out["apop_set_absent"] = [g for g in PRO_APOPTOTIC if g not in present]
out["apop_set_n"] = len(present)
out["apop_set_genes"] = present
A = QG.loc[[gid(g) for g in present]]
apop = pd.DataFrame({"query": QG.columns, "mean_qgi": A.mean().values,
                     "n_pos_fdr05": ((A > 0) & (FD.loc[A.index] < 0.05)).sum().values,
                     "query_fitness": qfit.values})
apop = apop.sort_values(["mean_qgi", "query"], ascending=[False, True]).reset_index(drop=True)
apop["rank_desc"] = np.arange(1, len(apop) + 1)
apop.to_csv(RES / "apoptosis_set_by_screen.tsv", sep="\t", index=False, float_format="%.6g")
AP = apop.set_index("query")
for qn in GPI_QUERIES + ["BCL2"]:
    out[f"apop_{qn}_mean_qgi"] = float(AP.loc[qn, "mean_qgi"])
    out[f"apop_{qn}_rank"] = int(AP.loc[qn, "rank_desc"])
    out[f"apop_{qn}_n_pos_fdr05"] = int(AP.loc[qn, "n_pos_fdr05"])
out["apop_top_queries"] = apop["query"].head(6).tolist()
out["apop_median_mean_qgi"] = float(apop["mean_qgi"].median())
# random gene sets of the same size within the PIGO screen
rng = np.random.default_rng(SEED)
vals = QG["PIGO"].dropna().values
obs = float(A["PIGO"].mean())
draws = np.array([vals[rng.choice(len(vals), len(present), replace=False)].mean() for _ in range(100000)])
out["apop_pigo_random_n"] = len(draws)
out["apop_pigo_random_p"] = float(((draws >= obs).sum() + 1) / (len(draws) + 1))
out["apop_pigt_random_p"] = float(((np.array([QG["PIGT"].dropna().values[rng.choice(QG["PIGT"].notna().sum(),
                                   len(present), replace=False)].mean() for _ in range(100000)])
                                   >= float(A["PIGT"].mean())).sum() + 1) / 100001)
# leave-one-out: rank of the PIGO screen when each gene is dropped
loo = []
for g in present:
    keep = [id_of[x] for x in present if x != g]
    m = QG.loc[keep].mean()
    loo.append({"dropped": g, "pigo_rank": int((m > m["PIGO"]).sum() + 1), "pigo_mean": float(m["PIGO"])})
loo = pd.DataFrame(loo)
loo.to_csv(RES / "apoptosis_set_leave_one_out.tsv", sep="\t", index=False, float_format="%.6g")
out["apop_loo_pigo_rank_min"] = int(loo["pigo_rank"].min())
out["apop_loo_pigo_rank_max"] = int(loo["pigo_rank"].max())
keep = [id_of[x] for x in present if x not in ("BAK1", "BBC3", "HRK")]
m = QG.loc[keep].mean()
out["apop_wo_bak1_bbc3_hrk_pigo_rank"] = int((m > m["PIGO"]).sum() + 1)
out["apop_wo_bak1_bbc3_hrk_n"] = len(keep)
for g in present:
    out[f"apop_gene_{g}_pigo_qgi"] = float(QG.loc[id_of[g], "PIGO"])
    out[f"apop_gene_{g}_pigt_qgi"] = float(QG.loc[id_of[g], "PIGT"])
    out[f"apop_gene_{g}_piga_qgi"] = float(QG.loc[id_of[g], "PIGA"])

# the same set in every Data S4 screen of the GPI queries (includes the second PIGT screen)
for col in S4_GPI_SCREENS:
    v = S4["qGI_scores"][col].reindex(present)
    if v.isna().any():
        print(f"WARNING: Data S4 {col}: no value for {sorted(v.index[v.isna()])}", flush=True)
    out[f"apop_s4_{col}_mean_qgi"] = float(v.mean())

# named suppressors across the GPI screens and the BCL2 screen (the apoptosis positive control)
mx = []
for g in [GENE] + APOPTOSIS_NAMED + OTHER_PIGO_ONLY + GPI_GENES:
    i = gid(g)
    row = {"gene": g}
    for qn in ("PIGO", "PIGT", "PIGA", "BCL2"):
        row[f"qgi_{qn}"], row[f"fdr_{qn}"] = float(QG.loc[i, qn]), float(FD.loc[i, qn])
    row["qgi_PIGT_second"] = float(S4["qGI_scores"]["PIGT_403_rich"][g])
    row["fdr_PIGT_second"] = float(S4["qGI_FDR"]["PIGT_403_rich"][g])
    mx.append(row)
    out[f"bcl2_{g}_qgi"], out[f"bcl2_{g}_fdr"] = row["qgi_BCL2"], row["fdr_BCL2"]
pd.DataFrame(mx).to_csv(RES / "named_suppressors_matrix.tsv", sep="\t", index=False, float_format="%.6g")
out["medium_BCL2"] = str(medium["BCL2"])
out["bcl2_query_fitness"] = float(qfit["BCL2"])

# ---------------------------------------------------------------- the authors' non-specific centroid signatures
# Billmann et al. flagged two groups of query screens whose shared profiles may not reflect the query mutation
# (Data S1, "Centroid Signature"). The BCL2 control screen belongs to centroid 1, so we check whether the PIGO screen
# resembles either signature and whether the TMEM39A and apoptosis results survive projecting each one out.
cent_of = s1nr["Centroid Signature"].reindex(QG.columns)
cent_of = cent_of.where(cent_of.isin(["Centroid 1 signature", "Centroid 2 signature"]))
cen_rows = []
for k, name in ((1, "Centroid 1 signature"), (2, "Centroid 2 signature")):
    mem = sorted(cent_of.index[cent_of == name])
    out[f"centroid{k}_members"] = mem
    for qn in ["PIGO", "PIGT", "PIGA", "BCL2"]:
        # a screen that belongs to the group is compared with the shared profile of the other members only,
        # so that its own profile does not inflate the overlap
        c = QG[[m for m in mem if m != qn]].mean(axis=1).fillna(0)
        u = c / np.linalg.norm(c)
        v = QG[qn].fillna(0)
        proj = float(u @ v)
        corr = v - u * proj
        row = {"centroid": k, "query": qn, "query_in_centroid": qn in mem, "cosine": proj / float(np.linalg.norm(v)),
               "tmem39a_qgi": float(QG.loc[GID, qn]), "tmem39a_qgi_corrected": float(corr[GID]),
               "apop_mean": float(QG.loc[A.index, qn].mean()), "apop_mean_corrected": float(corr[A.index].mean())}
        cen_rows.append(row)
        for key in ("cosine", "tmem39a_qgi_corrected", "apop_mean_corrected"):
            out[f"centroid{k}_{qn}_{key}"] = row[key]
    out[f"centroid{k}_tmem39a_pct"] = float(QG[mem].mean(axis=1).rank(pct=True)[GID] * 100)
pd.DataFrame(cen_rows).to_csv(RES / "centroid_check.tsv", sep="\t", index=False, float_format="%.6g")
out["pigo_in_centroid"] = bool(pd.notna(cent_of["PIGO"]))
noncen = apop[~apop["query"].isin(cent_of.index[cent_of.notna()])].reset_index(drop=True)
out["apop_pigo_rank_noncentroid"] = int(noncen.index[noncen["query"] == "PIGO"][0] + 1)
out["n_noncentroid_queries"] = len(noncen)
out["apop_top6_in_centroid"] = sorted(q for q in apop["query"].head(6) if pd.notna(cent_of[q]))

# ---------------------------------------------------------------- slow-growth artefact
oth = prof[~prof["query"].isin(["PIGO"])].dropna(subset=["query_fitness"])
rho, p = stats.spearmanr(oth["qgi"], oth["query_fitness"])
out["tmem39a_qgi_vs_query_fitness_rho"] = float(rho)
out["tmem39a_qgi_vs_query_fitness_p"] = float(p)
out["tmem39a_qgi_vs_query_fitness_n"] = len(oth)
sick = oth[oth["query_fitness"] <= query_fitness("PIGO")]
out["n_queries_as_sick_as_pigo"] = len(sick)
out["tmem39a_max_qgi_sick_queries"] = float(sick["qgi"].max())
out["tmem39a_max_qgi_sick_query"] = str(sick.sort_values("qgi", ascending=False)["query"].iloc[0])
out["n_sick_queries_tmem39a_gt0p6_fdr05"] = int(((sick["qgi"] > 0.6) & (sick["fdr"] < 0.05)).sum())
out["pigo_query_fitness"] = query_fitness("PIGO")
out["pigt_query_fitness"] = query_fitness("PIGT")
out["piga_query_fitness"] = query_fitness("PIGA")

# ---------------------------------------------------------------- wild-type fitness of GPI-pathway genes
wf = []
for g in WT_FITNESS_GENES:
    if g not in id_of:
        print(f"WARNING: {g} is not in the wild-type screen; left out of the fitness table", flush=True)
        continue
    i = id_of[g]
    wf.append({"gene": g, "wt_lfc_min": float(smf_min[i]), "wt_lfc_rich": float(smf_rich[i])})
    out[f"wt_{g}_min"] = float(smf_min[i])
    out[f"wt_{g}_rich"] = float(smf_rich[i])
pd.DataFrame(wf).to_csv(RES / "gpi_wt_fitness.tsv", sep="\t", index=False, float_format="%.6g")
out["wt_genome_median_min"] = float(smf_min.median())
out["wt_genome_median_rich"] = float(smf_rich.median())

# ---------------------------------------------------------------- DepMap 24Q4: is PIGO loss toxic elsewhere?
hdr = pd.read_csv(DEPMAP, nrows=0).columns
want = {c.split(" (")[0]: c for c in hdr if c.split(" (")[0] in ("PIGO", "PIGA", "PIGT", "PIGM", GENE)}
if len(want) != 5:
    raise KeyError(f"DepMap columns not found: {want}")
dm = pd.read_csv(DEPMAP, usecols=[hdr[0]] + list(want.values()), index_col=0)
dm.columns = [c.split(" (")[0] for c in dm.columns]
for g in dm.columns:
    v = dm[g].dropna()
    out[f"depmap_{g}_n"] = int(len(v))
    out[f"depmap_{g}_median"] = float(v.median())
    out[f"depmap_{g}_frac_lt_m0p5"] = float((v < -0.5).mean())
HAP1 = "ACH-002475"   # HAP1 in DepMap (Avana library; screened independently of Billmann et al.)
if HAP1 not in dm.index:
    raise KeyError("HAP1 (ACH-002475) not in DepMap CRISPRGeneEffect")
for g in dm.columns:
    v = dm[g].dropna()
    out[f"depmap_hap1_{g}"] = float(dm.loc[HAP1, g])
    out[f"depmap_hap1_{g}_rank_most_negative"] = int((v < dm.loc[HAP1, g]).sum() + 1)
both = dm[["PIGO", GENE]].dropna()
r, p = stats.spearmanr(both["PIGO"], both[GENE])
out["depmap_pigo_tmem39a_rho"], out["depmap_pigo_tmem39a_p"], out["depmap_pigo_tmem39a_n"] = float(r), float(p), len(both)
dm.describe().T.to_csv(RES / "depmap_gpi_summary.tsv", sep="\t", float_format="%.6g")

# ---------------------------------------------------------------- TMEM39A as a hit in the other ORCS human screens
others = idx[(idx["SOURCE_ID"].astype(str) != PMID) & (idx["ORGANISM_ID"].astype(str) == "9606")].copy()
if len(others) < 2000:
    raise ValueError(f"expected about 2,100 other human screens in the ORCS index, found {len(others)}")
out["orcs_n_other_human_screens"] = len(others)
measured, hits = {}, {}
trows = []
others = others.sort_values("SCREEN_ID")
if os.environ.get("BB_TEST_SLICE"):   # quick test of the code path only; never used for results
    others = others.head(int(os.environ["BB_TEST_SLICE"]))
for _, r in others.iterrows():
    sid = int(r["SCREEN_ID"])
    d = pd.read_csv(screen_path(sid), sep="\t", usecols=["IDENTIFIER_ID", "IDENTIFIER_TYPE", "HIT", "SCORE.1"],
                    dtype=str, low_memory=False)
    d = d[d["IDENTIFIER_TYPE"] == "ENTREZ_GENE"]
    ids = pd.unique(d["IDENTIFIER_ID"])
    hid = pd.unique(d.loc[d["HIT"] == "YES", "IDENTIFIER_ID"])
    for i in ids:
        measured[i] = measured.get(i, 0) + 1
    for i in hid:
        hits[i] = hits.get(i, 0) + 1
    t = d[d["IDENTIFIER_ID"] == GID]
    if len(t) and (t["HIT"] == "YES").any():
        trows.append({"screen_id": sid, "author": r["AUTHOR"], "cell_line": r["CELL_LINE"],
                      "condition": r["CONDITION_NAME"], "phenotype": r["PHENOTYPE"],
                      "library_type": r["LIBRARY_TYPE"], "score1_type": r["SCORE.1_TYPE"],
                      "score1": t["SCORE.1"].iloc[0], "n_hits_screen": int(len(hid)), "n_genes_screen": int(len(ids))})
hr = pd.DataFrame({"measured": pd.Series(measured), "hits": pd.Series(hits)}).fillna(0)
if GID not in hr.index:
    raise ValueError("TMEM39A was not measured in any other ORCS screen")
hr["rate"] = hr["hits"] / hr["measured"]
cov = hr[hr["measured"] >= 0.5 * hr["measured"].max()]
out["orcs_other_tmem39a_measured"] = int(hr.loc[GID, "measured"])
out["orcs_other_tmem39a_hits"] = int(hr.loc[GID, "hits"])
out["orcs_other_tmem39a_hit_rate"] = float(hr.loc[GID, "rate"])
out["orcs_other_n_genes_compared"] = len(cov)
out["orcs_other_median_hit_rate"] = float(cov["rate"].median())
out["orcs_other_median_hits"] = float(cov["hits"].median())
out["orcs_other_tmem39a_rate_pct"] = float((cov["rate"] < hr.loc[GID, "rate"]).mean() * 100)
pd.DataFrame(trows).to_csv(RES / "tmem39a_hits_other_orcs_screens.tsv", sep="\t", index=False)
out["orcs_other_tmem39a_hit_screens"] = len(trows)

with open(RES / "numbers_01.json", "w") as fh:
    json.dump(out, fh, indent=1, sort_keys=True, default=lambda x: x.item() if hasattr(x, "item") else str(x))
print(f"wrote {len(out)} values", flush=True)
