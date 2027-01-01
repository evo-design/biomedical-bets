#!/usr/bin/env python3
"""Step 02: every analysis behind the page.

Reads DATA/pafah1b2-garp/extract/ (step 01) and PUBLIC/data/depmap_24q4/CRISPRGeneEffect.csv.
Writes analysis/pafah1b2-garp/results/: small tables and numbers_02.json.

Definitions (Billmann et al. 2026, STAR Methods):
  qGI       quantitative genetic interaction score of a library gene in a query-knockout screen
  standard  interaction call: qGI > 0.3 (or < -0.3) and FDR < 0.1
  SMF       single-mutant fitness, a gene's log2 fold change in wild-type HAP1 screens of the same medium
  DMF       expected double-mutant fitness, SMF(library) + SMF(query) + qGI
  S         suppression score, (DMF - SMFmin) / |SMFmin| when SMFmin < -0.9 and SMFmin < DMF, else 0,
            where SMFmin is the lower of the two SMFs; S > 0.5 is the authors' cut-off for suppression
"""
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA, PUBLIC  # noqa: E402

EX = DATA / "pafah1b2-garp" / "extract"
RES = HERE / "results"
RES.mkdir(exist_ok=True)

FDR = 0.05            # significance used for counting interactions across screens
STD_Q, STD_F = 0.3, 0.1   # the authors' standard interaction call
STRONG = 1.0          # qGI threshold for a "strong" VPS52 suppressor in the specificity background
TARGET = "PAFAH1B2"
GARP = ["VPS52", "VPS54"]
MAIN = {"VPS52": "VPS52_241_rich", "VPS54": "VPS54_271_rich"}
REPS52 = ["VPS52_241_rich", "VPS52_268_rich", "VPS52_290_rich", "VPS52_293_rich", "VPS52_297_rich"]
PARALOGS = ["PAFAH1B3", "PAFAH1B1"]
GOLGI_Q = ["RIC1", "RGP1", "ARL1"]
LIPID = ["SPTLC1", "SPTLC2", "ETNK1", "SELENOI", "PCYT1A", "CHKA", "CEPT1"]
S4_ALIAS = {"SELENOI": "EPT1"}   # older symbol used in the Billmann tables
# Suppressors the paper names for each GARP query (Fig. S15A, cholesterol synthesis; Fig. S15B, sphingolipid synthesis)
NAMED = {
    "VPS52": {"cholesterol": ["SQLE", "LSS", "CYP51A1", "HSD17B7", "MSMO1", "NSDHL", "EBP", "SC5D", "DHCR7"],
              "sphingolipid": ["PITPNB", "DEGS1", "CERK", "ORMDL1"]},
    "VPS54": {"cholesterol": ["SQLE", "MSMO1", "EBP", "SC5D"],
              "sphingolipid": ["PITPNB", "CERK", "ORMDL1"]},
}
N = {}


def put(key, val):
    if isinstance(val, (np.floating, np.integer)):
        val = val.item()
    N[key] = val


# ================================================================ ORCS: 222 query screens
orcs = pd.read_parquet(EX / "orcs_long.parquet")
scr = pd.read_csv(EX / "orcs_screens.tsv", sep="\t")
put("n_query_screens", int(scr.shape[0]))
rows_per = orcs.groupby("orcs_id").size()
if rows_per.nunique() != 1:
    raise RuntimeError("ORCS screens differ in row count")
put("n_rows_per_screen", int(rows_per.iloc[0]))
dupsym = orcs.groupby(["orcs_id", "gene"]).size()
dupsym = sorted(dupsym[dupsym > 1].index.get_level_values(1).unique())
put("n_duplicated_symbols", len(dupsym))
print("symbols listed twice in each ORCS screen (averaged):", dupsym)
agg = orcs.groupby(["gene", "query"]).agg(qgi=("qgi", "mean"), fdr=("fdr", "min")).reset_index()
Q = agg.pivot(index="gene", columns="query", values="qgi")
F = agg.pivot(index="gene", columns="query", values="fdr")
if Q.isna().any().any():
    raise RuntimeError("missing qGI values in the ORCS matrix")
put("n_genes", int(Q.shape[0]))
queries = list(Q.columns)
nongarp = [q for q in queries if q not in GARP]
put("n_nongarp_screens", len(nongarp))
put("garp_queries_screened", sorted(q for q in queries if q in ("VPS50", "VPS51", "VPS52", "VPS53", "VPS54")))


def rank_desc(q, g):
    return int((Q[q] > Q.at[g, q]).sum()) + 1


# ---------------------------------------------------------------- PAFAH1B2 profile
prof = pd.DataFrame({"query": queries, "qgi": Q.loc[TARGET].values, "fdr": F.loc[TARGET].values})
pos = prof[(prof.qgi > 0) & (prof.fdr < FDR)].sort_values("qgi", ascending=False)
neg = prof[(prof.qgi < 0) & (prof.fdr < FDR)]
neg10 = prof[(prof.qgi < 0) & (prof.fdr < 0.10)]
put("pafah1b2_n_pos_fdr05", len(pos))
put("pafah1b2_pos_fdr05_queries", pos["query"].tolist())
put("pafah1b2_n_neg_fdr05", len(neg))
put("pafah1b2_n_neg_fdr10", len(neg10))
put("pafah1b2_neg_fdr10_queries", neg10["query"].tolist())
for q in GARP:
    put(f"pafah1b2_{q}_qgi", float(Q.at[TARGET, q]))
    put(f"pafah1b2_{q}_fdr", float(F.at[TARGET, q]))
    put(f"pafah1b2_{q}_rank", rank_desc(q, TARGET))
ng = prof[prof["query"].isin(nongarp)]
top_ng = ng.sort_values("qgi", ascending=False).iloc[0]
put("pafah1b2_top_nongarp_query", top_ng["query"])
put("pafah1b2_top_nongarp_qgi", float(top_ng.qgi))
put("pafah1b2_top_nongarp_fdr", float(top_ng.fdr))
low = prof.sort_values("qgi").iloc[0]
put("pafah1b2_most_negative_query", low["query"])
put("pafah1b2_most_negative_qgi", float(low.qgi))
put("pafah1b2_most_negative_fdr", float(low.fdr))
put("pafah1b2_nongarp_qgi_max", float(ng.qgi.max()))

# ---------------------------------------------------------------- screen hit counts (standard call and FDR < 0.05)
for q in GARP:
    put(f"{q}_n_pos_standard", int(((Q[q] > STD_Q) & (F[q] < STD_F)).sum()))
    put(f"{q}_n_neg_standard", int(((Q[q] < -STD_Q) & (F[q] < STD_F)).sum()))
    put(f"{q}_n_pos_fdr05", int(((Q[q] > 0) & (F[q] < FDR)).sum()))
n_std_all = ((Q.abs() > STD_Q) & (F < STD_F)).sum(axis=0)
put("median_standard_hits_per_screen", float(n_std_all.median()))
put("VPS52_standard_hits_rank_among_screens", int((n_std_all > n_std_all["VPS52"]).sum()) + 1)

# ---------------------------------------------------------------- controls: paralogs, other trans-Golgi queries, lipid genes
ctrl = []
for g in [TARGET] + PARALOGS + LIPID:
    for q in GARP:
        ctrl.append({"gene": g, "query": q, "qgi": Q.at[g, q], "fdr": F.at[g, q], "rank_desc": rank_desc(q, g)})
for q in GOLGI_Q:
    ctrl.append({"gene": TARGET, "query": q, "qgi": Q.at[TARGET, q], "fdr": F.at[TARGET, q],
                 "rank_desc": rank_desc(q, TARGET)})
ctrl = pd.DataFrame(ctrl)
ctrl.to_csv(RES / "orcs_controls.tsv", sep="\t", index=False, float_format="%.6g")
for r in ctrl.itertuples():
    put(f"orcs_{r.gene}_{r.query}_qgi", float(r.qgi))
    put(f"orcs_{r.gene}_{r.query}_fdr", float(r.fdr))
for g in PARALOGS:
    put(f"{g}_n_sig_fdr05_all", int((F.loc[g] < FDR).sum()))

# ---------------------------------------------------------------- specificity background
sig_ng = (F[nongarp] < FDR)
n_sig_ng = sig_ng.sum(axis=1)
put("pafah1b2_n_sig_nongarp", int(n_sig_ng[TARGET]))
put("all_genes_frac_zero_sig_nongarp", float((n_sig_ng == 0).mean()))
put("all_genes_median_sig_nongarp", float(n_sig_ng.median()))
strong = Q.index[(Q["VPS52"] >= STRONG) & (F["VPS52"] < FDR)]
sp = pd.DataFrame({"gene": strong, "qgi_VPS52": Q.loc[strong, "VPS52"].values,
                   "fdr_VPS52": F.loc[strong, "VPS52"].values,
                   "qgi_VPS54": Q.loc[strong, "VPS54"].values, "fdr_VPS54": F.loc[strong, "VPS54"].values,
                   "n_sig_nongarp": n_sig_ng.loc[strong].values})
sp["silent_elsewhere"] = sp.n_sig_nongarp == 0
sp["also_VPS54_fdr05"] = (sp.qgi_VPS54 > 0) & (sp.fdr_VPS54 < FDR)
sp = sp.sort_values(["qgi_VPS52", "gene"], ascending=[False, True]).reset_index(drop=True)
sp.to_csv(RES / "strong_vps52_suppressors.tsv", sep="\t", index=False, float_format="%.6g")
put("n_strong_vps52", int(len(sp)))
put("n_strong_vps52_silent", int(sp.silent_elsewhere.sum()))
put("frac_strong_vps52_silent", float(sp.silent_elsewhere.mean()))
put("median_sig_nongarp_strong_vps52", float(sp.n_sig_nongarp.median()))
sil = sp[sp.silent_elsewhere]
put("pafah1b2_rank_among_silent_strong", int((sil.qgi_VPS52 > Q.at[TARGET, "VPS52"]).sum()) + 1)
both = sp[sp.silent_elsewhere & sp.also_VPS54_fdr05]
put("n_strong_vps52_silent_and_vps54", int(len(both)))
put("strong_vps52_silent_and_vps54_genes", both.gene.tolist())
put("pafah1b2_rank_strong_vps52", int(sp.index[sp.gene == TARGET][0]) + 1)

# whole VPS52 screen, ranked, for the figure
v52 = pd.DataFrame({"gene": Q.index, "qgi": Q["VPS52"].values, "fdr": F["VPS52"].values,
                    "n_sig_nongarp": n_sig_ng.values})
v52 = v52.sort_values(["qgi", "gene"], ascending=[False, True]).reset_index(drop=True)
v52["rank"] = np.arange(1, len(v52) + 1)
v52["named"] = v52.gene.map({g: k for k, gs in NAMED["VPS52"].items() for g in gs}).fillna("")
v52.to_csv(RES / "vps52_screen_ranked.tsv", sep="\t", index=False, float_format="%.6g")
put("vps52_top_genes_above_pafah1b2", v52.gene.iloc[:rank_desc("VPS52", TARGET) - 1].tolist())

# ================================================================ Billmann Data S4: map ORCS screens to the deposit
S4 = {s: pd.read_parquet(EX / f"s4_{s}.parquet").set_index("gene")
      for s in ("qGI_scores", "qGI_FDR", "queries_lfc", "wt_lfc")}
if S4["qGI_scores"].index.duplicated().any():
    raise RuntimeError("duplicate genes in Data S4")
s4q = S4["qGI_scores"]
shared = Q.index.intersection(s4q.index).difference(dupsym)
put("n_genes_shared_orcs_s4", int(len(shared)))
A = s4q.loc[shared].to_numpy()
pat = re.compile(r"^(.+)_(\d{3})_(rich|min)$")
mapping = []
for q in queries:
    v = Q.loc[shared, q].to_numpy()[:, None]
    mad = np.nanmax(np.abs(A - v), axis=0)
    j = int(np.nanargmin(mad))
    m = pat.match(s4q.columns[j])
    mapping.append({"query": q, "s4_screen": s4q.columns[j], "s4_query": m.group(1), "medium": m.group(3),
                    "max_abs_diff": float(mad[j])})
mapping = pd.DataFrame(mapping)
put("orcs_s4_max_abs_diff", float(mapping.max_abs_diff.max()))
put("orcs_s4_n_mapped_unique", int(mapping.s4_screen.nunique()))
for q in GARP:
    put(f"orcs_{q}_s4_screen", mapping.set_index("query").at[q, "s4_screen"])
s1 = pd.read_csv(EX / "s1_screens.tsv", sep="\t")
s1["s4_screen"] = s1["Query Gene"].astype(str) + "_" + s1["GIN_ID"].str.replace("GIN", "") + "_" + s1["Media.type"]
nonred = set(s1.loc[s1["In NonRedundant Dataset"] == 1, "s4_screen"])
put("orcs_screens_all_nonredundant", bool(set(mapping.s4_screen) == nonred))
centroid = s1.set_index("s4_screen")["Centroid Signature"]
put("VPS52_main_centroid_signature", str(centroid.get(MAIN["VPS52"])))

# ---------------------------------------------------------------- PAFAH1B2 in the replicate and redundant screens
# Data S4 holds every query screen; the 222 ORCS screens used above are the authors' non-redundant set. The other
# screens (replicates and redundant screens of the same queries) are checked here for PAFAH1B2 interactions.
s4f = S4["qGI_FDR"]
allq = pd.DataFrame({"screen": list(s4q.columns), "qgi": s4q.loc[TARGET].to_numpy(),
                     "fdr": s4f.loc[TARGET, list(s4q.columns)].to_numpy()})
allq["query"] = allq.screen.str.replace(r"_\d{3}_(rich|min)$", "", regex=True)
red = allq[~allq.screen.isin(nonred)]
red_ng = red[~red["query"].isin(GARP)]
put("n_s4_screens_all", int(len(allq)))
put("n_s4_screens_redundant", int(len(red)))
put("n_s4_screens_redundant_nongarp", int(len(red_ng)))
hits = red_ng[red_ng.fdr < FDR].sort_values("screen")
put("pafah1b2_redundant_nongarp_sig_n", int(len(hits)))
put("pafah1b2_redundant_nongarp_sig_screens", hits.screen.tolist())
for r in hits.itertuples():
    put(f"pafah1b2_{r.screen}_qgi", float(r.qgi))
    put(f"pafah1b2_{r.screen}_fdr", float(r.fdr))
    same = allq[allq["query"] == r.query]
    put(f"n_s4_screens_{r.query}", int(len(same)))
    put(f"pafah1b2_n_sig_screens_{r.query}", int((same.fdr < FDR).sum()))

# ---------------------------------------------------------------- single-mutant fitness (the authors' values, Data S17)
# The authors' single-mutant fitness (SMF) values are not a plain mean of the deposited wild-type log2 fold changes, so
# the suppression scores here use their deposited SMFs. Wild-type log2 fold changes are used only to describe how
# PAFAH1B2-knockout cells grow in wild-type screens.
wt = S4["wt_lfc"]
wt_rich = [c for c in wt.columns if c.endswith("_rich")]
put("n_wt_rich", len(wt_rich))
s17 = pd.read_parquet(EX / "s17_suppression.parquet")
SMF = {}
for who, gcol in (("Library", "Library_gene"), ("Query", "Query_gene")):
    for med, mcol in (("rich", f"{who}_SMF_rich"), ("min", f"{who}_SMF_minimal")):
        t = s17[[gcol, mcol]].dropna().drop_duplicates()
        if t[gcol].duplicated().any():
            raise RuntimeError(f"Data S17: {mcol} is not unique per gene")
        for g, v in zip(t[gcol], t[mcol]):
            if (g, med) in SMF and abs(SMF[(g, med)] - v) > 1e-9:
                raise RuntimeError(f"Data S17: library and query SMF disagree for {g} ({med})")
            SMF[(g, med)] = float(v)


def s4sym(g):
    return S4_ALIAS.get(g, g) if g not in s4q.index else g


def smf_of(g, medium="rich"):
    for sym in (g, S4_ALIAS.get(g, g)):
        if (sym, medium) in SMF:
            return SMF[(sym, medium)]
    return np.nan


def suppression(l, q, gi):
    if not (np.isfinite(l) and np.isfinite(q)):
        return np.nan, np.nan
    dmf = l + q + gi
    m = min(l, q)
    return dmf, ((dmf - m) / abs(m) if (m < -0.9 and m < dmf) else 0.0)


put("smf_PAFAH1B2_rich", smf_of(TARGET))
put("smf_VPS52_rich", smf_of("VPS52"))
put("smf_VPS54_rich", smf_of("VPS54"))
put("wt_rich_lfc_PAFAH1B2_mean", float(wt.loc[TARGET, wt_rich].mean()))
put("wt_rich_lfc_PAFAH1B2_min", float(wt.loc[TARGET, wt_rich].min()))
put("wt_rich_lfc_PAFAH1B2_max", float(wt.loc[TARGET, wt_rich].max()))

# ---------------------------------------------------------------- replicate screens and the GARP screens in Data S4
lfc = S4["queries_lfc"]
fdr4 = S4["qGI_FDR"]
rep_rows = []
for g in [TARGET] + PARALOGS + LIPID + NAMED["VPS52"]["cholesterol"] + NAMED["VPS52"]["sphingolipid"]:
    gs = s4sym(g)
    for col in REPS52 + [MAIN["VPS54"]]:
        q = col.split("_")[0]
        gi = float(s4q.at[gs, col])
        dmf, S = suppression(smf_of(g), smf_of(q), gi)
        rep_rows.append({"gene": g, "screen": col, "query": q, "qgi": gi, "fdr": float(fdr4.at[gs, col]),
                         "lfc_in_query": float(lfc.at[gs, col]),
                         "lfc_pct_in_query": float((lfc[col] < lfc.at[gs, col]).mean() * 100),
                         "rank_desc": int((s4q[col] > gi).sum()) + 1, "n_genes": int(s4q[col].notna().sum()),
                         "smf_lib": smf_of(g), "smf_query": smf_of(q),
                         "dmf": dmf, "suppression": S})
rep = pd.DataFrame(rep_rows)
rep.to_csv(RES / "garp_screens_s4.tsv", sep="\t", index=False, float_format="%.6g")
pr = rep[(rep.gene == TARGET) & (rep["query"] == "VPS52")].set_index("screen").loc[REPS52]
for i, col in enumerate(REPS52, 1):
    put(f"rep{i}_pafah1b2_qgi", float(pr.at[col, "qgi"]))
    put(f"rep{i}_pafah1b2_fdr", float(pr.at[col, "fdr"]))
    put(f"rep{i}_pafah1b2_lfc", float(pr.at[col, "lfc_in_query"]))
    put(f"rep{i}_pafah1b2_rank", int(pr.at[col, "rank_desc"]))
    put(f"rep{i}_pafah1b2_suppression", float(pr.at[col, "suppression"]))
put("reps_pafah1b2_qgi_mean", float(pr.qgi.mean()))
put("reps_pafah1b2_qgi_min", float(pr.qgi.min()))
put("reps_pafah1b2_qgi_max", float(pr.qgi.max()))
put("reps_pafah1b2_fdr_max", float(pr.fdr.max()))
put("reps_pafah1b2_fdr_min", float(pr.fdr.min()))
put("reps_pafah1b2_n_pos_fdr05", int(((pr.qgi > 0) & (pr.fdr < FDR)).sum()))
put("reps_pafah1b2_lfc_min", float(pr.lfc_in_query.min()))
put("reps_pafah1b2_lfc_max", float(pr.lfc_in_query.max()))
put("reps_pafah1b2_n_lfc_above_wt", int((pr.lfc_in_query > N["wt_rich_lfc_PAFAH1B2_max"]).sum()))
put("reps_pafah1b2_rank_max", int(pr.rank_desc.max()))
put("reps_pafah1b2_rank_min", int(pr.rank_desc.min()))
put("reps_pafah1b2_suppression_min", float(pr.suppression.min()))
put("reps_pafah1b2_suppression_max", float(pr.suppression.max()))
p54 = rep[(rep.gene == TARGET) & (rep.screen == MAIN["VPS54"])].iloc[0]
put("vps54_pafah1b2_lfc", float(p54.lfc_in_query))
for g in PARALOGS + LIPID:
    r = rep[(rep.gene == g) & (rep["query"] == "VPS52")]
    put(f"reps_{g}_n_pos_fdr05", int(((r.qgi > 0) & (r.fdr < FDR)).sum()))
    put(f"reps_{g}_n_neg_fdr05", int(((r.qgi < 0) & (r.fdr < FDR)).sum()))
    put(f"reps_{g}_qgi_min", float(r.qgi.min()))
    put(f"reps_{g}_qgi_max", float(r.qgi.max()))

# double-mutant fitness and suppression score in the main screens
for q in GARP:
    r = rep[(rep.gene == TARGET) & (rep.screen == MAIN[q])].iloc[0]
    put(f"dmf_pafah1b2_{q}", float(r.dmf))
    put(f"expected_noGI_pafah1b2_{q}", float(r.smf_lib + r.smf_query))
    put(f"suppression_pafah1b2_{q}", float(r.suppression))

# ---------------------------------------------------------------- Data S17: check our scores and rank PAFAH1B2
put("s17_n_rows", int(len(s17)))
put("s17_n_suppression_gt05", int((s17["Suppression score"] > 0.5).sum()))
for q in GARP:
    s = s17[s17["Query cell line"] == MAIN[q]].sort_values(["Suppression score", "Library_gene"],
                                                           ascending=[False, True]).reset_index(drop=True)
    put(f"s17_{q}_n_rows", int(len(s)))
    put(f"s17_{q}_n_gt05", int((s["Suppression score"] > 0.5).sum()))
    i = s.index[s.Library_gene == TARGET][0]
    put(f"s17_pafah1b2_{q}_score", float(s.at[i, "Suppression score"]))
    put(f"s17_pafah1b2_{q}_rank", int(i) + 1)
# our suppression scores (from the authors' SMFs and the qGI scores) against the authors' column, all 41,881 rows
s17c = s17.copy()
s17c["S_ours"] = [suppression(l, q, gi)[1] for l, q, gi in
                  zip(s17c.apply(lambda r: SMF.get((r["Library_gene"], r["Query cell line"].rsplit("_", 1)[1] if
                                                    r["Query cell line"].endswith("_rich") else "min"), np.nan), axis=1),
                      s17c.apply(lambda r: SMF.get((r["Query_gene"], "rich" if r["Query cell line"].endswith("_rich")
                                                    else "min"), np.nan), axis=1),
                      s17c["qGI_score"])]
put("s17_score_recompute_max_abs_diff", float((s17c["S_ours"] - s17c["Suppression score"]).abs().max()))
# positive control: the suppressors the paper names
named_rows = []
for q in GARP:
    s = s17[s17["Query cell line"] == MAIN[q]].set_index("Library_gene")
    for cls, genes in NAMED[q].items():
        for g in genes:
            named_rows.append({"query": q, "class": cls, "gene": g,
                               "s17_score": float(s.at[g, "Suppression score"]) if g in s.index else np.nan,
                               "orcs_qgi": float(Q.at[g, q]), "orcs_fdr": float(F.at[g, q]),
                               "n_sig_nongarp": int(n_sig_ng[g])})
named = pd.DataFrame(named_rows)
named.to_csv(RES / "named_suppressors.tsv", sep="\t", index=False, float_format="%.6g")
for q in GARP:
    nq = named[named["query"] == q]
    put(f"named_{q}_n", int(len(nq)))
    put(f"named_{q}_n_pos_fdr05", int(((nq.orcs_qgi > 0) & (nq.orcs_fdr < FDR)).sum()))
    put(f"named_{q}_n_gt05", int((nq.s17_score > 0.5).sum()))
    put(f"named_{q}_score_median", float(nq.s17_score.median()))
    put(f"named_{q}_n_below_pafah1b2", int((nq.s17_score < N[f"s17_pafah1b2_{q}_score"]).sum()))
    put(f"named_{q}_median_sig_nongarp", float(nq.n_sig_nongarp.median()))
    put(f"named_{q}_n_silent", int((nq.n_sig_nongarp == 0).sum()))

# Data S5: Bayesian consensus of the five VPS52 screens
s5 = pd.read_csv(EX / "s5_vps52_consensus.tsv", sep="\t").set_index("Library Gene")
put("s5_pafah1b2_pos_prob", float(s5.at[TARGET, "Positive GI prob."]))
put("s5_pafah1b2_call", str(s5.at[TARGET, "GI call"]))
put("s5_n_positive_calls", int((s5["GI call"] == "Positive").sum()))

# ---------------------------------------------------------------- generic slow-growth check across the 222 queries
# Query fitness: the authors' SMF of the query gene in the screen's medium (Data S17).
mp = mapping.set_index("query")
qfit, n_missing = [], 0
for q in queries:
    sq, med, col = mp.at[q, "s4_query"], mp.at[q, "medium"], mp.at[q, "s4_screen"]
    val = smf_of(sq, med)
    if not np.isfinite(val):
        n_missing += 1
        print(f"WARNING: no query fitness for {q} ({col}) in Data S17; left out of the slow-growth check")
    qfit.append({"query": q, "s4_screen": col, "medium": med, "query_smf": val,
                 "pafah1b2_qgi": float(Q.at[TARGET, q]), "pafah1b2_fdr": float(F.at[TARGET, q])})
qfit = pd.DataFrame(qfit).sort_values("query").reset_index(drop=True)
put("qsmf_n_missing", n_missing)
qfit["garp"] = qfit["query"].isin(GARP)
qfit.to_csv(RES / "pafah1b2_profile.tsv", sep="\t", index=False, float_format="%.6g")
ngq = qfit[~qfit.garp & qfit.query_smf.notna()]
put("n_nongarp_with_smf", int(len(ngq)))
rho, p = stats.spearmanr(ngq.query_smf, ngq.pafah1b2_qgi)
put("slowgrowth_spearman_rho", float(rho))
put("slowgrowth_spearman_p", float(p))
sick = ngq[ngq.query_smf <= N["smf_VPS54_rich"]]
put("n_nongarp_queries_as_sick_as_vps54", int(len(sick)))
put("sick_nongarp_pafah1b2_qgi_max", float(sick.pafah1b2_qgi.max()))
put("sick_nongarp_pafah1b2_qgi_median", float(sick.pafah1b2_qgi.median()))
put("query_smf_VPS52_check", float(qfit.set_index("query").at["VPS52", "query_smf"]))

# ================================================================ DepMap 24Q4 co-dependency (exploratory)
ge = pd.read_csv(PUBLIC / "data" / "depmap_24q4" / "CRISPRGeneEffect.csv", index_col=0)
ge.columns = [c.split(" (")[0] for c in ge.columns]
put("depmap_n_lines", int(ge.shape[0]))
put("depmap_n_genes", int(ge.shape[1]))
# comparators: every gene ranked above PAFAH1B2 in the main VPS52 screen
DEPMAP_COMP = N["vps52_top_genes_above_pafah1b2"]
cod = []
for g in [TARGET] + DEPMAP_COMP:
    for q in ["VPS51", "VPS52", "VPS53", "VPS54"]:
        x = ge[[g, q]].dropna()
        r, pp = stats.pearsonr(x[g], x[q])
        cod.append({"gene": g, "garp": q, "r": r, "p": pp, "n": len(x)})
cod = pd.DataFrame(cod)
cod.to_csv(RES / "depmap_codependency.tsv", sep="\t", index=False, float_format="%.6g")
for r in cod[cod.gene == TARGET].itertuples():
    put(f"depmap_pafah1b2_{r.garp}_r", float(r.r))
    put(f"depmap_pafah1b2_{r.garp}_p", float(r.p))
put("depmap_pafah1b2_garp_absr_max", float(cod[cod.gene == TARGET].r.abs().max()))
c = ge.corrwith(ge[TARGET]).drop(TARGET).dropna().sort_values()
put("depmap_pafah1b2_top_negative_gene", c.index[0])
put("depmap_pafah1b2_top_negative_r", float(c.iloc[0]))
put("depmap_pafah1b2_top_positive_gene", c.index[-1])
put("depmap_pafah1b2_top_positive_r", float(c.iloc[-1]))

(RES / "numbers_02.json").write_text(json.dumps(N, indent=1, sort_keys=True) + "\n")
print(json.dumps(N, indent=1, sort_keys=True))
