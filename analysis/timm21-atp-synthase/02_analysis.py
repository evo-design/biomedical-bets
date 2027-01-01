#!/usr/bin/env python3
"""All numbers of the bet from the extracted screen tables (01_extract.py).

HAP1 (Billmann et al. 2026): TIMM21 qGI with the 19 mitochondrial queries, fitness-matched percentiles of its
mean, specificity against the other queries (and a permutation of query sets), its rank in the ATP5L, ATP5J and
NDUFA2 screens, estimated double-mutant fitness and the File S17 suppression scores, and the class of strong ATP5L
alleviators. K562 (To et al. 2019): dZ in the seven respiratory-chain inhibitor screens, fitness-matched percentile,
complex I subunits as the published positive control. Joint HAP1 x K562 ranking. Galactose (Arroyo et al. 2016) and
mubritinib (Baccelli et al. 2019) screens. Writes results/*.tsv(.gz) and results/numbers_analysis.json.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

SLUG = "timm21-atp-synthase"
HERE = Path(__file__).resolve().parent
EX = DATA / SLUG / "extract"
RES = HERE / "results"
RES.mkdir(exist_ok=True)

# The 19 mitochondrial query genes in which the pattern was first noticed (fixed before any computation here).
MITO19 = ["NDUFA2", "FOXRED1", "TMEM126A", "ATP5J", "ATP5L", "ATPAF2", "COQ7", "COQ9", "TAFAZZIN", "MPV17",
          "NSUN3", "FASTKD3", "CLPX", "ACO2", "DLAT", "IDH2", "PPOX", "SLC25A32", "TIMM8A"]
HITS3 = ["ATP5L", "ATP5J", "NDUFA2"]
FDR_SIG = 0.05          # significance for single interactions
STD_QGI, STD_FDR = 0.3, 0.1   # Billmann's standard interaction threshold
N_BINS = 20             # fitness-matching bins
K_NN = 500              # nearest-neighbour matching window
N_PERM = 10000          # random query sets
SEED = 0
TO_HIT = 4.8            # To et al. 2019 buffering threshold (dZ > 4.8)
NONESS_MED, NONESS_FRAC = -0.3, 0.2   # non-essential: DepMap median > -0.3 and < 20% of lines below -0.5
SUPP_SMF = -0.9         # Billmann suppression score: sicker single mutant must be below -0.9
CLASS_QGI = 1.0         # strong alleviators of ATP5L: qGI >= 1 at FDR < 0.05
GZ = {"method": "gzip", "compresslevel": 6, "mtime": 0}   # deterministic gzip output

N = {}


def put(key, val):
    if isinstance(val, (np.floating, float)):
        val = float(val)
    elif isinstance(val, (np.integer,)):
        val = int(val)
    N[key] = val


# ------------------------------------------------------------------ load
genes = pd.read_csv(EX / "genes.tsv", sep="\t", index_col="entrez")
Q = pd.read_csv(EX / "billmann_qgi.tsv.gz", sep="\t", index_col="entrez")
F = pd.read_csv(EX / "billmann_fdr.tsv.gz", sep="\t", index_col="entrez")
mito = pd.read_csv(EX / "mitocarta.tsv", sep="\t", index_col="entrez")
paths = pd.read_csv(EX / "mitopathways.tsv", sep="\t")
dep = pd.read_csv(EX / "depmap_summary.tsv.gz", sep="\t", index_col="entrez")
T = pd.read_csv(EX / "to2019.tsv.gz", sep="\t", index_col="entrez")
arr = pd.read_csv(EX / "arroyo_galactose.tsv.gz", sep="\t", index_col="entrez")
bac = pd.read_csv(EX / "baccelli_mubritinib.tsv.gz", sep="\t", index_col="entrez")
s17 = pd.read_csv(EX / "billmann_s17.tsv.gz", sep="\t")

sym = genes["symbol"]
e_of = {s: e for e, s in sym.items()}
TIMM21, COX14 = e_of["TIMM21"], e_of["COX14"]
put("entrez_TIMM21", TIMM21)
in_mc = set(mito.index)
pset = lambda name: set(paths.loc[paths["pathway"] == name, "entrez"])  # noqa: E731
OXPHOS, OXSUB = pset("OXPHOS"), pset("OXPHOS_subunits")
CI_SUB = pset("Complex_I") & OXSUB
CV_SUB = pset("Complex_V") & OXSUB

missing = [q for q in MITO19 if q not in Q.columns]
if missing:
    raise ValueError(f"mitochondrial queries missing: {missing}")
OTHER = [q for q in Q.columns if q not in MITO19]
put("n_queries", Q.shape[1]); put("n_mito_queries", len(MITO19)); put("n_other_queries", len(OTHER))

# label for the 19 queries
QLABEL = {"NDUFA2": "Complex I subunit", "FOXRED1": "Complex I assembly", "TMEM126A": "Complex I assembly",
          "ATP5J": "ATP synthase subunit", "ATP5L": "ATP synthase subunit", "ATPAF2": "ATP synthase assembly",
          "COQ7": "Coenzyme Q synthesis", "COQ9": "Coenzyme Q synthesis", "TAFAZZIN": "Cardiolipin remodelling",
          "MPV17": "mtDNA maintenance", "NSUN3": "mt-tRNA modification", "FASTKD3": "mtRNA processing",
          "CLPX": "Matrix protease", "ACO2": "TCA cycle", "DLAT": "Pyruvate dehydrogenase", "IDH2": "TCA cycle",
          "PPOX": "Heme synthesis", "SLC25A32": "Folate carrier", "TIMM8A": "Protein import"}

# ------------------------------------------------------------------ check File S17 against the ORCS deposit
# SMF columns in File S17 should equal the HAP1 wild-type screen values (minimal = SCORE.1, rich = SCORE.3).
chk = s17[s17["Library_gene"].isin(["TIMM21", "COX14"])].drop_duplicates("Library_gene")
for _, r in chk.iterrows():
    e = e_of[r["Library_gene"]]
    if not (np.isclose(r["Library_SMF_minimal"], genes.loc[e, "smf_minimal"], atol=1e-5)
            and np.isclose(r["Library_SMF_rich"], genes.loc[e, "smf_rich"], atol=1e-5)):
        raise ValueError(f"File S17 SMF does not match ORCS 2548 for {r['Library_gene']}")
qmed = s17.drop_duplicates("Query_gene").set_index("Query_gene")["Query cell line"].str.extract(r"_(rich|min)$")[0]
for q in HITS3:
    row = s17[s17["Query_gene"] == q].iloc[0]
    e = e_of[q]
    if not (np.isclose(row["Query_SMF_minimal"], genes.loc[e, "smf_minimal"], atol=1e-5)
            and np.isclose(row["Query_SMF_rich"], genes.loc[e, "smf_rich"], atol=1e-5)):
        raise ValueError(f"File S17 query SMF does not match ORCS 2548 for {q}")
    put(f"medium_{q}", qmed[q])
put("mito19_media", {q: qmed.get(q, "absent") for q in MITO19})

# ------------------------------------------------------------------ 1. TIMM21 with the 19 mitochondrial queries
t19 = pd.DataFrame({"query": MITO19, "label": [QLABEL[q] for q in MITO19],
                    "qgi": Q.loc[TIMM21, MITO19].values, "fdr": F.loc[TIMM21, MITO19].values})
t19["significant"] = t19["fdr"] < FDR_SIG
t19 = t19.sort_values("qgi", ascending=False)
t19.to_csv(RES / "timm21_mito19.tsv", sep="\t", index=False, float_format="%.6g")
for q in MITO19:
    put(f"timm21_qgi_{q}", round(float(Q.loc[TIMM21, q]), 3))
    put(f"timm21_fdr_{q}", float(F.loc[TIMM21, q]))
sig = F.loc[TIMM21] < FDR_SIG
pos, neg = (Q.loc[TIMM21] > 0) & sig, (Q.loc[TIMM21] < 0) & sig
put("timm21_n_sig_pos_mito", int(pos[MITO19].sum())); put("timm21_n_sig_neg_mito", int(neg[MITO19].sum()))
put("timm21_n_sig_pos_other", int(pos[OTHER].sum())); put("timm21_n_sig_neg_other", int(neg[OTHER].sum()))
put("timm21_sig_pos_mito", sorted(pos[MITO19][pos[MITO19]].index.tolist()))
put("timm21_sig_neg_other", {q: [round(float(Q.loc[TIMM21, q]), 3), float(F.loc[TIMM21, q])]
                             for q in neg[OTHER][neg[OTHER]].index})
put("timm21_sig_pos_other", {q: [round(float(Q.loc[TIMM21, q]), 3), float(F.loc[TIMM21, q])]
                             for q in pos[OTHER][pos[OTHER]].index})
std = (F.loc[TIMM21] < STD_FDR) & (Q.loc[TIMM21].abs() > STD_QGI)
put("timm21_n_std_neg_all", int((std & (Q.loc[TIMM21] < 0)).sum()))
put("timm21_n_std_pos_all", int((std & (Q.loc[TIMM21] > 0)).sum()))

# ------------------------------------------------------------------ 2. mean over the 19 queries, fitness matching
h = pd.DataFrame({"symbol": sym.reindex(Q.index), "mean19": Q[MITO19].mean(axis=1),
                  "mean_other": Q[OTHER].mean(axis=1),
                  "smf_minimal": genes["smf_minimal"].reindex(Q.index),
                  "smf_rich": genes["smf_rich"].reindex(Q.index)})
for q in HITS3:
    h[f"qgi_{q}"] = Q[q]; h[f"fdr_{q}"] = F[q]
h["mitocarta"] = h.index.isin(in_mc)
h["oxphos"] = h.index.isin(OXPHOS)
h = h.dropna(subset=["mean19", "smf_minimal"])


def bin_z(df, val, cov, nb=N_BINS):
    b = pd.qcut(df[cov], nb, labels=False, duplicates="drop")
    return df.groupby(b)[val].transform(lambda s: (s - s.mean()) / s.std())


def nn_pct(df, val, cov, e, k=K_NN):
    o = df.sort_values(cov)
    i = o.index.get_loc(e)
    lo = max(0, i - k // 2); hi = min(len(o), lo + k + 1); lo = max(0, hi - k - 1)
    v = o.iloc[lo:hi][val]
    return float((v < o.loc[e, val]).mean() * 100)


h["z_minimal"] = bin_z(h, "mean19", "smf_minimal")
h["pct_minimal"] = h["z_minimal"].rank(pct=True) * 100
h["z_rich"] = bin_z(h.dropna(subset=["smf_rich"]), "mean19", "smf_rich")
h["pct_rich"] = h["z_rich"].rank(pct=True) * 100
h["pct_raw"] = h["mean19"].rank(pct=True) * 100
h["diff"] = h["mean19"] - h["mean_other"]
h["pct_diff"] = h["diff"].rank(pct=True) * 100
put("hap1_n_genes_matched", len(h))
put("timm21_mean19", round(float(h.loc[TIMM21, "mean19"]), 3))
put("timm21_mean_other", round(float(h.loc[TIMM21, "mean_other"]), 3))
put("timm21_mean19_pct_raw", round(float(h.loc[TIMM21, "pct_raw"]), 2))
put("timm21_mean19_rank_raw", int(h["mean19"].rank(ascending=False, method="min")[TIMM21]))
put("timm21_mean19_z_minimal", round(float(h.loc[TIMM21, "z_minimal"]), 2))
put("timm21_mean19_pct_minimal", round(float(h.loc[TIMM21, "pct_minimal"]), 2))
put("timm21_mean19_rank_minimal", int(h["z_minimal"].rank(ascending=False, method="min")[TIMM21]))
put("timm21_mean19_pct_rich", round(float(h.loc[TIMM21, "pct_rich"]), 2))
put("timm21_mean19_pct_nn_minimal", round(nn_pct(h, "mean19", "smf_minimal", TIMM21), 2))
put("timm21_diff", round(float(h.loc[TIMM21, "diff"]), 3))
put("timm21_diff_pct", round(float(h.loc[TIMM21, "pct_diff"]), 2))
put("timm21_smf_minimal", round(float(genes.loc[TIMM21, "smf_minimal"]), 3))
put("timm21_smf_rich", round(float(genes.loc[TIMM21, "smf_rich"]), 3))
put("timm21_hap1_essential", bool(genes.loc[TIMM21, "hap1_essential"]))

# sensitivity: mitochondrial queries defined by MitoCarta3.0 instead of the fixed list. Query genes are matched by the
# Entrez ID in the ORCS condition name ("Mutation: ATP5L (ETG10632) KO"), not through the library rows: the screen files
# carry TAFAZZIN (Entrez 6901) under a placeholder identifier, so a symbol lookup would miss that query.
qtab = pd.read_csv(EX / "billmann_queries.tsv", sep="\t")
qtab["entrez"] = pd.to_numeric(qtab["condition"].str.extract(r"\(ETG:?(\d+)\)")[0], errors="raise")
if qtab["entrez"].isna().any() or set(qtab["query"]) != set(Q.columns):
    raise ValueError("could not read an Entrez ID for every query from the ORCS condition names")
q_ent = dict(zip(qtab["query"], qtab["entrez"].astype(int)))
clash = {q: (e, e_of[q]) for q, e in q_ent.items() if q in e_of and e_of[q] != e}
if clash:
    raise ValueError(f"query Entrez IDs disagree with the library rows: {clash}")
mc_q = [q for q in Q.columns if q_ent[q] in in_mc]
put("n_mitocarta_queries", len(mc_q))
put("mitocarta_queries_not_in_19", sorted(set(mc_q) - set(MITO19)))
put("mito19_not_in_mitocarta", sorted(set(MITO19) - set(mc_q)))
hm = h[["smf_minimal"]].copy()
hm["m"] = Q.loc[h.index, mc_q].mean(axis=1)
hm["z"] = bin_z(hm, "m", "smf_minimal")
put("timm21_mean_mitocarta_queries", round(float(hm.loc[TIMM21, "m"]), 3))
put("timm21_mean_mitocarta_queries_pct_minimal", round(float(hm["z"].rank(pct=True)[TIMM21] * 100), 2))

# leave-one-query-out over the 19 (does one query carry the percentile?)
loo = []
for q in MITO19:
    keep = [x for x in MITO19 if x != q]
    d = h[["smf_minimal"]].copy(); d["m"] = Q.loc[h.index, keep].mean(axis=1)
    d["z"] = bin_z(d, "m", "smf_minimal")
    loo.append({"left_out": q, "timm21_mean": float(d.loc[TIMM21, "m"]),
                "timm21_pct_minimal": float(d["z"].rank(pct=True)[TIMM21] * 100)})
loo = pd.DataFrame(loo)
loo.to_csv(RES / "hap1_leave_one_query_out.tsv", sep="\t", index=False, float_format="%.6g")
put("loo_pct_min", round(float(loo["timm21_pct_minimal"].min()), 2))
put("loo_pct_min_query", loo.loc[loo["timm21_pct_minimal"].idxmin(), "left_out"])
d = h[["smf_minimal"]].copy(); d["m"] = Q.loc[h.index, [x for x in MITO19 if x not in ("ATP5L", "ATP5J")]].mean(axis=1)
d["z"] = bin_z(d, "m", "smf_minimal")
put("timm21_mean17_no_atp5", round(float(d.loc[TIMM21, "m"]), 3))
put("timm21_mean17_no_atp5_pct_minimal", round(float(d["z"].rank(pct=True)[TIMM21] * 100), 2))

# negative control: TIMM21's mean over random sets of 19 of the 203 other queries (13 of them are MitoCarta3.0 genes)
rng = np.random.default_rng(SEED)
row = Q.loc[TIMM21, OTHER].to_numpy()
okq = ~np.isnan(row)
row = row[okq]
perm = np.array([np.mean(rng.choice(row, size=len(MITO19), replace=False)) for _ in range(N_PERM)])
pd.DataFrame({"mean_qgi": np.round(np.sort(perm), 6)}).to_csv(RES / "timm21_random_query_sets.tsv", sep="\t", index=False)
obs = float(Q.loc[TIMM21, MITO19].mean())
put("perm_n", N_PERM); put("perm_n_ge_obs", int((perm >= obs).sum()))
put("perm_p", (int((perm >= obs).sum()) + 1) / (N_PERM + 1))
put("perm_max", round(float(perm.max()), 3)); put("perm_median", round(float(np.median(perm)), 3))
put("timm21_n_other_with_value", int(okq.sum()))

# ------------------------------------------------------------------ 3. ranks in the three query screens; class
for q in HITS3:
    col = Q[q].dropna()
    put(f"timm21_rank_in_{q}", int(col.rank(ascending=False, method="min")[TIMM21]))
    put(f"n_genes_{q}", int(len(col)))
    put(f"cox14_qgi_{q}", round(float(Q.loc[COX14, q]), 3)); put(f"cox14_fdr_{q}", float(F.loc[COX14, q]))
    put(f"cox14_rank_in_{q}", int(col.rank(ascending=False, method="min")[COX14]))
cl = h[(h["qgi_ATP5L"] >= CLASS_QGI) & (h["fdr_ATP5L"] < FDR_SIG)].copy()
cl["dep_median"] = dep["dep_median"].reindex(cl.index)
cl = cl.sort_values("qgi_ATP5L", ascending=False)
cl[["symbol", "qgi_ATP5L", "fdr_ATP5L", "qgi_ATP5J", "fdr_ATP5J", "smf_minimal", "smf_rich", "mitocarta", "oxphos",
    "dep_median"]].to_csv(RES / "atp5l_strong_alleviators.tsv", sep="\t", float_format="%.6g")
put("atp5l_n_strong", len(cl)); put("atp5l_n_strong_mitocarta", int(cl["mitocarta"].sum()))
put("atp5l_n_strong_oxphos", int(cl["oxphos"].sum()))
put("atp5l_strong_frac_mitocarta", round(float(cl["mitocarta"].mean()), 3))
put("mitocarta_frac_of_library", round(float(h["mitocarta"].mean()), 3))
put("atp5l_top15", {str(s): round(float(v), 3) for s, v in zip(cl["symbol"].head(15), cl["qgi_ATP5L"].head(15))})
put("atp5l_strong_dep_gt_m0.3", int((cl["dep_median"] > NONESS_MED).sum()))
# known disease genes named on the page, if present among the strong alleviators
put("atp5l_strong_named", {g: (round(float(cl.loc[e_of[g], "qgi_ATP5L"]), 3) if e_of.get(g) in cl.index else None)
                           for g in ["SURF1", "COX14", "NDUFAF5", "NDUFAF6", "FOXRED1", "BOLA3", "ACAD9", "TACO1",
                                     "NDUFS3", "PDHA1", "LIPT1", "SLC25A19", "NDUFC1"]})

# positive control: the published TAFAZZIN-ABHD18 suppression (Masud et al. 2025)
ab = e_of.get("ABHD18")
if ab is None:
    raise ValueError("ABHD18 not found in the screens")
colt = Q["TAFAZZIN"].dropna()
put("pc_abhd18_tafazzin_qgi", round(float(Q.loc[ab, "TAFAZZIN"]), 3))
put("pc_abhd18_tafazzin_fdr", float(F.loc[ab, "TAFAZZIN"]))
put("pc_abhd18_tafazzin_rank", int(colt.rank(ascending=False, method="min")[ab])); put("n_genes_TAFAZZIN", len(colt))

# ------------------------------------------------------------------ 4. estimated double-mutant fitness and File S17
fit = []
for q in HITS3:
    for medium, col in (("rich", "smf_rich"), ("minimal", "smf_minimal")):
        L = float(genes.loc[TIMM21, col]); Qf = float(genes.loc[e_of[q], col]); gi = float(Q.loc[TIMM21, q])
        dmf = L + Qf + gi; smin = min(L, Qf)
        score = (dmf - smin) / abs(smin) if (smin < SUPP_SMF and smin < dmf) else 0.0
        fit.append({"query": q, "medium": medium, "smf_timm21": L, "smf_query": Qf, "qgi": gi,
                    "expected_double": L + Qf, "double": dmf, "smf_min": smin, "double_minus_smf_min": dmf - smin,
                    "suppression_score": score})
fit = pd.DataFrame(fit)
fit.to_csv(RES / "timm21_double_mutant_fitness.tsv", sep="\t", index=False, float_format="%.6g")
for _, r in fit.iterrows():
    k = f"{r['query']}_{r['medium']}"
    put(f"dmf_{k}", round(r["double"], 3)); put(f"smfq_{k}", round(r["smf_query"], 3))
    put(f"smfmin_{k}", round(r["smf_min"], 3)); put(f"expected_{k}", round(r["expected_double"], 3))
    put(f"supp_{k}", round(r["suppression_score"], 3))
    put(f"alleviation_{k}", bool(r["double"] > r["smf_min"]))
s17 = s17.copy()
s17["rank"] = s17["Suppression score"].rank(ascending=False, method="min")
put("s17_n_rows", len(s17)); put("s17_n_score_gt_0.5", int((s17["Suppression score"] > 0.5).sum()))
for q in HITS3:
    r = s17[(s17["Library_gene"] == "TIMM21") & (s17["Query_gene"] == q)]
    if len(r) != 1:
        raise ValueError(f"File S17: expected one TIMM21 x {q} row, found {len(r)}")
    r = r.iloc[0]
    put(f"s17_timm21_{q}_score", round(float(r["Suppression score"]), 3))
    put(f"s17_timm21_{q}_rank", int(r["rank"]))
    ours = fit[(fit["query"] == q) & (fit["medium"] == qmed[q])]["suppression_score"].iloc[0]
    if not np.isclose(ours, r["Suppression score"], atol=1e-3):
        raise ValueError(f"recomputed suppression score for {q} ({ours}) differs from File S17 ({r['Suppression score']})")
r = s17[(s17["Library_gene"] == "COX14") & (s17["Query_gene"] == "ATP5L")].iloc[0]
put("s17_cox14_ATP5L_score", round(float(r["Suppression score"]), 3))
atp5 = s17[s17["Query_gene"].isin(["ATP5L", "ATP5J"]) & (s17["Suppression score"] > 0.5)]
put("s17_n_atp5_suppression_pairs", len(atp5))

# ------------------------------------------------------------------ 5. K562: To et al. 2019
drugs = [c.split("|")[0] for c in T.columns if c.endswith("|dz")]
DZ = T[[f"{d}|dz" for d in drugs]].copy(); DZ.columns = drugs
HIT = T[[f"{d}|hit" for d in drugs]].copy(); HIT.columns = drugs
k = pd.DataFrame({"symbol": sym.reindex(DZ.index), "mean_dz": DZ.mean(axis=1), "oligomycin": DZ["Oligomycin"]})
k = k.join(dep[["dep_median", "dep_frac_lt_m0.5", "k562_effect"]], how="left")
put("k562_n_genes_scored", int(k["mean_dz"].notna().sum()))
put("k562_n_oligomycin", int(DZ["Oligomycin"].notna().sum()))
kk = k.dropna(subset=["mean_dz", "dep_median"]).copy()
kk["z"] = bin_z(kk, "mean_dz", "dep_median")
kk["pct"] = kk["z"].rank(pct=True) * 100
kk["pct_raw"] = kk["mean_dz"].rank(pct=True) * 100
put("k562_n_genes_matched", len(kk))
non = kk[(kk["dep_median"] > NONESS_MED) & (kk["dep_frac_lt_m0.5"] < NONESS_FRAC)]
put("k562_n_noness", len(non))
put("timm21_k562_rank_noness", int(non["z"].rank(ascending=False, method="min")[TIMM21]))
put("timm21_k562_rank_noness_raw", int(non["mean_dz"].rank(ascending=False, method="min")[TIMM21]))
put("timm21_k562_pct", round(float(kk.loc[TIMM21, "pct"]), 2))
put("timm21_k562_pct_raw", round(float(kk.loc[TIMM21, "pct_raw"]), 2))
put("timm21_k562_pct_nn_k562", round(nn_pct(kk.dropna(subset=["k562_effect"]), "mean_dz", "k562_effect", TIMM21), 2))
# sensitivity: join To 2019 genes to DepMap by gene symbol instead of Entrez ID
ks = pd.DataFrame({"sym": sym.reindex(DZ.index), "mean_dz": DZ.mean(axis=1)}).dropna(subset=["sym"])
ks = ks.drop_duplicates("sym").set_index("sym").join(
    dep.drop_duplicates("depmap_symbol").set_index("depmap_symbol")[["dep_median", "dep_frac_lt_m0.5"]],
    how="inner").dropna()
ks["z"] = bin_z(ks, "mean_dz", "dep_median")
nons = ks[(ks["dep_median"] > NONESS_MED) & (ks["dep_frac_lt_m0.5"] < NONESS_FRAC)]
put("k562_symbol_join_n", len(ks)); put("k562_symbol_join_pct", round(float(ks["z"].rank(pct=True)["TIMM21"] * 100), 2))
put("k562_symbol_join_noness_n", len(nons))
put("k562_symbol_join_noness_rank", int(nons["z"].rank(ascending=False, method="min")["TIMM21"]))
put("timm21_oligo_rank", int(DZ["Oligomycin"].dropna().rank(ascending=False, method="min")[TIMM21]))
for g, e in (("timm21", TIMM21), ("cox14", COX14)):
    for d_ in drugs:
        put(f"{g}_dz_{d_}", round(float(DZ.loc[e, d_]), 3))
    put(f"{g}_mean_dz", round(float(DZ.loc[e].mean()), 3))
    put(f"{g}_n_pos", int((DZ.loc[e] > 0).sum()))
    put(f"{g}_n_hits_buffering", int(((DZ.loc[e] > TO_HIT)).sum()))
    put(f"{g}_hit_calls", {d_: str(HIT.loc[e, d_]) for d_ in drugs})
put("timm21_dep_median", round(float(dep.loc[TIMM21, "dep_median"]), 3))
put("timm21_dep_frac_lt_m0.5_pct", round(float(dep.loc[TIMM21, "dep_frac_lt_m0.5"]) * 100, 2))
put("timm21_dep_n_lines", int(dep.loc[TIMM21, "dep_n_lines"]))
put("cox14_dep_median", round(float(dep.loc[COX14, "dep_median"]), 3))
# positive control: complex I subunits buffer oligomycin (To et al. 2019)
ci = DZ.index.isin(CI_SUB)
rows = []
for d_ in drugs:
    v = DZ[d_].dropna()
    a, b = v[v.index.isin(CI_SUB)], v[~v.index.isin(CI_SUB)]
    rows.append({"drug": d_, "n_ci": len(a), "ci_median": a.median(), "other_median": b.median(),
                 "ci_q1": a.quantile(0.25), "ci_q3": a.quantile(0.75),
                 "mwu_p": stats.mannwhitneyu(a, b, alternative="two-sided").pvalue,
                 "timm21": DZ.loc[TIMM21, d_], "cox14": DZ.loc[COX14, d_]})
pc = pd.DataFrame(rows)
pc.to_csv(RES / "k562_drugs_focus.tsv", sep="\t", index=False, float_format="%.6g")
o = pc.set_index("drug").loc["Oligomycin"]
put("pc_ci_oligo_n", int(o["n_ci"])); put("pc_ci_oligo_median", round(float(o["ci_median"]), 2))
put("pc_other_oligo_median", round(float(o["other_median"]), 2)); put("pc_ci_oligo_p", float(o["mwu_p"]))
put("pc_ci_n_drugs_median_pos", int((pc["ci_median"] > 0).sum()))

# ------------------------------------------------------------------ 6. joint HAP1 x K562 ranking
j = h[["symbol", "mean19", "smf_minimal", "pct_minimal"]].join(kk[["mean_dz", "dep_median", "pct"]], how="inner")
j = j.rename(columns={"pct_minimal": "hap1_pct", "pct": "k562_pct"})
j["min_pct"] = j[["hap1_pct", "k562_pct"]].min(axis=1)
j["mitocarta"] = j.index.isin(in_mc)
CI_ALL = pset("Complex_I")
j["group"] = np.where(j.index.isin(CI_ALL), "Complex I", np.where(j["mitocarta"], "Other mitochondrial",
                                                                   "Not mitochondrial"))
j = j.sort_values(["min_pct", "symbol"], ascending=[False, True])
j.round(6).to_csv(RES / "joint_hap1_k562.tsv.gz", sep="\t", compression=GZ)
put("joint_n", len(j))
put("timm21_joint_rank", int((j["min_pct"] > j.loc[TIMM21, "min_pct"]).sum() + 1))
both = j[(j["hap1_pct"] >= 99) & (j["k562_pct"] >= 99)].copy()
lab = {}
for name in ["Complex_I", "Complex_IV", "Complex_V", "TCA_cycle", "Lipoate_insertion", "Pyruvate_metabolism",
             "Protein_import_and_sorting", "Mitochondrial_ribosome", "Fe-S_cluster_biosynthesis"]:
    for e in pset(name):
        lab.setdefault(e, name)
both["mito_group"] = [lab.get(e, "MitoCarta, other" if e in in_mc else "not in MitoCarta") for e in both.index]
both.to_csv(RES / "joint_both_ge99.tsv", sep="\t", float_format="%.6g")
put("joint_n_both_ge99", len(both))
put("joint_n_both_ge99_mitocarta", int(both["mitocarta"].sum()))
put("joint_n_both_ge99_dep_gt_m0.3", int((both["dep_median"] > NONESS_MED).sum()))
put("joint_both_ge99_genes", both["symbol"].tolist())
put("joint_both_ge99_groups", both["mito_group"].value_counts().sort_index().to_dict())
put("joint_rank2_gene", j["symbol"].iloc[1]); put("joint_rank2_min_pct", round(float(j["min_pct"].iloc[1]), 2))
put("timm21_joint_min_pct", round(float(j.loc[TIMM21, "min_pct"]), 2))
put("cox14_joint_rank", int((j["min_pct"] > j.loc[COX14, "min_pct"]).sum() + 1) if COX14 in j.index else None)
bm = both[both["mitocarta"]]
put("joint_both_ge99_mito_n_dep_pos", int((bm["dep_median"] > 0).sum()))
put("joint_both_ge99_mito_dep_pos_genes", bm.loc[bm["dep_median"] > 0, "symbol"].tolist())
put("joint_both_ge99_mito_smf_rank_timm21", int(bm["smf_minimal"].rank(ascending=False, method="min")[TIMM21]))
put("joint_both_ge99_mito_smf_lt_m1", int((bm["smf_minimal"] < -1).sum()))
put("joint_both_ge99_mito_dep_next", round(float(bm.loc[bm.index != TIMM21, "dep_median"].max()), 3))
put("joint_both_ge99_dep_rank_timm21",
    int(both["dep_median"].rank(ascending=False, method="min")[TIMM21]) if TIMM21 in both.index else None)

# ------------------------------------------------------------------ 7. galactose (Arroyo 2016) and mubritinib
a = arr.dropna(subset=["rank"]).copy()
a["oxphos_sub"] = a.index.isin(OXSUB)
a.round(6).to_csv(RES / "arroyo_galactose.tsv.gz", sep="\t", compression=GZ)
put("arroyo_n", len(a)); put("arroyo_max_rank", int(a["rank"].max()))
put("timm21_arroyo_rank", int(a.loc[TIMM21, "rank"])); put("timm21_arroyo_p", round(float(a.loc[TIMM21, "p"]), 2))
put("cox14_arroyo_rank", int(a.loc[COX14, "rank"])); put("cox14_arroyo_p", float(a.loc[COX14, "p"]))
put("cox14_arroyo_hit", str(a.loc[COX14, "hit"])); put("timm21_arroyo_hit", str(a.loc[TIMM21, "hit"]))
put("arroyo_oxphos_sub_n", int(a["oxphos_sub"].sum()))
put("arroyo_oxphos_sub_median_rank", float(a.loc[a["oxphos_sub"], "rank"].median()))
put("arroyo_n_hits", int((a["hit"] == "YES").sum()))
put("arroyo_oxphos_sub_n_hits", int(((a["hit"] == "YES") & a["oxphos_sub"]).sum()))
b = bac.dropna(subset=["ranks_score"]).copy()
ox = b.index.isin(OXPHOS)
put("bac_n", len(b)); put("timm21_bac_score", round(float(b.loc[TIMM21, "ranks_score"]), 3))
put("timm21_bac_p", round(float(b.loc[TIMM21, "p"]), 2))
put("bac_oxphos_n", int(ox.sum())); put("bac_oxphos_median", round(float(b.loc[ox, "ranks_score"].median()), 3))
put("bac_oxphos_frac_pos", round(float((b.loc[ox, "ranks_score"] > 0).mean()), 3))
put("bac_all_frac_pos", round(float((b["ranks_score"] > 0).mean()), 3))
put("bac_oxphos_n_fdr05_pos", int(((b["fdr"] < 0.05) & (b["ranks_score"] > 0) & ox).sum()))

# ------------------------------------------------------------------ write gene-level HAP1 and K562 tables (figures)
h[["symbol", "mean19", "mean_other", "smf_minimal", "smf_rich", "z_minimal", "pct_minimal", "pct_raw",
   "qgi_ATP5L", "fdr_ATP5L", "qgi_ATP5J", "fdr_ATP5J", "qgi_NDUFA2", "fdr_NDUFA2", "mitocarta", "oxphos"]] \
    .sort_index().round(6).to_csv(RES / "hap1_genes.tsv.gz", sep="\t", compression=GZ)
kk[["symbol", "mean_dz", "oligomycin", "dep_median", "z", "pct"]].sort_index().round(6) \
    .to_csv(RES / "k562_genes.tsv.gz", sep="\t", compression=GZ)

json.dump(N, open(RES / "numbers_analysis.json", "w"), indent=1, sort_keys=True, default=str)
for kx in sorted(N):
    print(kx, N[kx])
