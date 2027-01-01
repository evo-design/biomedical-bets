"""Does each participant's arrays come from one person? Sex-chromosome check and expression fingerprints.

Sex score per array = mean z-score of Y-chromosome gene probes minus mean z-score of XIST probes (z across all 172
arrays); arrays are called at the largest gap in the sorted scores. Positive control: the baseline calls must
reproduce the male and female counts by arm in the article's Table I. Two fingerprints that ignore the sex
chromosomes (a fixed panel of common deletion and strong expression-QTL genes, and the 500 autosomal probes most
stable within the other participants' pairs, chosen leaving each participant out) are scored with their own
positive control (at least 90% of labeled pre/post pairs above the 99th percentile of between-person similarity).

Writes results/sex_summary.tsv (aggregates), results/sex_scores.tsv (all array scores, unlabeled and sorted),
results/within_subject_sex_diff.tsv (absolute score differences between arrays of the same participant, by kind of
array pair, without identifiers), and the paired differences and pair flags used by 03_limma.R to data/<slug>/work/.
"""
import itertools

import numpy as np
import pandas as pd

from common import WORK, load_gpl570, load_sinus, pairs_of, symbols_of, write_tsv

expr, s, _ = load_sinus()
ann = load_gpl570().reindex(expr.index)
P = pairs_of(s)
rows = []


def rec(k, v):
    rows.append((k, v))
    print(k, v, flush=True)


X = expr.values
Z = (X - X.mean(1, keepdims=True)) / (X.std(1, keepdims=True) + 1e-9)
symlist = [symbols_of(x) for x in ann.symbol]


def has(g):
    return np.array([g in x for x in symlist])


# ---------- sex ----------
YGENES = ["RPS4Y1", "DDX3Y", "KDM5D", "EIF1AY", "UTY", "USP9Y", "ZFY", "NLGN4Y", "TXLNGY"]
ymask = np.zeros(len(symlist), bool)
for g in YGENES:
    ymask |= has(g)
xmask = has("XIST")
rec("n_y_probes", int(ymask.sum()))
rec("n_xist_probes", int(xmask.sum()))
score = Z[ymask].mean(0) - Z[xmask].mean(0)
ss = np.sort(score)
gaps = np.diff(ss)
gi = int(np.argmax(gaps))
mid = (ss[gi] + ss[gi + 1]) / 2
rec("largest_gap", float(gaps[gi]))
rec("second_gap", float(np.sort(gaps)[-2]))
sex = np.where(score > mid, "M", "F")
rec("ambiguous_arrays", int((np.abs(score - mid) < 0.25 * gaps[gi]).sum()))
s["sex"] = sex
s["score"] = score
base = s[s.visit == "pre"]
for arm in ["Dupilumab", "Placebo"]:
    for x in ["M", "F"]:
        rec(f"baseline_{arm}_{x}", int(((base.arm == arm) & (base.sex == x)).sum()))
TABLE_I = {("Dupilumab", "M"): 39, ("Dupilumab", "F"): 19, ("Placebo", "M"): 21, ("Placebo", "F"): 10}
rec("table_i_reproduced_exactly", all(int(((base.arm == a) & (base.sex == x)).sum()) == n for (a, x), n in TABLE_I.items()))
multi = s.groupby("subject").filter(lambda g: len(g) > 1)
rec("multi_array_subjects", int(multi.subject.nunique()))
disc = [sj for sj, g in multi.groupby("subject") if g.sex.nunique() > 1]
rec("sex_discordant_subjects", len(disc))
trip_subj = [sj for sj, g in s.groupby("subject") if len(g) >= 3]
assert len(trip_subj) == 1
g3 = s[s.subject == trip_subj[0]].set_index("visit")
rec("triplet_in_discordant", trip_subj[0] in disc)
rec("triplet_pre_post_same_sex", bool(g3.loc["pre", "sex"] == g3.loc["post", "sex"]))
rec("triplet_early_differs_from_pre_and_post", bool(g3.loc["early", "sex"] != g3.loc["pre", "sex"]))
other = [sj for sj in disc if sj != trip_subj[0]]
rec("other_discordant_subjects", len(other))
for sj in other:
    g = s[s.subject == sj]
    rec("other_discordant_arm", g.arm.iloc[0])
    rec("other_discordant_visits", ",".join(sorted(g.visit)))
    rec("other_discordant_is_analyzed_pair", bool(sj in set(P.subject)))

# absolute score differences within participants (no identifiers)
wd = []
for sj, g in multi.groupby("subject"):
    for (i1, r1), (i2, r2) in itertools.combinations(g.iterrows(), 2):
        kinds = tuple(sorted([r1.visit, r2.visit]))
        if sj == trip_subj[0] and "early" in kinds:
            kind = "ET array vs its participant's other arrays"
        elif "early" in kinds:
            kind = "other ET array vs baseline"
        elif r1.sex != r2.sex:
            kind = "discordant baseline-week 24 pair"
        else:
            kind = "baseline-week 24 pair"
        wd.append((kind, abs(r1.score - r2.score)))
wd = pd.DataFrame(wd, columns=["kind", "abs_score_diff"]).sort_values(["kind", "abs_score_diff"]).reset_index(drop=True)
write_tsv(wd, "within_subject_sex_diff.tsv", float_format="%.6g")
write_tsv(pd.DataFrame({"sex_score": np.sort(score)}), "sex_scores.tsv", float_format="%.6g")
rec("sex_score_threshold", float(mid))
rec("within_pairs_concordant_max_abs_diff", float(wd.loc[wd.kind == "baseline-week 24 pair", "abs_score_diff"].max()))
rec("et_vs_own_min_abs_diff", float(wd.loc[wd.kind.str.startswith("ET array"), "abs_score_diff"].min()))

# ---------- expression fingerprints (sex chromosomes and control probes excluded) ----------
auto = ~(ann.chrom.str.contains("Chromosome X") | ann.chrom.str.contains("Chromosome Y")).values
auto &= (ann.chrom != "").values & ~np.asarray(expr.index.str.startswith("AFFX"))
PANEL = ["GSTM1", "GSTT1", "GSTT2", "GSTT2B", "UGT2B17", "ERAP2", "HLA-DRB4", "HLA-DQA1", "HLA-DQB1", "HLA-DRB1",
         "HLA-DRB5", "CHI3L2", "PSPHP1", "PSPHL", "POMZP3", "LRRC37A4P", "CRYBB2", "UTS2", "ZNF890P", "THNSL2", "PEX6",
         "CYP4F11", "NLRP2"]
pmask = np.zeros(len(symlist), bool)
found = 0
for g in PANEL:
    m = has(g)
    found += bool(m.any())
    pmask |= m
pmask &= auto
rec("panel_genes_found", found)
rec("panel_probes", int(pmask.sum()))
gsm = list(s.index)
idx = {x: i for i, x in enumerate(gsm)}
subj = s.subject.values
n = len(gsm)
iu = np.triu_indices(n, 1)
same = subj[iu[0]] == subj[iu[1]]


def corrmat(M):
    M = M - M.mean(0, keepdims=True)
    M = M / (np.linalg.norm(M, axis=0, keepdims=True) + 1e-12)
    return M.T @ M


Ci = corrmat(Z[pmask])
thr_panel = np.quantile(Ci[iu][~same], 0.99)
pp = np.array([Ci[idx[a], idx[b]] for a, b in zip(P.pre, P.post)])
rec("panel_null_99th", float(thr_panel))
rec("panel_pairs_above", int((pp > thr_panel).sum()))
rec("panel_pairs_total", len(pp))
rec("panel_control_pass", bool((pp > thr_panel).mean() >= 0.9))

pre_i = np.array([idx[a] for a in P.pre])
post_i = np.array([idx[b] for b in P.post])
A, B = X[:, pre_i], X[:, post_i]


def icc_from(cols):
    a, b = A[:, cols], B[:, cols]
    m = (a + b) / 2
    msb = 2 * m.var(1, ddof=1)
    msw = ((a - b) ** 2).sum(1) / (2 * len(cols))
    return (msb - msw) / (msb + msw + 1e-12)


loso_above, et_loso = [], {}
for sj, g in s.groupby("subject"):
    if len(g) < 2:
        continue
    keep = np.where(P.subject.values != sj)[0]
    ic = icc_from(keep)
    ic[~auto] = -np.inf
    C = corrmat(Z[np.argsort(-ic)[:500]])
    oth = np.array([k for k in range(n) if subj[k] != sj])
    sub = C[np.ix_(oth, oth)]
    so = subj[oth]
    ju = np.triu_indices(len(oth), 1)
    t99 = np.quantile(sub[ju][so[ju[0]] != so[ju[1]]], 0.99)
    v = dict(zip(g.visit, g.index))
    if "pre" in v and "post" in v:
        loso_above.append(C[idx[v["pre"]], idx[v["post"]]] > t99)
    if sj == trip_subj[0]:
        et_loso = {"t99": t99, "pre_post": C[idx[v["pre"]], idx[v["post"]]],
                   "early_pre": C[idx[v["early"]], idx[v["pre"]]], "early_post": C[idx[v["early"]], idx[v["post"]]],
                   "early_best_other": C[idx[v["early"]], oth].max()}
rec("loso_pairs_above", int(np.sum(loso_above)))
rec("loso_pairs_total", len(loso_above))
rec("loso_control_pass", bool(np.mean(loso_above) >= 0.9))
for k, v in et_loso.items():
    rec(f"et_loso_{k}", float(v))
ti = {v: idx[x] for x, v in zip(s.index[s.subject == trip_subj[0]], s.visit[s.subject == trip_subj[0]])}
rec("et_panel_pre_post", float(Ci[ti["pre"], ti["post"]]))
rec("et_panel_early_pre", float(Ci[ti["early"], ti["pre"]]))
rec("et_panel_early_post", float(Ci[ti["early"], ti["post"]]))
oth = [k for k in range(n) if subj[k] != trip_subj[0]]
rec("et_panel_other_above_999th", int((Ci[ti["early"], oth] > np.quantile(Ci[iu][~same], 0.999)).sum()))

# ---------- internal: paired differences and pair flags for 03_limma.R ----------
WORK.mkdir(parents=True, exist_ok=True)
Dif = pd.DataFrame(expr[list(P.post)].values - expr[list(P.pre)].values, index=expr.index,
                   columns=[f"pair{i:02d}" for i in range(len(P))])
Dif.to_csv(WORK / "diffs.tsv.gz", sep="\t", float_format="%.8f", compression={"method": "gzip", "mtime": 0})
meta = pd.DataFrame({"col": Dif.columns, "arm": P.arm.values,
                     "sex_discordant_pair": [s.loc[a, "sex"] != s.loc[b, "sex"] for a, b in zip(P.pre, P.post)],
                     "triplet": P.subject.isin(trip_subj).values})
meta.to_csv(WORK / "pairs_meta.tsv", sep="\t", index=False)
ann[["symbol"]].to_csv(WORK / "probe_symbols.tsv", sep="\t")
rec("pairs_flagged_sex_discordant", int(meta.sex_discordant_pair.sum()))
write_tsv(pd.DataFrame(rows, columns=["quantity", "value"]), "sex_summary.tsv")
print("done")
