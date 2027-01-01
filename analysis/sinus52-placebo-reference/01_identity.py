"""Which visit is the reference of the placebo column of Table E4?

Recomputes every numeric entry of Table E4 (Gayvert et al. 2024) from the deposited GEO matrix under the paired
baseline design stated in the article and under alternatives, including a patient-intercept model whose reference
level is the early-termination (ET) visit. Also: the range test (printed placebo values that no average of the 19
paired changes can produce), the shrinkage of the printed selection rule, and which permutation construction
reproduces the printed P values.

Writes results/e4_recomputed.tsv (one row per Table E4 entry, including the recomputed permutation P values),
results/identity_summary.tsv (aggregates, including the P-value comparisons), and results/alternatives.tsv. No
participant or sample identifiers are written.
"""
import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr

from common import TOL, load_e4, load_sinus, pairs_of, write_tsv

SEED = 20261229
NPERM = 10000

expr, s, series = load_sinus()
e4 = load_e4()
P = pairs_of(s)
summ = []


def rec(k, v):
    summ.append((k, v))
    print(k, v, flush=True)


rec("geo_last_update", series["!Series_last_update_date"][0][0])
rec("n_probes_matrix", expr.shape[0])
rec("n_arrays", expr.shape[1])
for (arm, visit), n in s.groupby(["arm", "visit"]).size().items():
    rec(f"arrays_{arm}_{visit}", int(n))
for arm in ["Dupilumab", "Placebo"]:
    rec(f"subjects_{arm}", int(s.loc[s.arm == arm, "subject"].nunique()))
    rec(f"pairs_{arm}", int((P.arm == arm).sum()))
    rec(f"pairs_with_early_{arm}", int(((P.arm == arm) & P.early.notna()).sum()))
multi = s.groupby("subject").size()
rec("multi_array_subjects", int((multi > 1).sum()))
rec("subjects_with_three_arrays", int((multi >= 3).sum()))

rec("e4_rows", len(e4))
assert e4.probe.isin(expr.index).all()
probes = list(e4.probe)
pd_ = P[P.arm == "Dupilumab"].reset_index(drop=True)
pp_ = P[P.arm == "Placebo"].reset_index(drop=True)


def changes(pp, prb):
    return expr.loc[prb, list(pp.post)].values - expr.loc[prb, list(pp.pre)].values


Cd = changes(pd_, probes)            # 197 x 47
Cp = changes(pp_, probes)            # 197 x 19
Dm, Pm = Cd.mean(1), Cp.mean(1)


def visit_model(arm, ref, subjects):
    """Patient fixed effects plus a visit factor with an explicit reference level, fitted by least squares to all
    arrays of the chosen subjects; returns the post-treatment coefficient for each Table E4 probe."""
    sub = s[(s.arm == arm) & s.subject.isin(subjects)]
    subj = sorted(sub.subject.unique())
    levels = sorted(sub.visit.unique())
    nonref = [l for l in levels if l != ref]
    X = np.zeros((len(sub), len(subj) + len(nonref)))
    for i, (sj, v) in enumerate(zip(sub.subject, sub.visit)):
        X[i, subj.index(sj)] = 1
        if v != ref:
            X[i, len(subj) + nonref.index(v)] = 1
    assert np.linalg.matrix_rank(X) == X.shape[1]
    Y = expr.loc[probes, list(sub.index)].values.T
    beta = np.linalg.lstsq(X, Y, rcond=None)[0]
    return beta[len(subj) + nonref.index("post")], X.shape


P_ET, shp = visit_model("Placebo", "early", list(pp_.subject))
rec("placebo_et_design_rows", shp[0])
rec("placebo_et_design_cols", shp[1])
P_pre_all, _ = visit_model("Placebo", "pre", list(s.loc[s.arm == "Placebo", "subject"].unique()))
D_pre_all, _ = visit_model("Dupilumab", "pre", list(s.loc[s.arm == "Dupilumab", "subject"].unique()))

# closed form for the one placebo participant with three arrays
trip = pp_.index[pp_.early.notna()]
assert len(trip) == 1
t = int(trip[0])
a = expr.loc[probes, pp_.pre[t]].values
b = expr.loc[probes, pp_.post[t]].values
e = expr.loc[probes, pp_.early[t]].values
P_closed = (a + b + Pm) / 2 - e
rec("max_abs_ols_minus_closed_form", float(np.max(np.abs(P_ET - P_closed))))
rec("max_abs_preref_ols_minus_paired_mean_placebo", float(np.max(np.abs(P_pre_all - Pm))))
rec("max_abs_preref_ols_minus_paired_mean_drug", float(np.max(np.abs(D_pre_all - Dm))))

pl, dr, df_, pv = e4.placebo.values, e4.drug.values, e4.dfc.values, e4.p.values
mp, md, mf = ~np.isnan(pl), ~np.isnan(dr), ~np.isnan(df_)
rec("n_numeric_placebo", int(mp.sum()))
rec("n_numeric_drug", int(md.sum()))
rec("n_numeric_dfc", int(mf.sum()))
rec("n_nonnumeric_placebo", int((~mp).sum()))


def nmatch(v, ref, m):
    return int((np.abs(v[m] - ref[m]) <= TOL).sum())


rec("placebo_match_et_reference", nmatch(P_ET, pl, mp))
rec("placebo_match_baseline_paired", nmatch(Pm, pl, mp))
rec("placebo_et_max_abs_dev", float(np.max(np.abs(P_ET[mp] - pl[mp]))))
rec("drug_match_paired", nmatch(Dm, dr, md))
rec("drug_paired_max_abs_dev", float(np.max(np.abs(Dm[md] - dr[md]))))
rec("dfc_match_et_reference", nmatch(Dm - P_ET, df_, mf))
rec("dfc_match_paired", nmatch(Dm - Pm, df_, mf))
r, _ = pearsonr(Pm[mp], pl[mp])
rec("pearson_printed_placebo_vs_paired", float(r))
rec("slope_printed_placebo_on_paired", float(np.polyfit(Pm[mp], pl[mp], 1)[0]))

# ---- alternative constructions of the placebo column ----
pre_all = s[(s.arm == "Placebo") & (s.visit == "pre")].index
post_all = s[(s.arm == "Placebo") & (s.visit == "post")].index
alts = {}
alts["Paired baseline mean (the stated design)"] = Pm
alts["Patient-intercept model, all placebo participants, baseline reference"] = P_pre_all
alts["Unpaired mean of all placebo arrays"] = expr.loc[probes, post_all].mean(axis=1).values - expr.loc[probes, pre_all].mean(axis=1).values
x = Cp.copy(); x[:, t] = e - a
alts["ET array used as week 24 for its participant"] = x.mean(1)
x = Cp.copy(); x[:, t] = b - e
alts["ET array used as baseline for its participant"] = x.mean(1)
x = Cp.copy(); x[:, t] = ((b - a) + (e - a)) / 2
alts["ET array averaged with week 24"] = x.mean(1)
alts["Participant with the ET array dropped"] = np.delete(Cp, t, axis=1).mean(1)
alts["Median paired change"] = np.median(Cp, axis=1)
alts["Reversed sign (baseline minus week 24)"] = -Pm
alts["Week 24 minus ET array, one participant alone"] = b - e
alts["Patient-intercept model, ET reference"] = P_ET
rows = []
for k, v in alts.items():
    d = np.abs(v[mp] - pl[mp])
    rows.append((k, int(mp.sum()), int((d <= TOL).sum()), float(d.max()), float(np.median(d))))
alt = pd.DataFrame(rows, columns=["construction", "n_numeric", "matches_within_0.005", "max_abs_diff", "median_abs_diff"])
write_tsv(alt, "alternatives.tsv", float_format="%.6g")
print(alt.to_string())
others = alt[~alt.construction.isin(["Patient-intercept model, ET reference"])]
rec("n_alternatives", len(others))
rec("alternatives_max_matches", int(others["matches_within_0.005"].max()))

# ---- the ET array given to each other paired placebo participant ----
amatch = []
for j in range(len(pp_)):
    if j == t:
        continue
    aj = expr.loc[probes, pp_.pre[j]].values
    bj = expr.loc[probes, pp_.post[j]].values
    amatch.append(nmatch((aj + bj + Pm) / 2 - e, pl, mp))
rec("assignment_other_participants", len(amatch))
rec("assignment_other_max_matches", int(max(amatch)))

# ---- range test ----
mn, mx = Cp.min(1), Cp.max(1)
outside = mp & ((pl < mn - TOL) | (pl > mx + TOL))
rec("placebo_outside_individual_range", int(outside.sum()))

# ---- printed selection rule and its shrinkage ----
paired_dfc = Dm - Pm
rule = mf & (np.abs(df_) >= 1.5) & (pv < 0.05)
rec("printed_rule_probes", int(rule.sum()))
rec("printed_rule_below_1p5_paired", int((rule & (np.abs(paired_dfc) < 1.5)).sum()))
rec("printed_rule_sign_reversed_paired", int((rule & (np.sign(paired_dfc) != np.sign(df_))).sum()))
rec("dfc_inflated", int((mf & (np.abs(paired_dfc) < np.abs(df_))).sum()))
rec("median_abs_printed_dfc", float(np.median(np.abs(df_[mf]))))
rec("median_abs_paired_dfc", float(np.median(np.abs(paired_dfc[mf]))))
rec("median_abs_printed_placebo", float(np.median(np.abs(pl[mp]))))
rec("median_abs_paired_placebo", float(np.median(np.abs(Pm[mp]))))

# ---- which permutation construction reproduces the printed P values ----
C = np.hstack([Cd, Cp])
is_drug = np.r_[np.ones(Cd.shape[1], bool), np.zeros(Cp.shape[1], bool)]
tt = Cd.shape[1] + t                      # column of the participant with the ET array
n, nd = C.shape[1], Cd.shape[1]


def grp(mask):
    g = C[:, mask].mean(1)
    return (a + b + g) / 2 - e if mask[tt] else g


obs_art = grp(is_drug) - grp(~is_drug)
obs_clean = C[:, is_drug].mean(1) - C[:, ~is_drug].mean(1)
assert np.max(np.abs(obs_art - (Dm - P_ET))) < 1e-9
rng = np.random.default_rng(SEED)
c_hyb = np.zeros(len(probes)); c_clean = np.zeros(len(probes)); c_art = np.zeros(len(probes))
c_hyb1 = np.zeros(len(probes)); c_clean1 = np.zeros(len(probes))
for _ in range(NPERM):
    m = np.zeros(n, bool)
    m[rng.permutation(n)[:nd]] = True
    d_clean = C[:, m].mean(1) - C[:, ~m].mean(1)
    d_art = grp(m) - grp(~m)
    c_hyb += np.abs(d_clean) >= np.abs(obs_art) - 1e-12
    c_clean += np.abs(d_clean) >= np.abs(obs_clean) - 1e-12
    c_art += np.abs(d_art) >= np.abs(obs_art) - 1e-12
    # one-sided: null differences at least as extreme in the direction of the observed difference
    c_hyb1 += np.sign(obs_art) * d_clean >= np.abs(obs_art) - 1e-12
    c_clean1 += np.sign(obs_clean) * d_clean >= np.abs(obs_clean) - 1e-12
p_hyb = c_hyb / NPERM
p_clean = (c_clean + 1) / (NPERM + 1)
p_art = c_art / NPERM
p_hyb1 = c_hyb1 / NPERM
p_clean1 = c_clean1 / NPERM
rec("n_perm_pvalue", NPERM)
mm = mf & ~np.isnan(pv)
for lab, q in [("hybrid", p_hyb), ("clean_paired", p_clean), ("artifact_in_null", p_art),
               ("hybrid_onesided", p_hyb1), ("clean_onesided", p_clean1)]:
    rec(f"pearson_printed_p_vs_{lab}", float(pearsonr(pv[mm], q[mm])[0]))
    rec(f"spearman_printed_p_vs_{lab}", float(spearmanr(pv[mm], q[mm])[0]))
    rec(f"within_0.0005_printed_p_vs_{lab}", int((np.abs(pv[mm] - q[mm]) <= 0.0005 + 1e-12).sum()))
    rec(f"agree_p_lt_0.05_printed_vs_{lab}", int(((pv[mm] < 0.05) == (q[mm] < 0.05)).sum()))
    rec(f"within_0.005_printed_p_vs_{lab}", int((np.abs(pv[mm] - q[mm]) <= 0.005 + 1e-12).sum()))
    rec(f"max_abs_printed_p_vs_{lab}", float(np.max(np.abs(pv[mm] - q[mm]))))
rec("n_printed_p", int(mm.sum()))
rec("printed_p_zero", int((mm & (pv == 0)).sum()))
rec("printed_p_zero_clean_paired_ge_0.05", int((mm & (pv == 0) & (p_clean >= 0.05)).sum()))

out = e4[["row", "probe", "gene", "drug", "q_drug", "placebo", "dfc", "p", "endotype"]].copy()
out = out.rename(columns={"drug": "printed_drug", "placebo": "printed_placebo", "dfc": "printed_dfc", "p": "printed_p",
                          "q_drug": "printed_q_drug"})
out["paired_drug"] = Dm
out["paired_placebo"] = Pm
out["et_reference_placebo"] = P_ET
out["paired_dfc"] = paired_dfc
out["et_reference_dfc"] = Dm - P_ET
out["min_individual_placebo_change"] = mn
out["max_individual_placebo_change"] = mx
out["outside_individual_range"] = outside
out["printed_rule"] = rule
out["p_hybrid"] = p_hyb
out["p_clean_paired"] = p_clean
out["p_artifact_in_null"] = p_art
out["p_hybrid_onesided"] = p_hyb1
out["p_clean_onesided"] = p_clean1
write_tsv(out, "e4_recomputed.tsv", float_format="%.6g")
write_tsv(pd.DataFrame(summ, columns=["quantity", "value"]), "identity_summary.tsv")
print("done")
