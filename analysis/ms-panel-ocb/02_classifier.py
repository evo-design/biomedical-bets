"""Refit a protein-only MS score on the published 22-peptide Stellar panel and score the replication cohort, then
compare MS with non-MS demyelinating events (DM) within and across oligoclonal-band (OCB) strata. The same strata are
scored with the authors' own final Stellar and Astral models (rebuilt from their deposited per-sample SHAP values), an
IgG-index analogue, and a reference model of clinical markers that includes OCB status.

Inputs: DATA/ms-panel-ocb/parsed/ (01_parse.py). Outputs: results/*.tsv.

Design:
  - Training: cross-sectional discovery records of NC, AIM_P, AIM_C_nMS, AIM_DM_nMS, and MS with a Stellar run, minus
    discovery records that a replication record links to (ID_MAIN_RP). Test: every replication record of those groups.
  - Features: the 22 peptides flagged "contained in final panel"; log2 after flooring at half the smallest positive
    training value; missing values set to the training median; z-scored with training means and SDs.
  - Model: L2 logistic regression, C = 0.1, class-balanced, MS against the other four groups; score = decision function.
  - AUCs are Mann-Whitney AUCs with percentile bootstrap 95% intervals (2,000 resamples of each group, fixed seed).
  - Differences between AUCs on overlapping records (panel minus clinical model; within-diagnosis OCB AUC minus the
    MS vs DM AUC) use paired bootstraps over patients.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from statsmodels.discrete.discrete_model import Logit  # statsmodels.api fails to import under pandas 3
from statsmodels.tools.tools import add_constant
from scipy.stats import mannwhitneyu
from sklearn.linear_model import LogisticRegression

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

A = Path(__file__).resolve().parent
P = DATA / "ms-panel-ocb" / "parsed"
RES = A / "results"
RES.mkdir(exist_ok=True)

ann = pd.read_pickle(P / "annotations.pkl")
st = pd.read_pickle(P / "stellar.pkl")
fin = st[st["contained in final panel"] == "yes"]
assert len(fin) == 22, len(fin)
feat = (fin.Genes + "_" + fin.col0.astype(str)).tolist()
runs = [c for c in st.columns[7:]]
X = fin[runs].T.astype(float)
X.columns = feat
run2id = ann.dropna(subset=["Run_Stellar_Measurement"]).set_index("Run_Stellar_Measurement").ID
X.index = X.index.map(run2id)
assert X.index.notna().all() and X.index.is_unique

G = ["NC", "AIM_P", "AIM_C_nMS", "AIM_DM_nMS", "MS"]
DM = "AIM_DM_nMS"
a = ann[ann.MSgroup.isin(["MS", "nonMS"])].set_index("ID")
linked = set(a.loc[a.Experiment == "cross-sectional_replication", "ID_MAIN_RP"].dropna())
grp = a.Diagnosis_group_autoimmune_split_short
tr_ids = a.index[(a.Experiment == "cross-sectional_discovery") & grp.isin(G) & a.index.isin(X.index) & ~a.index.isin(linked)]
te_ids = a.index[(a.Experiment == "cross-sectional_replication") & grp.isin(G) & a.index.isin(X.index)]
print("train", len(tr_ids), "test", len(te_ids), grp[te_ids].value_counts().to_dict())
pd.DataFrame([{"n_train": len(tr_ids), "n_train_ms": int((grp[tr_ids] == "MS").sum()), "n_test": len(te_ids),
               "n_linked_discovery_excluded": int(a.index[(a.Experiment == "cross-sectional_discovery") & grp.isin(G)
                                                          & a.index.isin(X.index) & a.index.isin(linked)].size)}]).to_csv(
    RES / "cohort.tsv", sep="\t", index=False)


def prep():
    xt = X.loc[tr_ids].copy()
    xe = X.loc[te_ids].copy()
    for f in feat:
        lo = xt.loc[xt[f] > 0, f].min() / 2
        xt[f] = np.log2(xt[f].clip(lower=lo))
        xe[f] = np.log2(xe[f].clip(lower=lo))
    med = xt.median()
    xt, xe = xt.fillna(med), xe.fillna(med)
    mu, sd = xt.mean(), xt.std(ddof=0)
    return (xt - mu) / sd, (xe - mu) / sd


xt, xe = prep()
ytr = (grp[tr_ids] == "MS").astype(int).values


def fit(C=0.1, bal="balanced", mask=None, cols=feat):
    m = np.ones(len(tr_ids), bool) if mask is None else mask
    clf = LogisticRegression(C=C, class_weight=bal, max_iter=5000).fit(xt.loc[m, cols], ytr[m])
    return clf.decision_function(xe[cols])


ocb = a.Oligoclonal_bands.fillna("unknown")
te = pd.DataFrame({"grp": grp[te_ids].values, "ocb": ocb[te_ids].values,
                   "linked": a.loc[te_ids, "ID_MAIN_RP"].notna().values}, index=te_ids)
te.index.name = "ID"
te["panel"] = fit()
te["panel_C1_unbalanced"] = fit(C=1.0, bal=None)
te["panel_ms_vs_dm_training"] = fit(mask=grp[tr_ids].isin(["MS", DM]).values)
humoral = ["JCHAIN", "IGHM", "FCRL5", "CD27", "SDC1"]
te["panel_minus_humoral"] = fit(cols=[f for f in feat if f.split("_")[0] not in humoral])
te["panel_minus_humoral_ctsw"] = fit(cols=[f for f in feat if f.split("_")[0] not in humoral + ["CTSW"]])
qigg = pd.to_numeric(a.QIgG, errors="coerce")
qalb = pd.to_numeric(a.QAlb, errors="coerce")
te["igg_index_analogue"] = (np.log2(qigg.where(qigg > 0)[te_ids]) - np.log2(qalb[te_ids])).values


# Reference model of clinical markers: age, sex, log2(1 + leukocytes), log2 QAlb, log2 QIgG and OCB category
def clin(ids):
    t = a.loc[ids]
    q = pd.to_numeric(t.QIgG, errors="coerce")
    return pd.DataFrame({"age": pd.to_numeric(t.Age, errors="coerce"), "female": (t.Sex == "F").astype(float),
                         "leuko": np.log2(1 + pd.to_numeric(t.Leukocyte_count, errors="coerce")),
                         "QAlb": np.log2(pd.to_numeric(t.QAlb, errors="coerce")), "QIgG": np.log2(q.where(q > 0)),
                         "ocbpos": (ocb[ids] == "positive").astype(float), "border": (ocb[ids] == "borderline").astype(float),
                         "unknown": (ocb[ids] == "unknown").astype(float)}, index=ids)


ct, ce = clin(tr_ids), clin(te_ids)
med = ct.median()
ct, ce = ct.fillna(med), ce.fillna(med)
mu, sd = ct.mean(), ct.std(ddof=0).replace(0, 1)
te["clinical_reference"] = LogisticRegression(C=0.1, class_weight="balanced", max_iter=5000).fit(
    (ct - mu) / sd, ytr).decision_function((ce - mu) / sd)


# Authors' final models: P(MS) from the deposited per-sample SHAP values (softmax over the six classes, equal bases)
def authors_pms(sheet, idcol):
    s = pd.read_pickle(P / sheet)
    if idcol != "Sample_ID":
        rep = ann[ann.Experiment == "cross-sectional_replication"]
        s["Sample_ID"] = s[idcol].map(dict(zip(rep[idcol], rep.ID)))
        assert s.Sample_ID.notna().all()
    meta = {"predicting_for_this_disease", "dataset", "cohort", "Sample_ID", idcol}
    fcols = [c for c in s.columns if c not in meta and pd.api.types.is_numeric_dtype(s[c])]
    s["margin"] = s[fcols].sum(axis=1)
    M = s.pivot(index="Sample_ID", columns="predicting_for_this_disease", values="margin")
    Pm = np.exp(M.sub(M.max(axis=1), axis=0))
    Pm = Pm.div(Pm.sum(axis=1), axis=0)
    print(sheet, "features", len(fcols), "samples", M.shape[0])
    return Pm["MS"]


stellar_pms = authors_pms("shap_stellar_rep.pkl", "Sample_ID")
astral_pms = authors_pms("shap_astral_rep.pkl", "Run_Astral_Measurement")
te["authors_stellar"] = stellar_pms.reindex(te.index).values
te["authors_astral"] = astral_pms.reindex(te.index).values

SEEDS = iter(range(10_000, 20_000))


def auc_ci(s1, s0, B=2000):
    s1 = np.asarray(s1, float)
    s0 = np.asarray(s0, float)
    s1, s0 = s1[~np.isnan(s1)], s0[~np.isnan(s0)]
    d = s1[:, None] - s0[None, :]
    rel = (d > 0) + 0.5 * (d == 0)
    rng = np.random.default_rng(next(SEEDS))
    w1 = rng.multinomial(len(s1), np.ones(len(s1)) / len(s1), B)
    w0 = rng.multinomial(len(s0), np.ones(len(s0)) / len(s0), B)
    bs = ((w1 @ rel) * w0).sum(1) / rel.size
    p = mannwhitneyu(s1, s0, method="asymptotic").pvalue
    return len(s1), len(s0), rel.mean(), np.quantile(bs, .025), np.quantile(bs, .975), p


PAIRS = [("all", "all"), ("positive", "positive"), ("negative", "negative"), ("positive", "negative"), ("negative", "positive")]
SCORERS = ["panel", "authors_stellar", "authors_astral", "igg_index_analogue", "clinical_reference", "panel_C1_unbalanced",
           "panel_ms_vs_dm_training", "panel_minus_humoral", "panel_minus_humoral_ctsw"]
rows = []
for subset in ["all_records", "unlinked_only"]:
    t0 = te if subset == "all_records" else te[~te.linked]
    for model in SCORERS:
        for comp in ["NC", DM]:
            for i, j in PAIRS:
                s1 = t0[(t0.grp == "MS") & ((t0.ocb == i) if i != "all" else True)][model]
                s0 = t0[(t0.grp == comp) & ((t0.ocb == j) if j != "all" else True)][model]
                if min(s1.notna().sum(), s0.notna().sum()) < 5:
                    continue
                rows.append([subset, model, comp, i, j, *auc_ci(s1, s0)])
r = pd.DataFrame(rows, columns="subset scorer comparator ms_ocb comp_ocb n_ms n_comp auc lo hi p".split())
r.to_csv(RES / "auc_strata.tsv", sep="\t", index=False, float_format="%.6g")
pd.set_option("display.width", 200)
print(r[(r.subset == "all_records") & (r.comparator == DM)].round(4).to_string(index=False))

# How well does each score separate OCB-positive from OCB-negative patients within one diagnosis?
rows = []
for model in ["panel", "authors_stellar", "igg_index_analogue"]:
    for g in ["MS", DM, "NC"]:
        t = te[te.grp == g]
        rows.append([model, g, *auc_ci(t[t.ocb == "positive"][model], t[t.ocb == "negative"][model])])
w = pd.DataFrame(rows, columns="scorer group n_pos n_neg auc lo hi p".split())
w.to_csv(RES / "within_diagnosis_ocb.tsv", sep="\t", index=False, float_format="%.6g")
print(w.round(4).to_string(index=False))

# Does the panel score add to OCB status? Logistic regression of MS vs DM in the test set (OCB positive or negative)
t = te[te.grp.isin(["MS", DM]) & te.ocb.isin(["positive", "negative"])].copy()
t["y"] = (t.grp == "MS").astype(int)
t["ocb_positive"] = (t.ocb == "positive").astype(int)
t["panel_z"] = (t.panel - t.panel.mean()) / t.panel.std()
rows = []
for terms in [["ocb_positive"], ["panel_z"], ["ocb_positive", "panel_z"]]:
    m = Logit(t.y.values, add_constant(t[terms].values.astype(float))).fit(disp=0)
    for k, name in enumerate(["const"] + terms):
        rows.append([" + ".join(terms), name, m.params[k], m.bse[k], m.pvalues[k], m.aic, len(t)])
lg = pd.DataFrame(rows, columns="model term coef se p aic n".split())
lg.to_csv(RES / "logit_ocb_panel.tsv", sep="\t", index=False, float_format="%.6g")
print(lg.round(5).to_string(index=False))

# Protein panel minus clinical reference within OCB-negative MS vs OCB-negative DM (paired bootstrap)
i1 = np.flatnonzero(((te.grp == "MS") & (te.ocb == "negative")).values)
i0 = np.flatnonzero(((te.grp == DM) & (te.ocb == "negative")).values)


def auc_fast(x1, x0):
    d = x1[:, None] - x0[None, :]
    return ((d > 0) + 0.5 * (d == 0)).mean()


pv, cv = te.panel.values, te.clinical_reference.values
obs = auc_fast(pv[i1], pv[i0]) - auc_fast(cv[i1], cv[i0])
rng = np.random.default_rng(97)
bs = []
for _ in range(2000):
    b1, b0 = rng.choice(i1, len(i1)), rng.choice(i0, len(i0))
    bs.append(auc_fast(pv[b1], pv[b0]) - auc_fast(cv[b1], cv[b0]))
pd.DataFrame([{"comparison": "OCB-negative MS vs OCB-negative DM", "n_ms": len(i1), "n_dm": len(i0),
               "auc_panel": auc_fast(pv[i1], pv[i0]), "auc_clinical": auc_fast(cv[i1], cv[i0]), "difference": obs,
               "lo": np.quantile(bs, .025), "hi": np.quantile(bs, .975)}]).to_csv(
    RES / "panel_minus_clinical.tsv", sep="\t", index=False, float_format="%.6g")
print("panel minus clinical, OCB-neg/OCB-neg:", round(obs, 4), np.quantile(bs, [.025, .975]).round(4))

# Within-diagnosis OCB AUC minus the MS vs DM AUC on the same records (paired bootstrap over patients, resampled within
# each diagnosis-by-OCB stratum so that every resample keeps the stratum sizes)
assert te.panel.notna().all()
gv, ov = te.grp.values, te.ocb.fillna("missing").values
strata = [np.flatnonzero((gv == g) & (ov == o)) for g in ["MS", DM] for o in sorted(set(ov[gv == g]))]


def within_minus_diag(idx):
    g, o, s = gv[idx], ov[idx], pv[idx]
    diag = auc_fast(s[g == "MS"], s[g == DM])
    return [auc_fast(s[(g == x) & (o == "positive")], s[(g == x) & (o == "negative")]) - diag for x in ["MS", DM]]


obs = within_minus_diag(np.concatenate(strata))
rng = np.random.default_rng(98)
bs = np.array([within_minus_diag(np.concatenate([rng.choice(ix, len(ix)) for ix in strata])) for _ in range(2000)])
wd = pd.DataFrame([{"group": x, "difference": obs[k], "lo": np.quantile(bs[:, k], .025),
                    "hi": np.quantile(bs[:, k], .975), "frac_bootstrap_le_0": (bs[:, k] <= 0).mean()}
                   for k, x in enumerate(["MS", DM])])
wd.to_csv(RES / "within_minus_diagnostic.tsv", sep="\t", index=False, float_format="%.6g")
print(wd.round(4).to_string(index=False))

# Check of the SHAP reconstruction against the authors' deposited ROC AUC tables (replication, Stellar and Astral)
checks = [("OCB_all_states", "MS", "All others"), ("OCB_all_states", "MS", "NC"), ("OCB_all_states", "MS", DM),
          ("OCB_negatives", "MS", "All others"), ("OCB_negatives", "MS", "NC"), ("OCB_negatives", "MS", DM)]
rows = []
for model, pms, rocfile in [("Stellar", stellar_pms, "roc_stellar_rep.pkl"), ("Astral", astral_pms, "roc_astral_rep.pkl")]:
    roc = pd.read_pickle(P / rocfile)
    rep_all = pd.DataFrame({"grp": grp, "ocb": ocb}).loc[pms.index]
    rep_all["pms"] = pms
    for status, cls, other in checks:
        dep = roc[(roc.OCBstatus == status) & (roc.Class_to_identify == cls)
                  & (roc.Additional_classes_to_identify_from == other)]
        assert len(dep) == 1, (model, status, cls, other)
        t = rep_all if status == "OCB_all_states" else rep_all[rep_all.ocb == "negative"]
        s1 = t[t.grp == cls].pms
        s0 = t[t.grp != cls].pms if other == "All others" else t[t.grp == other].pms
        rows.append([model, status, cls, other, len(s1), len(s0), auc_fast(s1.values, s0.values),
                     float(dep.proteomic_marker_AUC.iloc[0]), float(dep.clinical_marker_AUC.iloc[0]),
                     float(dep["AUC_difference_p-val"].iloc[0])])
ck = pd.DataFrame(rows, columns=("model ocb_status class other n_class n_other auc_rebuilt auc_deposited "
                                 "auc_clinical_deposited p_deposited").split())
ck["abs_diff"] = (ck.auc_rebuilt - ck.auc_deposited).abs()
ck.to_csv(RES / "authors_model_check.tsv", sep="\t", index=False, float_format="%.6g")
print(ck.round(4).to_string(index=False))

# Linkage of the test strata to discovery donors (ID_MAIN_RP)
lk = te.groupby(["grp", "ocb"]).linked.agg(["size", "sum"]).reset_index().rename(columns={"size": "n", "sum": "linked"})
lk.to_csv(RES / "test_strata_linkage.tsv", sep="\t", index=False)
print(lk.to_string(index=False))

# Per-record test scores for the figure (public pseudonymous record IDs)
te.reset_index().sort_values("ID").to_csv(RES / "test_scores.tsv", sep="\t", index=False, float_format="%.6g")
