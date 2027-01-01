#!/usr/bin/env python3
"""Step 3: what a GSE44770 'validation' of a GSE33000-trained model can show.

Gene-level matrices: GPL4372 gene symbols (single-symbol probes), one probe per gene chosen by mean GSE33000 level
(label-free). Training uses the 467 GSE33000 Alzheimer (AD) and non-demented control arrays; 'without twins' drops the
GSE33000 arrays whose copy sits in GSE44770 (from step 1). Test set: all 230 GSE44770 arrays.

1. Refits of four published gene lists with logistic regression and with each paper's model class: AUC in GSE44770
   when trained on all 467 arrays, on the arrays without a twin, on 50 random training sets of the same size, and in
   30 random 70% training splits, scoring separately the GSE44770 arrays whose twin was or was not in training.
2. Real-label pipeline: top-k genes by Welch t on the training set, L2 logistic regression (C = 1) on standardised
   genes, AUC in GSE44770, k = 5, 20, 50.
3. Random-label test: AD and control labels permuted across the 467 GSE33000 arrays (200 times); each
   GSE44770 twin inherits its twin's label and the 3 arrays without a twin get random labels; the same pipeline
   trained with and without the twins.

One random generator (seed 20261224) is used in this order. Writes results/refits.tsv, results/real_label_pipeline.tsv,
results/permutation_aucs.tsv, results/permutation_summary.tsv and results/gene_presence.tsv.
"""
import os

import numpy as np
import pandas as pd
from sklearn.ensemble import GradientBoostingClassifier, RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVC

from common import GEO, HERE, RES, SEED, load_ad_pair, read_annot

NPERM = int(os.environ.get("NPERM", 200))
NSUB, NSPLIT = (3, 2) if os.environ.get("QUICK") else (50, 30)   # QUICK=1: code test only
NJOBS = int(os.environ.get("SLURM_CPUS_PER_TASK", 1))
rng = np.random.default_rng(SEED)

A, B, ma, mb, sa, sb, _ = load_ad_pair()
pairs = pd.read_csv(RES / "overlap_pairs.tsv", sep="\t")
twin_of = dict(zip(pairs.gsm_GSE44770, pairs.best_gsm_GSE33000.where(pairs.twin, None)))
twins33 = set(pairs.loc[pairs.twin, "best_gsm_GSE33000"])

lab33 = ma["ch2|disease status"].map({"Alzheimer's disease": 1, "non-demented": 0})
lab44 = mb["ch2|disease"].map({"A": 1, "N": 0})

ann = read_annot(GEO / "GPL4372.annot.gz")
ann = ann[~ann["Gene symbol"].str.contains("///")]
sym = dict(zip(ann["ID"], ann["Gene symbol"]))
probes = [p for p in A.index if p in sym]
pick = (pd.DataFrame({"p": probes, "s": [sym[p] for p in probes], "m": A.loc[probes].mean(axis=1).values})
        .sort_values(["m", "p"], ascending=[False, True]).drop_duplicates("s"))
GA = A.loc[pick.p.values]
GA.index = pick.s.values
GB = B.loc[pick.p.values]
GB.index = pick.s.values
print("genes", GA.shape[0])

keepA = sorted(lab33.dropna().index)
XA = GA[keepA].T
yB = lab44.loc[GB.columns].astype(int).values
XB = GB.T
nodupA = [g for g in keepA if g not in twins33]
print("GSE33000 AD and control arrays", len(keepA), "without a GSE44770 twin", len(nodupA))


def make(model):
    if model == "lr":
        return LogisticRegression(C=1.0, max_iter=5000)
    if model == "svm_rbf":
        return SVC(kernel="rbf", C=1.0, gamma="scale")
    if model == "rf":
        return RandomForestClassifier(n_estimators=500, random_state=1, n_jobs=NJOBS)
    if model == "gb":
        return GradientBoostingClassifier(random_state=1)
    raise ValueError(model)


def score(clf, X):
    return clf.decision_function(X) if hasattr(clf, "decision_function") else clf.predict_proba(X)[:, 1]


def fit_eval(genes, train_idx, model, by_seen=False):
    Xtr = XA.loc[train_idx, genes].values
    ytr = lab33.loc[train_idx].astype(int).values
    sc = StandardScaler().fit(Xtr)
    clf = make(model).fit(sc.transform(Xtr), ytr)
    s = score(clf, sc.transform(XB[genes].values))
    auc = roc_auc_score(yB, s)
    if not by_seen:
        return auc
    tr = set(train_idx)
    seen = np.array([twin_of[g] is not None and twin_of[g] in tr for g in GB.columns])
    a_seen = roc_auc_score(yB[seen], s[seen]) if len(set(yB[seen])) == 2 else np.nan
    a_unseen = roc_auc_score(yB[~seen], s[~seen]) if len(set(yB[~seen])) == 2 else np.nan
    return auc, a_seen, a_unseen, int(seen.sum())


# ------------------------------------------------------------------ 1. refits of published gene lists
papers = pd.read_csv(HERE / "paper_models.tsv", sep="\t", dtype=str).fillna("")
gp, rows = [], []
for p in papers.itertuples():
    genes_all = p.genes.split(",")
    genes = [g for g in genes_all if g in GA.index]
    gp += [{"source_id": p.source_id, "gene": g, "on_array": g in GA.index} for g in genes_all]
    if len(genes) < len(genes_all):
        print(f"WARNING {p.source_id}: genes not on the array: {sorted(set(genes_all) - set(genes))}")
    for model in p.models.split(","):
        full = fit_eval(genes, keepA, model)
        nod = fit_eval(genes, nodupA, model)
        sm = [fit_eval(genes, sorted(rng.choice(keepA, size=len(nodupA), replace=False)), model) for _ in range(NSUB)]
        sp = [fit_eval(genes, sorted(rng.choice(keepA, size=int(0.7 * len(keepA)), replace=False)), model, by_seen=True)
              for _ in range(NSPLIT)]
        per_gene = {g: round(max(roc_auc_score(yB, XB[g]), 1 - roc_auc_score(yB, XB[g])), 3) for g in genes}
        rows.append({"source_id": p.source_id, "label": p.label, "model": model, "n_genes": len(genes),
                     "reported_auc_GSE44770": p.reported_auc_GSE44770,
                     "auc_trained_all": round(full, 4), "auc_trained_without_twins": round(nod, 4),
                     "change": round(nod - full, 4),
                     "auc_size_matched_median": round(float(np.median(sm)), 4),
                     "split70_auc_all_median": round(float(np.median([x[0] for x in sp])), 4),
                     "split70_auc_twin_in_training_median": round(float(np.nanmedian([x[1] for x in sp])), 4),
                     "split70_auc_twin_held_out_median": round(float(np.nanmedian([x[2] for x in sp])), 4),
                     "split70_n_twin_in_training_median": float(np.median([x[3] for x in sp])),
                     "per_gene_auc": ";".join(f"{g}={v}" for g, v in per_gene.items())})
        print(rows[-1], flush=True)
pd.DataFrame(rows).to_csv(RES / "refits.tsv", sep="\t", index=False)
pd.DataFrame(gp).to_csv(RES / "gene_presence.tsv", sep="\t", index=False)


# ------------------------------------------------------------------ 2. real-label pipeline
def welch_top(X, y, k):
    x1, x0 = X[y == 1], X[y == 0]
    t = (x1.mean(0) - x0.mean(0)) / np.sqrt(x1.var(0, ddof=1) / len(x1) + x0.var(0, ddof=1) / len(x0))
    return np.argsort(-np.abs(t), kind="stable")[:k]


def pipe(train_idx, ytr, ytest, k):
    Xtr = XA.loc[train_idx].values
    top = welch_top(Xtr, ytr, k)
    sc = StandardScaler().fit(Xtr[:, top])
    clf = LogisticRegression(C=1.0, max_iter=5000).fit(sc.transform(Xtr[:, top]), ytr)
    return roc_auc_score(ytest, clf.decision_function(sc.transform(XB.values[:, top])))


KS = [5, 20, 50]
real = []
for k in KS:
    full = pipe(keepA, lab33.loc[keepA].astype(int).values, yB, k)
    nod = pipe(nodupA, lab33.loc[nodupA].astype(int).values, yB, k)
    real.append({"k": k, "auc_with_twins": round(full, 4), "auc_without_twins": round(nod, 4)})
    print(real[-1], flush=True)
pd.DataFrame(real).to_csv(RES / "real_label_pipeline.tsv", sep="\t", index=False)

# ------------------------------------------------------------------ 3. random-label test
brain = {g: (twin_of[g] if twin_of[g] is not None else g) for g in GB.columns}
no_twin = [g for g in pairs.gsm_GSE44770[~pairs.twin]]
perm_rows = []
for it in range(NPERM):
    perm = pd.Series(rng.permutation(lab33.loc[keepA].astype(int).values), index=keepA)
    extra = {g: int(rng.integers(0, 2)) for g in no_twin}
    yBp = np.array([perm[brain[g]] if brain[g] in perm.index else extra[g] for g in GB.columns])
    if len(set(yBp)) < 2:
        print(f"warning: permutation {it} gives GSE44770 a single label; skipped")
        continue
    for k in KS:
        w = pipe(keepA, perm.loc[keepA].values, yBp, k)
        wo = pipe(nodupA, perm.loc[nodupA].values, yBp, k)
        perm_rows.append({"perm": it, "k": k, "auc_with_twins": round(w, 6), "auc_without_twins": round(wo, 6)})
pr = pd.DataFrame(perm_rows)
pr.to_csv(RES / "permutation_aucs.tsv", sep="\t", index=False)
summ = []
for k in KS:
    d = pr[pr.k == k]
    w, wo = d.auc_with_twins.values, d.auc_without_twins.values
    summ.append({"k": k, "n_perm": len(d),
                 "with_median": round(float(np.median(w)), 4), "with_q25": round(float(np.percentile(w, 25)), 4),
                 "with_q75": round(float(np.percentile(w, 75)), 4), "with_frac_gt_065": round(float(np.mean(w > 0.65)), 4),
                 "with_min": round(float(w.min()), 4), "with_max": round(float(w.max()), 4),
                 "without_median": round(float(np.median(wo)), 4), "without_q25": round(float(np.percentile(wo, 25)), 4),
                 "without_q75": round(float(np.percentile(wo, 75)), 4),
                 "without_frac_gt_065": round(float(np.mean(wo > 0.65)), 4),
                 "without_min": round(float(wo.min()), 4), "without_max": round(float(wo.max()), 4)})
ps = pd.DataFrame(summ)
ps.to_csv(RES / "permutation_summary.tsv", sep="\t", index=False)
print(ps.to_string())
