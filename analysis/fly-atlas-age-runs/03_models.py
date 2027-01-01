"""Age effects per cell type under two models, the identity behind the run-adjusted model, and the sex-contrast test.

For each cell type (pseudobulk per library from 02_pseudobulk.py; libraries with at least MIN_CELLS_SAMPLE nuclei;
at least MIN_SAMPLES libraries, and at least 2 in each of the six sex x age groups), genes with CPM >= 1 in at least half of the libraries are modelled as log2(CPM + 1)
by ordinary least squares:
  model A   age (days, linear) + sex
  model B   age (days, linear) + sex + sequencing run
Outputs
  results/model_summary.tsv   per cell type: libraries, genes, Spearman rho of the two models' age t, genes at FDR < 0.05
  results/age_t_focal.tsv     per gene: age t and FDR under both models for head CNS neurons, glia, and ensheathing glia
  results/rox.tsv             roX1 and roX2 age t under both models in every cell type
  results/identity.tsv        model B's age coefficient against the contrast of group means it equals
  results/sex_contrast.tsv    male-versus-female median |t| per tissue x broad cell type x age (roX1/roX2 excluded)"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402
from common import MIN_CELLS_SAMPLE, MIN_SAMPLES, RES, ROX, WORK, write_tsv  # noqa: E402

samples = pd.read_csv(RES / "samples.tsv", sep="\t")
RUN = {(r.tissue, r.sex, int(r.age), r.rep): int(r.run) for r in samples.itertuples()}
FOCAL = [("head", "afca_annotation_broad|CNS neuron"), ("head", "afca_annotation_broad|glial cell"),
         ("head", "afca_annotation|ensheathing glial cell")]
# model B's age coefficient as a contrast of sex x age group means (saturated design; see README)
CONTRAST = {"head": ((("male", 70), 1), (("female", 50), -1), (("male", 30), -1), (("female", 30), 1)),
            "body": ((("male", 50), 1), (("female", 30), -1), (("male", 70), -1), (("female", 70), 1))}


def load(part):
    z = np.load(WORK / f"pb_{part}.npz", allow_pickle=False)
    genes = z["genes"]
    return genes, {k: (z[f"s{i}"], z[f"p{i}"], z[f"n{i}"]) for i, k in enumerate(z["keys"])}


def ols_age(Y, cov, cols):
    D = pd.get_dummies(cov[cols].astype(str), drop_first=True, dtype=float)
    D.insert(0, "age", cov["age"].values.astype(float))
    D.insert(0, "icpt", 1.0)
    X = D.values
    n, k = X.shape
    if np.linalg.matrix_rank(X) < k:
        raise ValueError(f"rank-deficient design for {cols}")
    XtXi = np.linalg.inv(X.T @ X)
    B = XtXi @ X.T @ Y
    R = Y - X @ B
    df = n - k
    s2 = (R ** 2).sum(0) / df
    t = B[1] / np.sqrt(s2 * XtXi[1, 1])
    p = 2 * stats.t.sf(np.abs(t), df)
    return B[1], t, p, df


summ, focal, rox, ident, sexc = [], [], [], [], []
for part in ("head", "body"):
    genes, pb = load(part)
    for key, (us, P, nc) in sorted(pb.items()):
        level, ct = key.split("|")
        cov = pd.DataFrame([u.split("_") for u in us], columns=["sex", "age", "rep"])
        cov["age"] = cov["age"].astype(int)
        cov["run"] = [RUN[(part, s, a, r)] for s, a, r in zip(cov["sex"], cov["age"], cov["rep"])]
        cov["n"] = nc
        # sex contrast at each age (broad types; at least 4 libraries per sex)
        if level == "afca_annotation_broad":
            for age in (30, 50, 70):
                kk = ((cov["age"] == age) & (cov["n"] >= MIN_CELLS_SAMPLE)).values
                ca = cov[kk].reset_index(drop=True)
                male = (ca["sex"] == "male").values
                if male.sum() < 4 or (~male).sum() < 4:
                    continue
                Pa = P[kk][:, ~np.isin(genes, ROX)]
                ca_cpm = Pa / Pa.sum(1, keepdims=True) * 1e6
                ga = (ca_cpm >= 1).mean(0) >= 0.5
                Ya = np.log2(ca_cpm[:, ga] + 1)
                t, p = stats.ttest_ind(Ya[male], Ya[~male], axis=0)
                ok = np.isfinite(t)
                runs = sorted(set(ca["run"]))
                sexc.append(dict(tissue=part, cell_type=ct, age=age, same_run=len(runs) == 1,
                                 runs="/".join(map(str, runs)), n_male=int(male.sum()), n_female=int((~male).sum()),
                                 cells_male=int(ca["n"][male].sum()), cells_female=int(ca["n"][~male].sum()),
                                 n_genes=int(ok.sum()), median_abs_t=float(np.median(np.abs(t[ok])))))
        k = (cov["n"] >= MIN_CELLS_SAMPLE).values
        cv = cov[k].reset_index(drop=True)
        per_group = cv.groupby(["sex", "age"]).size()
        if k.sum() < MIN_SAMPLES or len(per_group) < 6 or per_group.min() < 2:
            print(f"skip {part} {key}: {int(k.sum())} libraries with >= {MIN_CELLS_SAMPLE} nuclei, "
                  f"{len(per_group)} sex x age groups, smallest group {int(per_group.min()) if len(per_group) else 0}",
                  flush=True)
            continue
        Pk = P[k]
        cpm = Pk / Pk.sum(1, keepdims=True) * 1e6
        gk = (cpm >= 1).mean(0) >= 0.5
        Y = np.log2(cpm[:, gk] + 1)
        g = genes[gk]
        bA, tA, pA, dfA = ols_age(Y, cv, ["sex"])
        bB, tB, pB, dfB = ols_age(Y, cv, ["sex", "run"])
        fA, fB = stats.false_discovery_control(pA), stats.false_discovery_control(pB)
        groups = per_group
        summ.append(dict(tissue=part, level=level, cell_type=ct, n_libraries=len(cv), n_groups=len(groups),
                         n_genes=int(gk.sum()), df_A=dfA, df_B=dfB, rho=stats.spearmanr(tA, tB).statistic,
                         n_fdr05_A=int((fA < 0.05).sum()), n_fdr05_B=int((fB < 0.05).sum())))
        if (part, key) in FOCAL:
            focal.append(pd.DataFrame(dict(tissue=part, cell_type=ct, gene=g, t_A=tA, fdr_A=fA, t_B=tB, fdr_B=fB)))
        for gene in ROX:
            j = np.where(g == gene)[0]
            if len(j):
                j = j[0]
                rox.append(dict(tissue=part, level=level, cell_type=ct, gene=gene, t_A=tA[j], fdr_A=fA[j],
                                t_B=tB[j], fdr_B=fB[j]))
        mean = {(s, a): Y[((cv["sex"] == s) & (cv["age"] == a)).values].mean(0) for s, a in groups.index}
        c = sum(w * mean[grp] for grp, w in CONTRAST[part]) / 20.0
        ident.append(dict(tissue=part, level=level, cell_type=ct, n_genes=len(c),
                          max_abs_diff=float(np.max(np.abs(c - bB))), max_abs_coef=float(np.max(np.abs(bB)))))
        print(part, key, len(cv), "libraries", int(gk.sum()), "genes", flush=True)

write_tsv(pd.DataFrame(summ).sort_values(["tissue", "level", "cell_type"]), RES / "model_summary.tsv")
write_tsv(pd.concat(focal).sort_values(["tissue", "cell_type", "gene"]), RES / "age_t_focal.tsv")
write_tsv(pd.DataFrame(rox).sort_values(["tissue", "level", "cell_type", "gene"]), RES / "rox.tsv")
write_tsv(pd.DataFrame(ident).sort_values(["tissue", "level", "cell_type"]), RES / "identity.tsv")
write_tsv(pd.DataFrame(sexc).sort_values(["tissue", "cell_type", "age"]), RES / "sex_contrast.tsv")
