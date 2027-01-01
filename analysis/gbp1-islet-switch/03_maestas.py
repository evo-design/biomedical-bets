"""Step 3. GBP1 in adult primary beta cells after 48 h of single stimuli (GSE237448, Maestas et al. 2024).

Conditions: control (DMSO), thapsigargin (TG, ER stress), brefeldin A (BFA, ER-Golgi stress), IFN-gamma, IL-1beta,
TNF-alpha, IL-1beta + IFN-gamma, and a cytokine mix (CM). Patients 1-3 were pooled with hashtag antibodies: a cell is
assigned to the hashtag with the most counts if that count is >= 10 and >= 3 times the second highest (cells failing
this are dropped). The hashtag-to-condition key is the feature name column of each deposited features file (for
patients 1 and 2 the feature id and name agree; for patient 3 the id is a generic hashtag number and the name gives the
condition). Patients 4 and 5 have one matrix per condition. Beta gate and pseudobulks as in common.py; a pseudobulk
needs >= 20 gated beta cells. Fold change = (CPM treated + 1) / (CPM control + 1).

Outputs: results/maestas_beta_by_condition.tsv, results/maestas_folds.tsv
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
import pandas as pd

from common import DL, RES, Cells, cpm, log, read_10x

D = DL / "GSE237448"
GENES = ["GBP1", "INS", "HSPA5", "DDIT3", "CXCL10", "STAT1", "IRF1", "CD274", "GBP5", "IL18BP"]
CONDS = ["CTRL", "TG", "BFA", "IFNG", "IL1B", "TNFA", "IL1BIFNG", "CM"]
MIN_CELLS = 20


def summarise(c, beta_all, cells, patient, cond):
    sub = np.zeros(c.M.shape[1], bool)
    sub[cells] = True
    beta = beta_all & sub
    r = dict(patient=patient, condition=cond, n_cells=int(sub.sum()), n_beta=int(beta.sum()))
    if beta.sum() > 0:
        pb = c.pseudobulk(beta)
        pc = cpm(pb)
        r["GBP1_umis"] = int(pb["GBP1"])
        for g_ in GENES:
            r[f"{g_}_cpm"] = float(pc[g_])
    return r


rows = []
for prefix, patient in [("GSM7618316_patient1", "P1"), ("GSM7618317_patient2", "P2"), ("GSM7618318_Patient3", "P3")]:
    feats, M = read_10x(str(D / prefix), sep=".")
    ge = (feats[2] == "Gene Expression").to_numpy()
    ab = (feats[2] == "Antibody Capture").to_numpy()
    H = M[np.where(ab)[0], :].toarray()
    key = feats.loc[ab, 1].str.replace("_TotalA", "", regex=False).to_numpy()
    if sorted(key) != sorted(CONDS):
        raise SystemExit(f"{prefix}: unexpected hashtag names {key}")
    srt = np.sort(H, axis=0)
    top, sec = srt[-1], srt[-2]
    lab = key[H.argmax(axis=0)]
    ok = (top >= 10) & (top >= 3 * np.maximum(sec, 1))
    log(f"{patient}: cells {M.shape[1]}, hashtag-assigned {int(ok.sum())}", pd.Series(lab[ok]).value_counts().to_dict())
    c = Cells(M[np.where(ge)[0], :], feats.loc[ge, 1])
    beta_all = c.beta()
    for cond in CONDS:
        rows.append(summarise(c, beta_all, np.where(ok & (lab == cond))[0], patient, cond))
for stem, patient in [("GSM8144177_Patient4", "P4"), ("GSM8144178_Patient5", "P5")]:
    for cond, file_cond in [("CTRL", "DMSO"), ("TG", "TG"), ("BFA", "BFA"), ("IFNG", "IFNG"), ("IL1B", "IL1B"),
                            ("TNFA", "TNFA"), ("IL1BIFNG", "IL1BIFNG"), ("CM", "CM")]:
        feats, M = read_10x(str(D / f"{stem}{file_cond}"))
        ge = (feats[2] == "Gene Expression").to_numpy()
        c = Cells(M[np.where(ge)[0], :], feats.loc[ge, 1])
        rows.append(summarise(c, c.beta(), np.arange(M.shape[1]), patient, cond))
        log(f"{patient} {cond}: cells {M.shape[1]}, beta {rows[-1]['n_beta']}, GBP1 {rows[-1].get('GBP1_cpm', np.nan):.2f}")

R = pd.DataFrame(rows)
R["evaluable"] = R.n_beta >= MIN_CELLS
R.to_csv(RES / "maestas_beta_by_condition.tsv", sep="\t", index=False, float_format="%.6g")
E = R[R.evaluable]
W = E.pivot(index="patient", columns="condition", values="GBP1_cpm")
F = []
for cond in CONDS[1:]:
    for p in W.index:
        if pd.notna(W.loc[p, "CTRL"]) and pd.notna(W.loc[p].get(cond, np.nan)):
            F.append(dict(patient=p, condition=cond, gene="GBP1", ctrl_cpm=W.loc[p, "CTRL"], trt_cpm=W.loc[p, cond],
                          fold=(W.loc[p, cond] + 1) / (W.loc[p, "CTRL"] + 1),
                          pct_of_ifng=100 * W.loc[p, cond] / W.loc[p, "IFNG"] if pd.notna(W.loc[p].get("IFNG")) else np.nan))
for g_ in ["HSPA5", "DDIT3", "CXCL10", "STAT1"]:
    Wg = E.pivot(index="patient", columns="condition", values=f"{g_}_cpm")
    for cond in ["TG", "BFA", "IFNG", "TNFA"]:
        for p in Wg.index:
            if pd.notna(Wg.loc[p, "CTRL"]) and pd.notna(Wg.loc[p].get(cond, np.nan)):
                F.append(dict(patient=p, condition=cond, gene=g_, ctrl_cpm=Wg.loc[p, "CTRL"], trt_cpm=Wg.loc[p, cond],
                              fold=(Wg.loc[p, cond] + 1) / (Wg.loc[p, "CTRL"] + 1)))
F = pd.DataFrame(F)
F.to_csv(RES / "maestas_folds.tsv", sep="\t", index=False, float_format="%.6g")
log(R.pivot(index="patient", columns="condition", values="n_beta").to_string())
log(W.round(2).to_string())
log(F[F.gene == "GBP1"].groupby("condition").fold.agg(["count", "min", "median", "max"]).round(2).to_string())
log(F[F.gene != "GBP1"].groupby(["gene", "condition"]).fold.agg(["count", "min", "median", "max"]).round(2).to_string())
log("DONE")
