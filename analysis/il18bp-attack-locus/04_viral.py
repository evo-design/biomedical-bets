"""Step 4. IL18BP in adult beta cells after the viral RNA mimic poly(I:C) or coxsackievirus B3 (GSE274264,
Veronese-Paniagua et al. 2025).

Files are named <GSM>_<patient>_<time>_<condition> (patient 4 has untimed control and poly(I:C) files). Each treated
sample is paired with the control of the same patient and time; patient 4's untimed control serves for all its treated
samples. Beta gate as in common.py.

Rule: pass if beta-cell IL18BP log2((CPM + 1) ratio) >= 1 in at least half of the poly(I:C) pairs and the
median poly(I:C) CPM is >= 5, provided the positive control (GBP1 or STAT1 log2 fold change >= 1) passes in at least
half of the pairs. CVB3 pairs are descriptive.

Outputs: results/viral_by_sample.tsv, results/viral_pairs.tsv, results/viral_test.tsv
"""
import glob
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
import pandas as pd

from common import DL, QC_MAIN, RES, Cells, log, read_10x

GENES = ["IL18BP", "GBP1", "STAT1", "IRF1", "INS"]
rows = []
for mtx in sorted(glob.glob(str(DL / "GSE274264" / "GSM*_matrix.mtx.gz"))):
    base = Path(mtx).name[: -len("_matrix.mtx.gz")]
    parts = base.split("_")
    gsm, patient, cond = parts[0], parts[1], parts[-1]
    time = parts[2] if len(parts) == 4 else "untimed"
    feats, M = read_10x(str(Path(mtx).parent / base))
    ge = (feats[2] == "Gene Expression").to_numpy()
    c = Cells(M[np.where(ge)[0], :], feats.loc[ge, 1], QC_MAIN)
    r = dict(gsm=gsm, sample=base, patient=patient, time=time, condition=cond)
    r.update(c.summary(c.beta(), GENES))
    rows.append(r)
    log(f"{base}: cells {M.shape[1]} beta {r['n_cells']}")
S = pd.DataFrame(rows)
S.to_csv(RES / "viral_by_sample.tsv", sep="\t", index=False, float_format="%.6g")

pairs = []
for _, t in S[S.condition != "control"].iterrows():
    c = S[(S.patient == t.patient) & (S.condition == "control") & (S.time == t.time)]
    if len(c) == 0:
        c = S[(S.patient == t.patient) & (S.condition == "control") & (S.time == "untimed")]
    if len(c) != 1:
        raise SystemExit(f"{t['sample']}: {len(c)} matching controls")
    c = c.iloc[0]
    l2 = lambda gn: np.log2((t[f"{gn}_cpm"] + 1) / (c[f"{gn}_cpm"] + 1))
    pairs.append(dict(patient=t.patient, time=t.time, condition=t.condition, n_beta_ctrl=int(c.n_cells),
                      n_beta_trt=int(t.n_cells), IL18BP_ctrl=c.IL18BP_cpm, IL18BP_trt=t.IL18BP_cpm,
                      IL18BP_l2fc=l2("IL18BP"), GBP1_ctrl=c.GBP1_cpm, GBP1_trt=t.GBP1_cpm, GBP1_l2fc=l2("GBP1"),
                      STAT1_l2fc=l2("STAT1")))
P = pd.DataFrame(pairs).sort_values(["condition", "patient", "time"])
P.to_csv(RES / "viral_pairs.tsv", sep="\t", index=False, float_format="%.6g")
T = []
for cond in ["PolyIC", "CVB3"]:
    x = P[P.condition == cond]
    pc = int(((x.GBP1_l2fc >= 1) | (x.STAT1_l2fc >= 1)).sum())
    il = int((x.IL18BP_l2fc >= 1).sum())
    med = float(x.IL18BP_trt.median())
    T.append(dict(condition=cond, n_pairs=len(x), posctrl_pass_pairs=pc, posctrl_pass=pc >= len(x) / 2,
                  il18bp_pass_pairs=il, median_treated_cpm=med,
                  il18bp_pass=(il >= len(x) / 2) and (med >= 5) and (pc >= len(x) / 2),
                  gbp1_pass_pairs=int((x.GBP1_l2fc >= 1).sum())))
T = pd.DataFrame(T)
T.to_csv(RES / "viral_test.tsv", sep="\t", index=False, float_format="%.6g")
with pd.option_context("display.width", 250, "display.max_rows", 200):
    log(P.round(3).to_string())
    log(T.to_string())
log("DONE")
