"""Step 04: k-mer counter check on MILES (C1) and the MASTERS difference-in-differences (GEO GSE157585).

C1: on eight MILES muscle runs, PSI from 12 + 12 nt junction k-mer reads is compared with PSI from recount3 junction
counts (pass rule: at least 6 runs, Pearson r >= 0.8, median absolute difference <= 0.05).
MASTERS: for each subject with biopsies before (1) and after (3) 14 weeks of training on metformin or placebo, the change
in PSI; a subject is evaluable with at least 20 denominator reads at both biopsies. Primary test: Welch
95% CI of the mean change on metformin minus that on placebo (raw read counts). Sensitivity analyses: distinct read
sequences instead of raw reads; at least 10 denominator reads; FAS exon 6.
Writes results/tables/masters_subjects_<event>_<counts>_den<k>.tsv, results/c1.tsv and results/masters_summary.tsv.
"""
import numpy as np
import pandas as pd
from scipy import stats

from common import C1_RUNS, COUNTS, RES, TAB, paired_ci, psi, read_tsv, welch_ci


def load(cohort, runs):
    missing = [r for r in runs if not (COUNTS / cohort / f"{r}.tsv").exists()]
    if missing:
        raise SystemExit(f"missing k-mer counts for {len(missing)} {cohort} runs (run 03_count_kmers.sh): {missing[:5]}")
    return pd.concat([read_tsv(COUNTS / cohort / f"{r}.tsv") for r in runs], ignore_index=True)


def psi_table(km, col):
    w = km.pivot_table(index=["run", "event"], columns="junction", values=col).reset_index()
    w["psi"], w["den"] = psi(w.inc_a, w.inc_b, w.skip)
    return w


# ---------------- C1: k-mer counter against recount3 on MILES muscle runs ----------------
rc = read_tsv(TAB / "miles_run_counts.tsv")
rc = rc[rc.event == "INSR_ex11"].copy()
rc["psi_rc"], rc["den_rc"] = psi(rc.inc1, rc.inc2, rc.skip)
km = load("miles", C1_RUNS)
c1 = []
for col in ["raw", "uniq_seq"]:
    w = psi_table(km, col)
    w = w[w.event == "INSR_ex11"].merge(rc[["run", "inc1", "inc2", "skip", "psi_rc"]], on="run", suffixes=("", "_rc"))
    w = w.dropna(subset=["psi", "psi_rc"])
    r = stats.pearsonr(w.psi, w.psi_rc)[0]
    mad = float(np.median(np.abs(w.psi - w.psi_rc)))
    c1.append(dict(counts=col, n_runs=len(w), pearson_r=r, median_abs_diff=mad,
                   passed=bool(len(w) >= 6 and r >= 0.8 and mad <= 0.05)))
    w.to_csv(TAB / f"c1_runs_{col}.tsv", sep="\t", index=False)
c1 = pd.DataFrame(c1)
c1.to_csv(RES / "c1.tsv", sep="\t", index=False)
print(c1.round(4).to_string(index=False))
# library complexity example: inclusion reads and distinct inclusion read sequences per MILES run
lc = km[(km.event == "INSR_ex11") & km.junction.isin(["inc_a", "inc_b"])].groupby("run")[["raw", "uniq_seq"]].sum()
lc.to_csv(TAB / "c1_inclusion_complexity.tsv", sep="\t")

# ---------------- MASTERS ----------------
des = read_tsv(TAB / "masters_design.tsv", dtype={"subject": str})
km = load("masters", des.run.tolist())
nr = km.groupby("run").nreads.first()
print(f"MASTERS runs counted: {km.run.nunique()} of {len(des)}; reads per run median {nr.median() / 1e6:.1f}M, "
      f"min {nr.min() / 1e6:.1f}M")


def did(event, col, minden):
    w = psi_table(km, col)
    w = w[w.event == event].merge(des, on="run")
    p = w.pivot_table(index=["arm", "subject"], columns="biopsy", values=["psi", "den"])
    p.columns = [f"{a}{b}" for a, b in p.columns]
    p = p.reset_index().dropna(subset=["den1", "den3"])
    ev = p[(p.den1 >= minden) & (p.den3 >= minden)].copy()
    ev["d"] = ev.psi3 - ev.psi1
    ev.to_csv(TAB / f"masters_subjects_{event}_{col}_den{minden}.tsv", sep="\t", index=False)
    row = dict(event=event, counts=col, min_den=minden)
    for arm, lab in (("metPRT", "met"), ("plaPRT", "pla")):
        x = ev[ev.arm == arm]
        row[f"n_{lab}"] = len(x)
        row[f"n_{lab}_paired"] = int((p.arm == arm).sum())
        row[f"baseline_{lab}"] = x.psi1.mean()
        row[f"median_den_{lab}"] = float(np.median(np.r_[x.den1, x.den3])) if len(x) else np.nan
        if len(x) >= 2:
            r = paired_ci(x.d)
            row.update({f"within_{lab}": r["est"], f"within_{lab}_lo": r["lo"], f"within_{lab}_hi": r["hi"]})
    a, b = ev[ev.arm == "metPRT"].d, ev[ev.arm == "plaPRT"].d
    if len(a) >= 2 and len(b) >= 2:
        r = welch_ci(a, b)
        row.update(did=r["est"], lo=r["lo"], hi=r["hi"], half=r["half"], df=r["df"], p=r["p"])
    return row


rows = [did("INSR_ex11", "raw", 20), did("INSR_ex11", "uniq_seq", 20), did("INSR_ex11", "raw", 10),
        did("FAS_ex6", "raw", 10)]
res = pd.DataFrame(rows)
p0 = res.iloc[0]
res["decision"] = ""
dec = ("supports" if (p0.hi < 0.10 and p0.half <= 0.05 and c1.passed.iloc[0]) else
       "contradicts" if (p0.lo > 0 and p0.did >= 0.05) else "inconclusive")
res.loc[0, "decision"] = dec
res.to_csv(RES / "masters_summary.tsv", sep="\t", index=False)
print(res.round(4).T.to_string())
