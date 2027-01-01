"""Step 05: GSE224900 bed-rest trial (PRJNA933087), INSR exon 11 PSI from junction 24-mer counts.

Placebo or metformin (titrated to 2 g/day over a 2-week run-in, continued through 5 days of bed rest); vastus
lateralis biopsies at baseline (pre), after the run-in (wk2) and after bed rest (post). A biopsy is evaluable with at
least 10 denominator reads. Primary contrast: (wk2 - pre) on metformin minus the same on
placebo, Welch 95% CI. Secondary: the same for post bed rest, and within-arm paired changes. Exploratory: at least 20
denominator reads. Library check: the MILES library filter (discordant inclusion junctions or no inclusion reads).
Writes results/tables/gse224900_subject_psi.tsv, gse224900_changes_den10.tsv and results/gse224900_summary.tsv.
"""
import numpy as np
import pandas as pd
from scipy import stats

from common import COUNTS, RES, TAB, paired_ci, psi, read_tsv, welch_ci

des = read_tsv(TAB / "gse224900_design.tsv")
missing = [r for r in des.run if not (COUNTS / "gse224900" / f"{r}.tsv").exists()]
if missing:
    raise SystemExit(f"missing k-mer counts for {len(missing)} GSE224900 runs (run 03_count_kmers.sh): {missing[:5]}")
km = pd.concat([read_tsv(COUNTS / "gse224900" / f"{r}.tsv") for r in des.run], ignore_index=True)
d = des.merge(km, on="run", validate="one_to_one")
d = d.rename(columns={"skip_e12_e10": "skip", "inc_e12_e11": "inc1", "inc_e11_e10": "inc2"})
d["psi"], d["den"] = psi(d.inc1, d.inc2, d.skip)


def libflag(sk, i1, i2):
    if i1 + i2 > 0 and stats.binomtest(int(i1), int(i1 + i2), 0.5).pvalue < 0.001:
        return "discordant_inc"
    if i1 + i2 == 0 and sk >= 20:
        return "zero_inc"
    return ""


d["flag"] = [libflag(*x) for x in zip(d.skip, d.inc1, d.inc2)]
d.sort_values(["subject", "timepoint"]).to_csv(TAB / "gse224900_subject_psi.tsv", sep="\t", index=False)


def change(tp, minden):
    w = d[d.den >= minden].pivot_table(index=["subject", "arm"], columns="timepoint", values="psi").reset_index()
    w = w.dropna(subset=["pre", tp])
    w["d"] = w[tp] - w.pre
    return w


ch = change("wk2", 10)[["subject", "arm", "pre", "wk2", "d"]].merge(
    change("post", 10)[["subject", "post", "d"]].rename(columns={"d": "d_post"}), on="subject", how="left")
ch.rename(columns={"d": "d_wk2"}).to_csv(TAB / "gse224900_changes_den10.tsv", sep="\t", index=False)

rows = []
for minden, tps in ((10, ("wk2", "post")), (20, ("wk2", "post"))):
    for tp in tps:
        w = change(tp, minden)
        m, p = w[w.arm == "Metformin"].d, w[w.arm == "Placebo"].d
        r = welch_ci(m, p)
        row = dict(min_den=minden, timepoint=tp, did=r["est"], lo=r["lo"], hi=r["hi"], half=r["half"], p=r["p"],
                   n_met=r["n_x"], n_pla=r["n_y"], p_mannwhitney=stats.mannwhitneyu(m, p).pvalue)
        for arm, x in (("met", m), ("pla", p)):
            q = paired_ci(x)
            row.update({f"within_{arm}": q["est"], f"within_{arm}_lo": q["lo"], f"within_{arm}_hi": q["hi"]})
        rows.append(row)
res = pd.DataFrame(rows)
res.to_csv(RES / "gse224900_summary.tsv", sep="\t", index=False)
print(res.round(4).to_string(index=False))

# depth and baseline description
pre = d[d.timepoint == "pre"]
desc = dict(n_runs=len(d), n_flagged=int((d.flag != "").sum()), den_min=d.den.min(), den_max=d.den.max(),
            baseline_met=pre[pre.arm == "Metformin"].psi.mean(), baseline_pla=pre[pre.arm == "Placebo"].psi.mean(),
            n_met=pre[pre.arm == "Metformin"].subject.nunique(), n_pla=pre[pre.arm == "Placebo"].subject.nunique())
med = d.groupby(["arm", "timepoint"]).den.median()
desc.update(median_den_min=med.min(), median_den_max=med.max())
# sensitivity to the baseline imbalance: analysis of covariance, PSI at 2 weeks on arm and baseline PSI (10-read minimum)
w = change("wk2", 10)
X = np.column_stack([np.ones(len(w)), (w.arm == "Metformin").astype(float), w.pre])
b_, *_ = np.linalg.lstsq(X, w.wk2.to_numpy(float), rcond=None)
res_ = w.wk2.to_numpy(float) - X @ b_
dof_ = len(w) - X.shape[1]
se_ = float(np.sqrt(res_ @ res_ / dof_ * np.linalg.inv(X.T @ X)[1, 1]))
tq_ = stats.t.ppf(0.975, dof_)
desc.update(ancova_wk2=float(b_[1]), ancova_wk2_lo=float(b_[1] - tq_ * se_), ancova_wk2_hi=float(b_[1] + tq_ * se_),
            ancova_wk2_p=float(2 * stats.t.sf(abs(b_[1] / se_), dof_)), ancova_wk2_n=len(w))
pd.Series(desc).to_csv(RES / "gse224900_describe.tsv", sep="\t", header=False)
print(pd.Series(desc).round(4).to_string())
