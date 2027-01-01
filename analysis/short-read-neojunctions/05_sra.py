#!/usr/bin/env python3
"""SRA: the canonical RPL22 exon 2 -> 3 junction relative to exon 1 -> 2 by mate length, NJ PSI, and the RPL7 junctions.

Main test (on the fixed panel of 76 public nonmalignant studies in inputs/sra_panel_studies.tsv): per-study
median of J2/J1 over runs with J1 >= 100, in studies with >= 5 such runs per mate-length class (<= 52 nt, 53-74 nt,
>= 75 nt); one-sided Mann-Whitney test that >= 75-nt studies exceed <= 52-nt studies. Sensitivity: the same test over
every SRA study in Snaptron's srav3h compilation (excluding the panel). Both tests are repeated with the studies
that have qualifying runs in both the <= 52-nt and >= 75-nt classes left out, so that the two groups are disjoint.
Outputs (results/): sra_panel_study_medians.tsv, sra_pooled.tsv, sra_within_study.tsv, sra_all_study_medians.tsv,
sra_summary.json"""
import numpy as np
import polars as pl
from scipy.stats import mannwhitneyu

from srn import INTER, J1_MIN, LONG_MIN, RES, SHORT_MAX, STUDY_MIN_RUNS, write_json, write_tsv

s = pl.read_parquet(INTER / "sra_per_sample.parquet").filter(pl.col("mate_len").is_not_null())
s = s.with_columns(pl.when(pl.col("mate_len") <= SHORT_MAX).then(pl.lit("le52"))
                     .when(pl.col("mate_len") >= LONG_MIN).then(pl.lit("ge75"))
                     .otherwise(pl.lit("mid")).alias("rl"))
out = {}


def study_medians(d):
    q = d.filter(pl.col("J1") >= J1_MIN).with_columns((pl.col("J2") / pl.col("J1")).alias("r21"),
                                                        (pl.col("J3") / pl.col("J1")).alias("r31"))
    return (q.group_by(["study", "rl"]).agg(pl.len().alias("n"), pl.col("r21").median().alias("med_r21"),
                                            pl.col("r31").median().alias("med_r31"),
                                            pl.col("mate_len").median().alias("mate_len"),
                                            pl.col("library_layout").first().alias("layout"))
             .filter(pl.col("n") >= STUDY_MIN_RUNS).sort("rl", "study"))


def test(st, tag):
    a = st.filter(pl.col("rl") == "le52")
    b = st.filter(pl.col("rl") == "ge75")
    p = mannwhitneyu(b["med_r21"].to_numpy(), a["med_r21"].to_numpy(), alternative="greater").pvalue
    p3 = mannwhitneyu(b["med_r31"].to_numpy(), a["med_r31"].to_numpy(), alternative="greater").pvalue
    return dict(n_le52=a.height, n_ge75=b.height, n_mid=st.filter(pl.col("rl") == "mid").height,
                median_le52=float(a["med_r21"].median()), median_ge75=float(b["med_r21"].median()),
                n_le52_zero=int((a["med_r21"] == 0).sum()), p=float(p),
                median_r31_le52=float(a["med_r31"].median()), median_r31_ge75=float(b["med_r31"].median()),
                p_r31=float(p3), tag=tag)




def one_class(st):
    """Leave out studies with qualifying runs both at <= 52 nt and at >= 75 nt, so that the two groups are disjoint."""
    both = set(st.filter(pl.col("rl") == "le52")["study"]) & set(st.filter(pl.col("rl") == "ge75")["study"])
    return st.filter(~pl.col("study").is_in(sorted(both))), sorted(both)


panel = s.filter(pl.col("panel"))
st = study_medians(panel)
write_tsv(st, "sra_panel_study_medians.tsv")
out["panel_test"] = test(st, "panel")
st1, both1 = one_class(st)
out["panel_test_disjoint"] = test(st1, "panel, studies in both length classes left out") | {"left_out": both1}
out["panel_size"] = dict(runs=panel.height, studies=panel["study"].n_unique(),
                         studies_with_junction_reads=panel.filter(pl.col("J1") + pl.col("J2") > 0)["study"].n_unique())

# pooled values by mate-length class
rows = []
for lab, d0 in [("panel", panel), ("all_sra", s)]:
    for rl in ["le52", "mid", "ge75"]:
        g = d0.filter(pl.col("rl") == rl)
        nj, j2, j1 = int(g["NJ"].sum()), int(g["J2"].sum()), int(g["J1"].sum())
        e1, it, nv = int(g["R7e1"].sum()), int(g["R7int"].sum()), int(g["R7nov"].sum())
        rows.append(dict(set=lab, rl=rl, runs=g.height, studies=g["study"].n_unique(),
                         studies_nj=g.filter(pl.col("NJ") > 0)["study"].n_unique(),
                         NJ=nj, J2=j2, J1=j1, nj_psi=nj / max(nj + j2, 1), j2_over_j1=j2 / max(j1, 1),
                         nj_over_j1=nj / max(j1, 1),
                         R7e1=e1, R7int=it, R7nov=nv, r7e1_over_int=e1 / max(it, 1),
                         r7nov_psi=nv / max(nv + e1, 1), r7nov_over_int=nv / max(it, 1)))
P = pl.DataFrame(rows)
write_tsv(P, "sra_pooled.tsv")

# within-study comparisons: panel studies with >= 5 qualifying runs in two mate-length classes
both = st.group_by("study").agg(pl.col("rl").n_unique().alias("k")).filter(pl.col("k") >= 2)["study"]
W = st.filter(pl.col("study").is_in(both)).sort("study", "mate_len")
write_tsv(W, "sra_within_study.tsv")
ws = []
for sname in sorted(both.to_list()):
    w = W.filter(pl.col("study") == sname).sort("mate_len")
    ws.append(dict(study=sname, short_len=float(w["mate_len"][0]), long_len=float(w["mate_len"][-1]),
                   short_med=float(w["med_r21"][0]), long_med=float(w["med_r21"][-1]),
                   rises=bool(w["med_r21"][-1] > w["med_r21"][0])))
out["within_study"] = ws
out["within_study_n"] = len(ws)
out["within_study_n_rise"] = int(sum(x["rises"] for x in ws))

# sensitivity: every other srav3h study
oth = s.filter(~pl.col("panel"))
sa = study_medians(oth)
write_tsv(sa, "sra_all_study_medians.tsv")
out["all_other_test"] = test(sa, "all srav3h studies outside the panel")

from scipy.stats import norm  # noqa: E402
# normal-approximation z for the all-SRA test (its p-value underflows)
a_ = sa.filter(pl.col("rl") == "le52")["med_r21"].to_numpy()
b_ = sa.filter(pl.col("rl") == "ge75")["med_r21"].to_numpy()
U = mannwhitneyu(b_, a_, alternative="greater").statistic
n1, n2 = len(b_), len(a_)
z = (U - n1 * n2 / 2) / np.sqrt(n1 * n2 * (n1 + n2 + 1) / 12)
out["all_other_test"]["z"] = float(z)
out["all_other_test"]["log10_p"] = float(norm.logsf(z) / np.log(10))
sa1, both_a = one_class(sa)
a_ = sa1.filter(pl.col("rl") == "le52")["med_r21"].to_numpy()
b_ = sa1.filter(pl.col("rl") == "ge75")["med_r21"].to_numpy()
U = mannwhitneyu(b_, a_, alternative="greater").statistic
n1, n2 = len(b_), len(a_)
out["all_other_test_disjoint"] = dict(n_le52=int(n2), n_ge75=int(n1), n_left_out=len(both_a),
                                      z=float((U - n1 * n2 / 2) / np.sqrt(n1 * n2 * (n1 + n2 + 1) / 12)))

# dose response over all srav3h studies: per-study median J2/J1 and pooled NJ PSI in finer mate-length bins
BINS = [(0, 40, "<=40"), (41, 52, "41-52"), (53, 64, "53-64"), (65, 74, "65-74"), (75, 80, "75-80"),
        (81, 100, "81-100"), (101, 125, "101-125"), (126, 10 ** 6, ">125")]
# mate lengths are averages and can end in .5 (e.g. 74.5 nt), so each bin runs from its lower bound up to the next bin's
# lower bound (74.5 falls in 65-74, as in the main test's classes, where 74.5 is not "75 nt or more")
lab = pl.lit(None, dtype=pl.Utf8)
for (lo, hi, nm), nxt in zip(reversed(BINS), [None] + [b[0] for b in reversed(BINS)][:-1]):
    cond = pl.col("mate_len") >= lo
    if nxt is not None:
        cond = cond & (pl.col("mate_len") < nxt)
    lab = pl.when(cond).then(pl.lit(nm)).otherwise(lab)
s2 = s.with_columns(lab.alias("bin"))
q = s2.filter(pl.col("J1") >= J1_MIN).with_columns((pl.col("J2") / pl.col("J1")).alias("r21"))
sb = (q.group_by(["study", "bin"]).agg(pl.len().alias("n"), pl.col("r21").median().alias("med_r21"))
        .filter(pl.col("n") >= STUDY_MIN_RUNS))
rows = []
for lo, hi, nm in BINS:
    x = sb.filter(pl.col("bin") == nm)["med_r21"]
    g = s2.filter(pl.col("bin") == nm)
    nj, j2, j1 = int(g["NJ"].sum()), int(g["J2"].sum()), int(g["J1"].sum())
    inf = g.filter(pl.col("NJ") + pl.col("J2") >= 300)
    # the per-sample 1% rule as applied to TCGA tumours (at least 1 NJ read and NJ/(NJ+J2) >= 1%), among runs with
    # at least J1_MIN reads at the copy-free exon 1->2 junction, so that depth does not depend on read length
    dep = g.filter(pl.col("J1") >= J1_MIN)
    n_rule = int(((dep["NJ"] >= 1) & (dep["NJ"] / (dep["NJ"] + dep["J2"]) >= 0.01)).sum())
    rows.append(dict(bin=nm, lo=lo, hi=min(hi, 300), runs=g.height, studies=g["study"].n_unique(), n_studies_med=len(x),
                     q25=float(x.quantile(0.25)) if len(x) else None, median=float(x.median()) if len(x) else None,
                     q75=float(x.quantile(0.75)) if len(x) else None,
                     NJ=nj, J2=j2, J1=j1, nj_psi=nj / max(nj + j2, 1), nj_over_j1=nj / max(j1, 1),
                     pooled_j2_over_j1=j2 / max(j1, 1),
                     n_j1=dep.height, n_j1_rule1=n_rule,
                     n_inf=inf.height, n_inf_pos1=int((inf["NJ"] / (inf["NJ"] + inf["J2"]) >= 0.01).sum()),
                     r7e1_over_j1=float(g["R7e1"].sum() / max(j1, 1)), r7int_over_j1=float(g["R7int"].sum() / max(j1, 1)),
                     r7nov_over_j1=float(g["R7nov"].sum() / max(j1, 1)),
                     r7nov_psi=float(g["R7nov"].sum() / max(g["R7nov"].sum() + g["R7e1"].sum(), 1)),
                     j3_over_j1=float(g["J3"].sum() / max(j1, 1))))
B = pl.DataFrame(rows)
write_tsv(B, "sra_dose_response.tsv")
with pl.Config(tbl_rows=20, tbl_cols=20, tbl_width_chars=250):
    print(B)
write_json(RES / "sra_summary.json", out)
with pl.Config(tbl_rows=40, tbl_cols=40, tbl_width_chars=250):
    print(P)
    print(W)
print(out)
