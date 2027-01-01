"""Peak-set contrasts between 2PN and 3PN embryos at the 8-cell and 2-cell stages (GSE101571, hg19).

Definitions
  2PN-only peak   an embryo peak (chr1-22, X) with no base of overlap with any peak of the other embryo type at the
                  same stage (all peaks, no score cut-off); 3PN-only likewise.
  distal          more than 5 kb from every transcript start of GENCODE V19 comprehensive and RefSeq, and not
                  overlapping a UCSC CpG island.
  Alu             overlap of at least 1 bp with a RepeatMasker element of family Alu (whole peak; the window version
                  uses the peak midpoint +-150 bp instead).
  matching        1:1 nearest-neighbor matching of 2PN-only to 3PN-only distal peaks on GC fraction and CpG
                  observed/expected ratio of the midpoint +-150 bp (calipers 0.01 and 0.02), without replacement.
  score strata    within MACS-score deciles of one embryo type's distal peaks, the odds that a peak is missing from the
                  other embryo type when it overlaps an Alu, pooled over deciles (Cochran-Mantel-Haenszel), with a
                  Breslow-Day test of homogeneity across deciles.
  tests           two-sided Fisher exact tests for unmatched sets; exact McNemar tests on the discordant pairs for
                  matched sets (the Fisher test on matched sets is also recorded).

Writes results/peak_tests.tsv (key, value), results/peak_fractions.tsv, results/score_deciles.tsv,
results/sex_chromosomes.tsv and results/<stage>_<type>only_distal.tsv.gz.
"""
import re

import numpy as np
import pandas as pd
import pyfaidx
from scipy.stats import binomtest, fisher_exact
from statsmodels.stats.contingency_tables import StratifiedTable

from common import CHROMS, DL, RES, flag, flag_near, load_cgi, load_peaks, load_rmsk, load_tss, match_pairs, need, to_ivs

RES.mkdir(exist_ok=True)
rng = np.random.default_rng(171)          # used only by the matching, in the order 8-cell then 2-cell
rows = []        # (key, value) records
fracs = []       # tidy fractions for the figure


def rec(k, v):
    print(f"{k}\t{v}", flush=True)
    rows.append((k, v))


tss, n_tss = load_tss()
rec("annot.n_unique_tss", n_tss)
cgi = load_cgi()
rm = load_rmsk()
alu_df = rm[rm.repFamily == "Alu"]
alu = to_ivs(alu_df)
te = to_ivs(rm[rm.repClass.isin(["SINE", "LINE", "LTR", "DNA", "Retroposon"])])
rec("annot.n_alu", len(alu_df))
del rm
fa = pyfaidx.Fasta(str(need(DL / "hg19.fa")), as_raw=True, sequence_always_upper=True)
TPRX = re.compile(r"TAATCC|GGATTA")
YY1 = re.compile(r"GCCAT.TT|AA.ATGGC")


def annotate(df):
    df = df.copy()
    df["near_tss5k"] = flag_near(df, tss, 5000)
    df["near_tss1k"] = flag_near(df, tss, 1000)
    df["cgi"] = flag(df, cgi)
    df["distal"] = (~df.near_tss5k) & (~df.cgi)
    df["alu"] = flag(df, alu)
    df["alu_w300"] = flag(df, alu, half=150)
    df["te"] = flag(df, te)
    mids = (df.start.values + df.end.values) // 2
    gc, cpg, tprx, yy1 = [], [], [], []
    for c, m in zip(df.chrom.values, mids):
        s = fa[c][max(0, m - 150): m + 150]
        L = len(s)
        nc, ng, ncg = s.count("C"), s.count("G"), s.count("CG")
        gc.append((nc + ng) / L)
        cpg.append(ncg * L / (nc * ng) if nc * ng > 0 else 0.0)
        tprx.append(bool(TPRX.search(s)))
        yy1.append(bool(YY1.search(s)))
    df["gc"], df["cpg_oe"], df["tprx"], df["yy1"] = gc, cpg, tprx, yy1
    df["width"] = df.end - df.start
    return df


def fisher_row(a, b, key, stage, setname, feature):
    a = np.asarray(a, bool)
    b = np.asarray(b, bool)
    t = [[int(a.sum()), int((~a).sum())], [int(b.sum()), int((~b).sum())]]
    orr, p = fisher_exact(t)
    rec(key, f"{a.mean():.4f} ({t[0][0]}/{len(a)}) vs {b.mean():.4f} ({t[1][0]}/{len(b)}); OR={orr:.4f}; p={p:.3e}")
    fracs.append(dict(stage=stage, set=setname, feature=feature, n_2pn=len(a), x_2pn=t[0][0], frac_2pn=a.mean(),
                      n_3pn=len(b), x_3pn=t[1][0], frac_3pn=b.mean(), odds_ratio=orr, p=p))


def mcnemar_row(a, b, key):
    """Exact McNemar test for 1:1 matched pairs (a[i] paired with b[i])."""
    a, b = np.asarray(a, bool), np.asarray(b, bool)
    n10, n01 = int((a & ~b).sum()), int((~a & b).sum())
    rec(key, f"{n10} vs {n01}; p={binomtest(n10, n10 + n01, 0.5).pvalue:.3e}")


deciles = []
sexrows = []
for stage in ["8cell", "2cell"]:
    raw2, two = load_peaks(f"{stage}_2pn")
    raw3, three = load_peaks(f"{stage}_3pn")
    for nm, raw in [("2pn", raw2), ("3pn", raw3)]:
        rec(f"{stage}.{nm}.n_peaks_all", len(raw))
        sexrows.append(dict(stage=stage, type=nm, n_all=len(raw), n_chrX=int((raw.chrom == "chrX").sum()),
                            n_chrY=int((raw.chrom == "chrY").sum())))
    two, three = annotate(two), annotate(three)
    two["only"] = ~flag(two, to_ivs(three))
    three["only"] = ~flag(three, to_ivs(two))
    for nm, df in [("2pn", two), ("3pn", three)]:
        rec(f"{stage}.{nm}.n_main", len(df))
        rec(f"{stage}.{nm}.n_distal", int(df.distal.sum()))
        rec(f"{stage}.{nm}.n_only", int(df.only.sum()))
    A = two[two.only & two.distal].reset_index(drop=True)
    B = three[three.only & three.distal].reset_index(drop=True)
    rec(f"{stage}.distal_only.n", f"{len(A)} vs {len(B)}")
    rec(f"{stage}.distal_only.n_2pn", len(A))
    rec(f"{stage}.distal_only.n_3pn", len(B))
    rec(f"{stage}.distal_only.median_score", f"{np.median(A.score):.1f} vs {np.median(B.score):.1f}")
    rec(f"{stage}.distal_only.median_width", f"{np.median(A.width):.0f} vs {np.median(B.width):.0f}")
    fisher_row(A.alu, B.alu, f"{stage}.unmatched.alu", stage, "unmatched", "alu")
    fisher_row(A.alu_w300, B.alu_w300, f"{stage}.unmatched.alu_w300", stage, "unmatched", "alu_w300")
    fisher_row(A.te, B.te, f"{stage}.unmatched.te", stage, "unmatched", "te")
    fisher_row(A.tprx, B.tprx, f"{stage}.unmatched.tprx", stage, "unmatched", "tprx")
    fisher_row(A.chrom == "chrX", B.chrom == "chrX", f"{stage}.unmatched.chrX", stage, "unmatched", "chrX")
    MA, MB = match_pairs(A, B, rng)
    rec(f"{stage}.matched.n_pairs", len(MA))
    rec(f"{stage}.matched.mean_gc", f"{MA.gc.mean():.4f} vs {MB.gc.mean():.4f}")
    rec(f"{stage}.matched.mean_cpg_oe", f"{MA.cpg_oe.mean():.4f} vs {MB.cpg_oe.mean():.4f}")
    fisher_row(MA.alu, MB.alu, f"{stage}.matched.alu", stage, "matched", "alu")
    n10 = int((MA.alu & ~MB.alu).sum())
    n01 = int((~MA.alu & MB.alu).sum())
    rec(f"{stage}.matched.alu.mcnemar", f"{n10} vs {n01}; p={binomtest(n10, n10 + n01, 0.5).pvalue:.3e}")
    fisher_row(MA.alu_w300, MB.alu_w300, f"{stage}.matched.alu_w300", stage, "matched", "alu_w300")
    fisher_row(MA.te, MB.te, f"{stage}.matched.te", stage, "matched", "te")
    fisher_row(MA.tprx, MB.tprx, f"{stage}.matched.tprx", stage, "matched", "tprx")
    mcnemar_row(MA.tprx, MB.tprx, f"{stage}.matched.tprx.mcnemar")
    fisher_row(MA.yy1, MB.yy1, f"{stage}.matched.yy1", stage, "matched", "yy1")
    fisher_row(MA.chrom == "chrX", MB.chrom == "chrX", f"{stage}.matched.chrX", stage, "matched", "chrX")
    na = (~MA.alu.values) & (~MB.alu.values)
    rec(f"{stage}.matched.both_nonalu_pairs", int(na.sum()))
    fisher_row(MA.tprx.values[na], MB.tprx.values[na], f"{stage}.matched_both_nonalu.tprx", stage, "matched_both_nonalu", "tprx")
    mcnemar_row(MA.tprx.values[na], MB.tprx.values[na], f"{stage}.matched_both_nonalu.tprx.mcnemar")
    # whole libraries, no only-sets
    fisher_row(two[two.distal].alu, three[three.distal].alu, f"{stage}.all_distal.alu", stage, "all_distal", "alu")
    # score-stratified absence
    for nm, X in [("2pn_absent_in_3pn", two), ("3pn_absent_in_2pn", three)]:
        Y = X[X.distal].copy()
        Y["dec"] = pd.qcut(Y.score.rank(method="first"), 10, labels=False)
        tabs = []
        for d, g in Y.groupby("dec"):
            t = np.array([[int((g.alu & g.only).sum()), int((g.alu & ~g.only).sum())],
                          [int((~g.alu & g.only).sum()), int((~g.alu & ~g.only).sum())]])
            tabs.append(t.astype(float))
            deciles.append(dict(stage=stage, direction=nm, decile=int(d) + 1, median_score=float(g.score.median()),
                                alu_absent=t[0, 0], alu_n=t[0].sum(), nonalu_absent=t[1, 0], nonalu_n=t[1].sum()))
        st = StratifiedTable(tabs)
        rec(f"{stage}.strata.{nm}.cmh_or", f"{st.oddsratio_pooled:.4f}")
        rec(f"{stage}.strata.{nm}.cmh_p", f"{st.test_null_odds().pvalue:.3e}")
        rec(f"{stage}.strata.{nm}.breslow_day_p", f"{st.test_equal_odds().pvalue:.3e}")
    # gzip header without a timestamp, so that reruns are byte-identical
    A.drop(columns=["near_tss1k"]).to_csv(RES / f"{stage}_2pnonly_distal.tsv.gz", sep="\t", index=False,
                                          compression={"method": "gzip", "mtime": 0})
    B.drop(columns=["near_tss1k"]).to_csv(RES / f"{stage}_3pnonly_distal.tsv.gz", sep="\t", index=False,
                                          compression={"method": "gzip", "mtime": 0})

pd.DataFrame(rows, columns=["key", "value"]).to_csv(RES / "peak_tests.tsv", sep="\t", index=False)
pd.DataFrame(fracs).to_csv(RES / "peak_fractions.tsv", sep="\t", index=False, float_format="%.6g")
pd.DataFrame(deciles).to_csv(RES / "score_deciles.tsv", sep="\t", index=False, float_format="%.6g")
pd.DataFrame(sexrows).to_csv(RES / "sex_chromosomes.tsv", sep="\t", index=False)
print("done", flush=True)
