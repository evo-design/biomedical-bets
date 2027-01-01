"""Signal-level test from the GEO RPKM tracks, independent of which peaks were called in each embryo type.

For each stage, the 2PN and 3PN peaks are merged into one set of regions (overlapping peaks of either type join one
region, so shared regions do not take the coordinates of one embryo type), and each region is scored in both tracks
(mean RPKM). Each track is normalized by its median over shared promoter regions (regions within 1 kb of a transcript
start that contain peaks of both types), and r = log2((3PN + 0.05) / (2PN + 0.05)) on the normalized values. Among
distal regions (definition as in 01_peaks.py), Alu-overlapping regions are matched 1:1 to non-Alu regions on GC and
CpG o/e, and the difference of median r (Alu minus non-Alu) is tested with a paired Wilcoxon signed-rank test (the
unpaired Mann-Whitney test is also recorded). As a sensitivity test, the matching is repeated on GC, CpG o/e, log2
region width, and log2 normalized 2PN signal (signal_wide.* keys).

Also: normalized 2PN and 3PN signal at 2PN-only distal peaks against random 1-kb windows (6,900, placed in proportion
to chromosome length on chr1-22 and chrX and kept only if free of N bases), and r at promoter regions on chrX against
autosomes.

Writes results/signal_tests.tsv, results/signal_r_<stage>.tsv.gz and results/only_signal_8cell.tsv.gz.
"""
import numpy as np
import pandas as pd
import pyfaidx
from scipy.stats import mannwhitneyu, wilcoxon

from common import CHROMS, DL, RES, flag, flag_near, load_cgi, load_peaks, load_rmsk, load_tss, match_pairs, need, \
    read_track, to_ivs, track_mean

rows = []


def rec(k, v):
    print(f"{k}\t{v}", flush=True)
    rows.append((k, v))


tss, _ = load_tss()
cgi = load_cgi()
rm = load_rmsk()
alu = to_ivs(rm[rm.repFamily == "Alu"])
del rm
fa = pyfaidx.Fasta(str(need(DL / "hg19.fa")), as_raw=True, sequence_always_upper=True)


def gc_cpg(df):
    mids = (df.start.values + df.end.values) // 2
    gc, cpg = [], []
    for c, m in zip(df.chrom.values, mids):
        s = fa[c][max(0, m - 150): m + 150]
        L = len(s)
        nc, ng, ncg = s.count("C"), s.count("G"), s.count("CG")
        gc.append((nc + ng) / L)
        cpg.append(ncg * L / (nc * ng) if nc * ng > 0 else 0.0)
    df["gc"], df["cpg_oe"] = gc, cpg
    return df


def match_on(A, B, rng, cols, cals):
    """Greedy 1:1 nearest-neighbor matching as in common.match_pairs, on any set of columns with their calipers."""
    XA = np.column_stack([A[c].values for c in cols]) / cals
    XB = np.column_stack([B[c].values for c in cols]) / cals
    used = np.zeros(len(B), bool)
    ia, ib = [], []
    for i in rng.permutation(len(A)):
        d = np.abs(XB - XA[i])
        ok = (d <= 1).all(axis=1) & (~used)
        if not ok.any():
            continue
        dist = (d ** 2).sum(axis=1)
        dist[~ok] = np.inf
        j = int(np.argmin(dist))
        used[j] = True
        ia.append(i)
        ib.append(j)
    return A.iloc[ia].reset_index(drop=True), B.iloc[ib].reset_index(drop=True)


def merge_union(two, three):
    """Merge 2PN and 3PN peaks into regions: peaks that overlap (half-open) fall into one region."""
    P = pd.concat([two[["chrom", "start", "end"]].assign(k=2), three[["chrom", "start", "end"]].assign(k=3)])
    out = []
    for c, g in P.groupby("chrom"):
        g = g.sort_values(["start", "end"], kind="stable")
        s, e, k = g.start.values, g.end.values, g.k.values
        new = np.r_[True, s[1:] >= np.maximum.accumulate(e)[:-1]]
        r = pd.DataFrame({"cid": np.cumsum(new), "s": s, "e": e, "h2": k == 2, "h3": k == 3}).groupby("cid") \
            .agg(start=("s", "min"), end=("e", "max"), has2=("h2", "max"), has3=("h3", "max"))
        r.insert(0, "chrom", c)
        out.append(r)
    U = pd.concat(out, ignore_index=True)
    U["src"] = np.where(U.has2 & U.has3, "both", np.where(U.has2, "2pn", "3pn"))
    return U


for k, stage in enumerate(["8cell", "2cell"]):
    rng = np.random.default_rng(2026 + k)
    _, two = load_peaks(f"{stage}_2pn")
    _, three = load_peaks(f"{stage}_3pn")
    U = merge_union(two, three)
    rec(f"{stage}.union.n_regions", len(U))
    rec(f"{stage}.union.n_shared", int((U.src == "both").sum()))
    U["near1k"] = flag_near(U, tss, 1000)
    U["distal"] = (~flag_near(U, tss, 5000)) & (~flag(U, cgi))
    U["alu"] = flag(U, alu)
    t2, t3 = read_track(f"{stage}_2pn"), read_track(f"{stage}_3pn")
    U["sig2"], U["sig3"] = track_mean(U, t2), track_mean(U, t3)
    shared_prom = U[(U.src == "both") & U.near1k]
    n2, n3 = float(np.median(shared_prom.sig2)), float(np.median(shared_prom.sig3))
    rec(f"{stage}.shared_promoter_peaks", len(shared_prom))
    rec(f"{stage}.promoter_median_rpkm", f"{n2:.4f} vs {n3:.4f}")
    U["s2"], U["s3"] = U.sig2 / n2, U.sig3 / n3
    U["r"] = np.log2((U.s3 + 0.05) / (U.s2 + 0.05))
    D = gc_cpg(U[U.distal].copy().reset_index(drop=True))
    a, b = D[D.alu].reset_index(drop=True), D[~D.alu].reset_index(drop=True)
    am, bm = match_pairs(a, b, rng)
    diff = float(np.median(am.r) - np.median(bm.r))
    p = mannwhitneyu(am.r, bm.r).pvalue
    pw = wilcoxon(am.r.values - bm.r.values).pvalue          # am and bm are aligned matched pairs
    rec(f"{stage}.signal.n_distal_union", len(D))
    rec(f"{stage}.signal.n_alu_nonalu", f"{len(a)} vs {len(b)}")
    rec(f"{stage}.signal.n_pairs", len(am))
    rec(f"{stage}.signal.median_r_alu", f"{np.median(am.r):.4f}")
    rec(f"{stage}.signal.median_r_nonalu", f"{np.median(bm.r):.4f}")
    rec(f"{stage}.signal.diff", f"{diff:.4f}")
    rec(f"{stage}.signal.mw_p", f"{p:.3e}")
    rec(f"{stage}.signal.wilcoxon_p", f"{pw:.3e}")
    # baseline: matched non-Alu distal regions against all promoter regions (normalization makes shared promoters ~0)
    rec(f"{stage}.signal.median_width_alu_nonalu", f"{np.median(am.end - am.start):.0f} vs {np.median(bm.end - bm.start):.0f}")
    rec(f"{stage}.signal.median_s2_alu_nonalu", f"{np.median(am.s2):.4f} vs {np.median(bm.s2):.4f}")
    # sensitivity: match also on region width and on 2PN signal (log2 scale, calipers 0.25), with its own random stream
    D["lw"], D["ls2"] = np.log2(D.end - D.start), np.log2(D.s2 + 0.05)
    a2, b2 = D[D.alu].reset_index(drop=True), D[~D.alu].reset_index(drop=True)
    aw, bw = match_on(a2, b2, np.random.default_rng(3026 + k), ["gc", "cpg_oe", "lw", "ls2"],
                      np.array([0.01, 0.02, 0.25, 0.25]))
    rec(f"{stage}.signal_wide.n_pairs", len(aw))
    rec(f"{stage}.signal_wide.median_r_alu", f"{np.median(aw.r):.4f}")
    rec(f"{stage}.signal_wide.median_r_nonalu", f"{np.median(bw.r):.4f}")
    rec(f"{stage}.signal_wide.diff", f"{float(np.median(aw.r) - np.median(bw.r)):.4f}")
    rec(f"{stage}.signal_wide.wilcoxon_p", f"{wilcoxon(aw.r.values - bw.r.values).pvalue:.3e}")
    rec(f"{stage}.signal_wide.median_width_alu_nonalu", f"{np.median(aw.end - aw.start):.0f} vs {np.median(bw.end - bw.start):.0f}")
    rec(f"{stage}.signal_wide.median_s2_alu_nonalu", f"{np.median(aw.s2):.4f} vs {np.median(bw.s2):.4f}")
    pd.concat([am[["chrom", "start", "end", "r"]].assign(group="alu"), bm[["chrom", "start", "end", "r"]].assign(group="nonalu")]) \
        .to_csv(RES / f"signal_r_{stage}.tsv.gz", sep="\t", index=False, float_format="%.5f",
                compression={"method": "gzip", "mtime": 0})
    prom = U[U.near1k]
    x, o = prom[prom.chrom == "chrX"].r, prom[prom.chrom != "chrX"].r
    rec(f"{stage}.promoter_r.chrX_vs_autosomes", f"{np.median(x):.4f} (n={len(x)}) vs {np.median(o):.4f} (n={len(o)}); "
        f"p={mannwhitneyu(x, o).pvalue:.3e}")
    rec(f"{stage}.promoter_r.median_chrX", f"{np.median(x):.4f}")
    rec(f"{stage}.promoter_r.median_autosomes", f"{np.median(o):.4f}")
    if stage == "8cell":
        only = pd.read_csv(RES / "8cell_2pnonly_distal.tsv.gz", sep="\t")
        only["s2"], only["s3"] = track_mean(only, t2) / n2, track_mean(only, t3) / n3
        rec("8cell.2pnonly.n", len(only))
        rec("8cell.2pnonly.median_s2", f"{only.s2.median():.4f}")
        rec("8cell.2pnonly.median_s3", f"{only.s3.median():.4f}")
        # random 1-kb windows in proportion to chromosome length, kept only if free of N bases
        lens = {c: len(fa[c]) for c in CHROMS}
        w = np.array([lens[c] for c in CHROMS], float)
        w /= w.sum()
        bgr = []
        while len(bgr) < 300 * len(CHROMS):
            c = CHROMS[rng.choice(len(CHROMS), p=w)]
            st = int(rng.integers(0, lens[c] - 1000))
            if "N" not in fa[c][st:st + 1000]:
                bgr.append((c, st, st + 1000))
        bg = pd.DataFrame(bgr, columns=["chrom", "start", "end"])
        rec("8cell.background.n_windows", len(bg))
        b2, b3 = track_mean(bg, t2) / n2, track_mean(bg, t3) / n3
        rec("8cell.background.median_s2", f"{np.median(b2):.4f}")
        rec("8cell.background.median_s3", f"{np.median(b3):.4f}")
        rec("8cell.background.p90_s3", f"{np.percentile(b3, 90):.4f}")
        rec("8cell.2pnonly.frac_s3_above_bg_p90", f"{(only.s3 > np.percentile(b3, 90)).mean():.4f}")
        out = pd.concat([only[["alu", "s2", "s3"]].assign(set="2pn_only"),
                         pd.DataFrame({"alu": False, "s2": b2, "s3": b3, "set": "background"})], ignore_index=True)
        out.to_csv(RES / "only_signal_8cell.tsv.gz", sep="\t", index=False, float_format="%.5f",
                   compression={"method": "gzip", "mtime": 0})
    del t2, t3

pd.DataFrame(rows, columns=["key", "value"]).to_csv(RES / "signal_tests.tsv", sep="\t", index=False)
print("done", flush=True)
