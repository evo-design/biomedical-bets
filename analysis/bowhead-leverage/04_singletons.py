"""Per-species unique residues and leverage.

1. Singleton rate per species: the fraction of its valid residues that no other species shares at that position,
   over positions with at least 40 valid species, under two validity definitions: (i) any standard amino acid, and
   (ii) the scan's validity rule (common.gene_matrix).
2. Bowhead-right whale differences polarized by the rorquals: at positions where both are valid under the scan rule
   and at least 3 rorquals are valid and identical, a difference is assigned to the bowhead when the right whale
   matches the rorquals, and to the right whale when the bowhead does.
3. Leverage: t of LR ~ 1 + I(species) for each species (base and full-proxy trees), and PGLS of log10(singleton
   rate) on LR and log10(terminal branch length), with and without the bowhead.

    python3 04_singletons.py NPROC
Outputs: results/singletons_leverage.tsv, results/singletons_summary.json.
"""
import glob
import json
import sys
from multiprocessing import Pool

import numpy as np
import pandas as pd
from scipy import stats

from common import AASET, BOW, EGL, HUM, HUMFAA, PROJ, RES, bm_cov, build_tree, gene_matrix, read_fasta

tr = pd.read_csv(RES / "scan_traits.tsv", sep="\t")
sp = list(tr.species)
nS = len(sp)
pos = {s: i for i, s in enumerate(sp)}
ib, ie, ih = pos[BOW], pos[EGL], pos[HUM]
RORQ = [pos[s] for s in ["Balaenoptera_acutorostrata", "Balaenoptera_borealis", "Balaenoptera_musculus",
                         "Balaenoptera_physalus", "Megaptera_novaeangliae"]]
HUMSEQ = read_fasta(HUMFAA)


def per_chunk(fn):
    d = pd.read_parquet(fn)
    sing_a, tot_a, sing_b, tot_b = (np.zeros(nS) for _ in range(4))
    pol = np.zeros(4)   # bowhead-derived, right whale-derived, neither matches, compared positions
    for gene, sub in d.groupby("gene", sort=False):
        M, Hb, isaa, vscan = gene_matrix(sub, HUMSEQ[gene], pos, ih)
        for valid, sing, tot in ((isaa, sing_a, tot_a), (vscan, sing_b, tot_b)):
            cols = np.nonzero(valid.sum(0) >= 40)[0]
            if len(cols) == 0:
                continue
            Mc, Vc = M[:, cols], valid[:, cols]
            onehot = (Mc[:, :, None] == AASET[None, None, :]) & Vc[:, :, None]
            cnt = onehot.sum(0)
            own = (onehot * cnt[None, :, :]).sum(2)
            tot += Vc.sum(1)
            sing += ((own == 1) & Vc).sum(1)
        both = vscan[ib] & vscan[ie]
        rv = vscan[RORQ].sum(0) >= 3
        for i in np.nonzero(both & rv)[0]:
            rr = M[RORQ, i][vscan[RORQ, i]]
            if not np.all(rr == rr[0]):
                continue
            pol[3] += 1
            b, e = M[ib, i], M[ie, i]
            if b == e:
                continue
            if e == rr[0]:
                pol[0] += 1
            elif b == rr[0]:
                pol[1] += 1
            else:
                pol[2] += 1
    return sing_a, tot_a, sing_b, tot_b, pol


def gls(y, X, V):
    P = np.linalg.inv(V)
    A = X.T @ P @ X
    b = np.linalg.solve(A, X.T @ P @ y)
    r = y - X @ b
    s2 = (r @ P @ r) / (len(y) - X.shape[1])
    se = np.sqrt(s2 * np.diag(np.linalg.inv(A)))
    t = b / se
    return b, t, 2 * stats.t.sf(np.abs(t), len(y) - X.shape[1])


if __name__ == "__main__":
    nproc = int(sys.argv[1])
    files = sorted(glob.glob(str(PROJ / "chunk_*.parquet")))
    assert len(files) == 30
    with Pool(nproc) as pool:
        res = pool.map(per_chunk, files)
    sa, ta, sb, tb, pol = (sum(r[k] for r in res) for k in range(5))
    tree = build_tree("base")
    V = bm_cov(tree, sp)
    Vp = bm_cov(build_tree("proxyfull"), sp)
    y = tr.LR.values.astype(float)
    df = pd.DataFrame({"species": sp, "group": tr.group, "LR": y, "terminal_branch": tr.terminal_branch,
                       "sites_aa": ta, "singletons_aa": sa, "rate_aa": sa / ta,
                       "sites_scan": tb, "singletons_scan": sb, "rate_scan": sb / tb})
    lev, levp = [], []
    for k in range(nS):
        X = np.column_stack([np.ones(nS), np.arange(nS) == k])
        lev.append(gls(y, X, V)[1][1])
        levp.append(gls(y, X, Vp)[1][1])
    df["leverage_t"] = lev
    df["leverage_t_proxyfull"] = levp
    out = dict(polarized_bowhead=int(pol[0]), polarized_right_whale=int(pol[1]), polarized_neither=int(pol[2]),
               polarized_positions=int(pol[3]))
    keep = np.arange(nS) != ib
    for col in ("rate_aa", "rate_scan"):
        X = np.column_stack([np.ones(nS), y, np.log10(df.terminal_branch.values)])
        yy = np.log10(df[col].values)
        b, t, p = gls(yy, X, V)
        bm, tm, pm = gls(yy[keep], X[keep], V[np.ix_(keep, keep)])
        out[col] = dict(beta_LR=b[1], t_LR=t[1], p_LR=p[1], beta_branch=b[2], t_branch=t[2],
                        without_bowhead=dict(beta_LR=bm[1], t_LR=tm[1], p_LR=pm[1]))
    for col in ("rate_aa", "rate_scan"):
        r = df.set_index("species")[col]
        out[f"{col}_bowhead"], out[f"{col}_right_whale"] = float(r[BOW]), float(r[EGL])
        out[f"{col}_bowhead_rank"] = int((r > r[BOW]).sum()) + 1
    lv = df.sort_values("leverage_t", ascending=False)
    out["leverage_top"] = [[s, float(t)] for s, t in zip(lv.species[:3], lv.leverage_t[:3])]
    df.sort_values("rate_aa", ascending=False).to_csv(RES / "singletons_leverage.tsv", sep="\t", index=False)
    json.dump(out, open(RES / "singletons_summary.json", "w"), indent=1)
    print(json.dumps(out, indent=1))
