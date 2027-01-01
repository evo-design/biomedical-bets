"""Residue-level longevity scan: phylogenetic GLS of the longevity residual on carrying each residue state.

    python3 02_scan.py RUN EXCLUDE TREE NPROC [--perm]
      RUN      run name (outputs results/runs/RUN_summary.tsv and $WORK/scans/RUN_t3.tsv.gz)
      EXCLUDE  comma-separated species left out, or 'none'
      TREE     base | proxyfull | equal (see common.build_tree)
      --perm   also scan the 200 permulated LR vectors (results/permulation_counts.tsv)

Model per site-state: LR ~ 1 + I(residue == X), GLS with Brownian-motion covariance, two-sided t-test (df = n - 2).
A human position is tested when at least 30 species have a valid residue there (validity rule in common.gene_matrix);
a state X when it has at least 2 carriers and 2 non-carriers. A state is significant at p < 1e-4.
Long-lived convergent (LL) hit: significant, beta > 0, and the carriers include long-lived (LR >= 0.25) non-primate
species from at least 2 origin groups. Short-lived convergent (SL) hit: significant, beta < 0, and the carriers include
short-lived (LR <= -0.09) species from at least 2 origin groups. For permulations the long- and short-lived sets are
recomputed from each permulated vector.
"""
import argparse
import glob
import os
import sys
from multiprocessing import Pool

import numpy as np
import pandas as pd
from scipy import stats

from common import (BOW, EGL, HIGH_LR, HUM, HUMFAA, LOW_LR, MIN_VALID, P_HIT, PROJ, RES, WORK, bm_cov, build_tree,
                    gene_matrix, read_fasta)

G = {}


def init(excl, variant, use_perm):
    tr = pd.read_csv(RES / "scan_traits.tsv", sep="\t")
    tr = tr[~tr.species.isin(excl)].reset_index(drop=True)
    sp = list(tr.species)
    Y = tr.LR.values.astype(float)[:, None]
    if use_perm:
        perm = pd.read_csv(RES / "permulations_LR.tsv", sep="\t", index_col=0).loc[sp]
        Y = np.column_stack([Y, perm.values])
    grp = tr.group.values
    groups = sorted(set(grp))
    Gm = np.array([[g == h for h in groups] for g in grp], dtype=np.int64)
    G.update(sp=sp, V=bm_cov(build_tree(variant), sp), Y=Y, high=Y >= HIGH_LR, low=Y <= LOW_LR,
             nonprim=(grp != "Primates"), Gm=Gm, hum=read_fasta(HUMFAA),
             ih=sp.index(HUM) if HUM in sp else None, ib=sp.index(BOW) if BOW in sp else None,
             ie=sp.index(EGL) if EGL in sp else None)


def scan_chunk(fn):
    sp, V, Y, high, low, nonprim, Gm = G["sp"], G["V"], G["Y"], G["high"], G["low"], G["nonprim"], G["Gm"]
    hum, ih, ib, ie = G["hum"], G["ih"], G["ib"], G["ie"]
    K = Y.shape[1]
    pos_of = {s: i for i, s in enumerate(sp)}
    # per-trait-vector counts: n_p1e4, LL, SL, LL_bow, LL_hum, LL_egl, LL_classB, SL_bow, SL_egl
    cnt = np.zeros((K, 9), np.int64)
    rows, ntests = [], 0
    tcrit = {}
    d = pd.read_parquet(fn)
    for gene, sub in d.groupby("gene", sort=False):
        H = hum[gene]
        M, Hb, _, valid = gene_matrix(sub, H, pos_of, ih)
        nval = valid.sum(0)
        cache = {}
        for i in np.nonzero(nval >= MIN_VALID)[0]:
            v = valid[:, i]
            col = M[v, i]
            aas, cts = np.unique(col, return_counts=True)
            n = int(v.sum())
            todo = [a for a, c in zip(aas, cts) if c >= 2 and n - c >= 2]
            if not todo:
                continue
            key = v.tobytes()
            if key not in cache:
                S = np.nonzero(v)[0]
                P = np.linalg.inv(V[np.ix_(S, S)])
                one = np.ones(len(S))
                YS = Y[S]
                P1 = P @ one
                PY = P @ YS
                cache[key] = (S, P, P1, PY, one @ P1, one @ PY, (YS * PY).sum(0))
            S, P, P1, PY, a, dd, f = cache[key]
            df = len(S) - 2
            if df not in tcrit:
                tcrit[df] = stats.t.isf(P_HIT / 2, df) * 0.999
            for aa in todo:
                x = (col == aa).astype(float)
                b = x @ P1
                c = x @ P @ x
                e = x @ PY
                det = a * c - b * b
                b1 = (a * e - b * dd) / det
                b0 = (c * dd - b * e) / det
                rss = f - b0 * dd - b1 * e
                se = np.sqrt(np.maximum(rss, 1e-300) / df * a / det)
                t = b1 / se
                ntests += 1
                cand = np.nonzero(np.abs(t) >= tcrit[df])[0]
                carr = S[x.astype(bool)]
                if abs(t[0]) >= 3.0:
                    p0 = 2 * stats.t.sf(abs(t[0]), df)
                    hg = (Gm[carr].T @ (high[carr, 0] & nonprim[carr]) > 0).sum()
                    lg = (Gm[carr].T @ low[carr, 0] > 0).sum()
                    rows.append((gene.split("|")[0], gene.split("|")[1], i + 1, chr(Hb[i]), chr(aa), len(S), len(carr),
                                 b1[0], t[0], p0, int(hg), int(lg), ",".join(sp[k] for k in carr)))
                if not len(cand):
                    continue
                p = 2 * stats.t.sf(np.abs(t[cand]), df)
                ks = cand[p < P_HIT]
                if not len(ks):
                    continue
                cnt[ks, 0] += 1
                hgk = ((Gm[carr].T @ (high[carr][:, ks] & nonprim[carr, None])) > 0).sum(0)
                lgk = ((Gm[carr].T @ low[carr][:, ks]) > 0).sum(0)
                ll = ks[(b1[ks] > 0) & (hgk >= 2)]
                sl = ks[(b1[ks] < 0) & (lgk >= 2)]
                has_b = ib is not None and ib in carr
                has_h = ih is not None and ih in carr
                has_e = ie is not None and ie in carr
                cnt[ll, 1] += 1
                cnt[sl, 2] += 1
                if has_b:
                    cnt[ll, 3] += 1
                    cnt[sl, 7] += 1
                if has_h:
                    cnt[ll, 4] += 1
                if has_e:
                    cnt[ll, 5] += 1
                    cnt[sl, 8] += 1
                if Hb[i] != aa:
                    cnt[ll, 6] += 1
    return rows, ntests, cnt


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run")
    ap.add_argument("exclude")
    ap.add_argument("tree")
    ap.add_argument("nproc", type=int)
    ap.add_argument("--perm", action="store_true")
    a = ap.parse_args()
    excl = [] if a.exclude == "none" else a.exclude.split(",")
    # several copies of scan_runs.sbatch may share the runs: skip a run whose outputs all exist, and claim a run with
    # a lock directory holding the job id (a requeued job keeps its id and takes its own runs back)
    outs = [RES / "runs" / f"{a.run}_summary.tsv", WORK / "scans" / f"{a.run}_t3.tsv.gz"]
    if a.run == "base":
        outs += [RES / "base_LL_hits.tsv.gz", RES / "base_SL_hits.tsv.gz"]
    if a.perm:
        outs.append(RES / "permulation_counts.tsv")
    if all(f.exists() for f in outs):
        print(f"{a.run}: outputs exist; skipping")
        return
    lock = WORK / "locks" / a.run
    lock.parent.mkdir(parents=True, exist_ok=True)
    me = os.environ.get("SLURM_JOB_ID", f"pid{os.getpid()}")
    try:
        lock.mkdir()
        (lock / "owner").write_text(me)
    except FileExistsError:
        owner = (lock / "owner").read_text().strip() if (lock / "owner").exists() else "?"
        if owner != me:
            print(f"{a.run}: claimed by {owner}; skipping", file=sys.stderr)
            return
    files = sorted(glob.glob(str(PROJ / "chunk_*.parquet")))
    assert len(files) == 30, len(files)
    with Pool(a.nproc, initializer=init, initargs=(excl, a.tree, a.perm)) as pool:
        res = pool.map(scan_chunk, files)
    rows = [r for o, _, _ in res for r in o]
    ntests = sum(n for _, n, _ in res)
    cnt = sum(c for _, _, c in res)
    cols = ["ensg", "symbol", "pos", "href", "aa", "n", "nX", "beta", "t", "p", "nLLgroups_np", "nSLgroups", "carriers"]
    df = pd.DataFrame(rows, columns=cols)
    (WORK / "scans").mkdir(parents=True, exist_ok=True)
    df.to_csv(WORK / "scans" / f"{a.run}_t3.tsv.gz", sep="\t", index=False)
    sig = df[df.p < P_HIT]
    LL = sig[(sig.beta > 0) & (sig.nLLgroups_np >= 2)]
    SL = sig[(sig.beta < 0) & (sig.nSLgroups >= 2)]
    # the table-based counts and the in-loop counts must agree for the real trait
    assert (len(sig), len(LL), len(SL)) == tuple(cnt[0, :3]), (len(sig), len(LL), len(SL), cnt[0, :3])
    out = dict(run=a.run, exclude=",".join(excl) or "none", tree=a.tree, n_species=len(G.get("sp", [])) or None,
               ntests=ntests, n_p1e4=int(cnt[0, 0]), LL=int(cnt[0, 1]), SL=int(cnt[0, 2]), LL_with_bowhead=int(cnt[0, 3]),
               LL_with_human=int(cnt[0, 4]), LL_with_right_whale=int(cnt[0, 5]), LL_classB=int(cnt[0, 6]),
               SL_with_bowhead=int(cnt[0, 7]), SL_with_right_whale=int(cnt[0, 8]))
    tr = pd.read_csv(RES / "scan_traits.tsv", sep="\t")
    out["n_species"] = int((~tr.species.isin(excl)).sum())
    (RES / "runs").mkdir(exist_ok=True)
    pd.DataFrame([out]).to_csv(RES / "runs" / f"{a.run}_summary.tsv", sep="\t", index=False)
    if a.run == "base":
        LL.assign(classB=LL.href != LL.aa).sort_values(["p", "ensg", "pos", "aa"], kind="mergesort").to_csv(
            RES / "base_LL_hits.tsv.gz", sep="\t", index=False)
        SL.sort_values(["p", "ensg", "pos", "aa"], kind="mergesort").to_csv(RES / "base_SL_hits.tsv.gz", sep="\t", index=False)
    if a.perm:
        pc = pd.DataFrame(cnt[1:, :3], columns=["n_p1e4", "LL", "SL"])
        pc.insert(0, "perm", [f"perm{j + 1}" for j in range(len(pc))])
        pc.to_csv(RES / "permulation_counts.tsv", sep="\t", index=False)
    print(pd.DataFrame([out]).to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
