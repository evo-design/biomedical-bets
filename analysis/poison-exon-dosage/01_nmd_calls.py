"""Step 01. Call NMD-sensitive splice junctions in HeLa cells and pick NMD-insensitive control junctions.

Data: recount3 SRP083135 (Colombo et al. 2017): HeLa cells with scrambled siRNA, UPF1 knockdown, and SMG6+SMG7 double
knockdown, three replicates each. Pairings follow the study batches: UPF1 knockdown against scramble 1-3, the double
knockdown against scramble 4-6.

For each junction, share = reads of the junction / reads of every junction that shares its donor or acceptor.
  Testable: at least 20 reads at the junction's donor or acceptor in each arm and at least 5 junction reads in total.
  NMD-sensitive (NSE): in either contrast, quasi-binomial q < 0.05, log2 fold change of the pooled share >= 1 and pooled
    share >= 0.05 under NMD inhibition, with a positive change in the other contrast when it is testable; not a MANE
    Select intron; inside a protein-coding gene. The Benjamini-Hochberg family is the testable junctions whose share
    changed by at least 0.5 log2 units in that contrast; the others are not tested (q = 1). Because this pre-filter uses
    the same data as the test, the q-values do not control the false discovery rate over all testable junctions; the
    set is defined mainly by the fold-change and share thresholds.
  Control (CTRL): annotated junctions with pooled control share 0.02-0.6 whose share changes by less than 0.5 log2 units
    in both contrasts (where testable) and that are not NSE. These are annotated junctions that NMD does not change; the
    reading frame is not checked, and the set includes MANE Select introns.
Output: results/nmd_junctions.tsv
"""
import gzip

import numpy as np
import pandas as pd
import scipy.sparse as sp
import scipy.stats as st

from common import RES, read_rr, read_ids, proj_dir, gene_table, assign_genes, irls_binom, jid

P = "SRP083135"
CONTRASTS = {"dKD": ([992361, 992379, 992395], [992120, 992136, 992153]),
             "UPF1": ([495919, 991848, 991864], [495894, 991800, 495911])}
MIN_DEN = 20


def load_sparse():
    with gzip.open(proj_dir(P) / f"sra.junctions.{P}.ALL.MM.gz", "rt") as fh:
        line = fh.readline()
        while line.startswith("%"):
            line = fh.readline()
        nrow, ncol, nnz = (int(x) for x in line.split())
        m = pd.read_csv(fh, sep="\t", header=None, names=["r", "c", "v"], dtype=np.int64)
    if len(m) != nnz:
        raise RuntimeError(f"MM entries {len(m)} != header {nnz}")
    return sp.csr_matrix((m.v.to_numpy(float), (m.r.to_numpy() - 1, m.c.to_numpy() - 1)), shape=(nrow, ncol))


def main():
    rr = read_rr(P)
    ids = read_ids(P)
    M = load_sparse()
    keep = rr.strand.isin(["+", "-"]).to_numpy() & (np.asarray(M.sum(1)).ravel() >= 10)
    rr = rr[keep].reset_index(drop=True)
    M = M[np.where(keep)[0]]
    print(f"junctions with >= 10 reads: {len(rr)}", flush=True)
    col = {r: i for i, r in enumerate(ids)}
    # denominators: union of junctions sharing the donor or the acceptor
    dk = pd.factorize(rr.chrom + rr.strand + ":" + rr.s.astype(str))[0]
    ak = pd.factorize(rr.chrom + rr.strand + ":" + rr.e.astype(str))[0]
    Dg = sp.csr_matrix((np.ones(len(rr)), (dk, np.arange(len(rr)))))
    Ag = sp.csr_matrix((np.ones(len(rr)), (ak, np.arange(len(rr)))))
    stats = {}
    for name, (kd, ct) in CONTRASTS.items():
        cols = [col[r] for r in kd + ct]
        X = M[:, cols].toarray()
        dsum = (Dg @ X)[dk]
        asum = (Ag @ X)[ak]
        den = dsum + asum - X
        n_kd, d_kd = X[:, :3].sum(1), den[:, :3].sum(1)
        n_ct, d_ct = X[:, 3:].sum(1), den[:, 3:].sum(1)
        ok = (d_kd >= MIN_DEN) & (d_ct >= MIN_DEN) & ((n_kd + n_ct) >= 5)
        sh_kd = np.where(d_kd > 0, n_kd / np.maximum(d_kd, 1), np.nan)
        sh_ct = np.where(d_ct > 0, n_ct / np.maximum(d_ct, 1), np.nan)
        lfc = np.log2((sh_kd + 1e-3) / (sh_ct + 1e-3))
        p = np.full(len(rr), np.nan)
        g = np.array([1, 1, 1, 0, 0, 0], float)
        Xd = np.column_stack([np.ones(6), g])
        for i in np.where(ok & (np.abs(lfc) >= 0.5))[0]:
            dd = den[i]
            if (dd <= 0).any():
                m = dd > 0
                if m.sum() < 4 or len(set(g[m])) < 2:
                    continue
                b, cov, phi, df = irls_binom(X[i, m], dd[m], Xd[m])
            else:
                b, cov, phi, df = irls_binom(X[i], dd, Xd)
            t = b[1] / np.sqrt(cov[1, 1] * phi)
            p[i] = 2 * st.t.sf(abs(t), max(df, 1))
        q = np.full(len(rr), np.nan)
        tested = ok & ~np.isnan(p)
        q[tested] = st.false_discovery_control(p[tested])
        # junctions with |lfc| < 0.5 were not tested by design (cannot pass); give them q = 1
        q[ok & np.isnan(p)] = 1.0
        stats[name] = pd.DataFrame({f"share_ctrl_{name}": sh_ct, f"share_kd_{name}": sh_kd, f"lfc_{name}": lfc,
                                    f"q_{name}": q, f"testable_{name}": ok})
        print(f"{name}: testable {ok.sum()}, tested {tested.sum()}, q<0.05 & lfc>=1: "
              f"{int(((q < 0.05) & (lfc >= 1)).sum())}", flush=True)
    T = pd.concat([rr[["chrom", "s", "e", "strand", "annotated"]].reset_index(drop=True)] +
                  [stats[k].reset_index(drop=True) for k in CONTRASTS], axis=1)
    G, I = gene_table()
    mane = set(jid(I))
    T["mane"] = jid(T).isin(mane)

    def called(k):
        return (T[f"q_{k}"] < 0.05) & (T[f"lfc_{k}"] >= 1) & (T[f"share_kd_{k}"] >= 0.05)

    def agrees(other):
        return (~T[f"testable_{other}"]) | (T[f"lfc_{other}"] > 0)

    nse = ((called("dKD") & agrees("UPF1")) | (called("UPF1") & agrees("dKD"))) & ~T.mane
    flat = lambda k: (~T[f"testable_{k}"]) | (T[f"lfc_{k}"].abs() < 0.5)  # noqa: E731
    ctrl = (T.annotated == 1) & ~nse & T.testable_dKD & T.share_ctrl_dKD.between(0.02, 0.6) & flat("dKD") & flat("UPF1")
    T["set"] = np.where(nse, "NSE", np.where(ctrl, "CTRL", ""))
    T = T[T.set != ""].reset_index(drop=True)
    T = assign_genes(T, G, I)
    T = T[T.gene.notna()].reset_index(drop=True)
    T = T.sort_values(["set", "chrom", "s", "e", "strand"]).reset_index(drop=True)
    T.to_csv(RES / "nmd_junctions.tsv", sep="\t", index=False, float_format="%.6g")
    for s_ in ["NSE", "CTRL"]:
        x = T[T.set == s_]
        print(f"{s_}: {len(x)} junctions in {x.gene.nunique()} genes", flush=True)
    son = T[(T.chrom == "chr21") & (T.s == 33572631) & (T.e == 33573307)]
    print("SON exit junction:\n" + son.to_string(), flush=True)


if __name__ == "__main__":
    main()
