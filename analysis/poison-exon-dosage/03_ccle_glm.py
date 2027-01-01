"""Step 03. Does each junction's share rise with its own gene's copy number across cancer cell lines?

Data: recount3 SRP186687 (CCLE RNA-seq) junction counts from step 02; DepMap 24Q4 OmicsCNGene (linear relative copy
ratio), Model (lineage, CCLE name) and OmicsSignatures (ploidy).

Model per junction, over lines whose share denominator is at least 20 reads (at least 100 lines and 20 junction reads):
    logit E[n/d] = b0 + lineage fixed effects + b1 * NMD index + b2 * ploidy + b_cn * own log2 copy ratio
The copy ratio is clipped to 0.25-4 and centred within lineage. The NMD index of a line is the lineage-centred logit of
its pooled share over all NSE junctions. Fits are quasi-binomial (IRLS, Pearson dispersion floored at 1), with a Wald
t for b_cn. Null: the same model with the copy ratio of a random gene on another chromosome, three draws per junction
(seeded); null fits that did not converge (|beta| > 10) are skipped and the next draw is used. Junction fits that did not
converge are flagged (converged = False) and left out of the calibration in step 03b.

Outputs: results/ccle_glm.tsv (one row per junction), results/ccle_son_lines.tsv (per-line SON counts and copy ratio),
results/ccle_son_checks.tsv (SON robustness: sandwich t, leave-one-lineage-out, loss-only and gain-only fits).
"""
import numpy as np
import pandas as pd
import scipy.stats as st

from common import RES, SON, MAX_BETA, MIN_DEN, ccle_design, irls_binom

SEED = 11
MIN_LINES, MIN_READS = 100, 20


def main():
    D = ccle_design()
    J, NUM, DEN, mids, lin, base, cnd, ratio, gchr = (D[k] for k in ("J", "NUM", "DEN", "mids", "lin", "base", "cnd",
                                                                     "ratio", "gchr"))
    ploidy, nmdi = D["ploidy"], D["nmdi"]
    print(f"CCLE runs matched to DepMap models with copy number: {len(mids)}; with a ploidy estimate: "
          f"{int(np.isfinite(ploidy).sum())}", flush=True)
    genes_cn = np.array(sorted(cnd.columns))
    gene_chr = np.array([gchr[g] for g in genes_cn])
    rng = np.random.default_rng(SEED)
    rows = []
    for k in range(len(J)):
        g = J.gene.iat[k]
        draws = rng.choice(len(genes_cn), 40, replace=False)  # drawn for every junction so the stream is fixed
        if g not in cnd.columns:
            continue
        n, d = NUM[k], DEN[k]
        x = cnd[g].to_numpy()
        m = (d >= MIN_DEN) & np.isfinite(x) & np.isfinite(base).all(1)
        if m.sum() < MIN_LINES or n[m].sum() < MIN_READS:
            continue
        X = np.column_stack([base[m], x[m]])
        keep = X.std(0) > 0
        keep[0] = True
        X = X[:, keep]
        b, cov, phi, df = irls_binom(n[m], d[m], X)
        se = np.sqrt(cov[-1, -1] * phi)
        t = b[-1] / se
        # null: copy ratio of random genes on other chromosomes; non-converged null fits are skipped
        nulls, skipped = [], 0
        for h in draws:
            if gene_chr[h] == gchr[g]:
                continue
            xh = cnd[genes_cn[h]].to_numpy()
            mh = m & np.isfinite(xh)
            Xh = np.column_stack([base[mh], xh[mh]])[:, keep]
            bh, covh, phih, _ = irls_binom(n[mh], d[mh], Xh)
            if abs(bh[-1]) > MAX_BETA:
                skipped += 1
                continue
            nulls.append(bh[-1] / np.sqrt(covh[-1, -1] * phih))
            if len(nulls) == 3:
                break
        nulls += [np.nan] * (3 - len(nulls))
        rows.append(dict(jid=J.jid.iat[k], gene=g, set=J.set.iat[k], n_lines=int(m.sum()), beta=b[-1], se=se, t=t,
                         p=2 * st.t.sf(abs(t), df), phi=phi, pooled_share=n[m].sum() / d[m].sum(),
                         median_den=float(np.median(d[m])), converged=bool(abs(b[-1]) <= MAX_BETA),
                         null_t1=nulls[0], null_t2=nulls[1], null_t3=nulls[2], null_skipped=skipped))
    R = pd.DataFrame(rows).sort_values("jid").reset_index(drop=True)
    R.to_csv(RES / "ccle_glm.tsv", sep="\t", index=False, float_format="%.6g")
    for s_ in ["NSE", "CTRL"]:
        x = R[(R.set == s_) & R.converged]
        nt = x[["null_t1", "null_t2", "null_t3"]].to_numpy().ravel()
        nt = nt[np.isfinite(nt)]
        print(f"{s_}: {len(x)} converged junctions ({int(((R.set == s_) & ~R.converged).sum())} not converged); "
              f"t>3 {np.mean(x.t > 3):.4f} vs null {np.mean(nt > 3):.4f}; "
              f"t<-3 {np.mean(x.t < -3):.4f} vs null {np.mean(nt < -3):.4f}; null SD {nt.std():.3f}", flush=True)

    # ---------------------------------------------------------------- SON per line and robustness
    def row(key):
        return np.where(J.jid == f"{SON['chrom']}:{SON[key][0]}-{SON[key][1]}:{SON['strand']}")[0][0]
    ke, ks = row("exit"), row("skip")
    son = pd.DataFrame({"ModelID": mids, "lineage": lin, "cn_ratio": ratio["SON"].to_numpy(),
                        "log2cn_centred": cnd["SON"].to_numpy(), "ploidy": ploidy, "nmd_index": nmdi,
                        "exit": NUM[ke], "den": DEN[ke], "skip": NUM[ks]})
    son = son.sort_values("ModelID").reset_index(drop=True)
    son.to_csv(RES / "ccle_son_lines.tsv", sep="\t", index=False, float_format="%.6g")
    fin = np.isfinite(base).all(1)
    m = (DEN[ke] >= MIN_DEN) & np.isfinite(cnd["SON"].to_numpy()) & fin
    checks = []

    def fit(mask, label, cov_cols=None):
        B = base if cov_cols is None else base[:, cov_cols]
        X = np.column_stack([B[mask], cnd["SON"].to_numpy()[mask]])
        keep = X.std(0) > 0
        keep[0] = True
        X = X[:, keep]
        n, d = NUM[ke][mask], DEN[ke][mask]
        b, cov, phi, df = irls_binom(n, d, X)
        mu = 1 / (1 + np.exp(-(X @ b)))
        # HC0 sandwich on the binomial score
        W = d * mu * (1 - mu)
        bread = np.linalg.pinv((X.T * W) @ X)
        meat = (X.T * (n - d * mu) ** 2) @ X
        hc = bread @ meat @ bread
        se = np.sqrt(cov[-1, -1] * phi)
        checks.append(dict(check=label, n_lines=int(mask.sum()), beta=b[-1], se=se, t=b[-1] / se,
                           t_hc0=b[-1] / np.sqrt(hc[-1, -1]), ci_lo=b[-1] - 1.959964 * se, ci_hi=b[-1] + 1.959964 * se))
    fit(m, "all")
    mnp = (DEN[ke] >= MIN_DEN) & np.isfinite(cnd["SON"].to_numpy()) & np.isfinite(base[:, :-1]).all(1)
    fit(mnp, "without the ploidy covariate", cov_cols=list(range(base.shape[1] - 1)))
    for L in sorted(set(lin)):
        fit(m & (lin != L), f"without {L}")
    r = ratio["SON"].to_numpy()
    fit(m & (r <= 1.0), "copy ratio <= 1 (losses)")
    fit(m & (r >= 1.0), "copy ratio >= 1 (gains)")
    C = pd.DataFrame(checks)
    C.to_csv(RES / "ccle_son_checks.tsv", sep="\t", index=False, float_format="%.6g")
    print(C.to_string(), flush=True)


if __name__ == "__main__":
    main()
