"""Step 03d. Where do the extra SON transcripts go? Poison-exon and productive SON reads against SON copy number.

In each CCLE line, reads of SON's poison-exon exit junction (poison) and of the exon 8-to-9 skipping junction (productive
mRNA, the same acceptor) are scaled by a library size factor: the median, over NMD-insensitive control junctions
(step 01 CTRL set) with a denominator of at least 20 reads in every line, of the line's denominator divided by the
junction's geometric mean across lines. Each log2 normalized count (pseudocount 1) is regressed on SON's
lineage-centred log2 copy ratio with the covariates of step 03 (lineage, NMD index, ploidy) by OLS; slopes are log2
units of reads per doubling of SON copy number (1 means reads rise in proportion to copies). The decomposition is not
independent of the share model of step 03: a rising share forces the two slopes apart; it shows how much of the extra
dose reaches productive mRNA.

Comparator: for every other gene with control junctions, the same regression of its log2 normalized reads (the summed
denominators of its control junctions with at least 20 reads in every line, a proxy for its mRNA) on its own copy
number. These typical gene-dose slopes show how a gene without a dose-sensing exon responds in the same data.

Outputs: results/ccle_son_reads.tsv, results/ccle_gene_read_slopes.tsv
"""
import numpy as np
import pandas as pd

from common import RES, SON, MIN_DEN, ccle_design


def ols(y, X):
    b, *_ = np.linalg.lstsq(X, y, rcond=None)
    r = y - X @ b
    df = len(y) - X.shape[1]
    s2 = r @ r / df
    cov = s2 * np.linalg.pinv(X.T @ X)
    return b[-1], np.sqrt(cov[-1, -1]), df


def main():
    J0 = pd.read_csv(RES / "nmd_junctions.tsv", sep="\t", usecols=["set", "gene"])
    D = ccle_design(genes=["SON"] + sorted(set(J0[J0.set == "CTRL"].gene)))
    J, NUM, DEN, base, cnd = (D[k] for k in ("J", "NUM", "DEN", "base", "cnd"))
    ctrl = np.where((J.set == "CTRL").to_numpy())[0]
    good = ctrl[(DEN[ctrl] >= MIN_DEN).all(1)]
    L = np.log(DEN[good])
    sf = np.exp(np.median(L - L.mean(1, keepdims=True), axis=0))
    jx = lambda key: np.where(J.jid == f"{SON['chrom']}:{SON[key][0]}-{SON[key][1]}:{SON['strand']}")[0][0]  # noqa: E731
    ke, ks = jx("exit"), jx("skip")
    x = cnd["SON"].to_numpy()
    m = np.isfinite(x) & np.isfinite(base).all(1) & (DEN[ke] >= MIN_DEN)
    X = np.column_stack([base[m], x[m]])
    keep = X.std(0) > 0
    keep[0] = True
    X = X[:, keep]
    rows = []
    for name, counts in (("poison (exit junction)", NUM[ke]), ("productive (skipping junction)", NUM[ks]),
                         ("both", NUM[ke] + NUM[ks])):
        y = np.log2(counts[m] / sf[m] + 1)
        b, se, df = ols(y, X)
        rows.append(dict(reads=name, n_lines=int(m.sum()), control_junctions=len(good), slope=b, se=se,
                         ci_lo=b - 1.959964 * se, ci_hi=b + 1.959964 * se,
                         median_reads=float(np.median(counts[m]))))
    # comparator: other genes' control-junction reads against their own copy number
    gl = []
    G = J.iloc[good].assign(k=good)
    for g, gg in G.groupby("gene", sort=True):
        if g == "SON" or g not in cnd.columns:
            continue
        xg = cnd[g].to_numpy()
        mg = np.isfinite(xg) & np.isfinite(base).all(1)
        Xg = np.column_stack([base[mg], xg[mg]])
        kg = Xg.std(0) > 0
        kg[0] = True
        yg = np.log2(DEN[gg.k.to_numpy()][:, mg].sum(0) / sf[mg] + 1)
        b, se, df = ols(yg, Xg[:, kg])
        gl.append(dict(gene=g, n_lines=int(mg.sum()), junctions=len(gg), slope=b, se=se))
    GL = pd.DataFrame(gl).sort_values("gene").reset_index(drop=True)
    GL.to_csv(RES / "ccle_gene_read_slopes.tsv", sep="\t", index=False, float_format="%.6g")
    R = pd.DataFrame(rows)
    for i in range(len(R)):
        R.loc[i, "percentile_among_genes"] = float((GL.slope < R.slope.iat[i]).mean())
    R["genes_compared"] = len(GL)
    R["gene_slope_median"] = float(GL.slope.median())
    R["gene_slope_q25"] = float(GL.slope.quantile(0.25))
    R["gene_slope_q75"] = float(GL.slope.quantile(0.75))
    R.to_csv(RES / "ccle_son_reads.tsv", sep="\t", index=False, float_format="%.6g")
    print(R.to_string(), flush=True)


if __name__ == "__main__":
    main()
