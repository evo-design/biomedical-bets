"""Step 4: ATP9A RNA and ITFG1 protein in normal tissue (eGTEx proteomes with matched GTEx v8 RNA).

For colon (sigmoid RNA), liver, lung, and thyroid: samples with ITFG1 protein and RNA; every transcript with TPM above
0.1 in at least 60% of those samples is correlated with ITFG1 protein after adjusting for ITFG1 RNA and the covariates
supplied with the eGTEx protein tables (all ranked; partial Spearman by residualization). Tissue values are pooled
over transcripts tested in all four tissues with Fisher z weights n - 3 - k (k adjustment variables); the standard
error of the pooled z is 1 / sqrt(sum of weights). Calibration: the median Spearman correlation of each protein with
its own RNA (proteins measured in at least 70% of samples, at least 25 samples), and the values for ITFG1 and ATP9A.
"""
import gzip
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
import pandas as pd
from scipy.stats import rankdata

from common import CLIENT, DL, FLIPPASE, PARALOG, write_tsv

E = DL / "egtex"
TISSUES = [("Colon", "colon_sigmoid"), ("Liver", "liver"), ("Lung", "lung"), ("Thyroid", "thyroid")]
F, C, B = FLIPPASE, CLIENT, PARALOG


def specimen(s):
    return s.split("-SM-")[0]


def read_gct(path):
    with gzip.open(path, "rt") as f:
        f.readline()
        f.readline()
        df = pd.read_csv(f, sep="\t")
    df = df.drop(columns=["Name"]).groupby("Description").first()
    df.columns = [specimen(c) for c in df.columns]
    return df.loc[:, ~df.columns.duplicated()]


def read_egtex(tissue):
    prot = pd.read_csv(E / f"pQTL_Input.{tissue}_20250215.protein_normalized.tsv.gz", sep="\t", low_memory=False)
    prot = prot.drop(columns=["gene_id", "chr", "start", "end"]).groupby("gene_name").first()
    prot.columns = [specimen(c) for c in prot.columns]
    prot = prot.loc[:, ~prot.columns.duplicated()]
    cov = pd.read_csv(E / f"pQTL_Input.{tissue}_20250215.covarariates.tsv.gz", sep="\t", index_col=0)
    cov.columns = [specimen(c) for c in cov.columns]
    return prot, cov.loc[:, ~cov.columns.duplicated()]


def residualize(Y, Z):
    beta, *_ = np.linalg.lstsq(Z, Y, rcond=None)
    return Y - Z @ beta


def partial(y, X, Z):
    ry = residualize(y, Z)
    RX = residualize(X, Z)
    ry = ry - ry.mean()
    RX = RX - RX.mean(0)
    return (RX.T @ ry) / np.sqrt((RX ** 2).sum(0) * (ry ** 2).sum())


rows, scans, calib = [], {}, []
for ptis, rtis in TISSUES:
    prot, cov = read_egtex(ptis)
    rna = read_gct(E / f"gene_tpm_2017-06-05_v8_{rtis}.gct.gz")
    shared = [s for s in prot.columns if s in rna.columns and s in cov.columns]
    ok = prot.loc[C, shared].notna() & rna.loc[C, shared].notna()
    samp = [s for s in shared if ok[s]]
    n, covn = len(samp), list(cov.index)
    k = 1 + len(covn)
    if n < 25:
        raise SystemExit(f"{ptis}: only {n} samples with ITFG1")
    y = rankdata(prot.loc[C, samp].values.astype(float))
    Z = np.column_stack([np.ones(n), rankdata(np.log2(rna.loc[C, samp].values.astype(float) + 1))] +
                        [rankdata(cov.loc[c, samp].values.astype(float)) for c in covn])
    R = rna[samp]
    R = R[((R > 0.1).mean(1) >= 0.6) & (R.index != C)]
    X = np.apply_along_axis(rankdata, 0, np.log2(R.values.T.astype(float) + 1))
    s = pd.Series(partial(y, X, Z), index=R.index)
    scans[ptis] = (s, n, k)
    srt = s.sort_values(ascending=False, kind="mergesort")
    rows.append({"tissue": ptis, "n": n, "k": k, "transcripts": len(s),
                 "rho_ATP9A": s[F], "rank_ATP9A": int(srt.index.get_loc(F)) + 1,
                 "rho_ATP9B": s[B], "rank_ATP9B": int(srt.index.get_loc(B)) + 1})
    # own-RNA calibration (no covariates)
    P = prot[shared]
    cis = []
    for gname in P.index:
        if gname not in rna.index:
            continue
        m = P.loc[gname].notna().values
        if m.mean() < 0.7 or m.sum() < 25:
            continue
        cis.append(np.corrcoef(rankdata(P.loc[gname].values[m].astype(float)),
                               rankdata(rna.loc[gname, shared].values[m].astype(float)))[0, 1])
    cis = np.array(cis)
    out = {"tissue": ptis, "median_own_rna_rho": float(np.nanmedian(cis)), "proteins": int(np.isfinite(cis).sum())}
    for gname in (C, F):
        m = P.loc[gname].notna().values
        out[f"own_rna_rho_{gname}"] = float(np.corrcoef(rankdata(P.loc[gname].values[m].astype(float)),
                                                        rankdata(rna.loc[gname, shared].values[m].astype(float)))[0, 1])
    calib.append(out)
    print(rows[-1], out, flush=True)

common = sorted(set.intersection(*[set(s.index) for s, _, _ in scans.values()]))
zs, W = 0.0, 0
for s, n, k in scans.values():
    w = n - 3 - k
    zs = zs + w * np.arctanh(np.clip(s.reindex(common).astype(float), -0.999, 0.999))
    W += w
pooled = np.tanh(zs / W).sort_values(ascending=False, kind="mergesort")
pool_rows = [{"tissue": "pooled", "n": int(sum(n for _, n, _ in scans.values())), "k": np.nan,
              "transcripts": len(pooled), "rho_ATP9A": pooled[F], "rank_ATP9A": int(pooled.index.get_loc(F)) + 1,
              "rho_ATP9B": pooled[B], "rank_ATP9B": int(pooled.index.get_loc(B)) + 1, "z_se": 1 / np.sqrt(W)}]
write_tsv(pd.DataFrame(rows + pool_rows), "egtex_atp9a_itfg1.tsv")
write_tsv(pd.DataFrame(calib), "egtex_own_rna_calibration.tsv")
print(pd.DataFrame(rows + pool_rows).to_string(index=False))
