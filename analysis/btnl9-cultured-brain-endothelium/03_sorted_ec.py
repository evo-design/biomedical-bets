"""BTNL9 RNA in endothelial cells sorted from human temporal lobe (Walchli et al. 2024) and mouse brain (Vanlandewijck et
al. 2018).

Each human library is gated for endothelial cells (at least 2 of PECAM1, CDH5, CLDN5, ESAM detected, fewer than 2 of
RGS5, PDGFRB, CSPG4, PTPRC, AIF1, GFAP, MBP, and at least 500 UMIs) and pooled into one pseudobulk profile (counts per
million, CPM); libraries from one patient are averaged. Mouse Smart-seq2 cells are gated the same way (at least 10,000
reads) and pooled.

    python3 analysis/btnl9-cultured-brain-endothelium/03_sorted_ec.py
"""
import glob
import gzip
import re

import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp

from common import CONTROLS, GENE, IN, log, write

ECM = ["PECAM1", "CDH5", "CLDN5", "ESAM"]
EXC = ["RGS5", "PDGFRB", "CSPG4", "PTPRC", "AIF1", "GFAP", "MBP"]
GENES = [GENE] + CONTROLS + ["CLDN5", "PECAM1", "MFSD2A"]


def nmark(X, sym, genes):
    ix = [np.where(sym == g)[0] for g in genes]
    ix = [i[0] for i in ix if len(i)]
    return np.asarray((X[ix] > 0).sum(axis=0)).ravel()


def ec_gate(X, sym, min_total):
    """X is genes x cells."""
    tot = np.asarray(X.sum(axis=0)).ravel()
    return (nmark(X, sym, ECM) >= 2) & (nmark(X, sym, EXC) < 2) & (tot >= min_total), tot


def pseudobulk(X, sym, m, tot):
    s = np.asarray(X[:, m].sum(axis=1)).ravel()
    det = np.asarray((X[:, m] > 0).sum(axis=1)).ravel()
    cpm = pd.Series(s / tot[m].sum() * 1e6, index=sym).groupby(level=0).sum()
    pct = pd.Series(det / int(m.sum()) * 100, index=sym).groupby(level=0).max()
    return cpm, pct, int(m.sum())


meta = {}
with gzip.open(IN / "walchli2024" / "GSE256493_series_matrix.txt.gz", "rt") as h:
    for line in h:
        if line.startswith("!Sample_title") or line.startswith("!Sample_geo_accession"):
            f = line.rstrip("\n").replace('"', "").split("\t")
            meta[f[0]] = f[1:]
title = dict(zip(meta["!Sample_geo_accession"], meta["!Sample_title"]))
libs = []
for f in sorted(glob.glob(str(IN / "walchli2024" / "GSM*_matrix.mtx.gz"))):
    gsm = re.search(r"(GSM\d+)", f).group(1)
    mt = re.match(r"TL_patient(\d+)_EC", title[gsm])
    assert mt, (gsm, title[gsm])
    libs.append(dict(prefix=f.replace("_matrix.mtx.gz", ""), gsm=gsm, title=title[gsm], donor=f"TL{mt.group(1)}"))
libs = pd.DataFrame(libs)
log(libs[["gsm", "title", "donor"]].to_string())
assert len(libs) == 11 and libs.donor.nunique() == 9

rows = []
for lib in libs.itertuples():
    feat = pd.read_csv(lib.prefix + "_features.tsv.gz", sep="\t", header=None)
    sym = feat[1].astype(str).str.upper().values
    X = scipy.io.mmread(lib.prefix + "_matrix.mtx.gz").tocsr()
    m, tot = ec_gate(X, sym, 500)
    cpm, pct, n = pseudobulk(X, sym, m, tot)
    for g in GENES:
        rows.append(dict(gsm=lib.gsm, donor=lib.donor, n_cells=n, gene=g, cpm=float(cpm.get(g, np.nan)),
                         pct_cells=float(pct.get(g, np.nan))))
    log(lib.gsm, lib.donor, "EC", n)
hum = pd.DataFrame(rows)
donor = (hum.groupby(["donor", "gene"], as_index=False, sort=True)
         .agg(cpm=("cpm", "mean"), pct_cells=("pct_cells", "mean"), n_cells=("n_cells", "sum"),
              n_libraries=("gsm", "nunique")))
write(donor, "walchli_donor_cpm.tsv")

mm = pd.read_csv(IN / "vanlandewijck2018" / "GSE98816_Brain_samples_raw_read_counts_matrix.txt.gz", sep="\t", index_col=0)
msym = mm.index.astype(str).str.upper().values
MX = sp.csr_matrix(mm.values.astype(np.float64))
mmask, mtot = ec_gate(MX, msym, 10000)
mcpm, mpct, mn = pseudobulk(MX, msym, mmask, mtot)
log("mouse EC", mn)

summ = []
for g in GENES:
    d = donor[donor.gene == g]
    summ.append(dict(gene=g, n_donors=len(d), human_median=float(d.cpm.median()), human_min=float(d.cpm.min()),
                     human_max=float(d.cpm.max()), human_detected=int((d.cpm > 0).sum()),
                     human_median_pct_cells=float(d.pct_cells.median()), human_ec_cells=int(d.n_cells.sum()),
                     mouse_cpm=float(mcpm.get(g, np.nan)), mouse_pct_cells=float(mpct.get(g, np.nan)),
                     mouse_ec_cells=mn, n_exclusion_markers=len(EXC)))
S = pd.DataFrame(summ)
write(S, "sorted_ec_summary.tsv")
log(S.to_string())
