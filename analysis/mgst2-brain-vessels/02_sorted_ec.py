"""Sorted brain endothelial cells: human temporal lobe and glioblastoma (Walchli et al. 2024) and mouse brain
(Vanlandewijck et al. 2018), with mouse lung endothelial cells from the same study for comparison.

Each human library is gated for endothelial cells (at least 2 of PECAM1, CDH5, CLDN5, ESAM detected, fewer than 2 of
RGS5, PDGFRB, CSPG4, PTPRC, AIF1, GFAP, MBP, and at least 500 UMIs), pooled into one pseudobulk profile (counts per
million, CPM), and libraries from one patient are averaged. An alternative, stricter gate (CLDN5 plus one of FLT1, VWF,
PECAM1, SLC2A1, and none of 12 mural, immune, glial, and neuronal markers) is reported as a sensitivity check. Mouse
Smart-seq2 cells are gated the same way (at least 10,000 reads), with pericyte and smooth muscle gates for context.

    python3 analysis/mgst2-brain-vessels/02_sorted_ec.py
"""
import glob
import gzip
import re

import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp

from common import GENE, GENES, IN, background, log, one_to_one_orthologs, write

ECM = ["PECAM1", "CDH5", "CLDN5", "ESAM"]
EXC = ["RGS5", "PDGFRB", "CSPG4", "PTPRC", "AIF1", "GFAP", "MBP"]


def nmark(X, sym, genes):
    ix = [np.where(sym == g)[0] for g in genes]
    ix = [i[0] for i in ix if len(i)]
    return np.asarray((X[ix] > 0).sum(0)).ravel()


def gates(X, sym, min_total):
    """X is genes x cells."""
    tot = np.asarray(X.sum(0)).ravel()
    ec = (nmark(X, sym, ECM) >= 2) & (nmark(X, sym, EXC) < 2) & (tot >= min_total)
    alt = ((nmark(X, sym, ["CLDN5"]) >= 1) & (nmark(X, sym, ["FLT1", "VWF", "PECAM1", "SLC2A1"]) >= 1)
           & (nmark(X, sym, ["PTPRC", "AIF1", "PDGFRB", "RGS5", "KCNJ8", "ACTA2", "MYH11", "GFAP", "AQP4", "MBP",
                             "PLP1", "SNAP25"]) == 0) & (tot >= min_total))
    peri = ((nmark(X, sym, ["PDGFRB", "RGS5", "KCNJ8", "ABCC9", "HIGD1B", "VTN"]) >= 2)
            & (nmark(X, sym, ["ACTA2", "MYH11", "CNN1"]) == 0) & (nmark(X, sym, ["PECAM1", "CDH5", "CLDN5"]) == 0)
            & (tot >= min_total))
    smc = ((nmark(X, sym, ["ACTA2", "MYH11", "CNN1", "TAGLN"]) >= 3) & (nmark(X, sym, ["PECAM1", "CDH5", "CLDN5"]) == 0)
           & (tot >= min_total))
    return dict(EC=ec, ECalt=alt, pericyte=peri, SMC=smc), tot


def pseudobulk(X, sym, m, tot):
    s = np.asarray(X[:, m].sum(1)).ravel()
    det = np.asarray((X[:, m] > 0).sum(1)).ravel()
    T = tot[m].sum()
    cpm = pd.Series(s / T * 1e6 if T > 0 else s * 0.0, index=sym).groupby(level=0).sum()
    pct = pd.Series(det / max(int(m.sum()), 1) * 100, index=sym).groupby(level=0).max()
    return cpm, pct, int(m.sum())


def read10x(prefix):
    feat = sorted(glob.glob(prefix + "_features.tsv.gz") + glob.glob(prefix + "_genes.tsv.gz"))
    f = pd.read_csv(feat[0], sep="\t", header=None)
    X = scipy.io.mmread(prefix + "_matrix.mtx.gz").tocsr()
    return X, f[1].astype(str).str.upper().values


# ---- human libraries: patient of each library from the GEO series matrix ----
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
    t = title[gsm]
    mt = re.match(r"(TL|GBM)_patient(\d+)_EC", t)
    if not mt:
        continue
    libs.append(dict(prefix=f.replace("_matrix.mtx.gz", ""), gsm=gsm, title=t,
                     tissue="control" if mt.group(1) == "TL" else "GBM", donor=f"{mt.group(1)}{mt.group(2)}"))
libs = pd.DataFrame(libs)
log(libs[["gsm", "title", "tissue", "donor"]].to_string())

rows, lib_cells, genewide = [], [], {}
for lib in libs.itertuples():
    X, sym = read10x(lib.prefix)
    gt, tot = gates(X, sym, 500)
    lib_cells.append(dict(gsm=lib.gsm, title=lib.title, tissue=lib.tissue, donor=lib.donor,
                          **{f"n_{k}": int(v.sum()) for k, v in gt.items()}))
    for gname in ("EC", "ECalt"):
        cpm, pct, n = pseudobulk(X, sym, gt[gname], tot)
        if gname == "EC" and lib.tissue == "control":
            genewide[lib.gsm] = cpm
        for g in GENES:
            rows.append(dict(tissue=lib.tissue, gsm=lib.gsm, donor=lib.donor, gate=gname, n_cells=n, gene=g,
                             cpm=float(cpm.get(g, np.nan)), pct_cells=float(pct.get(g, np.nan))))
    log(lib.tissue, lib.gsm, {k: int(v.sum()) for k, v in gt.items()})
write(pd.DataFrame(lib_cells), "walchli_library_cells.tsv")
hum = pd.DataFrame(rows)
donor = (hum.groupby(["tissue", "donor", "gate", "gene"], as_index=False, sort=True)
         .agg(cpm=("cpm", "mean"), pct_cells=("pct_cells", "mean"), n_cells=("n_cells", "sum"), n_libraries=("gsm", "nunique")))
write(donor, "walchli_donor_cpm.tsv")

# ---- mouse GSE98816 (Smart-seq2 read counts, genes x cells) ----
mm = pd.read_csv(IN / "vanlandewijck2018" / "GSE98816_Brain_samples_raw_read_counts_matrix.txt.gz", sep="\t", index_col=0)
msym = mm.index.astype(str).str.upper().values
MX = sp.csr_matrix(mm.values.astype(np.float64))
gtm, totm = gates(MX, msym, 10000)
log("mouse gates", {k: int(v.sum()) for k, v in gtm.items()})
mrows, mgw = [], {}
for gname, m in gtm.items():
    cpm, pct, n = pseudobulk(MX, msym, m, totm)
    mgw[gname] = cpm
    for g in GENES:
        mrows.append(dict(gate=gname, n_cells=n, gene=g, cpm=float(cpm.get(g, np.nan)), pct_cells=float(pct.get(g, np.nan))))
mres = pd.DataFrame(mrows)
write(mres, "vanlandewijck_mouse_cpm.tsv")

# ---- mouse lung GSE99235, same gates: is low endothelial Mgst2 specific to the brain? ----
ml = pd.read_csv(IN / "vanlandewijck2018" / "GSE99235_Lung_samples_raw_reads_counts_matrix.txt.gz", sep="\t", index_col=0)
lsym = ml.index.astype(str).str.upper().values
LX = sp.csr_matrix(ml.values.astype(np.float64))
gtl, totl = gates(LX, lsym, 10000)
log("mouse lung gates", {k: int(v.sum()) for k, v in gtl.items()})
lrows = []
for gname, m in gtl.items():
    cpm, pct, n = pseudobulk(LX, lsym, m, totl)
    for g in GENES:
        lrows.append(dict(gate=gname, n_cells=n, gene=g, cpm=float(cpm.get(g, np.nan)), pct_cells=float(pct.get(g, np.nan))))
write(pd.DataFrame(lrows), "vanlandewijck_mouse_lung_cpm.tsv")

# ---- summary per gene and gate: control donors, glioblastoma donors, pairwise comparison, mouse ----
summ = []
for g in GENES:
    for gname in ("EC", "ECalt"):
        c = donor[(donor.tissue == "control") & (donor.gate == gname) & (donor.gene == g)]
        t = donor[(donor.tissue == "GBM") & (donor.gate == gname) & (donor.gene == g)]
        pairs = int(sum(x > y for x in t.cpm for y in c.cpm))
        mval = float(mres[(mres.gate == gname) & (mres.gene == g)].cpm.iloc[0])
        summ.append(dict(gene=g, gate=gname, n_control=len(c), control_median=c.cpm.median(), control_min=c.cpm.min(),
                         control_max=c.cpm.max(), control_detected=int((c.cpm > 0).sum()),
                         control_median_pct_cells=c.pct_cells.median(), n_gbm=len(t), gbm_median=t.cpm.median(),
                         gbm_gt_control_pairs=pairs, n_pairs=len(t) * len(c), gbm_over_control=t.cpm.median() / c.cpm.median(),
                         mouse=mval, human_over_mouse=c.cpm.median() / mval if mval > 0 else np.nan))
write(pd.DataFrame(summ), "sorted_ec_summary.tsv")

# ---- background: human control EC (median of patients) against mouse EC over one-to-one orthologs ----
orth = one_to_one_orthologs()
cmat = pd.DataFrame(genewide).fillna(0)
d_of = dict(zip(libs.gsm, libs.donor))
cmat = cmat.T.groupby(lambda x: d_of[x]).mean().T
bg, expr = background(cmat.median(axis=1), mgw["EC"], orth, [GENE, "MGST3", "LTC4S", "MGST1", "CLDN5"])
bg.insert(0, "contrast", "walchli_control_vs_vanlandewijck")
write(bg, "sorted_ec_background.tsv")
write(expr[["H", "h", "m", "l2"]].sort_values("H").rename(columns={"H": "gene", "h": "human_cpm", "m": "mouse_cpm", "l2": "log2_ratio"}),
      "sorted_ec_background_genes.tsv")
