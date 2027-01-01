"""Step 1: gene-level log expression and sample labels for the 47 scanned matrices.

For each matrix: probes with a single gene symbol, highest-mean probe per gene, log2 where the values are not yet on
a log scale (or log2(CPM + 1) for NCBI RNA-seq counts), genes with any missing value dropped. Three matrices
(common.CENTERED: GSE21521, GSE42834, GSE83456) were deposited centered on each probe's median across samples, so all
probe means are near zero; there the probe per gene is the one with the largest interquartile range across samples.
Every array matrix is tested for this property, and the step stops if the test disagrees with that list. Quantile
normalisation is NOT applied here; the scoring steps apply it (or not) to the whole matrix. GSE59216 values come from
the authors' supplementary normalised log2 files, mapped to GEO samples through the sample titles.
Labels come from the GEO sample records only (common.load_groups).

Writes DATA/22q11-blood-score/work/expr/<stem>.parquet and work/labels/<stem>.tsv (not published), and
results/processing_log.tsv (one row per matrix: genes, samples, transform).
"""
import sys

import numpy as np
import pandas as pd

from common import GEO, WORK, RES, SCAN, CENTERED, gse_of, read_matrix, log_transform, collapse_maxmean, \
    collapse_maxiqr, is_centered, load_gpl, load_groups, ncbi_symbols, tissue

(WORK / "expr").mkdir(parents=True, exist_ok=True)
(WORK / "labels").mkdir(parents=True, exist_ok=True)
RES.mkdir(exist_ok=True)

SUPPL59216 = {"GSE59216-GPL10558": "GSE59216_normalizedData_log2transformed_HT12v4_91samples.csv.gz",
              "GSE59216-GPL6947": "GSE59216_normalizedData_log2transformed_HT12v3_21samples.csv.gz"}


def drop_nan_genes(df, stem):
    bad = df.isna().any(axis=1)
    if bad.any():
        print(f"  {stem}: dropping {int(bad.sum())} genes with a missing value", flush=True)
    return df[~bad]


only = sys.argv[1:]          # optional subset of stems, for testing only
rows = []
for stem in SCAN:
    if only and stem not in only:
        continue
    gse = gse_of(stem)
    fn = GEO / gse / f"{stem}_series_matrix.txt.gz"
    gpl, meta, data = read_matrix(fn)
    counts = GEO / gse / f"{gse}_raw_counts_GRCh38.p13_NCBI.tsv.gz"
    if stem in SUPPL59216:
        q2g = {t.split("_")[0]: g for t, g in zip(meta.title, meta.geo_accession)}
        if len(q2g) != len(meta):
            raise RuntimeError(f"{stem}: duplicate title prefixes")
        df = pd.read_csv(GEO / gse / SUPPL59216[stem], index_col=0)
        df = df[[c for c in df.columns if not c.startswith("detectionPval")]]
        pref = [c.split("_")[0] for c in df.columns]
        miss = [p for p in pref if p not in q2g]
        if miss:
            raise RuntimeError(f"{stem}: unmapped columns {miss}")
        df.columns = [q2g[p] for p in pref]
        df.index = df.index.astype(str)
        X = collapse_maxmean(df, load_gpl(stem.split("-")[1]))
        note = "authors' supplementary normalised log2"
    elif counts.exists():
        sym = ncbi_symbols()
        c = pd.read_csv(counts, sep="\t", index_col=0)
        c.index = c.index.astype(str)
        lib = c.sum(axis=0)
        lg = np.log2(c / lib * 1e6 + 1)
        lg.index = [sym.get(i, "") for i in lg.index]
        lg = lg[lg.index != ""]
        X = lg.groupby(level=0).max()
        note = f"NCBI counts, log2(CPM + 1); median library {int(lib.median())}"
    else:
        if data is None:
            raise RuntimeError(f"{stem}: empty data table")
        df, note = log_transform(data)
        centered = is_centered(df)
        if centered != (stem in CENTERED):
            raise RuntimeError(f"{stem}: per-probe centering test gives {centered}, but CENTERED lists it as "
                               f"{stem in CENTERED}")
        if centered:
            X = collapse_maxiqr(df, load_gpl(gpl))
            note = f"{note}; centered per probe, largest-IQR probe per gene"
        else:
            X = collapse_maxmean(df, load_gpl(gpl))
        X = X.dropna(axis=1, how="all")
        note = f"{gpl}; {note}"
    X = drop_nan_genes(X.astype(float), stem)
    if X.empty:
        raise RuntimeError(f"{stem}: no genes left")
    X.index.name = None
    X.columns = [str(c) for c in X.columns]
    X.to_parquet(WORK / "expr" / f"{stem}.parquet")
    g = load_groups(stem, meta)
    g[["gsm", "label"]].to_csv(WORK / "labels" / f"{stem}.tsv", sep="\t", index=False)
    lab = g[g.label.notna() & g.gsm.isin(X.columns)]
    rows.append(dict(stem=stem, tissue=tissue(stem), n_genes=X.shape[0], n_samples_matrix=X.shape[1],
                     n_labelled=len(lab), n_hc=int((lab.label == "HC").sum()), processing=note))
    print(f"{stem}: {X.shape} labelled {len(lab)} HC {rows[-1]['n_hc']} ({note})", flush=True)

if not only:
    pd.DataFrame(rows).to_csv(RES / "processing_log.tsv", sep="\t", index=False)
print("ALL DONE")
