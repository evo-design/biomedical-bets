"""Shared paths and loaders for analysis/synovium-visit-swap."""
import csv
import gzip
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA as _DATA  # noqa: E402

SLUG = "synovium-visit-swap"
DATA = _DATA / SLUG
GEO = DATA / "geo" / "GSE198520"
RES = HERE / "results"
RES.mkdir(exist_ok=True)
SALMON = DATA / "salmon"          # cached salmon output per run (02_quant.sh)


def series_meta():
    """GSE198520 sample table from the series matrix: title, donor, visit, response status, characteristics."""
    traits = {}
    with gzip.open(GEO / "GSE198520_series_matrix.txt.gz", "rt") as f:
        for s in f:
            a = next(csv.reader([s.rstrip("\n")], delimiter="\t"))
            if not a:
                continue
            if a[0] == "!Sample_title":
                traits["title"] = a[1:]
            elif a[0] == "!Sample_geo_accession":
                traits["gsm"] = a[1:]
            elif a[0] == "!Sample_characteristics_ch1":
                traits[a[1].split(": ")[0]] = [v.partition(": ")[2] for v in a[1:]]
            elif a[0] == "!series_matrix_table_begin":
                break
    meta = pd.DataFrame(traits).set_index("gsm")
    meta["donor"] = meta.title.str.rsplit("_", n=1).str[0]
    meta["visit"] = meta.title.str.rsplit("_", n=1).str[1]
    assert meta.title.is_unique and set(meta.visit) == {"pre", "post"}
    return meta


def deposited(meta):
    """Deposited count matrix (gene symbols x 92 GSMs); columns renamed from <title>_bx to GSM."""
    dep = pd.read_table(GEO / "GSE198520_Raw_gene_count_matrix.txt.gz", index_col=0)
    assert dep.index.is_unique
    dep.columns = dep.columns.str.replace(r"_bx$", "", regex=True)
    assert set(dep.columns) == set(meta.title), "deposited columns differ from GEO titles"
    dep.columns = dep.columns.map(pd.Series(meta.index, index=meta.title))
    return dep[meta.index]


def gene_info():
    return pd.read_table(DATA / "ref" / "Homo_sapiens.gene_info.gz",
                         usecols=["GeneID", "Symbol", "map_location", "chromosome"]).set_index("GeneID")


def ncbi(symbols=True):
    """NCBI-computed counts (91 GSMs). With symbols=True, Entrez IDs are mapped to NCBI gene_info symbols and
    unmapped or duplicated symbols are dropped."""
    nc = pd.read_table(GEO / "GSE198520_raw_counts_GRCh38.p13_NCBI.tsv.gz", index_col=0)
    if not symbols:
        return nc
    gi = gene_info().Symbol
    nc.index = nc.index.map(gi)
    nc = nc[nc.index.notna()]
    return nc[~nc.index.duplicated(keep=False)]


def logcpm(x, axis_samples=1):
    """log2(1 + CPM). x is genes x samples (axis_samples=1) or samples x genes (axis_samples=0)."""
    if axis_samples == 1:
        return np.log2(1 + x / x.sum(axis=0) * 1e6)
    return np.log2(1 + x.div(x.sum(axis=1), axis=0) * 1e6)


def tx2sym():
    """Ensembl 85 transcript ID -> gene symbol, from the FASTA headers used to build the salmon index."""
    out = {}
    for fn in ("Homo_sapiens.GRCh38.cdna.all.fa.gz", "Homo_sapiens.GRCh38.ncrna.fa.gz"):
        with gzip.open(DATA / "ref" / fn, "rt") as f:
            for s in f:
                if s.startswith(">"):
                    m = re.search(r"gene_symbol:(\S+)", s)
                    out[s[1:].split()[0]] = m.group(1) if m else None
    return out


def salmon_genes(runs, t2s):
    """Sum salmon NumReads per gene symbol for each run; returns genes x runs and mapping rates."""
    X, mp = {}, {}
    import json
    for run in runs:
        q = pd.read_table(SALMON / run / "quant.sf", index_col=0)
        sym = q.index.map(t2s)
        if sym.isna().mean() > 0.01:
            raise RuntimeError(f"{run}: {sym.isna().mean():.3f} of transcripts lack a symbol")
        X[run] = q.NumReads.groupby(sym).sum()
        mi = json.load(open(SALMON / run / "aux_info" / "meta_info.json"))
        mp[run] = (mi["num_processed"], mi["percent_mapped"])
    return pd.DataFrame(X).fillna(0), mp
