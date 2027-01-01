"""Shared paths, gene sets and loaders for analysis/lining-score-response."""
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

SLUG = "lining-score-response"
DATA = _DATA / SLUG
GEO = DATA / "geo"
RES = HERE / "results"
RES.mkdir(exist_ok=True)

LINING = ["PRG4", "CLIC5", "HBEGF", "CD55", "CLU"]
HOUSEKEEPING = ["PPIA", "ACTB", "GAPDH", "RPLP0", "HPRT1"]


def series_meta(acc):
    """Sample table of a GEO series matrix: GSM index, title and one column per characteristics key."""
    traits = {}
    with gzip.open(GEO / acc / f"{acc}_series_matrix.txt.gz", "rt", errors="replace") as f:
        for s in f:
            a = next(csv.reader([s.rstrip("\n")], delimiter="\t"))
            if not a:
                continue
            if a[0] == "!Sample_title":
                traits["title"] = a[1:]
            elif a[0] == "!Sample_geo_accession":
                traits["gsm"] = a[1:]
            elif a[0] == "!Sample_characteristics_ch1" and ": " in a[1]:
                traits[a[1].split(": ")[0]] = [v.partition(": ")[2] if ": " in v else np.nan for v in a[1:]]
            elif a[0] == "!series_matrix_table_begin":
                break
    return pd.DataFrame(traits).set_index("gsm")


def series_weeks(acc, field, pattern):
    """Follow-up time in weeks, read with a regular expression from one header field of a GEO series matrix."""
    with gzip.open(GEO / acc / f"{acc}_series_matrix.txt.gz", "rt", errors="replace") as f:
        text = " ".join(s for s in f if s.startswith(field))
    hits = {int(m) for m in re.findall(pattern, text)}
    assert len(hits) == 1, f"{acc}: expected one follow-up time in {field}, found {sorted(hits)}"
    return hits.pop()


def series_values(acc):
    """Value table of a GEO series matrix (probes x GSMs)."""
    with gzip.open(GEO / acc / f"{acc}_series_matrix.txt.gz", "rt", errors="replace") as f:
        for s in f:
            if s.startswith("!series_matrix_table_begin"):
                break
        return pd.read_csv(f, sep="\t", index_col=0, comment="!", na_values=["", "null", "NA"])


def gse198520_meta():
    meta = series_meta("GSE198520")
    meta["donor"] = meta.title.str.rsplit("_", n=1).str[0]
    meta["visit"] = meta.title.str.rsplit("_", n=1).str[1]
    assert (meta.visit == meta.timepoint.str.lower()).all()
    return meta


def deposited(meta):
    """Deposited count matrix (gene symbols x 92 GSMs); columns renamed from <title>_bx to GSM."""
    dep = pd.read_table(GEO / "GSE198520" / "GSE198520_Raw_gene_count_matrix.txt.gz", index_col=0)
    assert dep.index.is_unique
    dep.columns = dep.columns.str.replace(r"_bx$", "", regex=True)
    assert set(dep.columns) == set(meta.title), "deposited columns differ from GEO titles"
    dep.columns = dep.columns.map(pd.Series(meta.index, index=meta.title))
    return dep[meta.index]


def ncbi_raw():
    """NCBI-computed counts, NCBI Gene IDs x 91 GSMs."""
    return pd.read_table(GEO / "GSE198520" / "GSE198520_raw_counts_GRCh38.p13_NCBI.tsv.gz", index_col=0)


def gene_info():
    return pd.read_table(DATA / "ref" / "Homo_sapiens.gene_info.gz",
                         usecols=["GeneID", "Symbol", "type_of_gene"]).set_index("GeneID")


def auc(pos, neg):
    """Mann-Whitney AUC: probability that a value from pos exceeds one from neg (ties count one half)."""
    pos, neg = np.asarray(pos, float), np.asarray(neg, float)
    d = pos[:, None] - neg[None, :]
    return float(((d > 0).sum() + 0.5 * (d == 0).sum()) / (len(pos) * len(neg)))


def hanley_mcneil(a, n1, n2):
    """95% confidence interval of an AUC by the Hanley-McNeil standard error."""
    q1, q2 = a / (2 - a), 2 * a * a / (1 + a)
    se = np.sqrt((a * (1 - a) + (n1 - 1) * (q1 - a * a) + (n2 - 1) * (q2 - a * a)) / (n1 * n2))
    return float(max(0.0, a - 1.959964 * se)), float(min(1.0, a + 1.959964 * se))
