"""Shared readers for analysis/alzheimer-twin-arrays (GEO series matrices, platform annotations, paper texts)."""
import gzip
import html
import io
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

DL = DATA / "alzheimer-twin-arrays"
GEO = DL / "geo"
RES = HERE / "results"
SEED = 20261224


def read_series_matrix(fn):
    """Return (values: probes x samples, sample metadata, series header dict of lists)."""
    meta, chars, series = {}, [], {}
    n_header = None
    with gzip.open(fn, "rt", errors="replace") as fh:
        for k, line in enumerate(fh):
            if line.startswith("!series_matrix_table_begin"):
                n_header = k + 1
                break
            if line.startswith("!Series_"):
                parts = line.rstrip("\n").split("\t")
                series.setdefault(parts[0][1:], []).extend(p.strip('"') for p in parts[1:])
            elif line.startswith("!Sample_"):
                parts = line.rstrip("\n").split("\t")
                key = parts[0][1:]
                vals = [p.strip('"') for p in parts[1:]]
                if key.startswith("Sample_characteristics"):
                    chars.append((key, vals))
                else:
                    meta.setdefault(key, vals)
    if n_header is None:
        raise RuntimeError(f"no data table in {fn}")
    # stream the table straight from the gzip file (no text copy in memory); the end marker becomes one row, dropped
    df = pd.read_csv(fn, sep="\t", skiprows=n_header, index_col=0, na_values=["null", "NA", ""],
                     engine="c", low_memory=False)
    df.columns = [str(c).strip('"') for c in df.columns]
    df.index = [str(i).strip('"') for i in df.index]
    df = df.loc[[i for i in df.index if not i.startswith("!series_matrix_table_end")]]
    if not all(np.issubdtype(t, np.number) for t in df.dtypes):
        df = df.apply(pd.to_numeric, errors="coerce")
    df = df.astype(np.float64)
    md = pd.DataFrame({k: v for k, v in meta.items() if len(v) == df.shape[1]}, index=df.columns)
    for key, vals in chars:
        for i, v in enumerate(vals):
            if ":" in v:
                k, val = v.split(":", 1)
                md.loc[md.index[i], key.replace("Sample_characteristics_", "") + "|" + k.strip()] = val.strip()
    df.index = df.index.astype(object)
    md.index = md.index.astype(object)
    return df, md, series


def read_annot(fn):
    """GEO platform .annot.gz table: ID -> Gene symbol (rows without a symbol dropped)."""
    with gzip.open(fn, "rt", errors="replace") as fh:
        L = fh.readlines()
    i = [k for k, line in enumerate(L) if line.startswith("ID\t")][0]
    j = [k for k, line in enumerate(L) if line.startswith("!platform_table_end")]
    j = j[0] if j else len(L)
    ann = pd.read_csv(io.StringIO("".join(L[i:j])), sep="\t", low_memory=False, usecols=["ID", "Gene symbol"], dtype=str)
    return ann.dropna()


def load_ad_pair():
    """GSE33000 and GSE44770 on the probes complete in both (probes x arrays), with metadata and headers."""
    a, ma, sa = read_series_matrix(GEO / "GSE33000_series_matrix.txt.gz")
    b, mb, sb = read_series_matrix(GEO / "GSE44770_series_matrix.txt.gz")
    common = a.index.intersection(b.index)
    A, B = a.loc[common], b.loc[common]
    ok = A.notna().all(axis=1) & B.notna().all(axis=1)
    return A[ok], B[ok], ma, mb, sa, sb, int(len(common))


def zc(M):
    M = M - M.mean(0)
    return M / np.sqrt((M ** 2).sum(0))


def paper_text(source_id):
    """Plain text of a paper: PMC full text without the reference list, or the Europe PMC abstract and title."""
    if source_id.startswith("ABS:"):
        d = json.load(open(DL / "papers" / f"{source_id[4:]}.json"))
        hits = d["resultList"]["result"]
        if not hits:
            raise RuntimeError(f"no Europe PMC record for {source_id}")
        r = hits[0]
        t = (r.get("title", "") + " " + r.get("abstractText", ""))
    else:
        x = open(DL / "papers" / f"{source_id}.xml", encoding="utf8", errors="replace").read()
        if "<body" not in x and "<abstract" not in x:
            raise RuntimeError(f"{source_id}: downloaded XML has no article body")
        t = re.sub(r"<ref-list.*?</ref-list>", " ", x, flags=re.S)
        t = re.sub(r"<[^>]+>", " ", t)
    return html.unescape(re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", t)))
