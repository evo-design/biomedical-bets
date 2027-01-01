"""Shared settings for the mgst2-brain-vessels analysis: paths, genes, and small helpers."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "mgst2-brain-vessels"
IN = DATA / SLUG
AN = REPO / "analysis" / SLUG
RES = AN / "results"
RES.mkdir(parents=True, exist_ok=True)

GENE = "MGST2"
# Genes reported alongside the target: the other leukotriene C4-forming enzymes (LTC4S, MGST3, MGST1), the
# 5-lipoxygenase pathway (ALOX5, ALOX5AP), and vascular markers for scale.
GENES = ["MGST2", "MGST1", "MGST3", "LTC4S", "ALOX5", "ALOX5AP", "CLDN5", "PECAM1", "CDH5", "PDGFRB", "ACTA2", "PTPRC"]


def log(*a):
    print(*a, flush=True)


def write(df, name):
    df.to_csv(RES / name, sep="\t", index=False, float_format="%.6g", lineterminator="\n")
    log(f"wrote results/{name} ({len(df)} rows)")


def one_to_one_orthologs():
    """Human-mouse one-to-one ortholog pairs (upper-case symbols) from the MGI homology report."""
    hom = pd.read_csv(IN / "misc" / "HOM_MouseHumanSequence.rpt", sep="\t", dtype=str)
    pairs = []
    for _, df in hom.groupby("DB Class Key", sort=True):
        h = df.loc[df["Common Organism Name"] == "human", "Symbol"].tolist()
        m = df.loc[df["Common Organism Name"] == "mouse, laboratory", "Symbol"].tolist()
        if len(h) == 1 and len(m) == 1:
            pairs.append((h[0].upper(), m[0].upper()))
    o = pd.DataFrame(pairs, columns=["H", "M"]).drop_duplicates()
    o = o[~o.H.duplicated(keep=False) & ~o.M.duplicated(keep=False)]
    return o.sort_values("H").reset_index(drop=True)


def background(h, m, orth, genes, min_cpm=10.0):
    """Rank genes by log2((human + 1) / (mouse + 1)) among one-to-one orthologs expressed (>= min_cpm) in either species.

    h, m: pd.Series of CPM indexed by upper-case symbol. Returns one row per requested gene with the number and
    fraction of expressed orthologs whose ratio is at least as extreme in the same direction."""
    df = orth[orth.H.isin(h.index) & orth.M.isin(m.index)].copy()
    df["h"] = h.reindex(df.H).values
    df["m"] = m.reindex(df.M).values
    df["l2"] = np.log2((df.h + 1) / (df.m + 1))
    expr = df[(df.h >= min_cpm) | (df.m >= min_cpm)]
    out = []
    for g in genes:
        r = df[df.H == g]
        if not len(r):
            out.append(dict(gene=g, n_expressed=len(expr)))
            continue
        r = r.iloc[0]
        same = (expr.l2 >= r.l2) if r.l2 >= 0 else (expr.l2 <= r.l2)
        out.append(dict(gene=g, human=float(r.h), mouse=float(r.m), log2_ratio=float(r.l2),
                        fold=float((r.h + 1) / (r.m + 1)), n_expressed=len(expr), n_as_extreme=int(same.sum()),
                        frac_as_extreme=float(same.mean()), frac_4fold_either=float((expr.l2.abs() >= 2).mean())))
    return pd.DataFrame(out), expr
