"""Shared paths, loaders, and helpers for analysis/btbd9-arhgap21.

Three panels of gene co-variation are built here:
  HAP1       genetic-interaction profiles of Billmann et al. 2026 (Data S8): each library gene's corrected qGI scores
             across query screens, repeated screens of a query averaged, missing values set to 0.
  discovery  DepMap 24Q4 CRISPR gene effects in 700 cancer cell lines (one line per patient), rank-transformed and
             residualized on lineage and eleven technical and biological covariates.
  holdout    the same in 347 further lines from other patients, split off by lineage with a fixed seed.
Correlations are Pearson correlations of the scaled columns (dot products of centered, unit-norm vectors).
"""
import sys
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, PUBLIC, REPO  # noqa: E402

SLUG = "btbd9-arhgap21"
A = REPO / "analysis" / SLUG
DL = DATA / SLUG / "dl"
TAB = DATA / SLUG / "tables"
RES = A / "results"
FIG = A / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG
DEP = PUBLIC / "data" / "depmap_24q4"

S8_ZIP = DL / "billmann" / "1-s2.0-S0092867426003454-mmc9.zip"
S8_MEMBER = "File S8_HAP1 GI matrix_Clustered_Final/File S8_HAP1 GI matrix_Clustered.txt"
BASE = ["Avana", "KY", "Humagne", "eff", "growth", "med", "sd", "cycle", "EMT", "rnamed", "rnasd"]
SEED = 9013            # seed of the patient-level discovery / held-out split
HOLDOUT_FRAC = 0.33    # share of each lineage's patients held out
MIN_PATIENTS = 9       # lineages with fewer patients are dropped
MIN_COVERAGE = 0.98    # a gene must be measured in more than 98% of discovery lines


def write_tsv(df, name, float_format="%.6g"):
    RES.mkdir(parents=True, exist_ok=True)
    df.to_csv(RES / name, sep="\t", index=False, float_format=float_format)


def read_tsv(name):
    return pd.read_csv(RES / name, sep="\t")


def scale(y, C=None):
    """Residualize the columns of y on C (if given), center them, and scale them to unit norm."""
    v = np.asarray(y, dtype=float).copy()
    if C is not None:
        v -= C @ (np.linalg.pinv(C) @ v)
    v -= v.mean(0)
    return v / np.maximum(1e-9, np.linalg.norm(v, axis=0))


def controls(m):
    """Lineage indicators plus percentile ranks of the eleven covariates (missing values set to the median rank)."""
    return np.column_stack([pd.get_dummies(m.OncotreeLineage, dtype=float).to_numpy(),
                            m[BASE].rank(pct=True).fillna(0.5).to_numpy()])


def hgnc():
    """Protein-coding HGNC genes with their chromosome, and a map from unambiguous previous symbols to current ones."""
    h = pd.read_csv(DL / "hgnc" / "hgnc_complete_set.txt.gz", sep="\t", dtype=str, low_memory=False)
    h = h[h.locus_group == "protein-coding gene"].copy()
    h["chr"] = h.location.str.extract(r"^([0-9XY]+)")[0]
    cur = set(h.symbol)
    al = h[["symbol", "prev_symbol"]].dropna()
    al = al.assign(prev=al.prev_symbol.str.split("|")).explode("prev")
    al = al[~al.prev.isin(cur)].drop_duplicates("prev", keep=False)
    return h.set_index("symbol"), dict(zip(al.prev, al.symbol))


def read_s8():
    """Billmann et al. Data S8 (library genes x query screens), with old symbols mapped to current HGNC symbols."""
    _, alias = hgnc()
    with zipfile.ZipFile(S8_ZIP) as z, z.open(S8_MEMBER) as f:
        g = pd.read_csv(f, sep="\t", index_col=0)
    g.index = [alias.get(s, s) for s in g.index.astype(str)]
    return g[~g.index.duplicated(keep=False)]


def hap1_profiles(g, genes):
    """Query-averaged HAP1 profiles (queries x genes), missing values set to 0."""
    u = g.loc[genes].T
    u = u.groupby(u.index.str.split("_").str[0]).mean()
    return u.fillna(0)


def depmap_symbols(cols, h):
    """Map DepMap 'SYMBOL (Entrez)' columns to HGNC protein-coding symbols through the Entrez ID (unique matches only)."""
    ent = pd.Series(cols, index=cols).str.extract(r"\((\d+)\)$")[0]
    hh = h.reset_index().dropna(subset=["entrez_id", "chr"])
    hh = hh[~hh.entrez_id.duplicated(keep=False)].set_index("entrez_id").symbol
    sym = ent.map(hh)
    sym = sym[sym.notna()]
    sym = sym[~sym.duplicated(keep=False)]
    return sym  # index: DepMap column, value: HGNC symbol


def load_tables():
    """Cached outputs of 01_prepare.py: panel (lines with covariates and group), gene effects, HAP1 profiles, genes."""
    m = pd.read_pickle(TAB / "panel.pkl")
    x = pd.read_pickle(TAB / "effects.pkl")
    u = pd.read_pickle(TAB / "hap1.pkl")
    genes = pd.Index(pd.read_pickle(TAB / "genes.pkl"))
    return m, x, u, genes


def panels(m, x, u, k):
    """Scaled matrices (rows x genes k) for HAP1, discovery, and held-out lines."""
    out = {"HAP1": scale(u[k])}
    for grp in ("discovery", "holdout"):
        w = m[m.group == grp]
        out[grp] = scale(x.loc[w.index, k].rank(pct=True).fillna(0.5), controls(w))
    return out


def joint(mat, k, chrom, a, b, extra_drop=()):
    """Correlations of every gene with a and b, the joint score (the smaller of the two), and its rank.

    Genes on the chromosomes of a or b are excluded (this also removes a and b themselves)."""
    i, j = k.get_indexer([a, b])
    co = pd.DataFrame((mat[:, [i, j]].T @ mat).T, index=k, columns=["r_a", "r_b"])
    co = co[~chrom.reindex(k).isin([chrom[a], chrom[b]]).to_numpy()]
    co = co.drop(index=[g for g in extra_drop if g in co.index])
    co["score"] = co.min(axis=1)
    co["rank"] = co.score.rank(ascending=False, method="min").astype(int)
    return co.sort_values(["rank", "r_a"], ascending=[True, False])


def partner_rank(mat, k, chrom, a, b):
    """r(a, b) and the rank of b among a's partners on other chromosomes (1 = strongest positive)."""
    i = k.get_loc(a)
    r = pd.Series(mat[:, i] @ mat, index=k)
    r = r[(chrom.reindex(k) != chrom[a]).to_numpy()]
    return float(r[b]), int((r > r[b]).sum() + 1), int(len(r))


def tdist_p(r, df):
    from scipy import stats
    t = r * np.sqrt(df / (1 - r * r))
    return float(2 * stats.t.sf(abs(t), df))


def rnai(h):
    """DEMETER2 combined RNAi dependency scores (cell lines x genes), genes mapped to HGNC symbols via Entrez IDs."""
    t = pd.read_csv(DL / "demeter2" / "D2_combined_gene_dep_scores.csv", index_col=0)
    sym = depmap_symbols(t.index, h)
    t = t.loc[sym.index].set_axis(sym.values, axis=0)
    return t.T


def depmap_genes(m, x):
    """DepMap universe without the HAP1 requirement: protein-coding genes measured in more than 98% of discovery lines."""
    d = m.index[m.group == "discovery"]
    return pd.Index(sorted(x.columns[x.loc[d].notna().mean().to_numpy() > MIN_COVERAGE]))
