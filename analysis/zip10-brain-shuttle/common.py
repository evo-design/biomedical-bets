"""Shared paths, gene sets and helpers for the zip10-brain-shuttle analysis."""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import REPO, DATA, PUBLIC  # noqa: E402,F401

SLUG = "zip10-brain-shuttle"
OWN = DATA / SLUG               # downloads and intermediates (not in the repository)
DL = OWN / "dl"                 # raw public downloads
INTER = OWN / "intermediate"    # per-sample pseudo-bulks and other large intermediates
RES = HERE / "results"          # small result tables (in the repository)
FIG = HERE / "figures"
for d in (INTER, RES, FIG):
    d.mkdir(parents=True, exist_ok=True)

ZIP10 = "SLC39A10"
TFRC = "TFRC"
# Known receptor-mediated transport (shuttle) receptors used as positive controls.
SHUTTLES = ["TFRC", "INSR", "IGF1R", "SLC3A2", "BSG", "SLC2A1", "ALPL", "LRP1"]
# Pan-endothelial markers used to call endothelial nuclei; none is a shuttle receptor or ZIP10.
EC_MARKERS = ["CLDN5", "FLT1", "PECAM1", "CDH5", "VWF", "EGFL7", "ERG"]
# Nuclei with 2 or more UMI of any of these are not called endothelial (neurons, immune cells, mural cells).
EXCLUDE_MARKERS = ["SNAP25", "RBFOX3", "SYT1", "PTPRC", "PDGFRB"]
MIN_GENES, MIN_UMI = 300, 500   # nucleus QC
# Genes used to call (or exclude) endothelial nuclei are left out of every ranking, since the call inflates or
# deflates them by construction.
RANK_EXCLUDE = set(EC_MARKERS + EXCLUDE_MARKERS)
MIN_EC = 20                     # samples with fewer endothelial nuclei are dropped


def hgnc():
    """HGNC approved protein-coding genes: symbol, Ensembl ID, and a symbol lookup that also accepts unique previous
    symbols and aliases."""
    h = pd.read_csv(PUBLIC / "data" / "hgnc" / "hgnc_complete_set.tsv", sep="\t", dtype=str, low_memory=False)
    h = h[(h["status"] == "Approved") & (h["locus_group"] == "protein-coding gene")].copy()
    h = h[["symbol", "ensembl_gene_id", "prev_symbol", "alias_symbol", "uniprot_ids"]].reset_index(drop=True)
    return h


def symbol_map(h):
    """Map any symbol (approved, then unique previous, then unique alias) to the approved symbol."""
    m = {s: s for s in h["symbol"]}
    for col in ("prev_symbol", "alias_symbol"):
        cand = {}
        for s, other in zip(h["symbol"], h[col].fillna("")):
            for o in other.strip('"').split("|"):
                if o:
                    cand.setdefault(o, set()).add(s)
        for o, ss in cand.items():
            if o not in m and len(ss) == 1:
                m[o] = next(iter(ss))
    return m


def ens_map(h):
    """Ensembl gene ID to approved symbol."""
    x = h.dropna(subset=["ensembl_gene_id"])
    return dict(zip(x["ensembl_gene_id"], x["symbol"]))


def load_universe():
    return pd.read_csv(RES / "surface_universe.tsv", sep="\t")


SURFACE_SETS = {
    "union": "surface protein in SURFY, UniProt or HPA",
    "surfy": "SURFY in silico surfaceome",
    "uniprot": "UniProt cell membrane with an extracellular segment",
    "hpa": "HPA plasma membrane location with a predicted membrane segment",
    "all_pc": "all protein-coding genes",
}


def surface_genes(u, which):
    if which == "all_pc":
        return set(u["symbol"])
    if which == "union":
        return set(u.loc[u["surfy"] | u["uniprot"] | u["hpa"], "symbol"])
    return set(u.loc[u[which], "symbol"])


def rank_desc(s):
    """Rank 1 = highest; ties share the best (minimum) rank."""
    return s.rank(ascending=False, method="min").astype(int)


def auroc(scores, positives):
    """AUROC of positives against all other genes (Mann-Whitney, ties counted half)."""
    s = scores.dropna()
    pos = s.index.isin(list(positives))
    if pos.sum() == 0 or (~pos).sum() == 0:
        return float("nan")
    r = s.rank(method="average")
    n1, n0 = pos.sum(), (~pos).sum()
    return float((r[pos].sum() - n1 * (n1 + 1) / 2) / (n1 * n0))


def perm_p(scores, positives, n=10000, seed=0):
    """One-sided permutation p-value of the AUROC against random gene sets of the same size."""
    s = scores.dropna()
    k = int(s.index.isin(list(positives)).sum())
    obs = auroc(s, positives)
    r = s.rank(method="average").to_numpy()
    rng = np.random.default_rng(seed)
    n0 = len(s) - k
    hits = 0
    for _ in range(n):
        idx = rng.choice(len(s), size=k, replace=False)
        a = (r[idx].sum() - k * (k + 1) / 2) / (k * n0)
        hits += a >= obs
    return (hits + 1) / (n + 1)


# Census donor identity. Allen Institute donor IDs (such as H18.30.002) and BrainSpan IDs (HSB...) name the same
# person in every collection; other donor IDs ("1", "D1", ...) are only unique within a collection.
GLOBAL_DONOR = r"^(?:H\d{2}\.\d{2}\.\d{3}|HSB\d+)$"


def donor_key(pbs):
    d = pbs["donor_id"].astype(str)
    return d.where(d.str.match(GLOBAL_DONOR), pbs["collection_name"].astype(str) + " | " + d)


def donor_units(pbs):
    """Group Census pseudo-bulks into one unit per donor and tissue_general, so that a donor profiled in several datasets
    (for example the brain regions of one atlas) counts once. Returns the unit table and the sparse unit x pseudo-bulk
    membership matrix."""
    key = donor_key(pbs)
    codes, uniq = pd.factorize(key + " || " + pbs["tissue_general"].astype(str), sort=True)
    P = sp.csr_matrix((np.ones(len(pbs)), (codes, np.arange(len(pbs)))), shape=(len(uniq), len(pbs)))
    u = (pbs.assign(donor=key.to_numpy(), unit=codes)
         .groupby("unit", sort=True)
         .agg(donor=("donor", "first"), tissue_general=("tissue_general", "first"), klass=("klass", "first"),
              n_pb=("pb", "size"), n_datasets=("dataset_id", "nunique"), n_cells=("n_cells", "sum"),
              raw_sum=("raw_sum", "sum"),
              collections=("collection_name", lambda x: " ; ".join(sorted(set(x.astype(str))))))
         .reset_index(drop=True))
    return u, P


def pool(P, X, w):
    """Pool per-pseudo-bulk values X (NaN = gene not measured) within units, weighting by w (raw_sum for CP10K, n_cells
    for fractions) and skipping pseudo-bulks that did not measure a gene: sum(X * w) / sum(w)."""
    m = ~np.isnan(X)
    num = P @ np.where(m, X * w[:, None], 0.0)
    den = P @ (m * w[:, None])
    out = np.full(num.shape, np.nan)
    np.divide(num, den, out=out, where=den > 0)
    return out


def write_json(obj, path):
    with open(path, "w") as f:
        json.dump(obj, f, indent=1, sort_keys=True, default=lambda o: o.item() if hasattr(o, "item") else str(o))
        f.write("\n")


def write_tsv(df, path, sort=None):
    if sort is not None:
        df = df.sort_values(sort, kind="mergesort")
    df.to_csv(path, sep="\t", index=False, float_format="%.6g")
