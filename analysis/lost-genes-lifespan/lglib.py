"""Shared helpers: phylogenetic generalized least squares (PGLS) with Pagel's lambda, tree covariance, and the
species-by-gene TOGA status matrix.

vcv for a pruned tree: C[i, j] = root-to-MRCA path length, C[i, i] = root-to-tip length.
pgls_ml fits lambda by maximum likelihood; gls_fit fits a model at a fixed covariance.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import optimize, stats, linalg
from Bio import Phylo

A = Path(__file__).resolve().parent
sys.path.insert(0, str(A.parents[1] / "shared"))
from paths import DATA, PUBLIC  # noqa: E402

SLUG = A.name
DL = DATA / SLUG / "dl"
WORK = DATA / SLUG / "work"
RES = A / "results"
TREE = DL / "upham2019" / "MamPhy_fullPosterior_BDvr_DNAonly_4098sp_topoFree_NDexp_MCC_v2_target.tre"
TAXO = DL / "upham2019" / "taxonomy_mamPhy_5911species_toPublish.csv"
ANAGE = DL / "anage" / "anage_data.txt"
TOGA = DL / "toga_hg38"
ANCESTRAL = DL / "toga_ref" / "Ancestral_placental.txt"
HGNC = PUBLIC / "data" / "hgnc" / "hgnc_complete_set.tsv"

# TOGA classes: intact, partially intact, uncertain loss, lost, missing, partially missing, paralogous projection.
# When a species has several assemblies, the most intact class wins (Kirilenko et al. 2023 precedence). A species is a
# binomial name: TOGA lists some subspecies under their own labels (Canis lupus familiaris and Canis lupus dingo), and
# their assemblies are merged with those of the species.
RANK = {"I": 0, "PI": 1, "UL": 2, "L": 3, "M": 4, "PM": 5, "PG": 6}
INV = {v: k for k, v in RANK.items()}


def load_tree(path=TREE):
    fmt = "nexus" if open(path).read(20).upper().startswith("#NEXUS") else "newick"
    return Phylo.read(str(path), fmt)


def prune_and_vcv(tree, keep):
    """(tips in tree order, Brownian-motion covariance) for the tips in `keep`."""
    keep = set(keep)
    sys.setrecursionlimit(100000)
    root = tree.root
    order = [t.name for t in tree.get_terminals() if t.name in keep]
    idx = {n: i for i, n in enumerate(order)}
    C = np.zeros((len(order), len(order)))

    def rec(clade, d):
        dd = d + (clade.branch_length or 0.0) if clade is not root else 0.0
        if clade.is_terminal():
            if clade.name in idx:
                C[idx[clade.name], idx[clade.name]] = dd
                return [idx[clade.name]]
            return []
        groups = [g for g in (rec(ch, dd) for ch in clade.clades) if g]
        for a in range(len(groups)):
            for b in range(a + 1, len(groups)):
                ia, ib = np.array(groups[a]), np.array(groups[b])
                C[np.ix_(ia, ib)] = dd
                C[np.ix_(ib, ia)] = dd
        return [i for g in groups for i in g]

    rec(root, 0.0)
    missing = keep - set(order)
    if missing:
        raise ValueError(f"{len(missing)} requested tips not in tree, e.g. {sorted(missing)[:5]}")
    return order, C


def lambda_transform(C, lam):
    D = np.diag(np.diag(C))
    return lam * (C - D) + D


def _gls(y, X, V):
    L = linalg.cholesky(V, lower=True)
    Xw = linalg.solve_triangular(L, X, lower=True)
    yw = linalg.solve_triangular(L, y, lower=True)
    beta, *_ = np.linalg.lstsq(Xw, yw, rcond=None)
    r = yw - Xw @ beta
    logdet = 2 * np.sum(np.log(np.diag(L)))
    return beta, r, Xw, logdet


def loglik_lambda(lam, y, X, C):
    n = len(y)
    beta, r, Xw, logdet = _gls(y, X, lambda_transform(C, lam))
    s2 = (r @ r) / n
    return -0.5 * (n * np.log(2 * np.pi * s2) + logdet + n)


def pgls_ml(y, X, C, lam_bounds=(1e-6, 1.0)):
    """Maximum-likelihood Pagel's lambda; GLS coefficients, SEs (sigma2 with n - p df), t and P."""
    y = np.asarray(y, float)
    X = np.asarray(X, float)
    n, p = X.shape
    res = optimize.minimize_scalar(lambda l: -loglik_lambda(l, y, X, C), bounds=lam_bounds, method="bounded")
    lam = res.x
    beta, r, Xw, logdet = _gls(y, X, lambda_transform(C, lam))
    s2 = (r @ r) / (n - p)
    se = np.sqrt(np.diag(s2 * np.linalg.inv(Xw.T @ Xw)))
    t = beta / se
    return dict(lam=lam, beta=beta, se=se, t=t, p=2 * stats.t.sf(np.abs(t), n - p), s2=s2, n=n, loglik=-res.fun,
                ll_lam0=loglik_lambda(lam_bounds[0], y, X, C), ll_lam1=loglik_lambda(1.0, y, X, C))


def gls_fit(y, X, V):
    """GLS at a fixed covariance V; returns beta, se, t, P of every column (df = n - p)."""
    beta, r, Xw, _ = _gls(np.asarray(y, float), np.asarray(X, float), V)
    n, p = X.shape
    s2 = (r @ r) / (n - p)
    se = np.sqrt(np.diag(s2 * np.linalg.pinv(Xw.T @ Xw)))
    t = beta / se
    return dict(beta=beta, se=se, t=t, p=2 * stats.t.sf(np.abs(t), n - p), n=n, df=n - p)


def assemblies():
    a = pd.read_csv(WORK / "toga" / "assemblies.tsv", sep="\t")
    a["species"] = a["Species"]
    fill = a.species.isna()
    a.loc[fill, "species"] = a.loc[fill, "species_dir"].str.split("__").str[0].str.replace("_", " ")
    if a.species.isna().any():
        raise RuntimeError("assemblies without species")
    return a


def binomial(label):
    """Genus and species epithet of a TOGA species label, so that subspecies labels count as their species; labels
    such as 'Microcebus sp. 3 GT-2019' are kept whole."""
    w = label.split()
    return label if len(w) > 1 and w[1] == "sp." else " ".join(w[:2])


def status_matrix():
    """Genes x species matrix of merged TOGA classes (NaN = no projection), and the assembly table.

    Classes are merged over every assembly of a binomial species, subspecies labels included (most intact class wins).
    Columns keep TOGA's species labels; labels of one binomial species carry the same merged classes."""
    asm = assemblies()
    S = pd.read_parquet(WORK / "toga" / "gene_status_long.parquet")
    S = S.merge(asm[["assembly", "species"]], on="assembly", how="left")
    if S.species.isna().any():
        raise RuntimeError("status rows with unknown assembly")
    unk = set(S.status.unique()) - set(RANK)
    if unk:
        raise RuntimeError(f"unknown TOGA classes {unk}")
    S["r"] = S.status.map(RANK).astype("int8")
    S["binom"] = S.species.map({s: binomial(s) for s in S.species.unique()})
    M = S.groupby(["binom", "ensg"]).r.min().reset_index()
    M["status"] = M.r.map(INV)
    Wb = M.pivot(index="ensg", columns="binom", values="status")
    labels = sorted(asm.species.unique())
    W = Wb.reindex(columns=[binomial(s) for s in labels])
    W.columns = pd.Index(labels, name="species")
    return W, asm


def symbols():
    hg = pd.read_csv(HGNC, sep="\t", dtype=str, usecols=["symbol", "ensembl_gene_id"])
    hg = hg.dropna(subset=["ensembl_gene_id"])
    return dict(zip(hg.ensembl_gene_id, hg.symbol))
