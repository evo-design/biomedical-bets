"""Loaders and profile-similarity statistics shared by this bet's scripts.

The same module is used, unchanged, by two bets about poorly studied Golgi and ER genes (tm9sf3-cog,
golt1b-retrograde); each bet folder keeps its own copy so that it runs on its own.

Similarity statistics (all genes are compared with all genes of the same dataset):
  - r(g, h): Pearson correlation of two genes' profiles (pairwise-complete, at least 50 shared queries, for the HAP1
    genetic-interaction matrix, which has missing values).
  - z(g, h): r(g, h) standardised within gene g's row (mean and SD of r(g, .) over all other genes).
  - set score T(g, S): mean z(g, s) over the members s of a gene set S (g itself left out when it is a member).
  - set Zc: T(g, S) as a robust z across all genes of the dataset, (T - median) / (1.4826 x MAD). This column-wise null
    asks how unusual gene g's affinity for S is compared with every other gene's affinity for the same set.
  - pair Zp: mean z(g, s) over a partner list, against 10,000 random partner lists of the same size drawn from g's
    own row (fixed seed).
DepMap profiles are compared in three versions: plain Chronos scores, and two decorrelated versions following the
approach of Wainberg et al. (2021, Nature Genetics): the top four principal components of olfactory-receptor gene
scores (which carry screen artefacts rather than biology; Wainberg et al. took this step from Boyle et al. 2018,
Molecular Systems Biology) are projected out, and cell lines are whitened by
generalised least squares (GLS) so that related lines do not count many times; "M1-g" additionally removes the mean
whitened profile, a component shared by all genes. The whitening uses the symmetric inverse square root of the
line-by-line covariance, which keeps profiles in cell-line coordinates, so that the Pearson correlations that follow
do not depend on how the eigenvectors happen to be oriented.
"""
import re
import sys
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
SLUG = HERE.name
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

DL = DATA / SLUG / "dl"
RES = HERE / "results"
ORCS_RELEASE = "2.0.19"
BILLMANN_PMID = "42049019"      # Billmann et al. 2026, Cell: HAP1 genetic-interaction screens in BioGRID ORCS
N_DRAW = 10000                  # random partner lists for pair Zp
MIN_SHARED = 50                 # minimum shared HAP1 query screens for a correlation


# ----------------------------------------------------------------------------------------------- loaders
def load_depmap():
    """DepMap 24Q4 Chronos gene effects, cell lines x genes, columns renamed to the gene symbol."""
    ge = pd.read_csv(DL / "depmap_24q4" / "CRISPRGeneEffect.csv", index_col=0)
    ge.columns = [c.split(" (")[0] for c in ge.columns]
    if ge.columns.duplicated().any():
        raise ValueError(f"duplicate DepMap symbols: {list(ge.columns[ge.columns.duplicated()])}")
    return ge.sort_index()


def orcs_index():
    f = DL / "orcs" / f"BIOGRID-ORCS-SCREEN_INDEX-{ORCS_RELEASE}.index.tab.txt"
    return pd.read_csv(f, sep="\t", low_memory=False).rename(columns={"#SCREEN_ID": "SCREEN_ID"})


def load_orcs_screen(sid, usecols=None):
    f = DL / "orcs" / f"BIOGRID-ORCS-SCREEN_{sid}-{ORCS_RELEASE}.screen.tab.txt"
    d = pd.read_csv(f, sep="\t", low_memory=False, dtype={"IDENTIFIER_ID": str, "OFFICIAL_SYMBOL": str}, usecols=usecols)
    for c in ("SCORE.1", "SCORE.2", "SCORE.3"):
        if c in d.columns:
            d[c] = pd.to_numeric(d[c].replace("-", np.nan), errors="coerce")
    return d


def billmann_screens():
    """The 222 query-knockout screens of Billmann et al. 2026 (qGI score) from the BioGRID ORCS index."""
    idx = orcs_index()
    b = idx[(idx["SOURCE_ID"].astype(str) == BILLMANN_PMID)
            & idx["SCORE.1_TYPE"].astype(str).str.contains("qGI")].copy()
    b["query"] = b["CONDITION_NAME"].str.extract(r"Mutation: (\S+) \(")[0]
    if b["query"].isna().any() or len(b) != 222:
        raise ValueError(f"unexpected Billmann screen list ({len(b)} screens)")
    return b.sort_values("SCREEN_ID").reset_index(drop=True)


def load_qgi():
    """HAP1 qGI scores, library genes x 222 query screens. Rows keyed by Entrez Gene ID; duplicate rows of one gene
    within a screen are averaged. Returns (matrix with symbol index, table of screens)."""
    scr = billmann_screens()
    parts = []
    for sid, q in zip(scr["SCREEN_ID"], scr["query"]):
        d = load_orcs_screen(sid, usecols=["IDENTIFIER_ID", "OFFICIAL_SYMBOL", "SCORE.1"]).assign(query=q)
        parts.append(d)
    L = pd.concat(parts, ignore_index=True)
    M = L.pivot_table(index="IDENTIFIER_ID", columns="query", values="SCORE.1", aggfunc="mean")
    sym = L.drop_duplicates("IDENTIFIER_ID").set_index("IDENTIFIER_ID")["OFFICIAL_SYMBOL"]
    M.index = [sym[i] for i in M.index]
    if M.index.duplicated().any():
        dup = sorted(set(M.index[M.index.duplicated()]))
        print(f"WARNING: {len(dup)} symbols map to several identifiers; keeping the first: {dup[:10]}")
        M = M[~M.index.duplicated()]
    return M.sort_index(), scr


def load_sanger():
    """Sanger Project Score (Behan et al. 2019) CRISPR-corrected log fold changes, genes x cell lines. Genes with more
    than 5% missing values are dropped; remaining gaps take the gene's mean."""
    with zipfile.ZipFile(DL / "sanger" / "essentiality_matrices.zip") as z:
        with z.open("EssentialityMatrices/01_corrected_logFCs.tsv") as f:
            s = pd.read_csv(f, sep="\t", index_col=0)
    s = s.loc[s.isna().mean(axis=1) <= 0.05]
    s = s.T.fillna(s.T.mean()).T
    return s.sort_index()


def load_k562():
    """Replogle et al. 2022 genome-wide K562 CRISPRi Perturb-seq, pseudobulk z-normalised expression profiles.
    Returns (profiles: perturbation x measured gene, obs table with gene, energy-test p value and knockdown)."""
    import h5py
    with h5py.File(DL / "replogle2022" / "K562_gwps_normalized_bulk_01.h5ad", "r") as f:
        X = f["X"][:]

        def dec(a):
            return np.array([x.decode() if isinstance(x, bytes) else str(x) for x in a])

        def col(name):
            d = f["obs"][name]
            if hasattr(d, "keys"):
                return dec(d["categories"][:])[d["codes"][:]]
            v = d[:]
            return dec(v) if v.dtype.kind in "SO" else v

        idx_name = f["obs"].attrs["_index"]
        obs = pd.DataFrame({"id": col(idx_name), "energy_p": col("energy_test_p_value").astype(float),
                            "fold_expr": col("fold_expr").astype(float)})
    obs["gene"] = obs["id"].str.split("_").str[1]
    return X, obs


def k562_profiles(X, obs, p_max=0.05):
    """Perturbations with a detectable transcriptional phenotype (energy-test p < 0.05), one per gene (lowest p),
    non-targeting controls removed, measured genes with any non-finite value dropped."""
    keepcol = np.isfinite(X).all(axis=0)
    o = obs[(obs["energy_p"] < p_max) & ~obs["gene"].str.contains("non-targeting")]
    o = o.sort_values(["energy_p", "id"]).drop_duplicates("gene").sort_values("gene")
    return X[o.index.values][:, keepcol].astype(np.float64), list(o["gene"]), int((~keepcol).sum())


def load_interactions():
    """OpenCell (Cho et al. 2022) and BioPlex 3.0 (Huttlin et al. 2021) protein interactions as one edge table."""
    oc = pd.read_csv(DL / "opencell" / "opencell-protein-interactions.csv")
    oc = pd.DataFrame({"a": oc["target_gene_name"], "b": oc["interactor_gene_name"], "source": "OpenCell"})
    bp = []
    for f, lab in [("BioPlex_293T_Network_10K_Dec_2019.tsv", "BioPlex 293T"),
                   ("BioPlex_HCT116_Network_5.5K_Dec_2019.tsv", "BioPlex HCT116")]:
        d = pd.read_csv(DL / "bioplex" / f, sep="\t")
        bp.append(pd.DataFrame({"a": d["SymbolA"], "b": d["SymbolB"], "source": lab}))
    return pd.concat([oc] + bp, ignore_index=True)


def partners_of(edges, gene):
    e = edges[(edges["a"] == gene) | (edges["b"] == gene)]
    out = {}
    for src, d in e.groupby("source"):
        out[src] = sorted((set(d["a"]) | set(d["b"])) - {gene})
    return out


# ------------------------------------------------------------------------------------------- DepMap spaces
def depmap_spaces(ge, n_pcs=4):
    """Return (genes, {"plain": X, "M1": X, "M1g": X}, info) with X genes x features."""
    miss = ge.isna().mean(axis=0)
    orcols = [c for c in ge.columns if re.match(r"^OR\d", c) and miss[c] <= 0.20]
    Xor = ge[orcols].fillna(ge[orcols].mean()).to_numpy(np.float64).T          # OR genes x lines
    G = ge.loc[:, miss <= 0.05]
    G = G.fillna(G.mean())
    genes = list(G.columns)
    X = G.to_numpy(np.float64).T                                                # genes x lines
    mu = Xor.mean(axis=0)
    _, s, Vt = np.linalg.svd(Xor - mu, full_matrices=False)
    V = Vt[:n_pcs].T
    X1 = (X - mu) - (X - mu) @ V @ V.T                                           # olfactory-receptor PCs removed
    S = np.cov(X1.T)                                                             # line x line covariance
    ev, U = np.linalg.eigh(S)
    ok = ev > ev.max() * 1e-8
    w = np.zeros_like(ev)
    w[ok] = ev[ok] ** -0.5
    Lw = (U * w) @ U.T                                                           # symmetric inverse square root
    Xw = X1 @ Lw                                                                 # GLS whitening
    u = Lw.sum(axis=0)
    u /= np.linalg.norm(u)
    Xw = Xw - np.outer(Xw @ u, u)                                                # GLS intercept
    Xw /= np.linalg.norm(Xw, axis=1, keepdims=True)
    m = Xw.mean(axis=0)
    m /= np.linalg.norm(m)
    Xg = Xw - np.outer(Xw @ m, m)                                                # shared global component removed
    info = {"n_lines": int(G.shape[0]), "n_genes": len(genes), "n_or_genes": len(orcols),
            "or_pc_var_frac": [float(x) for x in (s[:n_pcs] ** 2 / np.sum(s ** 2))],
            "n_zero_eigen": int((~ok).sum())}
    return genes, {"plain": X, "M1": Xw, "M1g": Xg}, info


# ------------------------------------------------------------------------------------------ similarity
class Dense:
    """Pearson similarity of complete profiles (rows of X)."""

    def __init__(self, X, genes, chunk=2000):
        Xc = X - X.mean(axis=1, keepdims=True)
        Xc /= np.linalg.norm(Xc, axis=1, keepdims=True)
        self.Xc, self.genes = Xc, list(genes)
        self.gi = {g: i for i, g in enumerate(self.genes)}
        self._stats(chunk)

    def rows(self, idx):
        idx = np.asarray(idx)
        R = self.Xc[idx] @ self.Xc.T
        R[np.arange(len(idx)), idx] = np.nan
        return R

    def _stats(self, chunk):
        n = len(self.genes)
        self.mu, self.sd = np.empty(n), np.empty(n)
        for s0 in range(0, n, chunk):
            R = self.rows(np.arange(s0, min(n, s0 + chunk)))
            self.mu[s0:s0 + chunk] = np.nanmean(R, axis=1)
            self.sd[s0:s0 + chunk] = np.nanstd(R, axis=1)


class Pairwise(Dense):
    """Pearson similarity over pairwise-complete observations (rows of A may contain NaN)."""

    def __init__(self, A, genes, min_n=MIN_SHARED, chunk=1000):
        M = np.isfinite(A)
        self.Xz = np.where(M, A, 0.0)
        self.Mf = M.astype(np.float64)
        self.X2 = self.Xz ** 2
        self.min_n, self.genes = min_n, list(genes)
        self.gi = {g: i for i, g in enumerate(self.genes)}
        self._stats(chunk)

    def rows(self, idx):
        idx = np.asarray(idx)
        Mi, Xi = self.Mf[idx], self.Xz[idx]
        n = Mi @ self.Mf.T
        sx = Xi @ self.Mf.T
        sy = Mi @ self.Xz.T
        sxx = (Xi ** 2) @ self.Mf.T
        syy = Mi @ self.X2.T
        sxy = Xi @ self.Xz.T
        num = n * sxy - sx * sy
        den = np.sqrt(np.clip(n * sxx - sx ** 2, 0, None) * np.clip(n * syy - sy ** 2, 0, None))
        with np.errstate(invalid="ignore", divide="ignore"):
            R = num / den
        R[n < self.min_n] = np.nan
        R[np.arange(len(idx)), idx] = np.nan
        return R


def row_z(sim, g):
    """z(g, .) as a Series over all other genes, plus raw r."""
    i = sim.gi[g]
    r = sim.rows([i])[0]
    z = (r - sim.mu[i]) / sim.sd[i]
    return pd.DataFrame({"r": r, "z": z}, index=sim.genes).drop(index=g)


def set_scores(sim, members, min_measured=None):
    """Set score T(g, S) and column-wise robust Zc for every gene g. Returns (table, members measured)."""
    mem = [m for m in members if m in sim.gi]
    if min_measured is None:
        min_measured = min(3, len(mem) - 1)
    idx = [sim.gi[m] for m in mem]
    Zm = (sim.rows(idx).T - sim.mu[:, None]) / sim.sd[:, None]                    # genes x members
    n_used = np.sum(np.isfinite(Zm), axis=1)
    with np.errstate(invalid="ignore"):
        T = np.nanmean(np.where(np.isfinite(Zm), Zm, np.nan), axis=1)
    T[n_used < min_measured] = np.nan
    med = np.nanmedian(T)
    mad = 1.4826 * np.nanmedian(np.abs(T - med))
    Zc = (T - med) / mad
    t = pd.DataFrame({"T": T, "Zc": Zc, "n_used": n_used}, index=sim.genes)
    t["rank"] = t["Zc"].rank(ascending=False, method="min")
    return t, mem


def pair_z(z, partners, seed, n_draw=N_DRAW):
    """Mean z over partners against random partner lists of the same size from the same row."""
    zz = z.dropna()
    p = [x for x in partners if x in zz.index]
    obs = float(zz[p].mean())
    pool = zz.to_numpy()
    rng = np.random.default_rng(seed)
    draws = np.array([pool[rng.choice(len(pool), size=len(p), replace=False)].mean() for _ in range(n_draw)])
    return obs, float((obs - draws.mean()) / draws.std()), p


def ranked(z):
    """Row z sorted from the highest, with 1-based rank."""
    t = z.dropna(subset=["z"]).sort_values(["z"], ascending=False).copy()
    t["rank"] = np.arange(1, len(t) + 1)
    return t
