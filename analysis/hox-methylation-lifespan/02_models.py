"""Species means of DNA methylation from GSE223748, regressions of each CpG on maximum lifespan, and enrichment of
HOXL-subclass homeobox CpGs among the TOP CpGs whose methylation rises most with lifespan.

Samples: arrays without an experimental intervention, from eutherian species (or all mammals where stated) that have
maximum lifespan and adult weight in the GEO metadata and a tip in the Upham et al. 2019 tree.
Species means: by default the mean of a species' tissue means (each tissue counts once); "sample-weighted" means
average all arrays of a species. Models per CpG (species means as the outcome):
  OLS          ordinary least squares
  PGLS_lambda  phylogenetic GLS with Pagel's lambda fitted per CpG by maximum likelihood on a grid
  PGLS_BM      phylogenetic GLS under Brownian motion (lambda = 1)
  GLS_trait    GLS with one lambda, fitted to log maximum lifespan, for all CpGs
Predictors: log maximum lifespan ("mls"), plus log adult weight ("mls_mass"), plus the share of each species' tissues
that are each of the 8 most sampled tissues ("mls_mass_tissue8"). Enrichment: Fisher's exact test of HOXL CpGs
(nearest human gene in the HGNC group "HOXL subclass homeoboxes") among the TOP CpGs by lifespan t statistic.
Null: traits simulated on the tree (lambda fitted to log lifespan), used in place of log lifespan with log weight kept.
Outputs: results/models.tsv, results/nulls.tsv, results/species_shares.tsv, results/share_spearman.tsv,
results/analyses.tsv."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import pyarrow.parquet as pq  # noqa: E402
from Bio import Phylo  # noqa: E402
from scipy import linalg, stats  # noqa: E402
from common import DL, NSIM, RES, SEED, TOP, WORK, write_tsv  # noqa: E402

# ---------------------------------------------------------------- samples and traits
m = pd.read_csv(WORK / "sample_metadata.tsv.gz", sep="\t", low_memory=False)
m["mls"] = pd.to_numeric(m["maximumlifespanyears"], errors="coerce").fillna(pd.to_numeric(m["maximum_age"], errors="coerce"))
m["wt"] = pd.to_numeric(m["average_adultweight"], errors="coerce").fillna(pd.to_numeric(m["average_weight"], errors="coerce"))
m["tissue"] = m["Sample_source_name_ch1"].astype(str).str.strip()
ctrl = m["experiment"].isna() | m["intervention"].isin(["WT", "Control", "Normal", "1.Control"])
n_all = len(m)
m = m[ctrl].copy()
n_ctrl = len(m)
# current genus names in the metadata -> the names used in the tree
SYN = {"Aethalodelphis_obliquidens": "Lagenorhynchus_obliquidens", "Alexandromys_fortis": "Microtus_fortis",
       "Alexandromys_maximowiczii": "Microtus_maximowiczii", "Alexandromys_mongolicus": "Microtus_mongolicus",
       "Alexandromys_oeconomus": "Microtus_oeconomus", "Aonyx_cinereus": "Aonyx_cinerea",
       "Clethrionomys_gapperi": "Myodes_gapperi", "Craseomys_rufocanus": "Myodes_rufocanus",
       "Cricetiscus_campbelli": "Phodopus_campbelli", "Equus_asinus": "Equus_africanus",
       "Micaelamys_namaquensis": "Aethomys_namaquensis", "Mops_pumilus": "Chaerephon_pumilus",
       "Nannospalax_ehrenbergi": "Spalax_ehrenbergi", "Neogale_frenata": "Mustela_frenata",
       "Neogale_vison": "Neovison_vison", "Nesogale_talazaci": "Microgale_talazaci",
       "Nothocricetulus_migratorius": "Cricetulus_migratorius", "Orientallactaga_sibirica": "Allactaga_sibirica",
       "Phoca_groenlandica": "Pagophilus_groenlandicus", "Stenocranius_gregalis": "Microtus_gregalis",
       "Xanthonycticebus_pygmaeus": "Nycticebus_pygmaeus"}
m["sp"] = m["Sample_organism_ch1"].astype(str).str.strip().str.split().str[:2].str.join("_").replace(SYN)
tax = pd.read_csv(DL / "taxonomy_mamPhy_5911species.csv").set_index("Species_Name")
m = m[m["sp"].isin(tax.index)].copy()
m["euth"] = ~tax.loc[m["sp"], "higher"].isin(["Marsupialia", "Monotremata"]).values
m["order"] = tax.loc[m["sp"], "ord"].values
spt = m.groupby("sp").agg(mls=("mls", "median"), wt=("wt", "median")).dropna()
spt = spt[(spt["mls"] > 0) & (spt["wt"] > 0)]
m = m[m["sp"].isin(spt.index)].copy()
m["age_n"] = pd.to_numeric(m["age"], errors="coerce")
mat = pd.to_numeric(m["ageatsexualmaturityyears"], errors="coerce").fillna(pd.to_numeric(m["age.sexualmaturity"], errors="coerce"))
m["adult"] = m["age_n"].notna() & (m["age_n"] >= mat)
print("arrays", n_all, "without intervention", n_ctrl, "with traits and a tree tip", len(m), flush=True)

# ---------------------------------------------------------------- tree
tree = Phylo.read(DL / "MamPhy_5911sp_NDexp_MCC.tre", "nexus")


def bm_cov(spp):
    """Brownian-motion covariance among species: the branch length each pair shares, counted from the most recent
    common ancestor of all of them, scaled to max 1."""
    idx = {s: i for i, s in enumerate(spp)}
    n = len(spp)
    C = np.zeros((n, n))
    sel = {}
    for cl in tree.find_clades(order="postorder"):
        if cl.is_terminal():
            p = cl.name.strip("'").split("_")
            key = p[0] + "_" + p[1] if len(p) > 1 else cl.name
            arr = [idx[key]] if key in idx else []
        else:
            arr = []
            for ch in cl.clades:
                arr.extend(sel.pop(id(ch), []))
        if arr:
            if cl.branch_length:
                a = np.array(arr)
                C[np.ix_(a, a)] += cl.branch_length
            sel[id(cl)] = arr
    if not (np.diag(C) > 0).all():
        raise ValueError("species missing from the tree")
    # The tree is rooted on a reptile outgroup, so every species shares the long path from that root to their most
    # recent common ancestor. Removing it roots the covariance at the species' common ancestor, the tree on which
    # Pagel's lambda is defined (the path adds the same constant to every entry and would change what lambda measures).
    C = C - C.min()
    return C / C.diagonal().max()


# ---------------------------------------------------------------- CpG annotation
ann = pd.read_csv(DL / "Homo_sapiens.hg38.HorvathMammalMethylChip40.v1.csv.gz",
                  usecols=["CGid", "SYMBOL"]).drop_duplicates("CGid").set_index("CGid")["SYMBOL"]
hgnc = pd.read_csv(DL / "hgnc_complete_set.txt.gz", sep="\t", usecols=["symbol", "gene_group"], low_memory=False)
HOXL = set(hgnc.loc[hgnc["gene_group"].fillna("").str.contains("HOXL subclass"), "symbol"])
print("HOXL genes", len(HOXL), flush=True)

# ---------------------------------------------------------------- beta values
pf = pq.ParquetFile(WORK / "datBetaNormalized.parquet")
have = set(pf.schema_arrow.names)
m = m[m["basename"].isin(have)].reset_index(drop=True)
tab = pq.read_table(WORK / "datBetaNormalized.parquet", columns=["CGid"] + list(m["basename"]))
cg = np.array(tab.column("CGid").to_pylist())
B = np.column_stack([tab.column(c).to_numpy().astype(np.float32) for c in m["basename"]])
del tab
inHOXL = np.array([ann.get(c, None) in HOXL for c in cg])
POS = {b: i for i, b in enumerate(m["basename"])}
print("beta", B.shape, "HOXL CpGs", int(inHOXL.sum()), flush=True)

LAMS = np.array([0, .05, .1, .15, .2, .25, .3, .35, .4, .45, .5, .55, .6, .65, .7, .75, .8, .85, .9, .95, .97, .99, 1.0])


def species_means(mask, balanced):
    sub = m[mask.values]
    if not balanced:
        sps = sorted(sub["sp"].unique())
        M = np.column_stack([B[:, [POS[b] for b in sub.loc[sub["sp"] == s, "basename"]]].mean(1) for s in sps])
        return sps, M
    st = {}
    for (s, t), d in sub.groupby(["sp", "tissue"]):
        st.setdefault(s, []).append(B[:, [POS[b] for b in d["basename"]]].mean(1))
    sps = sorted(st)
    return sps, np.column_stack([np.mean(st[s], 0) for s in sps])


class GLSPre:
    """Whitened outcomes for each lambda on the grid (Y: species x CpGs)."""

    def __init__(self, Y, C):
        d = np.diag(C)
        self.n = Y.shape[0]
        self.Ls, self.Yw, self.yy, self.logdet = [], [], [], []
        for lam in LAMS:
            L = linalg.cholesky(lam * C + (1 - lam) * np.diag(d), lower=True)
            Yw = linalg.solve_triangular(L, Y, lower=True)
            self.Ls.append(L)
            self.Yw.append(Yw)
            self.yy.append((Yw ** 2).sum(0))
            self.logdet.append(2 * np.log(np.diag(L)).sum())

    def fit(self, X, fixed_lam=None):
        n, k = X.shape
        p = self.Yw[0].shape[1]
        best_ll, best_t, best_lam = np.full(p, -np.inf), np.zeros(p), np.zeros(p)
        rng = range(len(LAMS)) if fixed_lam is None else [int(np.argmin(np.abs(LAMS - fixed_lam)))]
        for i in rng:
            Xw = linalg.solve_triangular(self.Ls[i], X, lower=True)
            XtXi = np.linalg.inv(Xw.T @ Xw)
            XtY = Xw.T @ self.Yw[i]
            beta = XtXi @ XtY
            rss = np.maximum(self.yy[i] - (XtY * beta).sum(0), 1e-300)
            ll = -0.5 * n * np.log(2 * np.pi * rss / n) - 0.5 * n - 0.5 * self.logdet[i]
            t = beta[1] / np.sqrt(rss / (n - k) * XtXi[1, 1])
            upd = ll > best_ll
            best_ll[upd], best_t[upd], best_lam[upd] = ll[upd], t[upd], LAMS[i]
        return best_t, 2 * stats.t.sf(np.abs(best_t), n - k), best_lam


def ols_t(Y, X):
    n, k = X.shape
    XtXi = np.linalg.inv(X.T @ X)
    beta = XtXi @ (X.T @ Y)
    rss = ((Y - X @ beta) ** 2).sum(0)
    t = beta[1] / np.sqrt(rss / (n - k) * XtXi[1, 1])
    return t, 2 * stats.t.sf(np.abs(t), n - k)


def enrich(t):
    top = np.zeros(len(t), bool)
    top[np.argsort(-t)[:TOP]] = True
    a, b = int((top & inHOXL).sum()), int((top & ~inHOXL).sum())
    c, d = int((~top & inHOXL).sum()), int((~top & ~inHOXL).sum())
    OR, p = stats.fisher_exact([[a, b], [c, d]])
    return dict(hoxl_in_top=a, n_hoxl=a + c, n_cpg=a + b + c + d, OR=float(OR), p=float(p),
                p_greater=float(stats.fisher_exact([[a, b], [c, d]], alternative="greater")[1]))


def fit_lam_trait(y, Xc, C):
    best, n = (-np.inf, 1.0), len(y)
    for lam in LAMS:
        L = linalg.cholesky(lam * C + (1 - lam) * np.diag(np.diag(C)), lower=True)
        yw, Xw = linalg.solve_triangular(L, y, lower=True), linalg.solve_triangular(L, Xc, lower=True)
        b = np.linalg.lstsq(Xw, yw, rcond=None)[0]
        rss = ((yw - Xw @ b) ** 2).sum()
        ll = -0.5 * n * np.log(2 * np.pi * rss / n) - 0.5 * n - np.log(np.diag(L)).sum()
        if ll > best[0]:
            best = (ll, lam)
    return best[1]


MODELS_ALL = ("OLS", "PGLS_lambda", "PGLS_BM", "GLS_trait")
model_rows, null_rows, analysis_rows = [], [], []
rng = np.random.default_rng(SEED)


def run(name, mask, balanced=False, euth_only=True, tissue_cov=False, nsim=0, models=MODELS_ALL,
        xsets=("mls", "mls_mass"), drop_order=None, save_shares=False):
    mk = mask & (m["euth"] if euth_only else True)
    if drop_order is not None:
        mk = mk & (m["order"] != drop_order)
    sps, M = species_means(mk, balanced)
    C = bm_cov(sps)
    Y = M.T
    n = len(sps)
    lm, lw = np.log(spt.loc[sps, "mls"].values), np.log(spt.loc[sps, "wt"].values)
    X1, X2 = np.column_stack([np.ones(n), lm]), np.column_stack([np.ones(n), lm, lw])
    Xs = {k: v for k, v in {"mls": X1, "mls_mass": X2}.items() if k in xsets}
    sub = m[mk.values]
    if tissue_cov:
        pres = (pd.crosstab(sub["sp"], sub["tissue"]) > 0).reindex(sps).fillna(False).astype(float)
        share = pres.div(pres.sum(1), axis=0) if balanced else pd.crosstab(sub["sp"], sub["tissue"], normalize="index").reindex(sps).fillna(0)
        top_t = sorted(pres.sum(0).sort_values(ascending=False).index[:8])
        Xs["mls_mass_tissue8"] = np.column_stack([X2, share[top_t].values])
        for t in top_t:
            rho, p = stats.spearmanr(share[t].values, lm)
            null_rows.append(dict(analysis=name, kind="share_spearman", tissue=t, rho=rho, p=p,
                                  n_species_with=int((share[t] > 0).sum())))
        if save_shares:
            out = share[top_t].copy()
            out.columns = [f"share_{c}" for c in out.columns]
            out.insert(0, "n_tissues", pres.sum(1).astype(int).values)
            out.insert(0, "wt_g", spt.loc[sps, "wt"].values)
            out.insert(0, "mls_years", spt.loc[sps, "mls"].values)
            out.insert(0, "order", tax.loc[sps, "ord"].values)
            out.insert(0, "species", sps)
            write_tsv(out.reset_index(drop=True), RES / "species_shares.tsv")
    pre = GLSPre(Y, C)
    lam_tr = {k: fit_lam_trait(lm, X[:, [j for j in range(X.shape[1]) if j != 1]], C) for k, X in Xs.items()}
    for xn, X in Xs.items():
        for mod in models:
            lam_med = (np.nan, np.nan)
            if mod == "OLS":
                t, p = ols_t(Y, X)
            elif mod == "PGLS_lambda":
                t, p, lam = pre.fit(X)
                lam_med = (float(np.median(lam[inHOXL])), float(np.median(lam[~inHOXL])))
            elif mod == "PGLS_BM":
                t, p, _ = pre.fit(X, fixed_lam=1.0)
            else:
                t, p, _ = pre.fit(X, fixed_lam=lam_tr[xn])
            e = enrich(t)
            model_rows.append(dict(analysis=name, n_species=n, predictors=xn, model=mod, **e,
                                   frac_p05=float((p < 0.05).mean()), n_bonferroni=int((p < 0.05 / len(p)).sum()),
                                   trait_lambda=lam_tr[xn], median_lambda_hoxl=lam_med[0], median_lambda_other=lam_med[1]))
    if nsim:
        lam_mls = fit_lam_trait(lm, np.ones((n, 1)), C)
        Lv = linalg.cholesky(lam_mls * C + (1 - lam_mls) * np.diag(np.diag(C)), lower=True)
        for s in range(nsim):
            z = Lv @ rng.standard_normal(n)
            Xn = np.column_stack([np.ones(n), z, lw])
            to, po = ols_t(Y, Xn)
            tg, pg, _ = pre.fit(Xn)
            null_rows.append(dict(analysis=name, kind="tree_null", sim=s, lambda_logmls=lam_mls,
                                  OR_OLS=enrich(to)["OR"], OR_PGLS=enrich(tg)["OR"],
                                  frac_p05_OLS=float((po < 0.05).mean()), frac_p05_PGLS=float((pg < 0.05).mean())))
    analysis_rows.append(dict(analysis=name, n_species=n, n_arrays=int(mk.sum()), balanced=balanced,
                              euth_only=euth_only, drop_order=drop_order or ""))
    print("done", name, n, "species", flush=True)


allm = pd.Series(True, index=m.index)
run("pan", allm, balanced=True, tissue_cov=True, nsim=NSIM, save_shares=True)
run("pan_sample_weighted", allm, balanced=False, tissue_cov=True, models=("OLS", "PGLS_lambda"))
for tis in ("Blood", "Skin", "Liver"):
    tm = m["tissue"] == tis
    run(tis, tm, nsim=NSIM)
    run(f"{tis}_adult", tm & m["adult"], models=("OLS", "PGLS_lambda"), xsets=("mls_mass",))
sk = m[(m["tissue"] == "Skin") & m["euth"]].groupby("order")["sp"].nunique()
for o in sorted(sk[sk >= 5].index):
    run(f"Skin_drop_{o}", m["tissue"] == "Skin", drop_order=o, models=("PGLS_lambda",), xsets=("mls_mass",))
net = m["networktrainingset"].astype(str).str.lower().eq("yes")
run("network_subset", net, balanced=True, tissue_cov=True, models=("OLS", "PGLS_lambda", "GLS_trait"),
    xsets=("mls_mass",))

write_tsv(pd.DataFrame(model_rows), RES / "models.tsv")
nr = pd.DataFrame(null_rows)
write_tsv(nr[nr["kind"] == "tree_null"].drop(columns=["kind", "tissue", "rho", "p", "n_species_with"]), RES / "nulls.tsv")
write_tsv(nr[nr["kind"] == "share_spearman"][["analysis", "tissue", "rho", "p", "n_species_with"]], RES / "share_spearman.tsv")
an = pd.DataFrame(analysis_rows)
an["n_arrays_all"], an["n_arrays_no_intervention"], an["n_hoxl_genes"] = n_all, n_ctrl, len(HOXL)
write_tsv(an, RES / "analyses.tsv")
