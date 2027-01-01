"""Lifespan-correlated gene counts per tissue under the published rule, their tree-simulated null, species-level
counts, and phylogenetic regression.

For each tissue: Salmon gene counts are normalized by median-of-ratios size factors (genes counted in every sample);
genes not annotated in a species are treated as missing for that species. Spearman rho between each gene and maximum
lifespan is computed over samples (each sample carries its species' lifespan, as in the published analysis), with
p values from the t approximation and BH adjustment; a gene counts when |rho| > RHO and q < Q. The same rule is applied
to species means. Null: NSIM traits simulated on the Upham et al. 2019 tree under Pagel's lambda fitted to log
maximum lifespan, given to each sample by species, and counted with the same rule. PGLS: species means of log
expression regressed on log lifespan (and log adult weight) with lambda fitted per gene.
Brain and heart are analyzed with GSE190756 samples; kidney, liver, lung, and skin also include the blind mole rat
samples of GSE181413, as the published analysis did. Outputs: results/counts.tsv, results/null_counts.tsv,
results/traits.tsv."""
import gzip
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from Bio import Phylo  # noqa: E402
from scipy import linalg, stats  # noqa: E402
from common import BMR_TISSUES, DL, NSIM, Q, RES, RHO, SEED, TISSUES, WORK, write_tsv  # noqa: E402

S0 = pd.read_csv(RES / "samples.tsv", sep="\t")
# organism names in GEO -> species used for traits and the tree (genome used: R. norvegicus mRatBN7.2; Ellobius as in Lu Table S1)
S0["sp"] = S0["organism"].replace({"Bramus lutescens": "Ellobius lutescens", "Rattus rattus": "Rattus norvegicus"})

# ---------------------------------------------------------------- traits
anage = pd.read_csv(DL / "anage_data.txt", sep="\t", encoding="latin1")
an = anage.assign(bin=anage["Genus"] + " " + anage["Species"]).set_index("bin")
ALIAS = {"Fukomys damarensis": "Cryptomys damarensis", "Ellobius lutescens": "Ellobius talpinus",
         "Acomys russatus": "Acomys cahirinus"}
# three species absent from AnAge take maximum lifespan (years) and adult weight (g) from the sample metadata of the
# Mammalian Methylation Consortium (GEO GSE223748), which repeats each species' values on every sample
def mmc_traits(path, species):
    org, chars = None, []
    with gzip.open(path, "rt", errors="replace") as f:
        for line in f:
            if line.startswith("!Sample_organism_ch1"):
                org = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                chars.append([x.strip('"') for x in line.rstrip("\n").split("\t")[1:]])
    if org is None:
        raise RuntimeError(f"{path}: no organism row")
    out = {}
    for sp in species:
        idx = [i for i, o in enumerate(org) if o == sp]
        vals = {"maximumlifespanyears": set(), "average_adultweight": set()}
        for row in chars:
            for i in idx:
                k, _, v = row[i].partition(":")
                if k.strip() in vals and v.strip():
                    vals[k.strip()].add(float(v))
        if not idx or any(len(v) != 1 for v in vals.values()):
            raise RuntimeError(f"GSE223748: {sp} has {len(idx)} samples and trait values {vals}")
        out[sp] = (vals["maximumlifespanyears"].pop(), vals["average_adultweight"].pop())
    return out


MMC = mmc_traits(DL / "GSE223748_series_matrix.txt.gz", ["Neotoma cinerea", "Ondatra zibethicus", "Cricetulus barabensis"])
print("GSE223748 traits:", MMC)
trows = []
for sp in sorted(S0["sp"].unique()):
    mls = wt = np.nan
    src = []
    for nm in (sp, ALIAS.get(sp)):
        if nm and nm in an.index:
            r = an.loc[nm]
            if np.isnan(mls) and not pd.isna(r["Maximum longevity (yrs)"]):
                mls = float(r["Maximum longevity (yrs)"])
                src.append(f"lifespan AnAge {nm}")
            if np.isnan(wt) and not pd.isna(r["Adult weight (g)"]):
                wt = float(r["Adult weight (g)"])
                src.append(f"weight AnAge {nm}")
    if sp in MMC:
        if np.isnan(mls):
            mls = MMC[sp][0]
            src.append("lifespan GSE223748 metadata")
        if np.isnan(wt):
            wt = MMC[sp][1]
            src.append("weight GSE223748 metadata")
    trows.append(dict(species=sp, mls_years=mls, weight_g=wt, source="; ".join(src)))
T = pd.DataFrame(trows).set_index("species")
write_tsv(T.reset_index(), RES / "traits.tsv")

# ---------------------------------------------------------------- tree
tree = Phylo.read(DL / "MamPhy_5911sp_NDexp_MCC.tre", "nexus")


def bm_cov(spp):
    idx = {s.replace(" ", "_"): i for i, s in enumerate(spp)}
    n = len(spp)
    C = np.zeros((n, n))
    sel = {}
    for cl in tree.find_clades(order="postorder"):
        if cl.is_terminal():
            p = cl.name.split("_")
            key = "_".join(p[:2]) if len(p) > 1 else cl.name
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
        raise ValueError([s for s, i in idx.items() if C[i, i] == 0])
    return C / C.diagonal().max()


LAMS = np.array([0, .05, .1, .15, .2, .25, .3, .35, .4, .45, .5, .55, .6, .65, .7, .75, .8, .85, .9, .95, .97, .99, 1.0])


def fit_lambda_trait(y, C):
    n, best = len(y), (-np.inf, 0)
    for lam in LAMS:
        L = linalg.cholesky(lam * C + (1 - lam) * np.diag(np.diag(C)), lower=True)
        yw, xw = linalg.solve_triangular(L, y, lower=True), linalg.solve_triangular(L, np.ones(n), lower=True)
        b = xw @ yw / (xw @ xw)
        rss = ((yw - b * xw) ** 2).sum()
        ll = -0.5 * n * np.log(2 * np.pi * rss / n) - 0.5 * n - np.log(np.diag(L)).sum()
        if ll > best[0]:
            best = (ll, lam)
    return best[1]


def pgls_t(Y, X, C):
    n, k = X.shape
    bl, bt = np.full(Y.shape[1], -np.inf), np.zeros(Y.shape[1])
    for lam in LAMS:
        L = linalg.cholesky(lam * C + (1 - lam) * np.diag(np.diag(C)), lower=True)
        Xw, Yw = linalg.solve_triangular(L, X, lower=True), linalg.solve_triangular(L, Y, lower=True)
        XtXi = np.linalg.inv(Xw.T @ Xw)
        XtY = Xw.T @ Yw
        beta = XtXi @ XtY
        rss = np.maximum((Yw ** 2).sum(0) - (XtY * beta).sum(0), 1e-300)
        ll = -0.5 * n * np.log(2 * np.pi * rss / n) - 0.5 * n - np.log(np.diag(L)).sum()
        t = beta[1] / np.sqrt(rss / (n - k) * XtXi[1, 1])
        u = ll > bl
        bl[u], bt[u] = ll[u], t[u]
    return bt, 2 * stats.t.sf(np.abs(bt), n - k)


def prep_groups(E, groups):
    out = []
    for gi, sm in groups:
        if sm.sum() < 5:
            continue
        rx = stats.rankdata(E[np.ix_(sm, gi)], axis=0)
        rx = rx - rx.mean(0)
        out.append((gi, sm, rx, (rx ** 2).sum(0)))
    return out


def spearman_groups(pg, y, ngenes):
    rho, nn = np.full(ngenes, np.nan), np.zeros(ngenes, int)
    for gi, sm, rx, ssx in pg:
        ry = stats.rankdata(y[sm])
        ry = ry - ry.mean()
        with np.errstate(invalid="ignore", divide="ignore"):
            rho[gi] = (ry @ rx) / np.sqrt(ssx * (ry ** 2).sum())
        nn[gi] = sm.sum()
    return rho, nn


def rule(rho, nn):
    ok = ~np.isnan(rho) & (nn >= 5)
    r, n = np.clip(rho[ok], -0.999999, 0.999999), nn[ok]
    p = 2 * stats.t.sf(np.abs(r * np.sqrt((n - 2) / (1 - r ** 2))), n - 2)
    q = stats.false_discovery_control(p)
    return int(((np.abs(r) > RHO) & (q < Q)).sum()), int(((r > RHO) & (q < Q)).sum()), int(((r < -RHO) & (q < Q)).sum()), float((p < 0.05).mean())


def read_counts(S):
    cnt = {}
    for g, f in zip(S["gsm"], S["file"]):
        if f.startswith("gse181413/"):
            df = pd.read_csv(WORK / f, sep="\t")
            df["gene"] = df["Name"].astype(str).str.split("==").str[-1]
            cnt[g] = df.groupby("gene")["NumReads"].sum()
        else:
            df = pd.read_csv(WORK / f, sep="\t", header=None, names=["gene", "c"])
            cnt[g] = df.groupby("gene")["c"].sum()
    Cm = pd.DataFrame(cnt)
    sp = S.set_index("gsm").loc[Cm.columns, "sp"].values
    pres = Cm.notna().T.groupby(sp).any().T
    return Cm[pres.sum(1) >= 10]          # genes annotated in at least 10 species


lux = pd.ExcelFile(DL / "lu2022_mmc3.xlsx")
LU = {}
for s in TISSUES:
    d = lux.parse(s)
    d.columns = ["gene", "rho", "q"]
    LU[s] = d.dropna().set_index("gene")

count_rows, null_rows = [], []
for with_bmr, tissues in ((False, [t for t in TISSUES if t not in BMR_TISSUES]), (True, BMR_TISSUES)):
    S = S0 if with_bmr else S0[S0["source"] == "GSE190756"]
    Cm = read_counts(S)
    print("count matrix", Cm.shape, "with blind mole rat" if with_bmr else "", flush=True)
    rng = np.random.default_rng(SEED)
    for tis in tissues:
        st = S[(S["tissue"] == tis) & S["sp"].isin(T.dropna(subset=["mls_years"]).index)].reset_index(drop=True)
        X = Cm[st["gsm"]].values.T.astype(float)
        spp = sorted(st["sp"].unique())
        ns = len(spp)
        sp_idx = st["sp"].map({s: i for i, s in enumerate(spp)}).values
        present = ~np.isnan(X)
        sp_present = np.array([present[sp_idx == i].all(0) for i in range(ns)])
        gmask = (sp_present.sum(0) >= min(10, ns)) & (np.nansum(X, 0) > 0)
        X, genes, present = X[:, gmask], Cm.index.values[gmask], present[:, gmask]
        Xz = np.where(np.isnan(X), 0.0, X)
        allp = present.all(0) & (Xz > 0).all(0)
        lg = np.log(Xz[:, allp])
        sf = np.exp(np.median(lg - lg.mean(0), axis=1))
        mor = np.log2(Xz / sf[:, None] + 1)
        E = np.where(present, mor, np.nan)
        mls_s = st["sp"].map(T["mls_years"]).values.astype(float)
        pat = {}
        for j in range(present.shape[1]):
            pat.setdefault(present[:, j].tobytes(), []).append(j)
        pg = prep_groups(E, [(np.array(v), np.frombuffer(k, dtype=bool).copy()) for k, v in pat.items()])
        rho, nn = spearman_groups(pg, mls_s, len(genes))
        h = rule(rho, nn)
        lu = LU[tis]
        common = [g for g in genes if g in lu.index]
        gi = pd.Series(np.arange(len(genes)), index=genes)[common].values
        okc = ~np.isnan(rho[gi])
        r_lu = float(np.corrcoef(rho[gi][okc], lu.loc[common, "rho"].values[okc])[0, 1])
        # species level
        E_sp = np.array([np.nanmean(E[sp_idx == i], 0) for i in range(ns)])
        full = ~np.isnan(E_sp).any(0) & (E_sp.std(0) > 0)
        Esp = E_sp[:, full]
        mls_sp, wt_sp = T.loc[spp, "mls_years"].values.astype(float), T.loc[spp, "weight_g"].values.astype(float)
        rxsp = stats.rankdata(Esp, axis=0)
        rxsp = rxsp - rxsp.mean(0)
        ssxsp = (rxsp ** 2).sum(0)
        ry = stats.rankdata(mls_sp)
        ry = ry - ry.mean()
        rho_sp = (ry @ rxsp) / np.sqrt(ssxsp * (ry ** 2).sum())
        nsp = np.full(Esp.shape[1], ns)
        hs = rule(rho_sp, nsp)
        C = bm_cov(spp)
        lam = fit_lambda_trait(np.log(mls_sp), C)
        _, p1 = pgls_t(Esp, np.column_stack([np.ones(ns), np.log(mls_sp)]), C)
        q1 = stats.false_discovery_control(p1)
        q2n = np.nan
        if not np.isnan(wt_sp).any():
            _, p2 = pgls_t(Esp, np.column_stack([np.ones(ns), np.log(mls_sp), np.log(wt_sp)]), C)
            q2n = int((stats.false_discovery_control(p2) < 0.10).sum())
        # null
        Lv = linalg.cholesky(lam * C + (1 - lam) * np.diag(np.diag(C)), lower=True)
        Lbm = linalg.cholesky(C, lower=True)
        for s in range(NSIM):
            z = Lv @ rng.standard_normal(ns)
            r0, n0 = spearman_groups(pg, z[sp_idx], len(genes))
            h0 = rule(r0, n0)
            ry0 = stats.rankdata(z)
            ry0 = ry0 - ry0.mean()
            hs0 = rule((ry0 @ rxsp) / np.sqrt(ssxsp * (ry0 ** 2).sum()), nsp)
            bm = np.nan
            if s < 100:
                zb = Lbm @ rng.standard_normal(ns)
                bm = rule(*spearman_groups(pg, zb[sp_idx], len(genes)))[0]
            null_rows.append(dict(tissue=tis, sim=s, sample_hits=h0[0], sample_frac_p05=h0[3],
                                  species_hits=hs0[0], species_frac_p05=hs0[3], sample_hits_bm=bm))
        count_rows.append(dict(tissue=tis, with_blind_mole_rat=with_bmr, n_samples=len(st), n_species=ns,
                               n_genes=len(genes), median_n_per_gene=float(np.median(nn[nn > 0])),
                               hits=h[0], pos=h[1], neg=h[2], frac_p05=h[3], rho_vs_lu=r_lu, n_genes_vs_lu=int(okc.sum()),
                               lu_hits=int(((lu["rho"].abs() > RHO) & (lu["q"] < Q)).sum()),
                               lu_pos=int(((lu["rho"] > RHO) & (lu["q"] < Q)).sum()),
                               lu_neg=int(((lu["rho"] < -RHO) & (lu["q"] < Q)).sum()),
                               species_genes=int(full.sum()), species_hits=hs[0], lambda_logmls=lam,
                               pgls_mls_q10=int((q1 < 0.10).sum()), pgls_mls_mass_q10=q2n))
        print(tis, count_rows[-1], flush=True)

write_tsv(pd.DataFrame(count_rows).sort_values("tissue"), RES / "counts.tsv")
write_tsv(pd.DataFrame(null_rows).sort_values(["tissue", "sim"]), RES / "null_counts.tsv")
