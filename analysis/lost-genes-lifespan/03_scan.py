#!/usr/bin/env python3
"""Step 03: genome-wide scan of TOGA gene loss against mass-adjusted maximum lifespan, with a simulated-trait null.

Model per gene (PGLS, Pagel's lambda fixed at the base-model estimate, Upham et al. 2019 time tree):
    log10 maximum lifespan ~ log10 adult mass + log10 contig N50 + genome-wide fraction of lost genes + lost (0/1)
over species where the gene is called intact (I, PI: 0) or lost (L: 1). A gene is tested if at least 50 species are
called, at least 3 are lost and 3 intact, and the losses fall in at least 2 orders. The null: 1,000 traits simulated
by Brownian motion (with lambda) on the same tree from the base model, run through the same scan; empirical q per
direction = (mean number of null tests in that direction with P <= p) / (observed genes in that direction with
P <= p), made monotone.

usage: 03_scan.py NSIM NPROC [PARTS]
PARTS (comma-separated, default all): primary, u1, variants, ul, power, controls, marine
"""
import json
import multiprocessing as mp
import os
import sys
import time

import numpy as np
import pandas as pd
from scipy import linalg, stats

import lglib as L

NSIM, NPROC = int(sys.argv[1]), int(sys.argv[2])
SPIKE_GENES, SPIKE_TRAITS = 300, 20   # spike-in power test: random tested genes, simulated traits per gene
GZ = {"method": "gzip", "mtime": 0}   # no timestamp in the gzip header, so reruns give identical bytes
ALL = ["primary", "u1", "variants", "ul", "power", "controls", "marine"]
PARTS = sys.argv[3].split(",") if len(sys.argv) > 3 else ALL
L.RES.mkdir(parents=True, exist_ok=True)
L.WORK.mkdir(parents=True, exist_ok=True)
LOGTMP = L.RES / "scan_log.txt.part"   # renamed to scan_log.txt at the end
log = open(LOGTMP, "w")
summary = {"n_sims": NSIM}


def P(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    log.write(s + "\n")
    log.flush()


# ---------------------------------------------------------------- data
W, asm = L.status_matrix()
P("status matrix genes x species", W.shape)
summary["n_toga_genes"] = int(W.shape[0])
summary["n_toga_assemblies"] = int(len(asm))
fracL = (W == "L").sum(axis=0) / W.notna().sum(axis=0)
spt = pd.read_csv(L.WORK / "species_table_raw.tsv", sep="\t")
t = spt[spt.mls.notna() & spt.mass.notna() & spt.upham_tip.notna()].copy()
t = t.sort_values("best_contigN50", ascending=False, kind="mergesort").drop_duplicates("anage_name").drop_duplicates("upham_tip")
t = t[t.Species.isin(W.columns)]
tree = L.load_tree()
tips = set(x.name for x in tree.get_terminals())
miss = t[~t.upham_tip.isin(tips)]
P("trait species", len(t), "not in the DNA-only tree (dropped):", len(miss), miss.Species.tolist())
t = t[t.upham_tip.isin(tips)]
order, C = L.prune_and_vcv(tree, t.upham_tip.tolist())
t = t.set_index("upham_tip").loc[order].reset_index()
C = C / C.diagonal().max()
n = len(t)
y = np.log10(t.mls.values)
lm = np.log10(t.mass.values)
X_mass = np.column_stack([np.ones(n), lm])
base0 = L.pgls_ml(y, X_mass, C)
P(f"BASE log10MLS ~ log10mass: n={n} lambda={base0['lam']:.4f} slope={base0['beta'][1]:.4f} se={base0['se'][1]:.4f}")
t["resid"] = y - X_mass @ base0["beta"]
t["fracL"] = t.Species.map(fracL).values
t["log10N50"] = np.log10(t.best_contigN50.values.astype(float))
orders_arr = t.order.values
summary.update(n_species=n, lambda_mass=base0["lam"], slope_mass=base0["beta"][1],
               orders={k: int(v) for k, v in t.order.value_counts().sort_index().items()})
Cl0 = L.lambda_transform(C, base0["lam"])
for cov in ["log10N50", "fracL"]:
    r = L.gls_fit(y, np.column_stack([X_mass, t[cov].values]), Cl0)
    rho = stats.spearmanr(t[cov], t.resid)
    P(f"COVARIATE {cov}: beta={r['beta'][2]:.4g} t={r['t'][2]:.3f} P={r['p'][2]:.3g}; Spearman with residual rho={rho.correlation:.3f} P={rho.pvalue:.3g}")
    summary[f"cov_{cov}"] = dict(beta=r["beta"][2], t=r["t"][2], p=r["p"][2], rho=rho.correlation, rho_p=rho.pvalue)
t.drop(columns=["lineage"]).to_csv(L.RES / "trait_species_used.tsv", sep="\t", index=False, float_format="%.6g")

X_prim = np.column_stack([X_mass, t.log10N50.values, t.fracL.values])
MODELS = {"primary": X_prim, "nofracl": X_prim[:, :3], "massonly": X_mass}
sym = L.symbols()
sp_order = t.Species.tolist()
Wt = W.reindex(columns=sp_order)
genes = Wt.index.values
LOST = np.where(Wt.values == "L", 1.0, np.where(np.isin(Wt.values, ["I", "PI"]), 0.0, np.nan))
LOST_UL = np.where(np.isin(Wt.values, ["L", "UL"]), 1.0, np.where(np.isin(Wt.values, ["I", "PI"]), 0.0, np.nan))

# ---------------------------------------------------------------- scan machinery (parallel over genes)
_G = {}


def eligible(G, orders, min_called=50, min_pos=3, min_orders=2):
    keep = []
    for gi in range(G.shape[0]):
        g = G[gi]
        idx = np.where(~np.isnan(g))[0]
        if len(idx) < min_called:
            continue
        gg = g[idx]
        npos = int(gg.sum())
        if npos < min_pos or npos > len(idx) - 3:
            continue
        if len(set(orders[idx][gg == 1])) < min_orders:
            continue
        keep.append(gi)
    return keep


def _fit_chunk(gis):
    G, Y, Cl, Xc, orders = _G["G"], _G["Y"], _G["Cl"], _G["X"], _G["orders"]
    out = []
    j = Xc.shape[1]
    for gi in gis:
        g = G[gi]
        idx = np.where(~np.isnan(g))[0]
        gg = g[idx]
        Xg = np.column_stack([Xc[idx], gg])
        Lc = linalg.cholesky(Cl[np.ix_(idx, idx)], lower=True)
        Xw = linalg.solve_triangular(Lc, Xg, lower=True)
        Yw = linalg.solve_triangular(Lc, Y[idx], lower=True)
        XtX_inv = np.linalg.inv(Xw.T @ Xw)
        B = XtX_inv @ (Xw.T @ Yw)
        R = Yw - Xw @ B
        df = len(idx) - Xg.shape[1]
        s2 = (R * R).sum(0) / df
        se = np.sqrt(s2 * XtX_inv[j, j])
        tt = B[j] / se
        pp = 2 * stats.t.sf(np.abs(tt), df)
        ords = sorted(set(orders[idx][gg == 1]))
        out.append((dict(gi=gi, n_called=len(idx), n_pos=int(gg.sum()), n_orders_pos=len(ords), orders_pos=",".join(ords),
                         beta=B[j, 0], se=se[0], t=tt[0], p=pp[0]),
                    pp[1:].astype(np.float32), np.sign(tt[1:]).astype(np.int8)))
    return out


def scan(G, Y, Cl, Xc, orders, label):
    t0 = time.time()
    gis = eligible(G, orders)
    _G.update(G=G, Y=Y, Cl=Cl, X=Xc, orders=orders)
    chunks = [c.tolist() for c in np.array_split(np.array(gis, dtype=int), max(1, NPROC * 8)) if len(c)]
    with mp.get_context("fork").Pool(NPROC) as pool:
        parts = pool.map(_fit_chunk, chunks)
    rows = [r for part in parts for r in part]
    df = pd.DataFrame([r[0] for r in rows])
    df.insert(1, "ensg", genes[df.gi.values])
    df.insert(2, "symbol", df.ensg.map(sym))
    nullp = np.array([r[1] for r in rows]) if Y.shape[1] > 1 else None
    nullt = np.array([r[2] for r in rows]) if Y.shape[1] > 1 else None
    P(f"SCAN {label}: eligible genes {len(df)}")
    print(f"  ({time.time() - t0:.0f} s)", flush=True)   # timing to stdout only, so scan_log.txt is reproducible
    return df, nullp, nullt


def emp_q(p, tsign, nullp, nullt, sgn):
    obs = np.sign(tsign) == sgn
    # float64 throughout: searchsorted on a float32 array with a float64 key recasts the whole array on every call
    pooled = np.sort(np.where(nullt == sgn, nullp.astype(np.float64), np.inf).ravel())
    nsim = nullp.shape[1]
    ps = np.sort(p[obs])
    q = np.full(len(p), np.nan)
    for i in np.where(obs)[0]:
        q[i] = min(1.0, (np.searchsorted(pooled, p[i], side="right") / nsim) / max(np.searchsorted(ps, p[i], side="right"), 1))
    run = np.inf
    for k in np.argsort(np.where(obs, p, np.inf), kind="mergesort")[::-1]:
        if not np.isnan(q[k]):
            run = min(run, q[k])
            q[k] = run
    return q


def report(df, nullp, nullt, label, qcols=("q_pos", "q_neg")):
    fpr05, fpr001 = float((nullp < 0.05).mean()), float((nullp < 0.001).mean())
    s = dict(n_genes=len(df), null_fpr05=fpr05, null_fpr001=fpr001, obs_frac05=float((df.p < 0.05).mean()),
             obs_frac001=float((df.p < 0.001).mean()), obs_pos05=float(((df.p < 0.05) & (df.t > 0)).mean()),
             obs_neg05=float(((df.p < 0.05) & (df.t < 0)).mean()), min_p=float(df.p.min()),
             null_minp_p5=float(np.percentile(nullp.min(0), 5)))
    P(f"  [{label}] null FPR P<0.05 {fpr05:.4f}, P<0.001 {fpr001:.5f}; observed P<0.05 {s['obs_frac05']:.4f}, P<0.001 {s['obs_frac001']:.5f}")
    for d, qc in zip(["pos", "neg"], qcols):
        for thr in [0.05, 0.10, 0.25]:
            s[f"{d}_q{int(thr * 100):02d}"] = int((df[qc] <= thr).sum())
        s[f"{d}_minq"] = float(np.nanmin(df[qc]))
        top = df[np.sign(df.t) == (1 if d == "pos" else -1)].sort_values("p", kind="mergesort").head(5)
        s[f"{d}_top"] = [dict(symbol=r.symbol, t=r.t, p=r.p, q=getattr(r, qc), n_pos=r.n_pos) for r in top.itertuples()]
        P(f"  [{label}] {d}: q<=0.05 {s[f'{d}_q05']}, q<=0.10 {s[f'{d}_q10']}, q<=0.25 {s[f'{d}_q25']}, min q {s[f'{d}_minq']:.3f}; top "
          + "; ".join(f"{r['symbol']} P {r['p']:.2g} q {r['q']:.3f}" for r in s[f"{d}_top"]))
    return s


def base_and_null(Xc, seed):
    b = L.pgls_ml(y, Xc, C)
    Cl = L.lambda_transform(C, b["lam"])
    rng = np.random.default_rng(seed)
    E = linalg.cholesky(b["s2"] * Cl, lower=True) @ rng.standard_normal((n, NSIM))
    return b, Cl, np.column_stack([y, (Xc @ b["beta"])[:, None] + E])


COLS = ["ensg", "symbol", "n_called", "n_pos", "n_orders_pos", "orders_pos", "beta", "se", "t", "p", "q_pos", "q_neg"]

# ---------------------------------------------------------------- primary scan (and ancestral-gene restriction)
b, Cl, Y = base_and_null(X_prim, 20261226)
P(f"PRIMARY BASE log10MLS ~ log10mass + log10N50 + fracL: lambda={b['lam']:.4f} betas={np.round(b['beta'], 4).tolist()} P={np.round(b['p'], 4).tolist()}")
summary["primary_base"] = dict(lam=b["lam"], beta=b["beta"].tolist(), p=b["p"].tolist())
df, nullp, nullt = scan(LOST, Y, Cl, X_prim, orders_arr, "primary")
df["q_pos"] = emp_q(df.p.values, df.t.values, nullp, nullt, 1)
df["q_neg"] = emp_q(df.p.values, df.t.values, nullp, nullt, -1)
summary["primary"] = report(df, nullp, nullt, "primary")
np.save(L.WORK / "nullp_primary.npy", nullp)
np.save(L.WORK / "nullt_primary.npy", nullt)
prim = df

if "u1" in PARTS:
    anc = set(open(L.ANCESTRAL).read().split())
    hg = pd.read_csv(L.HGNC, sep="\t", dtype=str, usecols=["ensembl_gene_id", "location"]).dropna(subset=["ensembl_gene_id"])
    loc = dict(zip(hg.ensembl_gene_id, hg.location))
    prim["ancestral"] = prim.ensg.isin(anc)
    prim["chrY"] = prim.ensg.map(loc).fillna("").str.startswith("Y")
    keep = (prim.ancestral & ~prim.chrY).values
    sub = prim[keep]
    qp = emp_q(sub.p.values, sub.t.values, nullp[keep], nullt[keep], 1)
    qn = emp_q(sub.p.values, sub.t.values, nullp[keep], nullt[keep], -1)
    prim["q_pos_u1"] = np.nan
    prim["q_neg_u1"] = np.nan
    prim.loc[keep, "q_pos_u1"] = qp
    prim.loc[keep, "q_neg_u1"] = qn
    P(f"U1 (ancestral placental, not chrY): {int(keep.sum())} genes; chrY {int(prim.chrY.sum())}, non-ancestral {int((~prim.ancestral).sum())}")
    summary["u1"] = report(prim[keep], nullp[keep], nullt[keep], "u1", qcols=("q_pos_u1", "q_neg_u1"))
    COLS += ["ancestral", "chrY", "q_pos_u1", "q_neg_u1"]
prim[COLS].sort_values(["p", "ensg"], kind="mergesort").to_csv(L.RES / "scan_loss_primary.tsv.gz", sep="\t", index=False, compression=GZ,
                                                              float_format="%.6g")

# Q-Q table: observed P in each direction against the pooled null P of the same direction at matched quantiles
qq = []
for d, sgn in [("pos", 1), ("neg", -1)]:
    po = np.sort(prim.p.values[np.sign(prim.t.values) == sgn])
    pn = np.sort(nullp[nullt == sgn].astype(np.float64))
    ex = pn[np.minimum(((np.arange(len(po)) + 0.5) / len(po) * len(pn)).astype(int), len(pn) - 1)]
    qq.append(pd.DataFrame(dict(direction=d, rank=np.arange(1, len(po) + 1), p_obs=po, p_null=ex)))
pd.concat(qq).to_csv(L.RES / "qq_primary.tsv.gz", sep="\t", index=False, float_format="%.6g", compression=GZ)

# loss calls of the top positive-direction genes (for the RefSeq protein check)
calls = []


def add_calls(sub, label, M, codes):
    for r in sub.itertuples():
        g = M[r.gi]
        for k in np.where(g == 1)[0]:
            calls.append(dict(scan=label, symbol=r.symbol, ensg=r.ensg, species=sp_order[k], status=Wt.values[r.gi, k],
                              order=orders_arr[k]))


add_calls(prim[prim.t > 0].sort_values("p", kind="mergesort").head(10), "primary_top10_pos", LOST, ["L"])

# ---------------------------------------------------------------- covariate variants (own base model and null each)
if "variants" in PARTS:
    for k, name in enumerate(["nofracl", "massonly"]):
        Xc = MODELS[name]
        bv, Clv, Yv = base_and_null(Xc, 20261227 + k)
        dv, npv, ntv = scan(LOST, Yv, Clv, Xc, orders_arr, name)
        dv["q_pos"] = emp_q(dv.p.values, dv.t.values, npv, ntv, 1)
        dv["q_neg"] = emp_q(dv.p.values, dv.t.values, npv, ntv, -1)
        summary[name] = report(dv, npv, ntv, name)
        summary[name]["lam"] = bv["lam"]

# ---------------------------------------------------------------- uncertain losses counted as lost (primary null traits, then a matched share)
if "ul" in PARTS:
    du, npu, ntu = scan(LOST_UL, Y, Cl, X_prim, orders_arr, "ul_as_lost")
    du["q_pos"] = emp_q(du.p.values, du.t.values, npu, ntu, 1)
    du["q_neg"] = emp_q(du.p.values, du.t.values, npu, ntu, -1)
    summary["ul"] = report(du, npu, ntu, "ul")
    hits = du[(du.t > 0) & (du.q_pos <= 0.25)].sort_values("p", kind="mergesort")
    hits[COLS[:12]].to_csv(L.RES / "scan_ul_positive_hits.tsv", sep="\t", index=False, float_format="%.6g")
    add_calls(hits[hits.q_pos <= 0.10], "ul_pos_q10", LOST_UL, ["L", "UL"])
    # The scan above keeps the primary covariate, the share of clearly lost genes. Here the genome-wide share is
    # recomputed to count uncertain losses too, matching the loss definition, with null traits from that base model.
    fracLU = W.isin(["L", "UL"]).sum(axis=0) / W.notna().sum(axis=0)
    X_ul = np.column_stack([X_mass, t.log10N50.values, t.Species.map(fracLU).values])
    bu, Clu, Yu = base_and_null(X_ul, 20261226)
    P(f"UL-MATCHED BASE log10MLS ~ log10mass + log10N50 + share of L or UL: lambda={bu['lam']:.4f} betas={np.round(bu['beta'], 4).tolist()} P={np.round(bu['p'], 4).tolist()}")
    dm_, npm, ntm = scan(LOST_UL, Yu, Clu, X_ul, orders_arr, "ul_as_lost_matched_share")
    dm_["q_pos"] = emp_q(dm_.p.values, dm_.t.values, npm, ntm, 1)
    dm_["q_neg"] = emp_q(dm_.p.values, dm_.t.values, npm, ntm, -1)
    summary["ul_matched"] = report(dm_, npm, ntm, "ul_matched")
    summary["ul_matched"]["lam"] = bu["lam"]
    dm_[(dm_.t > 0) & (dm_.q_pos <= 0.25)].sort_values("p", kind="mergesort")[COLS[:12]].to_csv(
        L.RES / "scan_ul_matched_positive_hits.tsv", sep="\t", index=False, float_format="%.6g")

pd.DataFrame(calls).to_csv(L.RES / "top_positive_loss_calls.tsv", sep="\t", index=False)

# ---------------------------------------------------------------- power
if "power" in PARTS:
    tobs, pobs = prim.t.values, prim.p.values
    po = np.sort(pobs[tobs > 0])
    pn = np.sort(nullp[nullt > 0].astype(np.float64).ravel())
    grid = np.logspace(-9, -1, 801)
    obs_le = np.searchsorted(po, grid, side="right")
    null_le = np.searchsorted(pn, grid, side="right") / nullp.shape[1]
    qgrid = np.minimum.accumulate((null_le / (obs_le + 1))[::-1])[::-1]
    pstar = float(grid[qgrid <= 0.25].max())
    P(f"POWER detection threshold for one added true positive-direction gene at q<=0.25: P<={pstar:.3g}")
    zc = stats.norm.isf(pstar / 2) + stats.norm.isf(0.2)
    mde = zc * prim.se.values
    pw = dict(pstar=pstar, mde_fold_median=float(10 ** np.median(mde)), mde_fold_q25=float(10 ** np.percentile(mde, 25)),
              mde_fold_q75=float(10 ** np.percentile(mde, 75)))
    for f in [1.25, 1.5, 2.0]:
        pw[f"frac_mde_le_{f}"] = float(np.mean(mde <= np.log10(f)))
    P("POWER MDE80 (fold):", pw)
    pd.DataFrame(dict(ensg=prim.ensg, symbol=prim.symbol, n_pos=prim.n_pos, se=prim.se, mde80_fold=10 ** mde)).sort_values(
        "ensg").to_csv(L.RES / "power_mde80.tsv.gz", sep="\t", index=False, float_format="%.6g",
                  compression=GZ)
    rng2 = np.random.default_rng(7)
    gsel = rng2.choice(prim.gi.values, size=SPIKE_GENES, replace=False)
    Ynull = Y[:, 1:1 + SPIKE_TRAITS]
    rows = []
    for fold in [1.1, 1.25, 1.5, 1.75, 2.0, 2.5, 3.0]:
        beta = np.log10(fold)
        det = tot = 0
        for gi in gsel:
            g = LOST[gi]
            idx = np.where(~np.isnan(g))[0]
            x = g[idx]
            X = np.column_stack([X_prim[idx], x])
            Ysp = Ynull[idx] + beta * x[:, None]
            Lc = linalg.cholesky(Cl[np.ix_(idx, idx)], lower=True)
            Xw = linalg.solve_triangular(Lc, X, lower=True)
            Yw = linalg.solve_triangular(Lc, Ysp, lower=True)
            XtX_inv = np.linalg.inv(Xw.T @ Xw)
            B = XtX_inv @ (Xw.T @ Yw)
            R = Yw - Xw @ B
            df_ = len(idx) - X.shape[1]
            tt = B[-1] / np.sqrt(XtX_inv[-1, -1] * (R ** 2).sum(0) / df_)
            pp = 2 * stats.t.sf(np.abs(tt), df_)
            det += int(((tt > 0) & (pp <= pstar)).sum())
            tot += len(tt)
        rows.append(dict(fold=fold, detected=det, tests=tot, power=det / tot))
        P(f"POWER spike-in fold {fold}: {det}/{tot} = {det / tot:.3f}")
    pd.DataFrame(rows).to_csv(L.RES / "power_spikein.tsv", sep="\t", index=False, float_format="%.6g")
    pw["spikein"] = rows
    pw["spikein_genes"], pw["spikein_traits"] = SPIKE_GENES, SPIKE_TRAITS
    summary["power"] = pw

# ---------------------------------------------------------------- positive controls of the loss calls
if "controls" in PARTS:
    s2e = {v: k for k, v in sym.items()}
    lin = spt.drop_duplicates("Species").set_index("Species").lineage
    felids = [s for s in W.columns if s in lin.index and "Felidae" in lin[s]]
    cetaceans = [s for s in W.columns if s in lin.index and "Cetacea" in lin[s]]

    def status_in(symbol, species):
        return W.loc[s2e[symbol], [s for s in species if s in W.columns]]

    pc = []
    v = status_in("TAS1R2", felids)
    c = v[v.isin(["I", "PI", "L"])]
    pc.append(dict(control="TAS1R2 in cats", gene="TAS1R2", n_called=len(c), n_lost=int((c == "L").sum())))
    for g in ["F12", "KLKB1", "POLM", "MAP3K19", "SLC6A18", "SEC14L3", "SLC4A9", "AANAT", "MTNR1B", "KLK8", "MMP12"]:
        v = status_in(g, cetaceans)
        c = v[v.isin(["I", "PI", "L"])]
        pc.append(dict(control="ancestral cetacean losses", gene=g, n_called=len(c), n_lost=int((c == "L").sum())))
    v = status_in("UCP1", cetaceans)
    c = v[v.isin(["I", "PI", "L", "UL"])]
    pc.append(dict(control="UCP1 in cetaceans (L or UL)", gene="UCP1", n_called=len(c), n_lost=int(c.isin(["L", "UL"]).sum())))
    pc = pd.DataFrame(pc)
    pc["frac_lost"] = pc.n_lost / pc.n_called
    pc.to_csv(L.RES / "controls_loss_calls.tsv", sep="\t", index=False, float_format="%.6g")
    P(pc.to_string())
    cet = pc[pc.control == "ancestral cetacean losses"]
    summary["controls"] = dict(tas1r2_called=int(pc.n_called[0]), tas1r2_lost=int(pc.n_lost[0]),
                               cet_pass=int((cet.frac_lost >= 0.8).sum()), cet_n=len(cet))

# ---------------------------------------------------------------- marine-trait scan (positive control of the machinery)
if "marine" in PARTS:
    tm = spt[spt.upham_tip.notna() & spt.Species.isin(W.columns)].copy()
    tm = tm.sort_values("best_contigN50", ascending=False, kind="mergesort").drop_duplicates("upham_tip")
    tm = tm[tm.upham_tip.isin(tips)]
    o2, C2 = L.prune_and_vcv(tree, tm.upham_tip.tolist())
    tm = tm.set_index("upham_tip").loc[o2].reset_index()
    C2 = C2 / C2.diagonal().max()
    fam = tm.upham_tip.str.split("_").str[2]
    marine = (tm.lineage.str.contains("Cetacea") | tm.lineage.str.contains("Sirenia") |
              fam.isin(["PHOCIDAE", "OTARIIDAE", "ODOBENIDAE"]) | (tm.binom == "Enhydra lutris")).astype(float).values
    Xm = np.ones((len(tm), 1))
    bm = L.pgls_ml(marine, Xm, C2)
    Wm = W.reindex(columns=tm.Species.tolist())
    LOSTm = np.where(Wm.values == "L", 1.0, np.where(np.isin(Wm.values, ["I", "PI"]), 0.0, np.nan))
    dm, _, _ = scan(LOSTm, marine[:, None], L.lambda_transform(C2, bm["lam"]), Xm, tm.order.values, "marine")
    nan_t = int(dm.t.isna().sum())
    if nan_t:
        print(f"WARNING: marine scan: {nan_t} genes have an undefined t (exact fit, zero residual variance); ranked last", flush=True)
    dm = dm.sort_values(["t", "ensg"], ascending=[False, True], kind="mergesort", na_position="last").reset_index(drop=True)
    dm["rank"] = np.arange(1, len(dm) + 1)
    r = dm[dm.symbol == "PON1"].iloc[0]
    summary["marine"] = dict(n_species=len(tm), n_marine=int(marine.sum()), lam=bm["lam"], n_genes=len(dm), n_nan_t=nan_t,
                             pon1_rank=int(r["rank"]), pon1_t=r.t, pon1_p=r.p, pon1_lost=int(r.n_pos),
                             pon1_orders=r.orders_pos, pon1_called=int(r.n_called))
    P("MARINE:", summary["marine"])
    dm[["rank", "ensg", "symbol", "n_called", "n_pos", "orders_pos", "t", "p"]].to_csv(
        L.RES / "marine_scan.tsv.gz", sep="\t", index=False, float_format="%.6g", compression=GZ)


def clean(o):
    if isinstance(o, dict):
        return {k: clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, (np.floating, float)):
        return float(o)
    if isinstance(o, (np.integer,)):
        return int(o)
    return o


json.dump(clean(summary), open(L.RES / "scan_summary.json", "w"), indent=1, sort_keys=True)
P("DONE")
log.close()
os.replace(LOGTMP, L.RES / "scan_log.txt")
