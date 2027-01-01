"""Counts of allelically quiet genes, sensitivities, controls, replication and the model-free check.

Reads WORK/gene_table.tsv.gz, WORK/fits_<ds>.tsv.gz, WORK/ln_D1.tsv.gz and the D1 raw UMI tables. Writes small tables
to results/ and results/decide.json.
"""
import json
import os
import re
from multiprocessing import Pool

import numpy as np
import pandas as pd
from scipy import optimize, stats

import common as C

NCPU = int(os.environ.get("SLURM_CPUS_PER_TASK", "1"))
Q = C.Q
out = {}
gt = pd.read_csv(C.WORK / "gene_table.tsv.gz", sep="\t", index_col=0)
for col in ("H1", "H2", "autosomal", "rp_gene"):
    gt[col] = gt[col].astype(bool)
gt["imprinted"] = gt["imprinted"].fillna("")
ANN = ["GeneName", "human_symbol", "location", "autosomal", "imprinted", "rp_gene", "H1", "H2", "ensembl_gene_id",
       "tpm_10th", "n_tis_ge50", "max_abs_log2afc", "kappa_c57", "kappa_cast"]


def integrate(df, ds, M=C.M_CENTRAL, use_kin=True, fixed_hl=None):
    """Variance of the log allele ratio and fraction beyond 2:1 for the snapshot with molecule noise and for 6 h and
    24 h averages. Half-lives: measured (fibroblast actinomycin D; mESC SLAM-seq for D3), median-imputed if missing."""
    hl_col = "halflife_mesc_h" if ds == "D3" else "halflife_fib_h"
    hl = gt[hl_col].reindex(df.index)
    med = float(np.nanmedian(gt.loc[gt.index.isin(df.index[df.evaluable]), hl_col]))
    hl = hl.fillna(med).clip(lower=0.25) if fixed_hl is None else pd.Series(fixed_hl, index=df.index)
    tau_m = hl / C.LN2
    V_shot = 4.0 / (df.tpm_10th * M / 1e6)
    r = {"F_Smol": C.normal_tail(df.var_logit + V_shot)}
    for tag, tf in C.TAU_F.items():
        g = (tau_m / tf).values
        rb = []
        for al in ("c57", "cast"):
            kap = df[f"kappa_{al}"].values if (use_kin and ds != "D3") else np.full(len(df), np.nan)
            x = C.r_filter(kap, g)
            rb.append(np.where(np.isnan(x), g / (1 + g), x))
        Rb = np.mean(rb, axis=0)
        Rs = g / (1 + g)
        r[f"F_{tag}"] = C.normal_tail(Rb * df.var_logit.values + Rs * V_shot.values)
    return pd.DataFrame(r, index=df.index), med, hl


fits = {}
for ds in ("D1", "D2", "D3", "D4"):
    f = pd.read_csv(C.WORK / f"fits_{ds}.tsv.gz", sep="\t", index_col=0)
    f = f.join(gt[ANN], how="left")
    f["evaluable"] = f.autosomal.fillna(False).astype(bool) & f.fitted & (f.n_cells_ge5 >= C.MIN_CELLS5[ds]) & \
        (f.mean_n >= C.MIN_MEAN_N)
    f["candidate"] = f.evaluable & f.H1.fillna(False).astype(bool) & f.H2.fillna(False).astype(bool) & \
        f.ensembl_gene_id.notna() & (f.imprinted.fillna("") == "")
    integ, med, hl = integrate(f, ds)
    f = f.join(integ)
    f["halflife_h"] = hl
    fits[ds] = f
    out[f"{ds}_cells"] = len(json.load(open(C.WORK / f"cells_{ds}.json"))["cells"])
    out[f"{ds}_genes_fitted"] = int(f.fitted.sum())
    out[f"{ds}_genes_evaluable"] = int(f.evaluable.sum())
    out[f"{ds}_candidates"] = int(f.candidate.sum())

# ---------------- D1 counts ----------------
d1 = fits["D1"]
Cd = d1[d1.candidate].copy()
ln = pd.read_csv(C.WORK / "ln_D1.tsv.gz", sep="\t", index_col=0)
Cd = Cd.join(ln, how="left")
rp = Cd.rp_gene.astype(bool)
out["D1_candidates_rp"] = int(rp.sum())
out["D1_candidates_nonrp"] = int((~rp).sum())
counts = {"S_rate": Cd.F_c, "S_mol": Cd.F_Smol, "I6": Cd.F_I6, "I24": Cd.F_I24}
for k, v in counts.items():
    q = v <= Q
    out[f"D1_count_{k}"] = int(q.sum())
    out[f"D1_count_{k}_rp"] = int((q & rp).sum())
    out[f"D1_count_{k}_nonrp"] = int((q & ~rp).sum())
qual = Cd.F_I6 <= Q
out["D1_I6_qualifiers"] = sorted(Cd.loc[qual, "human_symbol"].astype(str).tolist())
out["D1_I6_qualifiers_min_tpm10th"] = round(float(Cd.loc[qual, "tpm_10th"].min()), 1)
out["D1_candidates_median_tpm10th"] = round(float(Cd.tpm_10th.median()), 1)
out["D1_candidates_tpm10th_ge400"] = int((Cd.tpm_10th >= 400).sum())
out["D1_candidates_tpm10th_ge400_I6"] = int(((Cd.tpm_10th >= 400) & qual).sum())
out["D1_candidates_median_sd_logit"] = float(Cd.sd_logit.median())
out["D1_I6_qualifiers_max_sd_logit"] = float(Cd.loc[qual, "sd_logit"].max())
out["D1_candidates_median_halflife_h"] = float(Cd.halflife_h.median())
out["D1_candidates_halflife_measured"] = int(gt.halflife_fib_h.reindex(Cd.index).notna().sum())
out["D1_candidates_with_kinetics"] = int((Cd.kappa_c57.notna() & Cd.kappa_cast.notna()).sum())
out["D1_candidates_lrt_p05"] = int((Cd.p_lrt < 0.05).sum())

# sensitivities
sens = []
for M in (1e5, C.M_CENTRAL, 5e5):
    x, _, _ = integrate(d1, "D1", M=M)
    x = x.loc[Cd.index]
    sens.append(dict(analysis="mRNA per cell", setting=f"{M:.0e}", I6=int((x.F_I6 <= Q).sum()), I24=int((x.F_I24 <= Q).sum()),
                     S_mol=int((x.F_Smol <= Q).sum())))
x, _, _ = integrate(d1, "D1", use_kin=False)
x = x.loc[Cd.index]
sens.append(dict(analysis="no burst kinetics", setting="", I6=int((x.F_I6 <= Q).sum()), I24=int((x.F_I24 <= Q).sum()),
                 S_mol=int((x.F_Smol <= Q).sum())))
for h in (9.0, 13.0):
    x, _, _ = integrate(d1, "D1", fixed_hl=h)
    x = x.loc[Cd.index]
    sens.append(dict(analysis="fixed half-life (h)", setting=f"{h:g}", I6=int((x.F_I6 <= Q).sum()),
                     I24=int((x.F_I24 <= Q).sum()), S_mol=int((x.F_Smol <= Q).sum())))
sens = pd.DataFrame(sens)
sens.to_csv(C.RES / "sensitivity.tsv", sep="\t", index=False)
for _, r in sens.iterrows():
    key = r.analysis.replace(" ", "_").replace("(", "").replace(")", "") + (f"_{r.setting}" if r.setting else "")
    out[f"sens_{key}_I6"] = int(r.I6)
    out[f"sens_{key}_I24"] = int(r.I24)
out["sens_logitnormal_Srate"] = int((Cd.F_ln <= Q).sum())
out["sens_logitnormal_agree"] = int(((Cd.F_ln <= Q) == (Cd.F_c <= Q)).sum())
out["sens_logitnormal_spearman"] = float(stats.spearmanr(Cd.F_ln, Cd.F_c).correlation)

# human filters: what the balance filter removes
ev = d1[d1.evaluable & d1.H1.fillna(False).astype(bool) & d1.ensembl_gene_id.notna() & (d1.imprinted.fillna("") == "")]
out["D1_H1only_evaluable"] = len(ev)
out["D1_H1only_I6"] = int((ev.F_I6 <= Q).sum())
out["D1_H1only_I6_failing_H2"] = int(((ev.F_I6 <= Q) & ~ev.H2.fillna(False).astype(bool)).sum())

# null check: observed cells beyond 2:1 against binomial-only and beta-binomial expectations
out["N1_cells_n20"] = int(Cd.raw20_n_cells_hi.sum())
out["N1_obs"] = int(Cd.raw20_obs.sum())
out["N1_exp_bb"] = float(Cd.raw20_exp_bb.sum())
out["N1_exp_binomial"] = float(Cd.raw20_exp_bin.sum())

# ---------------- model-free check: raw per-cell ratios in deeply sampled cells ----------------
c57 = pd.read_csv(C.DL / "lncRNAs_bursting/ss3_n682_fibs_umiCountsC57.csv", index_col=0)
cast = pd.read_csv(C.DL / "lncRNAs_bursting/ss3_n682_fibs_umiCountsCast.csv", index_col=0)
cells = json.load(open(C.WORK / "cells_D1.json"))["cells"]


def binom_beyond(n, mu):
    """Exact probability, per cell of depth n, that binomial sampling alone puts the observed ratio beyond 2:1 around
    the true ratio mu (cells with zero UMIs from one allele count as beyond)."""
    p = np.empty(len(n))
    c = np.log2(mu / (1 - mu))
    for i, ni in enumerate(n.astype(int)):
        k = np.arange(ni + 1)
        pmf = stats.binom.pmf(k, ni, mu)
        with np.errstate(divide="ignore"):
            lr = np.log2(k / (ni - k))
        beyond = (k == 0) | (k == ni) | (np.abs(lr - c) > 1)
        p[i] = pmf[beyond].sum()
    return p


rows = []
for NMIN in (50, 100):
    for gid, r in Cd.iterrows():
        a = c57.loc[gid, cells].to_numpy(float)
        b = cast.loc[gid, cells].to_numpy(float)
        ok = np.isfinite(a) & np.isfinite(b) & (a + b >= NMIN)
        a, b = a[ok], b[ok]
        if len(a) < 30:
            continue
        zero = (a == 0) | (b == 0)
        lr = np.log2(a[~zero] / b[~zero])
        med = float(np.median(lr)) if len(lr) else 0.0
        beyond = int((np.abs(lr - med) > 1).sum()) + int(zero.sum())
        rows.append(dict(nmin=NMIN, gene=gid, symbol=r.human_symbol, rp=bool(r.rp_gene), qualifier_I6=bool(r.F_I6 <= Q),
                         n_cells=len(a), n_beyond=beyond, raw_frac_beyond=beyond / len(a),
                         binom_exp_frac=float(binom_beyond(a + b, r.mu).mean()), F_Srate=r.F_c, F_I6=r.F_I6,
                         tpm_10th=r.tpm_10th))
raw = pd.DataFrame(rows).sort_values(["nmin", "gene"])
raw.to_csv(C.RES / "rawcheck_D1.tsv", sep="\t", index=False)
for NMIN in (50, 100):
    d = raw[raw.nmin == NMIN]
    qd, od = d[d.qualifier_I6], d[~d.qualifier_I6]
    p = f"raw{NMIN}"
    out[f"{p}_genes"] = len(d)
    out[f"{p}_qual_n"] = len(qd)
    out[f"{p}_others_n"] = len(od)
    out[f"{p}_qual_median"] = float(qd.raw_frac_beyond.median())
    out[f"{p}_qual_min"] = float(qd.raw_frac_beyond.min())
    out[f"{p}_qual_max"] = float(qd.raw_frac_beyond.max())
    out[f"{p}_qual_le1pct"] = int((qd.raw_frac_beyond <= Q).sum())
    out[f"{p}_others_median"] = float(od.raw_frac_beyond.median())
    out[f"{p}_qual_binom_max"] = float(qd.binom_exp_frac.max())
    out[f"{p}_qual_fit_median"] = float(qd.F_Srate.median())
    out[f"{p}_qual_raw_over_fit"] = float(qd.raw_frac_beyond.median() / qd.F_Srate.median())
    out[f"{p}_mannwhitney_p"] = float(stats.mannwhitneyu(qd.raw_frac_beyond, od.raw_frac_beyond, alternative="less").pvalue)
    out[f"{p}_spearman_raw_vs_I6"] = float(stats.spearmanr(d.raw_frac_beyond, d.F_I6).correlation)

# ---------------- diagnostic: candidates that look monoallelic cell by cell ----------------
# Genes with a very overdispersed fit (rho > 0.5) express one allele in most deep cells, with the allele differing
# between cells. Check whether the switch is shared across genes (a cell-level cause such as mixed genotypes) and
# whether the same genes behave this way in the other datasets.
bim = Cd.index[Cd.rho > 0.5]
out["bimodal_D1_n"] = len(bim)
out["bimodal_D1_rp"] = int(Cd.loc[bim, "rp_gene"].astype(bool).sum())
out["bimodal_D1_median_mean_umis"] = float(Cd.loc[bim, "mean_n"].median())
fr = {}
mono = []
for gid in bim:
    a = c57.loc[gid, cells].to_numpy(float)
    b = cast.loc[gid, cells].to_numpy(float)
    n = a + b
    with np.errstate(invalid="ignore", divide="ignore"):
        f = np.where(n >= 20, a / n, np.nan)
    fr[gid] = f
    deep = n >= 50
    mono.append(float(np.mean((a[deep] / n[deep] < 0.05) | (a[deep] / n[deep] > 0.95))) if deep.sum() else np.nan)
cor = pd.DataFrame(fr).corr(min_periods=50).values
out["bimodal_D1_median_abs_r_between_genes"] = float(np.nanmedian(np.abs(cor[np.triu_indices(len(bim), 1)])))
out["bimodal_D1_median_frac_deep_cells_mono"] = float(np.nanmedian(mono))
for ds in ("D2", "D3", "D4"):
    x = fits[ds].reindex(bim)
    ok = x.rho.notna() & (x.n_cells_ge5 >= C.FIT_MIN_CELLS5)
    out[f"bimodal_{ds}_fitted"] = int(ok.sum())
    out[f"bimodal_{ds}_rho_gt05"] = int((x.rho[ok] > 0.5).sum())
    y = fits[ds].reindex(Cd.index.difference(bim))
    ok2 = y.rho.notna() & (y.n_cells_ge5 >= C.FIT_MIN_CELLS5)
    out[f"nonbimodal_{ds}_fitted"] = int(ok2.sum())
    out[f"nonbimodal_{ds}_rho_gt05"] = int((y.rho[ok2] > 0.5).sum())
pd.DataFrame({"gene": bim, "symbol": Cd.loc[bim, "human_symbol"].values, "rp": Cd.loc[bim, "rp_gene"].values,
              "rho": Cd.loc[bim, "rho"].values, "mean_umis": Cd.loc[bim, "mean_n"].values,
              "frac_deep_cells_mono": mono}).sort_values("gene").to_csv(C.RES / "bimodal_D1.tsv", sep="\t", index=False)

# ---------------- positive controls: imprinted genes ----------------
ctrl = []
for ds in ("D1", "D2", "D4"):
    f = fits[ds]
    imp = f[(f.imprinted.fillna("") != "") & f.fitted & (f.n_cells_ge5 >= C.FIT_MIN_CELLS5)]
    for gid, r in imp.iterrows():
        ctrl.append(dict(dataset=ds, gene=r.GeneName, imprinted=r.imprinted, n_cells_ge5=int(r.n_cells_ge5),
                         expressed_allele="C57" if r.mu > 0.5 else "CAST", F_unc=r.F_unc, mu=r.mu))
ctrl = pd.DataFrame(ctrl).sort_values(["dataset", "gene"])
ctrl.to_csv(C.RES / "controls_imprinted.tsv", sep="\t", index=False)
for ds, d in ctrl.groupby("dataset"):
    out[f"imprinted_{ds}_n"] = len(d)
    out[f"imprinted_{ds}_mono"] = int((d.F_unc >= 0.9).sum())
    out[f"imprinted_{ds}_maternal_allele"] = sorted(d[d.imprinted == "maternal"].expressed_allele.unique().tolist())
    out[f"imprinted_{ds}_paternal_allele"] = sorted(d[d.imprinted == "paternal"].expressed_allele.unique().tolist())
out["imprinted_D1_median_F_unc"] = float(ctrl[ctrl.dataset == "D1"].F_unc.median())


# ---------------- method controls: simulation at the candidates' own depths ----------------
def s_for_target(mu, target):
    """Beta concentration s at which the fraction beyond 2:1 equals target."""
    fn = lambda ls: C.beta_tails(mu * np.exp(ls), (1 - mu) * np.exp(ls))["F_c"] - target
    return float(np.exp(optimize.brentq(fn, np.log(0.5), np.log(1e7), xtol=1e-6)))


def sim_gene(args):
    gid, n, mu, seed = args
    rng = np.random.default_rng(seed)
    res = dict(gene=gid)
    a = rng.binomial(n, mu).astype(float)
    res["null_F"] = C.beta_tails(**{k: v for k, v in C.fit_bb(a, n - a).items() if k in ("alpha", "beta")})["F_c"]
    for target in (0.005, 0.02):
        s = s_for_target(mu, target)
        p = rng.beta(mu * s, (1 - mu) * s, size=len(n))
        a = rng.binomial(n, p).astype(float)
        f = C.fit_bb(a, n - a)
        res[f"planted_{target}_F"] = C.beta_tails(f["alpha"], f["beta"])["F_c"]
    return res


sj = []
for j, (gid, r) in enumerate(Cd.sort_index().iterrows()):
    a = c57.loc[gid, cells].to_numpy(float)
    b = cast.loc[gid, cells].to_numpy(float)
    ok = np.isfinite(a) & np.isfinite(b) & (a + b >= 1)
    sj.append((gid, (a + b)[ok].astype(int), float(r.mu), 20261224 + j))
with Pool(NCPU) as p:
    sim = pd.DataFrame(p.map(sim_gene, sj, chunksize=4)).set_index("gene").sort_index()
sim.to_csv(C.RES / "simulation_D1.tsv", sep="\t")
out["sim_genes"] = len(sim)
out["sim_null_called_noisy"] = int((sim.null_F > Q).sum())
out["sim_null_max_F"] = float(sim.null_F.max())
out["sim_planted005_called_quiet"] = int((sim["planted_0.005_F"] <= Q).sum())
out["sim_planted02_called_noisy"] = int((sim["planted_0.02_F"] > Q).sum())
out["sim_planted005_median_F"] = float(sim["planted_0.005_F"].median())
out["sim_planted02_median_F"] = float(sim["planted_0.02_F"].median())

# ---------------- replication ----------------
q1 = set(Cd.index[qual])
rep = []
for ds in ("D2", "D3", "D4"):
    f = fits[ds]
    evd = f[f.evaluable]
    inter = sorted(g for g in q1 if g in evd.index)
    also = int((evd.loc[inter, "F_I6"] <= Q).sum())
    cd = evd[evd.candidate]
    both = d1.index[d1.evaluable].intersection(evd.index)
    rep.append(dict(dataset=ds, cells=out[f"{ds}_cells"], d1_qualifiers=len(q1), evaluable=len(inter), also_qualify=also,
                    candidates=len(cd), candidates_qualify=int((cd.F_I6 <= Q).sum()),
                    genes_both=len(both),
                    spearman_var_vs_D1=float(stats.spearmanr(d1.loc[both, "var_logit"], evd.loc[both, "var_logit"]).correlation),
                    median_log2_var_ratio=float(np.median(np.log2(evd.loc[both, "var_logit"] / d1.loc[both, "var_logit"]))),
                    median_depth_ratio=float(np.median(evd.loc[both, "mean_n"] / d1.loc[both, "mean_n"])),
                    not_replicated=",".join(sorted(d1.loc[[g for g in inter if evd.loc[g, "F_I6"] > Q], "human_symbol"].astype(str)))))
rep = pd.DataFrame(rep)
rep.to_csv(C.RES / "replication.tsv", sep="\t", index=False)
for _, r in rep.iterrows():
    for k in ("cells", "evaluable", "also_qualify", "candidates", "candidates_qualify", "spearman_var_vs_D1",
              "median_log2_var_ratio", "median_depth_ratio"):
        out[f"rep_{r.dataset}_{k}"] = r[k]

# ---------------- chromosome arms covered (human locations from HGNC) ----------------
def arm(loc):
    m = re.match(r"^(\d+|X|Y)([pq])", str(loc))
    return m.group(1) + m.group(2) if m else None


Cd["arm"] = Cd.location.map(arm)
ORDER = [f"{c}{a}" for c in range(1, 23) for a in ("p", "q")]
arms = []
for a in ORDER:
    s = Cd[Cd.arm == a]
    arms.append(dict(arm=a, candidates=len(s), I6=int((s.F_I6 <= Q).sum()), I24=int((s.F_I24 <= Q).sum()),
                     I6_genes=",".join(sorted(s.loc[s.F_I6 <= Q, "human_symbol"].astype(str)))))
arms = pd.DataFrame(arms)
# arm-level copy loss in TCGA tumors (Taylor et al. 2018 calls: -1 loss, 0 neutral, 1 gain, blank not called)
tc = pd.read_csv(C.DL / "tcga_arms/PANCAN_ArmCallsAndAneuploidyScore_092817.txt", sep="\t", lineterminator="\r")
tc = tc[tc.Sample.astype(str).str.startswith("TCGA")]
tc.columns = [re.sub(r"^(\d+) \((\d+q)\)$", r"\2", c) for c in tc.columns]
loss, called = [], []
for a in ORDER:
    if a in tc.columns:
        v = pd.to_numeric(tc[a], errors="coerce")
        loss.append(int((v == -1).sum()))
        called.append(int(v.notna().sum()))
    else:
        loss.append(0)
        called.append(0)
arms["tcga_loss"] = loss
arms["tcga_called"] = called
arms["tcga_loss_frac"] = np.where(arms.tcga_called > 0, arms.tcga_loss / arms.tcga_called.clip(lower=1), np.nan)
arms.to_csv(C.RES / "arms.tsv", sep="\t", index=False)
out["tcga_samples"] = int(len(tc))
i6arms = arms.loc[arms.I6 > 0, "arm"].tolist()
cols = [a for a in i6arms if a in tc.columns]
anyloss = (tc[cols].apply(pd.to_numeric, errors="coerce") == -1).any(axis=1)
out["tcga_frac_loss_any_I6_arm"] = float(anyloss.mean())
for a in ("3p", "17p", "9p", "13q", "18q"):
    r = arms[arms.arm == a].iloc[0]
    out[f"tcga_loss_frac_{a}"] = float(r.tcga_loss_frac)
out["arms_I6"] = int((arms.I6 > 0).sum())
out["arms_I24"] = int((arms.I24 > 0).sum())
out["arms_candidates"] = int((arms.candidates > 0).sum())
out["arms_I6_list"] = arms.loc[arms.I6 > 0, "arm"].tolist()
out["arms_I24_list"] = arms.loc[arms.I24 > 0, "arm"].tolist()

# ---------------- candidate table ----------------
keep = ["GeneName", "human_symbol", "location", "arm", "rp_gene", "tpm_10th", "max_abs_log2afc", "n_cells_ge5", "mean_n",
        "mu", "rho", "sd_logit", "var_logit", "F_c", "F_ln", "F_Smol", "F_I6", "F_I24", "halflife_h", "kappa_c57",
        "kappa_cast", "p_lrt"]
Cd[keep].sort_values(["F_I6", "GeneName"]).to_csv(C.RES / "candidates_D1.tsv", sep="\t", float_format="%.6g")


def clean(v):
    if isinstance(v, (np.integer,)):
        return int(v)
    if isinstance(v, (np.floating,)):
        return float(v)
    return v


json.dump({k: clean(v) for k, v in out.items()}, open(C.RES / "decide.json", "w"), indent=1, sort_keys=True)
for k in sorted(out):
    print(k, out[k])
