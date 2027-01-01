"""Within-marrow tests of C2orf76 in clonal against normal plasma cells, in each single-cell cohort.

    python 02_tests.py

Reads the matrices written by 01_extract.py and writes, for each cohort (results/<cohort>_*.tsv):
  withinmarrow   Mantel-Haenszel rate ratio (clone over normal; offsets = housekeeping or non-IG UMIs), marrow-bootstrap
                 95% interval, sign test over marrows, for C2orf76 and the control genes; marrows with at least 5
                 (and, separately, 10) clonal and normal plasma cells
  pairs          per-marrow pooled UMIs behind the rate ratios (for the figure)
  genome_band    housekeeping-referenced rate ratio of every non-IG gene whose pooled abundance is within 0.5-2 times
                 that of C2orf76 (at least 20 UMIs), the background for its percentile
  cnv            per-marrow inferred copy-number log ratios (arms 1q, 13q, 2p, 2q; a window of the 50 expressed
                 chromosome 2 genes on each side of C2orf76) and C2orf76's excess over that window
  glm            cell-level Poisson model with marrow fixed effects, unadjusted and adjusted for CD19, CD27, CD81 and
                 PTPRC detection and proliferation (MKI67 or TOP2A), offset non-IG UMIs, marrow-clustered errors
  strata         rate ratio within plasma cells with none of CD19, CD27, CD81, PTPRC detected (marker-negative) or some
  auc            per-marrow per-cell AUC (clone above normal) of C2orf76 and markers, and AUC of pools of 20 cells
and, across cohorts: strata_pooled.tsv, genome_joint.tsv, normal_vs_healthy.tsv, GSE293872_opposite_isotype.tsv.
"""
import numpy as np
import pandas as pd
import scipy.sparse as sp
from statsmodels.genmod import families
from statsmodels.genmod.generalized_linear_model import GLM
from statsmodels.tools.tools import add_constant

from common import (RES, WORK, HK, PANEL, MAT, TARGET, SEED, COHORTS, is_ig, auc, mh, boot, sign, gene_positions,
                    load_cohort)

RES.mkdir(parents=True, exist_ok=True)
SUBSETS = {"GSE193531": {"precursor": ["MGUS", "SMM"], "MM": ["MM"]},
           "GSE232988": {"precursor": ["MGUS", "SMM"], "MM": ["MM"]},
           "GSE293872": {"MM": ["MM"], "AL": ["AL"]}}
HEALTHY = {"GSE193531": "NBM", "GSE232988": "HV", "GSE293872": "HA"}
POS = gene_positions()
pd.set_option("display.width", 250)
fmt = lambda x: f"{x:.4g}"  # noqa: E731


def prepare(X, genes, cells):
    genes = np.asarray(genes)
    isig = is_ig(genes)
    gi = {g: int(np.where(genes == g)[0][0]) for g in PANEL if g in set(genes)}
    missing = [g for g in PANEL if g not in gi]
    if missing:
        print(f"WARNING: panel genes absent from matrix: {missing}", flush=True)
    cells = cells.reset_index(drop=True).copy()
    cells["nonig"] = np.asarray(X[:, ~isig].sum(1)).ravel()
    cells["hk"] = np.asarray(X[:, [gi[h] for h in HK]].sum(1)).ravel()
    P = pd.DataFrame(X[:, [gi[g] for g in gi]].toarray(), columns=list(gi))
    for g in gi:
        cells["u_" + g] = P[g].to_numpy()
    cells["matneg"] = (P[[m for m in MAT if m in gi]].sum(1) == 0).to_numpy()
    cells["prolif"] = ((P.get("MKI67", 0) + P.get("TOP2A", 0)) > 0).to_numpy()
    return genes, isig, gi, cells


def pseudobulk(X, cells):
    key = (cells.donor.astype(str) + "|" + cells.state.astype(str)).to_numpy()
    gl, gidx = np.unique(key, return_inverse=True)
    G = sp.csr_matrix((np.ones(len(gidx)), (gidx, np.arange(len(gidx)))), shape=(len(gl), len(gidx)))
    S = np.asarray((G @ X).todense())
    return gl, S, np.bincount(gidx)


def within_marrow(name, X, genes, cells, subsets, tag=None):
    tag = tag or name
    genes, isig, gi, cells = prepare(X, genes, cells)
    gl, S, ncell = pseudobulk(X, cells)
    idx = {g: i for i, g in enumerate(gl)}
    stage = cells.groupby("donor").stage.first()
    snonig = S[:, ~isig].sum(1)
    shk = S[:, [gi[h] for h in HK]].sum(1)

    def pairs(thr):
        return [d for d in stage.index if f"{d}|clone" in idx and f"{d}|normal" in idx
                and ncell[idx[f"{d}|clone"]] >= thr and ncell[idx[f"{d}|normal"]] >= thr]

    res = []
    for thr in (5, 10):
        P_ = pairs(thr)
        ic = np.array([idx[f"{d}|clone"] for d in P_], int)
        inn = np.array([idx[f"{d}|normal"] for d in P_], int)
        st = np.array([stage[d] for d in P_])
        subs = {"all": np.ones(len(P_), bool)}
        subs.update({lab: np.isin(st, vals) for lab, vals in subsets.items()})
        for g in gi:
            for rl, ref in (("HK", shk), ("nonIG", snonig)):
                if g in HK and rl == "HK":
                    continue
                for sl, keep in subs.items():
                    if keep.sum() == 0:
                        continue
                    c, n, a, b = S[ic[keep], gi[g]], S[inn[keep], gi[g]], ref[ic[keep]], ref[inn[keep]]
                    rr, pz, en, on = mh(c, n, a, b)
                    lo, hi = boot(c, n, a, b) if keep.sum() >= 3 else (np.nan, np.nan)
                    h, l_, p2, p1 = sign(c / a - n / b)
                    res.append([tag, thr, g, rl, sl, int(keep.sum()), h, l_, p1, p2, rr, lo, hi, pz, en, on])
    R = pd.DataFrame(res, columns=["cohort", "min_cells", "gene", "ref", "subset", "n_marrows", "clone_higher", "clone_lower",
                                   "sign_p1", "sign_p2", "rate_ratio", "boot_lo", "boot_hi", "score_p1",
                                   "expected_normal_umi", "observed_normal_umi"])
    R.to_csv(RES / f"{tag}_withinmarrow.tsv", sep="\t", index=False, float_format="%.6g")
    print(f"\n#### {tag}: plasma cells {len(cells)}; states {cells.state.value_counts().to_dict()}")
    print(R[R.gene.isin([TARGET, "CD27", "CD19", "CD81", "KIT", "CCND1", "GAPDH"]) & (R.min_cells == 5)]
          .to_string(index=False, float_format=fmt), flush=True)
    P5 = pairs(5)
    ic = np.array([idx[f"{d}|clone"] for d in P5], int)
    inn = np.array([idx[f"{d}|normal"] for d in P5], int)
    j = gi[TARGET]
    pr = pd.DataFrame({"cohort": tag, "donor": P5, "stage": [stage[d] for d in P5],
                       "clone_cells": ncell[ic], "normal_cells": ncell[inn],
                       "clone_target": S[ic, j], "normal_target": S[inn, j], "clone_hk": shk[ic], "normal_hk": shk[inn],
                       "clone_nonig": snonig[ic], "normal_nonig": snonig[inn]})
    for g in ["CD27", "KIT"]:
        pr[f"clone_{g}"] = S[ic, gi[g]]
        pr[f"normal_{g}"] = S[inn, gi[g]]
    pr.to_csv(RES / f"{tag}_pairs.tsv", sep="\t", index=False)
    return dict(genes=genes, isig=isig, gi=gi, cells=cells, S=S, idx=idx, ncell=ncell, stage=stage, snonig=snonig,
                shk=shk, P5=P5, ic=ic, inn=inn)


def genome(name, w):
    C, N = w["S"][w["ic"]], w["S"][w["inn"]]
    a, b = w["shk"][w["ic"]], w["shk"][w["inn"]]
    T = a + b
    rr = (C * (b / T)[:, None]).sum(0) / np.maximum((N * (a / T)[:, None]).sum(0), 1e-12)
    tot = (C + N).sum(0)
    elig = (tot >= 20) & ~w["isig"]
    j = w["gi"][TARGET]
    band = elig & (tot >= tot[j] / 2) & (tot <= tot[j] * 2)
    GW = pd.DataFrame({"gene": w["genes"], "hk_rate_ratio": rr, "total_umi": tot, "eligible": elig, "band": band})
    GW.to_csv(WORK / f"{name}_genomewide.tsv.gz", sep="\t", index=False, float_format="%.6g")
    GW[band].sort_values("gene").to_csv(RES / f"{name}_genome_band.tsv", sep="\t", index=False, float_format="%.6g")
    s = dict(cohort=name, target_rr=rr[j], n_eligible=int(elig.sum()), frac_eligible_ge=float(np.mean(rr[elig] >= rr[j])),
             n_band=int(band.sum()), frac_band_ge=float(np.mean(rr[band] >= rr[j])))
    print("genome-wide:", s, flush=True)
    return s


def cnv(name, w):
    genes, isig, gi, S, snonig = w["genes"], w["isig"], w["gi"], w["S"], w["snonig"]
    inpos = np.isin(genes.astype(str), np.asarray(POS.index, dtype=str))
    j = gi[TARGET]
    p0 = POS.loc[TARGET, "start"]
    out = []
    for k, d in enumerate(w["P5"]):
        ci, ni = w["ic"][k], w["inn"][k]
        cc = S[ci] / max(snonig[ci], 1) * 1e6
        nn = S[ni] / max(snonig[ni], 1) * 1e6
        ok = ((cc + nn) / 2 >= 10) & ~isig & inpos
        raw = np.log2((cc[ok] + 1) / (nn[ok] + 1))
        med = np.median(raw)
        df = pd.DataFrame({"gene": genes[ok], "lr": raw - med}).join(POS, on="gene")
        arm = df.groupby("arm").lr.median()
        c2 = df[df.chr == "chr2"].sort_values("start").reset_index(drop=True)
        left, right = c2[c2.start < p0].tail(50), c2[c2.start > p0].head(50)
        win = float(np.median(np.concatenate([left.lr.to_numpy(), right.lr.to_numpy()])))
        tlr = float(np.log2((cc[j] + 1) / (nn[j] + 1)) - med)
        out.append([name, d, w["stage"][d], int(ok.sum()), arm.get("1q", np.nan), arm.get("13q", np.nan),
                    arm.get("2p", np.nan), arm.get("2q", np.nan), win, tlr, tlr - win])
    CN = pd.DataFrame(out, columns=["cohort", "donor", "stage", "n_genes", "arm1q", "arm13q", "arm2p", "arm2q",
                                    "window_lr", "target_lr", "target_minus_window"])
    CN.to_csv(RES / f"{name}_cnv.tsv", sep="\t", index=False, float_format="%.6g")
    print(f"copy number: 1q gain or 13q loss in {np.mean((CN.arm1q >= .15) | (CN.arm13q <= -.15)):.2f} of {len(CN)}; "
          f"window >= .15 in {int((CN.window_lr >= .15).sum())}; target above window in "
          f"{int((CN.target_minus_window > 0).sum())}/{len(CN)}", flush=True)


def strata_glm(name, w):
    cells = w["cells"]
    rows = []
    for stratum, keepc in (("marker_negative", cells.matneg), ("marker_positive", ~cells.matneg)):
        sub = cells[keepc & cells.state.isin(["clone", "normal"])]
        agg = sub.groupby(["donor", "state"]).agg(n=("state", "size"), t=("u_" + TARGET, "sum"), hk=("hk", "sum")).reset_index()
        wd = agg.pivot(index="donor", columns="state").dropna()
        wd = wd[(wd[("n", "clone")] >= 5) & (wd[("n", "normal")] >= 5)]
        if len(wd) == 0:
            rows.append([name, stratum, 0] + [np.nan] * 6)
            continue
        c, n_, a_, b_ = wd[("t", "clone")], wd[("t", "normal")], wd[("hk", "clone")], wd[("hk", "normal")]
        rr = mh(c, n_, a_, b_)[0]
        lo, hi = boot(c, n_, a_, b_) if len(wd) >= 3 else (np.nan, np.nan)
        h, l_, p2, p1 = sign(c / a_ - n_ / b_)
        rows.append([name, stratum, len(wd), h, l_, p1, rr, lo, hi])
    ST = pd.DataFrame(rows, columns=["cohort", "stratum", "n_marrows", "higher", "lower", "sign_p1", "hk_rate_ratio", "boot_lo", "boot_hi"])
    ST.to_csv(RES / f"{name}_strata.tsv", sep="\t", index=False, float_format="%.6g")
    gd = cells[cells.donor.isin(w["P5"]) & cells.state.isin(["clone", "normal"])].copy()
    gd = gd[gd.nonig > 0].reset_index(drop=True)
    gd["clone"] = (gd.state == "clone").astype(float)
    gd["lhk"] = np.log((gd.hk + 1) / gd.nonig)
    for m in MAT:
        gd[m + "_pos"] = (gd["u_" + m] > 0).astype(float)
    gd["prolif_pos"] = gd.prolif.astype(float)
    D = pd.get_dummies(gd.donor.astype(str), prefix="d", drop_first=True, dtype=float)
    out = []
    for lab, cov in (("unadjusted", ["clone", "lhk"]), ("adjusted", ["clone", "lhk"] + [m + "_pos" for m in MAT] + ["prolif_pos"])):
        Xd = add_constant(pd.concat([gd[cov], D], axis=1), has_constant="add")
        Xd.index = Xd.index.astype(object)
        fit = GLM(gd["u_" + TARGET].to_numpy(float), Xd, family=families.Poisson(),
                     offset=np.log(gd.nonig.to_numpy(float))).fit(cov_type="cluster", cov_kwds={"groups": pd.factorize(gd.donor)[0]})
        b_, se = fit.params["clone"], fit.bse["clone"]
        out.append([name, lab, len(gd), gd.donor.nunique(), np.exp(b_), np.exp(b_ - 1.96 * se), np.exp(b_ + 1.96 * se), fit.pvalues["clone"]])
    GL = pd.DataFrame(out, columns=["cohort", "model", "n_cells", "n_marrows", "clone_rate_ratio", "lo", "hi", "p"])
    GL.to_csv(RES / f"{name}_glm.tsv", sep="\t", index=False, float_format="%.6g")
    print(ST.to_string(index=False, float_format=fmt))
    print(GL.to_string(index=False, float_format=fmt), flush=True)


def marker_auc(name, w):
    cells = w["cells"]
    rng = np.random.default_rng(SEED)
    genes = [TARGET, "CD19", "CD27", "CD81", "PTPRC", "KIT", "CCND1"]
    out = []
    for d in w["stage"].index:
        cc = cells[(cells.donor == d) & (cells.state == "clone")]
        nn = cells[(cells.donor == d) & (cells.state == "normal")]
        if len(cc) < 20 or len(nn) < 20:
            continue
        pc = np.array([rng.choice(len(cc), 20, replace=False) for _ in range(500)])
        pn = np.array([rng.choice(len(nn), 20, replace=False) for _ in range(500)])
        row = [name, d, w["stage"][d], len(cc), len(nn)]
        for g in genes:
            uc, un = cc["u_" + g].to_numpy(float), nn["u_" + g].to_numpy(float)
            gc, gn = cc.nonig.to_numpy(float), nn.nonig.to_numpy(float)
            row.append(auc(uc / gc, un / gn))
            row.append(auc(uc[pc].sum(1) / gc[pc].sum(1), un[pn].sum(1) / gn[pn].sum(1)))
            row.append(float((uc > 0).mean()))
            row.append(float((un > 0).mean()))
        out.append(row)
    cols = ["cohort", "donor", "stage", "n_clone", "n_normal"]
    for g in genes:
        cols += [f"auc_{g}", f"pool20_{g}", f"det_clone_{g}", f"det_normal_{g}"]
    AU = pd.DataFrame(out, columns=cols)
    AU.to_csv(RES / f"{name}_auc.tsv", sep="\t", index=False, float_format="%.6g")
    pair = cells[cells.donor.isin(w["P5"]) & cells.state.isin(["clone", "normal"])]
    det = pair.groupby("state")["u_" + TARGET].apply(lambda s: float((s > 0).mean()))
    print(f"per-cell AUC: {len(AU)} marrows with >= 20 of each; median C2orf76 {AU['auc_' + TARGET].median():.3f}; "
          f"pools {AU['pool20_' + TARGET].median():.3f}; detection clone {det['clone']:.4f} normal {det['normal']:.4f}", flush=True)
    return pd.DataFrame({"cohort": name, "state": det.index, "detected_fraction": det.to_numpy()})


panels, gsum, dets, summ = [], [], [], []
for name in COHORTS:
    X, genes, cells = load_cohort(name)
    for (stg, st), n_ in cells.groupby(["stage", "state"]).size().items():
        summ.append([name, stg, st, int(n_), cells[cells.stage == stg].donor.nunique()])
    w = within_marrow(name, X, genes, cells, SUBSETS[name])
    gsum.append(genome(name, w))
    cnv(name, w)
    strata_glm(name, w)
    dets.append(marker_auc(name, w))
    keep = ["donor", "stage", "state", "hk", "nonig", "matneg"] + ["u_" + g for g in [TARGET, "CD19", "CD27", "CD81", "PTPRC"]]
    pc = w["cells"][keep].copy()
    pc.insert(0, "cohort", name)
    panels.append(pc)
    if name == "GSE293872":
        opp = pd.read_csv(WORK / "GSE293872_cells_opposite_isotype.tsv.gz", sep="\t", dtype=str)
        within_marrow(name, X, genes, opp, SUBSETS[name], tag="GSE293872_opposite_isotype")

pd.DataFrame(summ, columns=["cohort", "stage", "state", "plasma_cells", "donors_in_stage"]).to_csv(
    RES / "cohort_summary.tsv", sep="\t", index=False)
pd.DataFrame(gsum).to_csv(RES / "genome_summary.tsv", sep="\t", index=False, float_format="%.6g")
pd.concat(dets).to_csv(RES / "detection.tsv", sep="\t", index=False, float_format="%.6g")
A = pd.concat(panels, ignore_index=True)
A.to_csv(WORK / "cells_panel.tsv.gz", sep="\t", index=False)

# ---- genes matching or beating C2orf76 in all three cohorts
T = {k: pd.read_csv(WORK / f"{k}_genomewide.tsv.gz", sep="\t").drop_duplicates("gene").set_index("gene") for k in COHORTS}
common = sorted(set.intersection(*[set(t.index[t.eligible]) for t in T.values()]))
R = pd.DataFrame({k: t.loc[common, "hk_rate_ratio"] for k, t in T.items()})
c2 = R.loc[TARGET]
band = np.ones(len(R), bool)
for k, t in T.items():
    tot = t.loc[common, "total_umi"].to_numpy()
    jj = common.index(TARGET)
    band &= (tot >= tot[jj] / 2) & (tot <= tot[jj] * 2)
joint = (R >= c2).all(1)
jb = (R[band] >= c2).all(1)
J = pd.DataFrame([dict(set="all eligible", n_genes=len(R), n_other_ge_all=int(joint.sum()) - 1),
                  dict(set="abundance matched", n_genes=int(band.sum()), n_other_ge_all=int(jb.sum()) - 1)])
J.to_csv(RES / "genome_joint.tsv", sep="\t", index=False)
print(J.to_string(index=False))

# ---- marker strata pooled over cohorts, and normal plasma cells only (marker-negative over marker-positive)
agg = A[A.state.isin(["clone", "normal"])].groupby(["cohort", "donor", "matneg", "state"]).agg(
    n=("hk", "size"), t=("u_" + TARGET, "sum"), hk=("hk", "sum")).reset_index()
rows = []
for lab, mn in (("marker_negative", True), ("marker_positive", False)):
    wd = agg[agg.matneg == mn].pivot_table(index=["cohort", "donor"], columns="state", values=["n", "t", "hk"], aggfunc="sum").dropna()
    wd = wd[(wd[("n", "clone")] >= 5) & (wd[("n", "normal")] >= 5)]
    c, n_, a_, b_ = wd[("t", "clone")], wd[("t", "normal")], wd[("hk", "clone")], wd[("hk", "normal")]
    h, l_, p2, p1 = sign(c / a_ - n_ / b_)
    rows.append([lab, len(wd), h, l_, mh(c, n_, a_, b_)[0], *boot(c, n_, a_, b_)])
wd = agg[agg.state == "normal"].pivot_table(index=["cohort", "donor"], columns="matneg", values=["n", "t", "hk"], aggfunc="sum").dropna()
wd = wd[(wd[("n", True)] >= 5) & (wd[("n", False)] >= 5)]
c, n_, a_, b_ = wd[("t", True)], wd[("t", False)], wd[("hk", True)], wd[("hk", False)]
h, l_, p2, p1 = sign(c / a_ - n_ / b_)
rows.append(["normal_only_negative_vs_positive", len(wd), h, l_, mh(c, n_, a_, b_)[0], *boot(c, n_, a_, b_)])
SP = pd.DataFrame(rows, columns=["stratum", "n_marrows", "higher", "lower", "hk_rate_ratio", "boot_lo", "boot_hi"])
SP.to_csv(RES / "strata_pooled.tsv", sep="\t", index=False, float_format="%.6g")
print(SP.to_string(index=False, float_format=fmt))

# ---- patients' normal plasma cells against healthy marrows' plasma cells (at least 10 normal cells per marrow)
nv = []
for name in COHORTS:
    s = A[(A.cohort == name) & (A.state == "normal")].groupby("donor").agg(
        n=("hk", "size"), t=("u_" + TARGET, "sum"), hk=("hk", "sum"), stage=("stage", "first")).reset_index()
    s = s[s.n >= 10].copy()
    s["ratio"] = s.t / s.hk
    s["group"] = np.where(s.stage == HEALTHY[name], "healthy", "patient")
    s.insert(0, "cohort", name)
    nv.append(s)
    x, y = s.ratio[s.group == "patient"], s.ratio[s.group == "healthy"]
    print(f"{name}: patients' normal plasma cells ({len(x)}) vs healthy ({len(y)}) AUC {auc(x, y):.3f}")
pd.concat(nv).sort_values(["cohort", "donor"]).to_csv(RES / "normal_vs_healthy.tsv", sep="\t", index=False, float_format="%.6g")
