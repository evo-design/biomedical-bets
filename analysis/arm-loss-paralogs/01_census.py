#!/usr/bin/env python3
"""Paralog dependencies after one-copy loss of the partner gene's chromosome arm, across DepMap 24Q4 cell lines.

Step 01 (SLURM, about 5 minutes, 4 CPUs, under 48 GB). Reads public DepMap 24Q4, DEMETER2, HGNC and the Ensembl
paralog table; writes the tables in results/ that the numbers and figure scripts read.

Definitions
  relative copy number (relCN) = 2 ** PortalOmicsCNGeneLog2 - 1 (1 = the line's average ploidy)
  arm loss:     median relCN over the arm's protein-coding genes < 0.78 and at least half of them < 0.78
  arm neutral:  arm median relCN >= 0.88
  one-copy loss line for gene A: A's arm lost, 0.30 <= relCN(A) < 0.78, no damaging mutation in A
  diploid line for gene A:       A's arm neutral, relCN(A) >= 0.85, no damaging mutation in A
  deep deletion of A:            relCN(A) < 0.30
  damaging mutation:             LikelyLoF true or VEP impact HIGH
  Chronos scores and expression are residualised on lineage, a 15-gene proliferation score, ploidy, whole-genome
  doubling and aneuploidy before testing.
Pair catalogue
  Ensembl paralogues with mean percent identity >= 20, family size <= 20 (or the two closest paralogues of a gene in a
  larger family), plus HGNC gene groups of 2 to 20 members, plus a short list of well-known pairs. Directed pairs
  A -> B are kept when A and B lie on different chromosomes, A has a copy-number, expression and arm call, B's
  Chronos median is above -0.5 (not common essential) and its minimum is at most -0.35 (some line depends on it), and
  A's median log2(TPM + 1) is at least 0.5.
Synthetic-lethal reference set
  lower A mRNA goes with stronger dependency on B (residualised Pearson r < -0.15, one-sided BH FDR < 0.01 over all
  tested pairs), or deep deletion of A in at least 4 lines raises dependency on B (difference < -0.15, FDR < 0.05).
Pass rule after one-copy loss
  one-sided Welch test of residualised Chronos of B, one-copy loss against diploid lines for A, BH FDR over all tested
  pairs < 0.05 and difference < -0.05.
"""
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, PUBLIC  # noqa: E402

A_DIR = Path(__file__).resolve().parent
OUT = A_DIR / "results"
OUT.mkdir(exist_ok=True)
DM = PUBLIC / "data" / "depmap_24q4"
HGNC = PUBLIC / "data" / "hgnc" / "hgnc_complete_set.tsv"
ENS = PUBLIC / "data" / "complexes" / "ensembl_human_paralogs.tsv"
D2 = DATA / "arm-loss-paralogs" / "dl" / "demeter2" / "D2_combined_gene_dep_scores.csv"

FLAG = ["3p", "8p", "9p", "10q", "13q", "17p", "18q", "22q"]          # arms for the genome-wide dosage check
TITLE = [("CRKL", "CRK"), ("RBBP4", "RBBP7"), ("RBM26", "RBM27"), ("CUL4A", "CUL4B")]
PUBLISHED = [("PPP2CB", "PPP2CA"), ("NDEL1", "NDE1"), ("VPS4B", "VPS4A"), ("BTRC", "FBXW11")]
NEGATIVE = [("MTAP", "PRMT5"), ("FOCAD", "PELO")]
NEIGHBOURS = [("HDAC1", "RBBP7"), ("UPF3A", "UPF3B")]
FOCUS = TITLE + PUBLISHED + NEGATIVE + NEIGHBOURS


def log(*a):
    print(*a, flush=True)


def ent(col):
    m = re.match(r"^(.+?) \((\d+)\)$", col)
    return (m.group(1), int(m.group(2))) if m else (col, None)


def bh(p):
    p = np.asarray(p, float)
    n = len(p)
    o = np.argsort(p, kind="stable")
    q = p[o] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n)
    out[o] = np.clip(q, 0, 1)
    return out


def welch_ci(a, b, level=0.95):
    a, b = np.asarray(a, float), np.asarray(b, float)
    va, vb = a.var(ddof=1) / len(a), b.var(ddof=1) / len(b)
    se = np.sqrt(va + vb)
    df = (va + vb) ** 2 / (va ** 2 / (len(a) - 1) + vb ** 2 / (len(b) - 1))
    h = stats.t.ppf(0.5 + level / 2, df) * se
    d = a.mean() - b.mean()
    return d - h, d + h


# ---------------------------------------------------------------- load
log("loading DepMap 24Q4 from", DM)
model = pd.read_csv(DM / "Model.csv", index_col="ModelID", low_memory=False)
sig = pd.read_csv(DM / "OmicsSignatures.csv", index_col=0)
crispr = pd.read_csv(DM / "CRISPRGeneEffect.csv", index_col=0).astype(np.float64)
expr = pd.read_csv(DM / "OmicsExpressionProteinCodingGenesTPMLogp1.csv", index_col=0).astype(np.float32)

h = pd.read_csv(HGNC, sep="\t", low_memory=False)
h = h[(h["status"] == "Approved") & (h["locus_group"] == "protein-coding gene")]
e2sym, sym2e, e2arm, e2chr, ensg2e, groups = {}, {}, {}, {}, {}, {}
for sym, eid, ensg, loc, gg in zip(h["symbol"], h["entrez_id"], h["ensembl_gene_id"], h["location"], h["gene_group_id"]):
    if pd.isna(eid):
        continue
    e = int(float(eid))
    e2sym[e] = sym
    sym2e[sym] = e
    if pd.notna(ensg):
        ensg2e[ensg] = e
    m = re.match(r"^(\d+|X|Y)([pq])", str(loc) if pd.notna(loc) else "")
    if m:
        e2chr[e] = m.group(1)
        e2arm[e] = m.group(1) + m.group(2)
    if pd.notna(gg):
        for g in str(gg).split("|"):
            groups.setdefault(g.strip(), set()).add(e)
log("HGNC protein-coding genes with Entrez IDs", len(e2sym), "with an arm", len(e2arm))

with open(DM / "PortalOmicsCNGeneLog2.csv") as fh:
    hdr = fh.readline().rstrip("\n").split(",")
keep = [0] + [i for i, c in enumerate(hdr) if i > 0 and ent(c)[1] in e2arm]
cn = pd.read_csv(DM / "PortalOmicsCNGeneLog2.csv", usecols=keep, index_col=0).astype(np.float32)
lines = sorted(set(crispr.index) & set(expr.index) & set(cn.index))
log("lines with CRISPR, expression and copy number:", len(lines))
crispr, expr, cn = crispr.loc[lines], expr.loc[lines], cn.loc[lines]
relcn = np.power(2.0, cn.astype(np.float64)) - 1.0
del cn


def colmap(df):
    return {ent(c)[1]: c for c in df.columns if ent(c)[1] is not None}


cr_c, ex_c, cn_c = colmap(crispr), colmap(expr), colmap(relcn)

mut = pd.read_csv(DM / "OmicsSomaticMutations.csv", usecols=["ModelID", "EntrezGeneID", "LikelyLoF", "VepImpact"], low_memory=False)
mut = mut[mut["ModelID"].isin(lines)]
lof = mut[(mut["LikelyLoF"].astype(str).str.lower() == "true") | (mut["VepImpact"].astype(str).str.upper() == "HIGH")]
lof = lof.dropna(subset=["EntrezGeneID"])
lof_sets = {}
for m_, e_ in zip(lof["ModelID"], lof["EntrezGeneID"].astype(float).astype(int)):
    lof_sets.setdefault(e_, set()).add(m_)
line_idx = {l: i for i, l in enumerate(lines)}


def lof_mask(e):
    m = np.zeros(len(lines), bool)
    for l in lof_sets.get(e, ()):
        m[line_idx[l]] = True
    return m


# ---------------------------------------------------------------- covariates and residualisation
PROLIF = ["MKI67", "TOP2A", "PCNA", "CDK1", "CCNB1", "CCNB2", "UBE2C", "BUB1", "AURKA", "BIRC5", "CDC20", "MCM2", "MCM6", "TYMS", "RRM2"]
pc = [c for c in expr.columns if ent(c)[0] in PROLIF]
assert len(pc) == 15, pc
pz = expr[pc].astype(float)
pz = ((pz - pz.mean()) / pz.std()).mean(axis=1)
lin = model.reindex(lines)["OncotreeLineage"].fillna("Unknown")
vc = lin.value_counts()
lin = lin.where(~lin.isin(vc[vc < 5].index), "Other")
s2 = sig.reindex(lines)
X = pd.concat([pd.Series(1.0, index=lines, name="int"), pz.rename("prolif"),
               s2["Ploidy"].fillna(sig["Ploidy"].median()).rename("ploidy"),
               s2["WGD"].fillna(0).astype(float).rename("wgd"),
               s2["Aneuploidy"].fillna(sig["Aneuploidy"].median()).rename("aneu"),
               pd.get_dummies(lin, drop_first=True, dtype=float)], axis=1).values.astype(float)
log("covariate matrix", X.shape, "lineage groups", lin.nunique())
Qx, _ = np.linalg.qr(X)


def resid(y):
    y = np.asarray(y, float)
    ok = np.isfinite(y)
    out = np.full_like(y, np.nan)
    if ok.sum() < 30:
        return out
    if ok.all():
        return y - Qx @ (Qx.T @ y)
    b, *_ = np.linalg.lstsq(X[ok], y[ok], rcond=None)
    out[ok] = y[ok] - X[ok] @ b
    return out


# ---------------------------------------------------------------- arm states
arm_cols = {}
for e, c in cn_c.items():
    a = e2arm.get(e)
    if a and e2chr[e] not in ("X", "Y"):
        arm_cols.setdefault(a, []).append(c)
arm_med, arm_frac = {}, {}
for a, cols in arm_cols.items():
    if len(cols) < 15:
        continue
    sub = relcn[cols].values
    arm_med[a] = np.nanmedian(sub, axis=1)
    arm_frac[a] = np.nanmean(sub < 0.78, axis=1)
arm_loss = {a: (arm_med[a] < 0.78) & (arm_frac[a] >= 0.5) for a in arm_med}
arm_neut = {a: arm_med[a] >= 0.88 for a in arm_med}
arm_df = pd.DataFrame([{"arm": a, "n_loss": int(arm_loss[a].sum()), "n_neutral": int(arm_neut[a].sum()),
                        "frac_loss": float(arm_loss[a].mean()),
                        "median_relcn_in_loss": float(np.median(arm_med[a][arm_loss[a]])) if arm_loss[a].any() else np.nan}
                       for a in arm_med]).sort_values(["frac_loss", "arm"], ascending=[False, True])
arm_df.to_csv(OUT / "arm_landscape.tsv", sep="\t", index=False, float_format="%.6g")


def masks(e_a, need_finite=None):
    arm = e2arm[e_a]
    g = relcn[cn_c[e_a]].values
    mu = lof_mask(e_a)
    fin = np.ones(len(lines), bool) if need_finite is None else np.isfinite(need_finite)
    hemi = arm_loss[arm] & (g >= 0.30) & (g < 0.78) & ~mu & fin
    dip = arm_neut[arm] & (g >= 0.85) & ~mu & fin
    deep = (g < 0.30) & fin
    return hemi, dip, deep, g


# ---------------------------------------------------------------- genome-wide mRNA dosage on 8 commonly lost arms
rows = []
for arm in FLAG:
    for e in sorted(e for e, a in e2arm.items() if a == arm):
        if e not in cn_c or e not in ex_c:
            continue
        x = expr[ex_c[e]].values.astype(float)
        if np.nanmedian(x) < 1.0:
            continue
        hemi, dip, deep, g = masks(e, x)
        if hemi.sum() < 15 or dip.sum() < 50:
            continue
        tpm = np.power(2.0, x) - 1.0
        rows.append({"arm": arm, "gene": e2sym[e], "n_hemi": int(hemi.sum()), "n_dip": int(dip.sum()),
                     "pct_remaining_logspace": 100 * 2 ** (x[hemi].mean() - x[dip].mean()),
                     "pct_remaining_linearTPM": 100 * tpm[hemi].mean() / tpm[dip].mean(),
                     "pct_expected_from_relcn": 100 * float(g[hemi].mean() / g[dip].mean())})
dos = pd.DataFrame(rows)
dos.to_csv(OUT / "dosage_genes.tsv", sep="\t", index=False, float_format="%.6g")
log("dosage genes", len(dos))

# ---------------------------------------------------------------- paralog catalogue
ens = pd.read_csv(ENS, sep="\t", low_memory=False)
ens.columns = ["g1", "s1", "g2", "s2", "pid1", "pid2"]
ens["mid"] = 0.5 * (pd.to_numeric(ens["pid1"], errors="coerce").fillna(0) + pd.to_numeric(ens["pid2"], errors="coerce").fillna(0))
ens["e1"] = ens["g1"].map(ensg2e)
ens["e2"] = ens["g2"].map(ensg2e)
ens = ens.dropna(subset=["e1", "e2"])
ens = ens[(ens["e1"] != ens["e2"]) & (ens["mid"] >= 20)].copy()
ens["e1"] = ens["e1"].astype(int)
ens["e2"] = ens["e2"].astype(int)
deg = ens.groupby("e1")["e2"].nunique()
ens["fs"] = np.maximum(ens["e1"].map(deg).fillna(2), ens["e2"].map(deg).fillna(2))
ens["rk"] = ens.groupby("e1")["mid"].rank(ascending=False, method="first")
ens = ens[(ens["fs"] <= 20) | (ens["rk"] <= 2)]
pairs = {}
for a, b, pid in zip(ens["e1"], ens["e2"], ens["mid"]):
    k = (min(a, b), max(a, b))
    if k not in pairs or pairs[k] < pid:
        pairs[k] = pid
for gid in sorted(groups):
    mem = groups[gid]
    if 2 <= len(mem) <= 20:
        ml = sorted(mem)
        for i in range(len(ml)):
            for j in range(i + 1, len(ml)):
                pairs.setdefault((ml[i], ml[j]), np.nan)
log("catalogue pairs", len(pairs))
med, mn = crispr.median(), crispr.min()
directed = []
for (u, v) in sorted(pairs):
    for a, b in ((u, v), (v, u)):
        if e2arm.get(a) not in arm_med or not e2arm.get(b) or e2chr.get(a) == e2chr.get(b):
            continue
        if a not in cn_c or a not in ex_c or b not in cr_c:
            continue
        bc = cr_c[b]
        if med[bc] <= -0.5 or mn[bc] > -0.35:
            continue
        directed.append((a, b, "paralog"))
have = set((a, b) for a, b, _ in directed)
canon = [("MTAP", "PRMT5"), ("MTAP", "WDR77"), ("MTAP", "MAT2A"), ("MTAP", "RIOK1"), ("FOCAD", "PELO"), ("ENO1", "ENO2"),
         ("ME2", "ME3"), ("VPS4A", "VPS4B"), ("VPS4B", "VPS4A"), ("MAGOH", "MAGOHB"), ("NXT1", "NXT2"), ("RPL22", "RPL22L1"),
         ("CNOT7", "CNOT8"), ("PPP2CB", "PPP2CA"), ("SMARCA4", "SMARCA2"), ("ARID1A", "ARID1B"), ("STAG2", "STAG1"),
         ("CREBBP", "EP300"), ("CHMP4B", "CHMP4C"), ("CSNK1A1", "CSNK1E"), ("LDHA", "LDHB"), ("DDX3Y", "DDX3X"), ("UBB", "UBC")]
for sa, sb in canon:
    a, b = sym2e.get(sa), sym2e.get(sb)
    if a and b and (a, b) not in have and a in cn_c and a in ex_c and b in cr_c and e2arm.get(a) in arm_med and e2chr.get(a) != e2chr.get(b):
        directed.append((a, b, "known pair"))
log("directed pairs on different chromosomes", len(directed))

# ---------------------------------------------------------------- test every directed pair
yres, xres = {}, {}


def yr_of(b):
    if b not in yres:
        yres[b] = resid(crispr[cr_c[b]].values)
    return yres[b]


def xr_of(a):
    if a not in xres:
        xres[a] = resid(expr[ex_c[a]].values.astype(float))
    return xres[a]


out = []
for a, b, src in directed:
    x = expr[ex_c[a]].values.astype(float)
    if np.nanmedian(x) < 0.5:
        continue
    y, xr = yr_of(b), xr_of(a)
    hemi, dip, deep, g = masks(a, y)
    if hemi.sum() < 15 or dip.sum() < 50:
        continue
    t = stats.ttest_ind(y[hemi], y[dip], equal_var=False)
    mw = stats.mannwhitneyu(y[hemi], y[dip], alternative="less").pvalue
    if deep.sum() >= 4:
        dd = y[deep].mean() - y[dip].mean()
        pdp = stats.ttest_ind(y[deep], y[dip], equal_var=False).pvalue
    else:
        dd, pdp = np.nan, 1.0
    ok = np.isfinite(xr) & np.isfinite(y)
    r, pr = stats.pearsonr(-xr[ok], y[ok])
    out.append({"A": e2sym[a], "B": e2sym[b], "arm_A": e2arm[a], "source": src, "n_loss": int(hemi.sum()), "n_diploid": int(dip.sum()),
                "n_deep": int(deep.sum()), "d_loss": y[hemi].mean() - y[dip].mean(), "p_loss": t.pvalue, "p_mw_less": mw,
                "d_deep": dd, "p_deep": pdp, "r_expr": r, "p_expr": pr})
P = pd.DataFrame(out)
p1h = np.where(P["d_loss"] < 0, P["p_loss"] / 2, 1 - P["p_loss"] / 2)
p1d = np.where(P["d_deep"].fillna(0) < 0, P["p_deep"] / 2, 1.0)
p1e = np.where(P["r_expr"] < 0, P["p_expr"] / 2, 1.0)
P["fdr_loss"], P["fdr_deep"], P["fdr_expr"] = bh(p1h), bh(p1d), bh(p1e)
P["fdr_mw"] = bh(P["p_mw_less"].values)
P = P.sort_values(["A", "B"]).reset_index(drop=True)
P.to_csv(OUT / "pairs_all.tsv", sep="\t", index=False, float_format="%.6g")
log("pairs tested", len(P))

SL = P[((P["fdr_expr"] < 0.01) & (P["r_expr"] < -0.15)) |
       ((P["n_deep"] >= 4) & (P["fdr_deep"] < 0.05) & (P["d_deep"] < -0.15))].copy()
SL["deep_support"] = (SL["n_deep"] >= 4) & (SL["fdr_deep"] < 0.05) & (SL["d_deep"] < -0.15)
SL["pass"] = (SL["fdr_loss"] < 0.05) & (SL["d_loss"] < -0.05)
SL["pass_mw"] = (SL["fdr_mw"] < 0.05) & (SL["d_loss"] < -0.05)
SL["fdr_loss_within"] = bh(np.where(SL["d_loss"] < 0, SL["p_loss"] / 2, 1 - SL["p_loss"] / 2))
SL["pass_within"] = (SL["fdr_loss_within"] < 0.05) & (SL["d_loss"] < -0.05)

# ---------------------------------------------------------------- lineage consistency and DEMETER2 RNAi
linv = lin.values
d2 = pd.read_csv(D2, index_col=0)
d2.index = [str(i).split(" (")[0] for i in d2.index]
c2m = {cn_: mid for mid, cn_ in model["CCLEName"].dropna().items()}
d2 = d2.T
d2.index = [c2m.get(i) for i in d2.index]
d2 = d2[pd.notna(d2.index)]
d2 = d2[~d2.index.duplicated()]


def lineage_effects(a, b):
    y = yr_of(b)
    hemi, dip, deep, g = masks(a, y)
    res = []
    for L in sorted(pd.unique(linv)):
        lm = linv == L
        if (hemi & lm).sum() >= 3 and (dip & lm).sum() >= 5:
            res.append((L, int((hemi & lm).sum()), int((dip & lm).sum()), y[hemi & lm].mean() - y[dip & lm].mean()))
    return res


def rnai(a, b):
    sb = e2sym[b]
    if sb not in d2.columns:
        return {"rnai": "not in DEMETER2"}
    hemi, dip, deep, g = masks(a)
    hv = d2.loc[[l for l, m in zip(lines, hemi) if m and l in d2.index], sb].dropna().values
    dv = d2.loc[[l for l, m in zip(lines, dip) if m and l in d2.index], sb].dropna().values
    if len(hv) < 5 or len(dv) < 5:
        return {"rnai": "too few lines"}
    t = stats.ttest_ind(hv, dv, equal_var=False)
    lo, hi = welch_ci(hv, dv)
    return {"rnai": "ok", "n_loss_rnai": len(hv), "n_diploid_rnai": len(dv), "d_rnai": hv.mean() - dv.mean(),
            "d_rnai_lo": lo, "d_rnai_hi": hi, "p_rnai": t.pvalue}


lin_rows, extra = [], []
for _, rr in SL.iterrows():
    a, b = sym2e[rr["A"]], sym2e[rr["B"]]
    if rr["pass"]:
        le = lineage_effects(a, b)
        for L, nh, nd, d in le:
            lin_rows.append({"A": rr["A"], "B": rr["B"], "lineage": L, "n_loss": nh, "n_diploid": nd, "d": d})
        ex_ = {"lineages_neg": sum(d < 0 for *_, d in le), "lineages_tested": len(le)}
        ex_.update(rnai(a, b))
    else:
        ex_ = {}
    ex_.update({"A": rr["A"], "B": rr["B"]})
    extra.append(ex_)
SL = SL.merge(pd.DataFrame(extra), on=["A", "B"], how="left")
SL = SL.sort_values(["A", "B"]).reset_index(drop=True)
SL.to_csv(OUT / "sl_pairs.tsv", sep="\t", index=False, float_format="%.6g")
log("synthetic-lethal reference pairs", len(SL), "pass", int(SL["pass"].sum()))

# ---------------------------------------------------------------- focus pairs (title pairs, published pairs, controls)
foc, per_line = [], []
for sa, sb in FOCUS:
    a, b = sym2e[sa], sym2e[sb]
    y = yr_of(b)
    hemi, dip, deep, g = masks(a, y)
    t = stats.ttest_ind(y[hemi], y[dip], equal_var=False)
    lo, hi = welch_ci(y[hemi], y[dip])
    le = lineage_effects(a, b)
    xr = xr_of(a)
    ok = np.isfinite(xr) & np.isfinite(y)
    r, pr = stats.pearsonr(-xr[ok], y[ok])
    x = expr[ex_c[a]].values.astype(float)
    tpm = np.power(2.0, x) - 1.0
    row = {"A": sa, "B": sb, "arm_A": e2arm[a], "n_loss": int(hemi.sum()), "n_diploid": int(dip.sum()),
           "d_loss": y[hemi].mean() - y[dip].mean(), "d_lo": lo, "d_hi": hi, "p_two_sided": t.pvalue,
           "lineages_neg": sum(d < 0 for *_, d in le), "lineages_tested": len(le), "r_expr": r, "p_expr": pr,
           "relcn_loss_mean": float(g[hemi].mean()), "relcn_diploid_mean": float(g[dip].mean()),
           "pct_mrna_remaining_linearTPM": 100 * tpm[hemi].mean() / tpm[dip].mean(),
           "pct_expected_from_relcn": 100 * float(g[hemi].mean() / g[dip].mean())}
    row.update(rnai(a, b))
    foc.append(row)
    if (sa, sb) in TITLE:
        for i, l in enumerate(lines):
            state = "loss" if hemi[i] else ("diploid" if dip[i] else ("deep" if deep[i] else "other"))
            per_line.append({"A": sa, "B": sb, "ModelID": l, "lineage": linv[i], "state": state, "relcn_A": g[i],
                             "resid_expr_A": xr[i], "resid_chronos_B": y[i]})
pd.DataFrame(foc).to_csv(OUT / "focus_pairs.tsv", sep="\t", index=False, float_format="%.6g")

# ---------------------------------------------------------------- sensitivity of the title and published pairs
# (1) sex (Model.csv; Unknown and missing as one level) added to the covariates; (2) the diploid group capped above,
# at relCN(A) <= 1.15 on arms with median relCN <= 1.12, so that lines with extra copies of A are left out.
sex = model.reindex(lines)["Sex"].fillna("Unknown")
Xs = np.column_stack([X, pd.get_dummies(sex, drop_first=True, dtype=float).values])
log("sex levels", sex.value_counts().to_dict())


def resid_sex(y):
    ok = np.isfinite(y)
    out = np.full_like(y, np.nan)
    b, *_ = np.linalg.lstsq(Xs[ok], y[ok], rcond=None)
    out[ok] = y[ok] - Xs[ok] @ b
    return out


sens = []
for sa, sb in TITLE + PUBLISHED:
    a, b = sym2e[sa], sym2e[sb]
    y = yr_of(b)
    hemi, dip, deep, g = masks(a, y)
    dip_cap = dip & (g <= 1.15) & (arm_med[e2arm[a]] <= 1.12)
    ys = resid_sex(crispr[cr_c[b]].values)
    for label, yy, d0 in (("sex covariate", ys, dip), ("diploid capped", y, dip_cap)):
        t = stats.ttest_ind(yy[hemi], yy[d0], equal_var=False)
        sens.append({"A": sa, "B": sb, "variant": label, "n_loss": int(hemi.sum()), "n_diploid": int(d0.sum()),
                     "d_loss": yy[hemi].mean() - yy[d0].mean(), "p_two_sided": t.pvalue,
                     "relcn_diploid_mean": float(g[d0].mean())})
pd.DataFrame(sens).to_csv(OUT / "sensitivity_pairs.tsv", sep="\t", index=False, float_format="%.6g")
pd.DataFrame(per_line).to_csv(OUT / "title_pairs_per_line.tsv", sep="\t", index=False, float_format="%.6g")
pd.DataFrame(lin_rows).sort_values(["A", "B", "lineage"]).to_csv(OUT / "lineage_effects.tsv", sep="\t", index=False, float_format="%.6g")

fail = SL[~SL["pass"]]
summ = {
    "n_lines": len(lines), "n_catalogue_pairs": len(pairs), "n_directed_candidates": len(directed), "n_pairs_tested": int(len(P)),
    "n_sl": int(len(SL)), "n_pass": int(SL["pass"].sum()), "n_fail": int(len(fail)),
    "n_sl_deep_support": int(SL["deep_support"].sum()), "n_sl_deep_support_pass": int((SL["deep_support"] & SL["pass"]).sum()),
    "n_pass_mw": int(SL["pass_mw"].sum()), "n_pass_within": int(SL["pass_within"].sum()),
    "n_fail_negative": int((fail["d_loss"] < 0).sum()), "fail_median_d": float(fail["d_loss"].median()),
    "sign_test_p_fail_negative": float(stats.binomtest(int((fail["d_loss"] < 0).sum()), len(fail), 0.5).pvalue),
    "dosage_n_genes": int(len(dos)),
    "dosage_median_pct_linearTPM": float(dos["pct_remaining_linearTPM"].median()),
    "dosage_median_pct_expected": float(dos["pct_expected_from_relcn"].median()),
    "dosage_median_obs_over_expected": float((dos["pct_remaining_linearTPM"] / dos["pct_expected_from_relcn"]).median()),
}
json.dump(summ, open(OUT / "summary.json", "w"), indent=1, sort_keys=True)
log(json.dumps(summ, indent=1, sort_keys=True))
log(pd.DataFrame(foc)[["A", "B", "n_loss", "n_diploid", "d_loss", "lineages_neg", "lineages_tested", "r_expr", "d_rnai", "p_rnai"]].to_string())
log("done")
