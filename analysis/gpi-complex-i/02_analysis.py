#!/usr/bin/env python3
"""Step 02: every regression on the page.

Model (as in the scan that produced the observation): Chronos gene effect ~ call + lineage indicators (lineages with
at least 10 lines in the set analysed, the rest pooled as "Other") + inferred growth rate (z-scored; missing values
filled with the lineage median) + a missing-growth indicator. Ordinary least squares; t is the call coefficient over
its standard error. Covariates are rebuilt within every subset.

Writes results/*.tsv and results/numbers_02.json. Reads DATA/gpi-complex-i/extract/ (step 01).
"""
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

HERE = Path(__file__).resolve().parent
EX = DATA / "gpi-complex-i" / "extract"
RES = HERE / "results"
RES.mkdir(exist_ok=True)
SEED = 20261224
NPERM = 2000
# glycolysis in pathway order, then the pentose phosphate entry enzyme
GLYC = ["SLC2A1", "HK2", "GPI", "PFKP", "ALDOA", "TPI1", "GAPDH", "PGK1", "ENO1", "PKM", "LDHA", "G6PD"]
CE_EXCLUDE = set(GLYC) | {"PGAM1"}
BLOOD = ["Lymphoid", "Myeloid"]

lines = pd.read_csv(EX / "lines.tsv", sep="\t", index_col=0, low_memory=False)
G = pd.read_parquet(EX / "gene_effect.parquet")
G = G.astype(float)
cells = list(G.index)
L = lines.loc[cells].copy()
L["lineage"] = L["OncotreeLineage"].fillna("Unknown")
N = {}


def covars(sub, growth=True):
    """Design matrix (constant first) for the models in index `sub`."""
    lin = lines.loc[sub, "OncotreeLineage"].fillna("Unknown")
    vc = lin.value_counts()
    lin2 = lin.where(lin.map(vc) >= 10, "Other")
    C = pd.get_dummies(lin2, drop_first=True).astype(float)
    C = C[sorted(C.columns)]
    if growth:
        gr = lines.loc[sub, "growth_raw"].astype(float)
        miss = gr.isna()
        gr = gr.groupby(lin2).transform(lambda s: s.fillna(s.median())).fillna(gr.median())
        C["growth"] = ((gr - gr.mean()) / gr.std()).values
        C["gmiss"] = miss.astype(float).values
    C.insert(0, "const", 1.0)
    return C


def fit(y, x, C):
    """OLS of y on x plus the columns of C; returns effect, se, t, p, n_with_call, n."""
    y = np.asarray(y, float)
    x = np.asarray(x, float)
    Cm = np.asarray(C, float)
    ok = np.isfinite(y) & np.isfinite(x) & np.isfinite(Cm).all(axis=1)
    X = np.column_stack([x[ok], Cm[ok]])
    b, *_ = np.linalg.lstsq(X, y[ok], rcond=None)
    r = y[ok] - X @ b
    dof = int(ok.sum()) - np.linalg.matrix_rank(X)
    se = float(np.sqrt((r @ r) / dof * np.linalg.pinv(X.T @ X)[0, 0]))
    t = float(b[0] / se)
    p = float(2 * stats.t.sf(abs(t), dof))
    return dict(effect=float(b[0]), se=se, t=t, p=p, dof=dof, n_call=int(x[ok].sum()), n=int(ok.sum()))


def basis(C):
    U, s, _ = np.linalg.svd(np.asarray(C, float), full_matrices=False)
    return U[:, s > s.max() * 1e-10]


def genome_scan(Y, x, C):
    """Exact OLS t of every column of Y on x given C. Complete columns are vectorised; others are fitted one by one."""
    Q = basis(C)
    x = np.asarray(x, float)
    xr = x - Q @ (Q.T @ x)
    complete = Y.notna().all().values
    Yc = Y.values[:, complete]
    Yr = Yc - Q @ (Q.T @ Yc)
    sxx = xr @ xr
    beta = (xr @ Yr) / sxx
    rss = (Yr ** 2).sum(axis=0) - beta ** 2 * sxx
    dof = len(x) - Q.shape[1] - 1
    t = beta / np.sqrt(rss / dof / sxx)
    out = pd.DataFrame({"gene": Y.columns[complete], "effect": beta, "t": t})
    rest = []
    for g in Y.columns[~complete]:
        f = fit(Y[g].values, x, C)
        rest.append(dict(gene=g, effect=f["effect"], t=f["t"]))
    out = pd.concat([out, pd.DataFrame(rest)], ignore_index=True)
    out = out.sort_values(["t", "gene"]).reset_index(drop=True)
    out["rank"] = np.arange(1, len(out) + 1)
    return out, (Q, Yr, complete)


C0 = covars(cells)
x_unit = L["unit_low"].astype(float).values
x_any = L["any_nduf_low"].astype(float).values
N["n_omics_models"] = int(len(lines))
N["n_cells"] = len(cells)
N["n_genes"] = int(G.shape[1])
N["n_unit"] = int(x_unit.sum())
N["n_unit_other"] = int(len(cells) - x_unit.sum())
N["n_unit_protein"] = int(L["unit_prot_low"].sum())
N["n_unit_genetic"] = int(L["unit_genetic"].sum())
N["n_any_nduf"] = int(x_any.sum())
N["n_lineages_unit"] = int(L.loc[L["unit_low"], "lineage"].nunique())
N["n_unit_in_any"] = int((L["unit_low"] & L["any_nduf_low"]).sum())
N["n_unit_with_ci_gene_loss"] = int((L["unit_low"] & (L["nuclear_nduf_loss"] | L["mtnd_loss"])).sum())
for name in ("ccle", "procan"):
    N[f"n_nduf_proteins_{name}"] = int(lines[f"n_nduf_{name}"].iloc[0])
PS = json.loads((EX / "proteomics_summary.json").read_text())
N["n_nduf_proteins_union"] = len(PS["nduf_union"])
for name in ("ccle", "procan"):
    N[f"prot_n_models_{name}"] = PS[name]["n_models"]
    N[f"prot_n_proteins_{name}"] = PS[name]["n_proteins"]
N["n_glyc_genes"] = len(GLYC)
routes = L.loc[L["unit_low"], "unit_routes"].fillna("")
for name in ("ccle", "procan"):
    N[f"n_unit_called_{name}"] = int(routes.str.contains(f":{name};").sum())
    for g in ("NDUFS4", "NDUFS7", "NDUFV2"):
        N[f"n_unit_called_{g}_{name}"] = int(routes.str.contains(f"{g}:{name};").sum())
N["n_unit_called_procan_only"] = int((routes.str.contains(":procan;") & ~routes.str.contains(":ccle;")).sum())

# the 25 lines
ul = L.loc[L["unit_low"], ["StrippedCellLineName", "lineage", "OncotreePrimaryDisease", "OncotreeSubtype", "unit_routes"]].copy()
ul["GPI_effect"] = G.loc[ul.index, "GPI"].round(4)
ul = ul.sort_values(["lineage", "StrippedCellLineName"])
ul.to_csv(RES / "unit_low_lines.tsv", sep="\t")
lin_counts = ul["lineage"].value_counts()
for lin, k in lin_counts.items():
    N[f"n_unit_lineage_{lin}"] = int(k)
pd.DataFrame({"lineage": lin_counts.index, "n": lin_counts.values}).sort_values(["n", "lineage"], ascending=[False, True]) \
    .to_csv(RES / "unit_low_lineages.tsv", sep="\t", index=False)
hur = re.compile(r"h[uü]rthle|oncocytic", re.I)
txt = lambda df: (df["OncotreeSubtype"].fillna("") + " " + df["OncotreePrimaryDisease"].fillna(""))  # noqa: E731
N["n_unit_thyroid"] = int((ul["lineage"] == "Thyroid").sum())
N["n_unit_hurthle"] = int(txt(ul).str.contains(hur).sum())
N["n_models_hurthle_annotated"] = int(txt(lines).str.contains(hur).sum())

# ---------------------------------------------------------------- headline and glycolytic genes
rows = []
for label, xv in (("unit", x_unit), ("any_nduf", x_any)):
    for g in GLYC:
        f = fit(G[g].values, xv, C0)
        rows.append(dict(set=label, gene=g, **f))
gly = pd.DataFrame(rows)
gly.to_csv(RES / "glycolysis_t.tsv", sep="\t", index=False, float_format="%.6g")
h = gly[(gly.set == "unit") & (gly.gene == "GPI")].iloc[0]
N.update(gpi_effect=h.effect, gpi_se=h.se, gpi_t=h.t, gpi_p=h.p,
         gpi_ci_lo=h.effect - stats.t.ppf(0.975, h.dof) * h.se, gpi_ci_hi=h.effect + stats.t.ppf(0.975, h.dof) * h.se)
for _, r in gly.iterrows():
    N[f"t_{r['set']}_{r['gene']}"] = r.t
    N[f"effect_{r['set']}_{r['gene']}"] = r.effect
N["gpi_median_unit"] = float(G.loc[L["unit_low"], "GPI"].median())
N["gpi_median_other"] = float(G.loc[~L["unit_low"], "GPI"].median())
oth = [g for g in GLYC if g != "GPI"]
N["max_abs_t_unit_other_glyc"] = float(gly[(gly.set == "unit") & gly.gene.isin(oth)].t.abs().max())
N["min_t_unit_other_glyc"] = float(gly[(gly.set == "unit") & gly.gene.isin(oth)].t.min())

# ---------------------------------------------------------------- genome-wide scans
scan_u, (Q0, Yr0, complete0) = genome_scan(G, x_unit, C0)
scan_u.to_csv(RES / "genomewide_unit.tsv", sep="\t", index=False, float_format="%.6g")
scan_a, _ = genome_scan(G, x_any, C0)
scan_a.to_csv(RES / "genomewide_any_nduf.tsv", sep="\t", index=False, float_format="%.6g")
N["gpi_rank_unit"] = int(scan_u.loc[scan_u.gene == "GPI", "rank"].iloc[0])
N["gpi_rank_any_nduf"] = int(scan_a.loc[scan_a.gene == "GPI", "rank"].iloc[0])
N["n_genes_scanned"] = int(len(scan_u))
N["n_genes_complete"] = int(complete0.sum())
N["second_gene_unit"] = str(scan_u.gene.iloc[1])
N["second_t_unit"] = float(scan_u.t.iloc[1])
N["first_gene_any_nduf"] = str(scan_a.gene.iloc[0])
N["first_t_any_nduf"] = float(scan_a.t.iloc[0])
N["gpi_t_scan_unit"] = float(scan_u.loc[scan_u.gene == "GPI", "t"].iloc[0])
for g in ("GAPDH", "PKM", "ENO1"):
    N[f"rank_any_nduf_{g}"] = int(scan_a.loc[scan_a.gene == g, "rank"].iloc[0])

# scan-wide null: permute the 25-line call within lineage groups, record the most negative t over complete genes
rng = np.random.default_rng(SEED)
lin2 = L["lineage"].where(L["lineage"].map(L["lineage"].value_counts()) >= 10, "Other").values
groups = [np.where(lin2 == g)[0] for g in sorted(set(lin2))]
sxx_fn = lambda xr: xr @ xr  # noqa: E731
dof0 = len(cells) - Q0.shape[1] - 1
ss_y = (Yr0 ** 2).sum(axis=0)
min_t = np.empty(NPERM)
for k in range(NPERM):
    xp = x_unit.copy()
    for idx in groups:
        xp[idx] = x_unit[idx][rng.permutation(len(idx))]
    xr = xp - Q0 @ (Q0.T @ xp)
    sxx = sxx_fn(xr)
    beta = (xr @ Yr0) / sxx
    t = beta / np.sqrt((ss_y - beta ** 2 * sxx) / dof0 / sxx)
    min_t[k] = t.min()
pd.DataFrame({"perm": np.arange(1, NPERM + 1), "min_t": min_t}).to_csv(RES / "permutation_min_t.tsv", sep="\t",
                                                                      index=False, float_format="%.6g")
N["nperm"] = NPERM
N["perm_n_le_gpi"] = int((min_t <= N["gpi_t_scan_unit"]).sum())
N["perm_p_scanwide"] = (1 + N["perm_n_le_gpi"]) / (1 + NPERM)
N["perm_min_t_median"] = float(np.median(min_t))
N["perm_min_t_q05"] = float(np.quantile(min_t, 0.05))

# ---------------------------------------------------------------- robustness
rob = []


def add(label, sub, xcol="unit_low", extra=None, gene="GPI", group="CRISPR"):
    sub = list(sub)
    C = covars(sub)
    if extra is not None:
        for k, v in extra.items():
            C[k] = v
    f = fit(G.loc[sub, gene].values, L.loc[sub, xcol].astype(float).values, C)
    rob.append(dict(group=group, analysis=label, gene=gene, **f))
    return f


add("all", cells)
m = L[["PatientID", "EngineeredModel", "CulturedResistanceDrug"]].copy()
m["eng"] = m["EngineeredModel"].notna() & (m["EngineeredModel"].astype(str).str.len() > 0)
m["res"] = m["CulturedResistanceDrug"].notna() & (m["CulturedResistanceDrug"].astype(str).str.len() > 0)
m["pid"] = m["PatientID"].fillna(pd.Series(m.index, index=m.index))
m = m.reset_index().sort_values(["pid", "eng", "res", "ModelID"])
keep = set(m.drop_duplicates("pid")["ModelID"])
add("one_per_patient", [c for c in cells if c in keep])
add("solid_only", [c for c in cells if L.at[c, "lineage"] not in BLOOD])
add("no_thyroid", [c for c in cells if L.at[c, "lineage"] != "Thyroid"])
add("no_thyroid_no_blood", [c for c in cells if L.at[c, "lineage"] not in BLOOD + ["Thyroid"]])
# comparison lines restricted to those with a measurement of NDUFS4, NDUFS7, or NDUFV2 protein (lines without one are
# otherwise counted as not complex I-low)
zc = [f"z_{g}_{d}" for g in ("NDUFS4", "NDUFS7", "NDUFV2") for d in ("ccle", "procan") if f"z_{g}_{d}" in L.columns]
measured = L[zc].notna().any(axis=1) | L["unit_low"]
prof = [c for c in cells if measured[c]]
add("unit_protein_measured_only", prof)
scan_p, _ = genome_scan(G.loc[prof], L.loc[prof, "unit_low"].astype(float).values, covars(prof))
N["n_cells_unit_measured"] = len(prof)
N["n_cells_unit_unmeasured"] = len(cells) - len(prof)
N["gpi_rank_unit_measured_only"] = int(scan_p.loc[scan_p.gene == "GPI", "rank"].iloc[0])
N["n_genes_scanned_unit_measured_only"] = int(len(scan_p))
ce = [g for g in (EX / "common_essentials.txt").read_text().split() if g in G.columns and g not in CE_EXCLUDE]
ce_mean = G[ce].mean(axis=1)
# proteomic noise: share of a line's measured proteins called low, averaged over the proteomic data sets that measured
# it (0 for lines measured in neither), with an indicator for each data set so that coverage is not read as noise
PS = json.loads((EX / "proteomics_summary.json").read_text())
in_c, in_p = L["in_ccle"].astype(bool), L["in_procan"].astype(bool)
n_sets = in_c.astype(int) + in_p.astype(int)
low_share = ((L["nlow_ccle"] / PS["ccle"]["n_proteins"]).where(in_c, 0.0)
             + (L["nlow_procan"] / PS["procan"]["n_proteins"]).where(in_p, 0.0)) / n_sets.clip(lower=1)
noise_extra = {"low_share": ((low_share - low_share.mean()) / low_share.std()).values,
               "in_ccle": in_c.astype(float).values, "in_procan": in_p.astype(float).values,
               "ce_mean": ((ce_mean - ce_mean.mean()) / ce_mean.std()).values}
add("plus_noise_screen_covariates", cells, extra=noise_extra)
add("plus_noise_screen_covariates", cells, gene="GAPDH", extra=noise_extra)
for lin in sorted(L.loc[L["unit_low"], "lineage"].unique()):
    add(f"drop_{lin}", [c for c in cells if L.at[c, "lineage"] != lin], group="leave_one_lineage_out")
add("nuclear_NDUF_loss", cells, xcol="nuclear_nduf_loss", group="genetic")
add("MT-ND_loss", cells, xcol="mtnd_loss", group="genetic")
N["n_common_essentials_used"] = len(ce)

# DEMETER2 RNAi: lineage indicators only (no growth rate for these screens)
D2 = pd.read_parquet(EX / "d2.parquet").astype(float)
LD = lines.loc[D2.index].copy()
LD["lineage"] = LD["OncotreeLineage"].fillna("Unknown")
CD = covars(list(D2.index), growth=False)
for g in ("GPI", "GAPDH"):
    f = fit(D2[g].values, LD["unit_low"].astype(float).values, CD)
    rob.append(dict(group="RNAi", analysis="DEMETER2", gene=g, **f))
okd = D2["GPI"].notna()
N["n_d2_unit_in_crispr"] = int(sum(1 for c in D2.index[okd & LD["unit_low"].values] if c in set(L.index[L["unit_low"]])))
# genome-wide RNAi rank among genes measured in at least 90% of these lines
D2s = D2.loc[:, D2.notna().mean() >= 0.9]
xd = LD["unit_low"].astype(float).values
d2scan = []
for g in D2s.columns:
    f = fit(D2s[g].values, xd, CD)
    d2scan.append(dict(gene=g, effect=f["effect"], t=f["t"], n=f["n"]))
d2scan = pd.DataFrame(d2scan).sort_values(["t", "gene"]).reset_index(drop=True)
d2scan["rank"] = np.arange(1, len(d2scan) + 1)
d2scan.to_csv(RES / "genomewide_unit_demeter2.tsv", sep="\t", index=False, float_format="%.6g")
N["gpi_rank_d2"] = int(d2scan.loc[d2scan.gene == "GPI", "rank"].iloc[0])
N["n_genes_d2_scanned"] = int(len(d2scan))

rob = pd.DataFrame(rob)
rob.to_csv(RES / "robustness.tsv", sep="\t", index=False, float_format="%.6g")
for _, r in rob.iterrows():
    key = f"{r['group']}__{r['analysis']}__{r['gene']}"
    N[f"t__{key}"] = r.t
    N[f"effect__{key}"] = r.effect
    N[f"n__{key}"] = r.n
    N[f"ncall__{key}"] = r.n_call
    N[f"p__{key}"] = r.p
lolo = rob[rob.group == "leave_one_lineage_out"]
N["lolo_max_t"] = float(lolo.t.max())
N["lolo_min_t"] = float(lolo.t.min())
N["lolo_max_t_lineage"] = str(lolo.loc[lolo.t.idxmax(), "analysis"]).replace("drop_", "")

# ---------------------------------------------------------------- continuous complex I protein score
cont = []
for name in ("ccle", "procan"):
    sub = [c for c in cells if np.isfinite(L.at[c, f"ndufz_{name}"])]
    C = covars(sub)
    for g in GLYC:
        f = fit(G.loc[sub, g].values, L.loc[sub, f"ndufz_{name}"].values, C)
        cont.append(dict(dataset=name, gene=g, **f))
    # the same with the 25-line call removed, so the score is tested on lines that were not called
    sub2 = [c for c in sub if not L.at[c, "unit_low"]]
    f = fit(G.loc[sub2, "GPI"].values, L.loc[sub2, f"ndufz_{name}"].values, covars(sub2))
    cont.append(dict(dataset=f"{name}_without_unit_lines", gene="GPI", **f))
cont = pd.DataFrame(cont)
cont.to_csv(RES / "continuous_score.tsv", sep="\t", index=False, float_format="%.6g")
for _, r in cont.iterrows():
    N[f"cont_t_{r['dataset']}_{r['gene']}"] = r.t
    N[f"cont_n_{r['dataset']}_{r['gene']}"] = r.n
N["n_ccle_and_procan"] = int(sum(1 for c in cells if np.isfinite(L.at[c, "ndufz_ccle"]) and np.isfinite(L.at[c, "ndufz_procan"])))
both = [c for c in cells if np.isfinite(L.at[c, "ndufz_ccle"]) and np.isfinite(L.at[c, "ndufz_procan"])]
N["r_ndufz_ccle_procan"] = float(np.corrcoef(L.loc[both, "ndufz_ccle"], L.loc[both, "ndufz_procan"])[0, 1])

# ---------------------------------------------------------------- what the calls mean at the protein level
pc = []
for name in ("ccle", "procan"):
    meas = L[np.isfinite(L[f"ndufz_other_{name}"])]
    # score: mean z of the complex I subunits other than NDUFS4, NDUFS7 and NDUFV2, so that the 25-line call
    # (made on those three) is not compared with itself
    for call in ("unit_low", "nuclear_nduf_loss", "mtnd_loss"):
        a = meas.loc[meas[call], f"ndufz_other_{name}"]
        b = meas.loc[~meas[call], f"ndufz_other_{name}"]
        if len(a) == 0:
            continue
        u = stats.mannwhitneyu(a, b, alternative="two-sided")
        pc.append(dict(dataset=name, call=call, score="other_subunits",
                       n_call=len(a), n_other=len(b), median_call=float(a.median()), median_other=float(b.median()),
                       p_mannwhitney=float(u.pvalue)))
pc = pd.DataFrame(pc)
pc.to_csv(RES / "protein_checks.tsv", sep="\t", index=False, float_format="%.6g")
for _, r in pc.iterrows():
    k = f"{r['dataset']}_{r['call']}"
    N[f"pc_ncall_{k}"] = int(r.n_call)
    N[f"pc_median_call_{k}"] = r.median_call
    N[f"pc_median_other_{k}"] = r.median_other
    N[f"pc_p_{k}"] = r.p_mannwhitney

# per-line table for the figures (screened lines only)
out = L[["lineage", "unit_low", "any_nduf_low", "nuclear_nduf_loss", "mtnd_loss", "ndufz_ccle", "ndufz_procan",
         "ndufz_other_ccle", "ndufz_other_procan"]].copy()
for g in ("GPI", "GAPDH", "TPI1"):
    out[g] = G[g]
    out[f"{g}_lineage_centered"] = G[g] - G[g].groupby(L["lineage"]).transform("mean")
out.sort_index().to_csv(RES / "lines_gpi.tsv", sep="\t", float_format="%.6g")

clean = {k: (v.item() if hasattr(v, "item") else v) for k, v in N.items()}
(RES / "numbers_02.json").write_text(json.dumps(clean, indent=1, sort_keys=True) + "\n")
print(json.dumps({k: clean[k] for k in ("n_cells", "n_unit", "gpi_effect", "gpi_t", "gpi_rank_unit", "n_any_nduf",
                                         "t_any_nduf_GPI", "t_any_nduf_GAPDH", "perm_p_scanwide", "gpi_rank_d2")}, indent=1))
print(rob[["group", "analysis", "gene", "n_call", "n", "effect", "t"]].round(3).to_string(index=False))
print(cont[["dataset", "gene", "n", "t"]].round(3).to_string(index=False))
print(pc.round(3).to_string(index=False))
print(scan_u.head(5).round(3).to_string(index=False))
print(scan_a.head(5).round(3).to_string(index=False))
print(d2scan.head(5).round(3).to_string(index=False))
