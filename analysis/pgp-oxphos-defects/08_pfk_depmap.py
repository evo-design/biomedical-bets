"""Step 08 (Figure 3). Are cancer cell lines with low complex I protein more dependent on PFKP, and not on PFKL or PFKM?
(DepMap 24Q4 Chronos gene effects, ProCan-DepMapSanger proteomics, DepMap RNA.)

Main test (the method of step 03, so that Figures 2D and 3D report the same comparison):
complex I score = mean z score (z per protein across lines) of the MitoCarta3.0 complex I subunits measured in a line
(at least 10), centred within lineage (lineages with at least 5 lines; others pooled). Lines with CRISPR data whose
centred score is in the lowest 15% are complex I-low. Gene effects are ranked across lines, the ranks centred within
lineage, and complex I-low lines compared with the rest by one-sided Mann-Whitney tests.
- Positive control: complex I genes (mean gene effect) should be less essential in complex I-low lines.
- Base rate: the fraction of all genes with one-sided p < 0.05 in the more-essential direction, and PFKP's rank.
Sensitivity: 10% and 25% cut-offs; Spearman correlation of the centred complex I score with the centred ranks; two
other residualisations (complex I score rank-centred within lineage without pooling; raw gene effects mean-centred
within lineage). Isoform supply: mRNA of the three isoforms in HAP1 (ACH-002475) and K562 (ACH-000551), PFKP mRNA in
complex I-low lines, and PFKP's share of PFK-1 mRNA.

Outputs: results/pfk_depmap.json; results/pfk_depmap_isoforms.tsv (gene effects per line with the complex I call).
"""
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, spearmanr

from common import DEPMAP, HGNC, ISOFORMS, PROCAN, RES, dump, mitopathways
from common import PFK_GENES as GENES

LOW_Q, MIN_PROT, MIN_LIN = 0.15, 10, 5
HAP1, K562 = "ACH-002475", "ACH-000551"

model = pd.read_csv(DEPMAP / "Model.csv", usecols=["ModelID", "SangerModelID", "OncotreeLineage", "CellLineName"])
for mid, name in ((HAP1, "HAP1"), (K562, "K-562")):
    got = model.loc[model.ModelID == mid, "CellLineName"].tolist()
    if got != [name]:
        raise RuntimeError(f"{mid} is {got}, expected {name}")
sid2mid = dict(zip(model.SangerModelID.dropna(), model.ModelID[model.SangerModelID.notna()]))
lin = model.set_index("ModelID").OncotreeLineage

# ProCan matrix: rows "SIDM...;name", columns "UniProt;ENTRY_HUMAN"; map to DepMap ModelID and HGNC symbol
pc = pd.read_csv(PROCAN, sep="\t", index_col=0)
pc.index = [sid2mid.get(str(i).split(";")[0]) for i in pc.index]
pc = pc[pd.notna(pc.index)]
pc = pc[~pd.Index(pc.index).duplicated()]
hg = pd.read_csv(HGNC, sep="\t", dtype=str, usecols=["symbol", "uniprot_ids"])
u2s = {}
for s, u in zip(hg.symbol, hg.uniprot_ids.fillna("")):
    for uu in u.split("|"):
        if uu:
            u2s[uu] = s
pc.columns = [u2s.get(c.split(";")[0], c) for c in pc.columns]
pc = pc.loc[:, ~pd.Index(pc.columns).duplicated()]
CIsym = mitopathways()["CI_subunits"]
CIp = [s for s in CIsym if s in pc.columns]
z = (pc[CIp] - pc[CIp].mean()) / pc[CIp].std()
sc_raw = z.mean(axis=1)[z.notna().sum(axis=1) >= MIN_PROT]


def lingroups(ix):
    lab = lin.reindex(ix).fillna("NA")
    vc = lab.value_counts()
    return lab.where(lab.map(vc) >= MIN_LIN, "other")


sc = sc_raw - sc_raw.groupby(lingroups(sc_raw.index)).transform("mean")

ge = pd.read_csv(DEPMAP / "CRISPRGeneEffect.csv", index_col=0)
sym = {c: c.split(" (")[0] for c in ge.columns}
col = {g: f"{g} ({e})" for g, e in GENES.items()}
for g, c in col.items():
    if c not in ge.columns:
        raise RuntimeError(f"{c} not in CRISPRGeneEffect")
common = sc.index.intersection(ge.index).sort_values()
sc = sc.loc[common]
low = sc <= sc.quantile(LOW_Q)


def rres(v):
    v = v.dropna()
    r = v.rank()
    return r - r.groupby(lingroups(v.index)).transform("mean")


def mw_less(v, lw):
    lw = lw.reindex(v.index)
    return float(mannwhitneyu(v[lw], v[~lw], alternative="less").pvalue)


out = {"n_lines": int(len(common)), "n_low": int(low.sum()), "n_rest": int((~low).sum()), "n_ci_proteins": len(CIp),
       "low_quantile": LOW_Q, "n_lineage_groups": int(lingroups(common).nunique())}
CIg = [c for c in ge.columns if sym[c] in set(CIsym)]
out["n_ci_genes_crispr"] = len(CIg)
v = rres(ge.loc[common, CIg].mean(axis=1))
lw = low.reindex(v.index)
out["control_ci_less_essential_p"] = float(mannwhitneyu(v[lw], v[~lw], alternative="greater").pvalue)

for g in GENES:
    raw = ge.loc[common, col[g]]
    v = rres(raw)
    lw = low.reindex(v.index)
    r = {"p_more_essential_in_low": mw_less(v, low),
         "p_less_essential_in_low": float(mannwhitneyu(v[lw], v[~lw], alternative="greater").pvalue),
         "raw_median_low": float(raw[low].median()), "raw_median_rest": float(raw[~low].median()),
         "raw_mean_low": float(raw[low].mean()), "raw_mean_rest": float(raw[~low].mean())}
    for q in (0.10, 0.25):
        lq = sc <= sc.quantile(q)
        r[f"p_more_essential_cut{int(q * 100)}"] = mw_less(v, lq)
        r[f"n_low_cut{int(q * 100)}"] = int(lq.sum())
    rho, p = spearmanr(sc.reindex(v.index), v)
    r["spearman_rho_ci_score"] = float(rho)
    r["spearman_p_ci_score"] = float(p)
    out[g] = r

# base rate over all genes and PFKP's rank
R = ge.loc[common]
Rr = R.rank()
Rr = Rr - Rr.groupby(lingroups(R.index)).transform("mean")
L = low.reindex(Rr.index).values
p_lo = mannwhitneyu(Rr.values[L], Rr.values[~L], alternative="less", axis=0, nan_policy="omit").pvalue
out["baserate_p_more_essential_lt_0.05"] = float(np.nanmean(p_lo < 0.05))
out["n_genes_baserate"] = int(np.isfinite(p_lo).sum())
for g in ISOFORMS:
    out[g]["rank_among_genes"] = int((p_lo < out[g]["p_more_essential_in_low"]).sum() + 1)

# alternative residualisations
# (a) complex I score ranked and centred within lineage (no pooling; lines without a lineage dropped), outcome ranks
#     centred within lineage
cm2 = common[lin.reindex(common).notna().values]
L2 = lin.reindex(cm2)
s2 = sc_raw.loc[cm2].rank()
s2 = s2 - s2.groupby(L2).transform("mean")
low2 = s2 <= s2.quantile(LOW_Q)
alt = {"rankcentred_no_pooling": {"n_lines": int(len(cm2)), "n_low": int(low2.sum())},
       "meancentred_raw_effects": {}}
pc2 = ge.loc[cm2, CIg].mean(axis=1).rank()
pc2 = pc2 - pc2.groupby(L2).transform("mean")
alt["rankcentred_no_pooling"]["control_p"] = float(
    mannwhitneyu(pc2[low2], pc2[~low2], alternative="greater").pvalue)
for g in ISOFORMS:
    y = ge.loc[cm2, col[g]].rank()
    y = y - y.groupby(L2).transform("mean")
    alt["rankcentred_no_pooling"][g] = float(mannwhitneyu(y[low2], y[~low2], alternative="less").pvalue)
# (b) same complex I call as the main test, gene effects mean-centred within lineage (pooled small lineages)
grp = lingroups(common)
for g in ISOFORMS:
    y = ge.loc[common, col[g]]
    y = y - y.groupby(grp).transform("mean")
    alt["meancentred_raw_effects"][g] = float(mannwhitneyu(y[low], y[~low], alternative="less").pvalue)
    # no lineage adjustment at all
    yr = ge.loc[common, col[g]]
    alt.setdefault("unadjusted", {})[g] = float(mannwhitneyu(yr[low], yr[~low], alternative="less").pvalue)
out["alt_residualisations"] = alt

# ------------------------------------------------------------------ isoform mRNA (log2 TPM + 1)
fx = DEPMAP / "OmicsExpressionProteinCodingGenesTPMLogp1.csv"
hdr = pd.read_csv(fx, nrows=0).columns
xcols = {g: f"{g} ({GENES[g]})" for g in ISOFORMS}
for g, c in xcols.items():
    if c not in hdr:
        raise RuntimeError(f"{c} not in the expression matrix")
X = pd.read_csv(fx, usecols=[hdr[0]] + list(xcols.values()), index_col=0)
X.columns = [c.split(" (")[0] for c in X.columns]
if X.index.duplicated().any():
    raise RuntimeError("duplicate lines in the expression matrix")
expr = {}
for mid, name in ((HAP1, "HAP1"), (K562, "K562")):
    if mid not in X.index:
        raise RuntimeError(f"{name} has no RNA data")
    expr[name] = {g: {"log2tpm1": float(X.at[mid, g]), "pct_among_lines": float((X[g] < X.at[mid, g]).mean())}
                  for g in ISOFORMS}
    tpm = (2 ** X.loc[mid] - 1)
    expr[name]["PFKP_share"] = float(tpm["PFKP"] / tpm.sum())
expr["n_lines_rna"] = int(len(X))
xc = X.reindex(common)
has = xc.notna().all(axis=1)
xl, xr = xc.loc[has & low, "PFKP"], xc.loc[has & ~low, "PFKP"]
expr["PFKP_mrna_low_median"] = float(xl.median())
expr["PFKP_mrna_rest_median"] = float(xr.median())
expr["PFKP_mrna_p_twosided"] = float(mannwhitneyu(xl, xr, alternative="two-sided").pvalue)
expr["n_low_with_rna"] = int(len(xl))
tp = 2 ** X - 1
share = tp["PFKP"] / tp.sum(axis=1)
eff = ge[col["PFKP"]]
cm = share.index.intersection(eff.dropna().index)
rho, p = spearmanr(share.loc[cm], eff.loc[cm])
expr["PFKP_share_vs_effect_all_lines"] = {"rho": float(rho), "p": float(p), "n": int(len(cm))}
# complex I-low test within halves of PFKP's mRNA share (main-test ranks)
v = rres(ge.loc[common, col["PFKP"]])
sh = share.reindex(v.index)
med = sh.median()
for lab, m in (("high_share", sh > med), ("low_share", sh <= med)):
    vv = v[m.fillna(False)]
    expr[f"PFKP_ci_low_p_{lab}"] = mw_less(vv, low)
    expr[f"n_{lab}"] = int(len(vv))
    expr[f"n_low_{lab}"] = int(low.reindex(vv.index).sum())
out["expression"] = expr
dump(out, "pfk_depmap.json")

tab = pd.DataFrame({"ModelID": common, "lineage": lin.reindex(common).values, "ci_score_centred": sc.values,
                    "ci_low": low.values})
for g in ISOFORMS:
    tab[f"{g}_gene_effect"] = ge.loc[common, col[g]].values
tab.to_csv(RES / "pfk_depmap_isoforms.tsv", sep="\t", index=False, float_format="%.5g")
print({k: v for k, v in out.items() if k not in ("expression", "alt_residualisations")})
print("alt", alt)
print("expr", expr)
print("done")
