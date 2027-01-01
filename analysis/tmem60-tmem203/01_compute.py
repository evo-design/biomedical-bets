#!/usr/bin/env python3
"""Step 01: every computation behind the TMEM60 bet. Writes results/*.tsv and results/numbers_01.json.

1. DepMap 24Q4 integrated Chronos (Broad Avana and Sanger KY screens combined): Spearman partners of TMEM60, TMEM203
   and JKAMP across all screened lines; lineage-adjusted partial correlations; GLS-whitened co-essentiality; effect sizes.
2. DepMap 24Q4 screen-level Chronos, fitted separately for each library: KY (Sanger) and Avana (Broad), including
   lines screened only with KY.
3. Sanger Project Score (Sanger processing), including lines never screened with Avana.
4. RNAi (DEMETER2) and tumour organoid CRISPR screens.
5. Human reference interactome (HuRI): yeast two-hybrid partners of TMEM60 and their co-dependency ranks.
"""
import json
import re
import zipfile

import numpy as np
import pandas as pd
from scipy import stats

from common import (DEP, DL, FOCAL, HGNC, PARTNERS, RES, complete_matrix, gls_whiten, read_depmap_matrix, row_table,
                    spearman_row, strip_cols, unit_rows)

RES.mkdir(exist_ok=True)
out = {}
G3 = [FOCAL] + PARTNERS
PAIRS = [("TMEM60", "TMEM203"), ("TMEM60", "JKAMP"), ("TMEM203", "JKAMP")]
CONTEXT = ["TMEM185A", "TMEM185B", "WLS", "XPR1", "KIDINS220"]


def spear(d, a, b):
    d = d[[a, b]].dropna()
    r, p = stats.spearmanr(d[a], d[b])
    return float(r), float(p), int(len(d))


def partial_lineage(d, a, b, lin):
    """Spearman partial correlation: ranks of a and b residualised on an intercept and lineage indicators."""
    d = d[[a, b]].dropna()
    X = np.column_stack([np.ones(len(d)),
                         pd.get_dummies(lin.reindex(d.index).fillna("-"), drop_first=True, dtype=float).values])
    ya, yb = d[a].rank().values, d[b].rank().values
    ea = ya - X @ np.linalg.lstsq(X, ya, rcond=None)[0]
    eb = yb - X @ np.linalg.lstsq(X, yb, rcond=None)[0]
    r = float(np.corrcoef(ea, eb)[0, 1])
    dfree = len(d) - np.linalg.matrix_rank(X) - 1
    t = r * np.sqrt(dfree / (1 - r * r))
    return r, float(2 * stats.t.sf(abs(t), dfree)), int(len(d))


def put_pairs(prefix, d):
    for a, b in PAIRS:
        r, p, n = spear(d, a, b)
        out[f"{prefix}_{a}_{b}_rho"], out[f"{prefix}_{a}_{b}_p"], out[f"{prefix}_{a}_{b}_n"] = r, p, n


def put_rank(prefix, t, names):
    for g in names:
        r = t[t.gene == g]
        if len(r) != 1:
            raise KeyError(f"{prefix}: {g} not in row")
        out[f"{prefix}_{g}_rank"] = int(r["rank"].iloc[0])
        out[f"{prefix}_{g}_rho"] = float(r.rho.iloc[0])


model = pd.read_csv(DEP / "Model.csv", usecols=["ModelID", "CellLineName", "StrippedCellLineName",
                                                "OncotreeLineage"]).set_index("ModelID")
lin = model.OncotreeLineage

# ---------------------------------------------------------------- 1. DepMap 24Q4 integrated Chronos
ge = read_depmap_matrix(DEP / "CRISPRGeneEffect.csv").sort_index()
out["dm_n_lines"] = int(ge.shape[0])
for a, b in PAIRS:
    r, p, n = spear(ge, a, b)
    out[f"dm_{a}_{b}_rho"], out[f"dm_{a}_{b}_p"], out[f"dm_{a}_{b}_n"] = r, p, n
    r, p, n = partial_lineage(ge, a, b, lin)
    out[f"dm_lin_{a}_{b}_rho"], out[f"dm_lin_{a}_{b}_p"] = r, p
rows = {}
for g in G3:
    t, nl = spearman_row(ge, g)
    rows[g] = t
    out[f"dm_row_{g}_n_partners"] = int(len(t))
    out[f"dm_row_{g}_top5"] = t.gene.head(5).tolist()
    put_rank(f"dm_row_{g}", t, [x for x in G3 if x != g] + (CONTEXT if g == FOCAL else []))
rows[FOCAL].to_csv(RES / "depmap_tmem60_row.tsv", sep="\t", index=False, float_format="%.6g")
out["dm_row_TMEM60_third_gene"] = rows[FOCAL].gene.iloc[2]
out["dm_row_TMEM60_third_rho"] = float(rows[FOCAL].rho.iloc[2])
# GLS-whitened co-essentiality (structure shared across lines removed)
genes, M = complete_matrix(ge)
A = unit_rows(gls_whiten(M))
for g in G3:
    t = row_table(A, genes, g)
    for p in [x for x in G3 if x != g]:
        r = t[t.gene == p].iloc[0]
        out[f"gls_{g}_{p}_z"], out[f"gls_{g}_{p}_rank"] = float(r.z), int(r["rank"])
    if g == FOCAL:
        out["gls_TMEM60_n_partners"] = int(len(t))
        out["gls_TMEM60_top5"] = t.gene.head(5).tolist()
        out["gls_TMEM60_third_z"] = float(t.z.iloc[2])
        t.to_csv(RES / "depmap_tmem60_gls_row.tsv", sep="\t", index=False, float_format="%.6g")
del A, M
# effect sizes
for g in G3:
    v = ge[g].dropna()
    out[f"eff_{g}_median"] = float(v.median())
    out[f"eff_{g}_n_below_m05"] = int((v < -0.5).sum())
    out[f"eff_{g}_n"] = int(len(v))
ge[G3].to_csv(RES / "lines_integrated.tsv", sep="\t", float_format="%.6g")

# ---------------------------------------------------------------- 2. screen-level Chronos by library
smap = pd.read_csv(DL / "depmap_24q4" / "CRISPRScreenMap.csv").set_index("ScreenID")
lib = pd.Series([s.split(".")[-1][:2] for s in smap.index], index=smap.index)
out["screens_by_library"] = {k: int(v) for k, v in sorted(lib.value_counts().items())}
av_models = set(smap.ModelID[lib == "AV"])
s = pd.read_csv(DL / "depmap_24q4" / "ScreenGeneEffect.csv", index_col=0)
s.columns = strip_cols(s.columns)
s = s.loc[:, ~s.columns.duplicated(keep=False)]
per_lib = {}
for L in ["KY", "AV"]:
    sids = [i for i in s.index if i in lib.index and lib[i] == L]
    sub = s.loc[sids].copy()
    sub["ModelID"] = smap.loc[sids, "ModelID"].values
    per_lib[L] = sub.groupby("ModelID").mean().sort_index()
del s
ky, av = per_lib["KY"], per_lib["AV"]
out["ky_n_models"] = int(ky.shape[0])
out["av_n_models"] = int(av.shape[0])
put_pairs("ky", ky)
put_pairs("av", av)
ky_only = ky.loc[[m for m in ky.index if m not in av_models]]
out["kyonly_n_models"] = int(ky_only.shape[0])
out["kyonly_n_in_integrated"] = int(ky_only.index.isin(ge.index).sum())  # lines also in the integrated matrix
put_pairs("kyonly", ky_only)
for tag, mat in (("ky", ky), ("kyonly", ky_only)):
    t, nl = spearman_row(mat, FOCAL)
    out[f"{tag}_row_n_partners"] = int(len(t))
    out[f"{tag}_row_top5"] = t.gene.head(5).tolist()
    put_rank(f"{tag}_row", t, PARTNERS)
    t.to_csv(RES / f"{tag}_tmem60_row.tsv", sep="\t", index=False, float_format="%.6g")
pd.concat({"KY": ky[G3], "AV": av[G3]}, names=["library", "ModelID"]).to_csv(
    RES / "lines_by_library.tsv", sep="\t", float_format="%.6g")
del per_lib, ky, av, ky_only

# ---------------------------------------------------------------- 3. Sanger Project Score
with zipfile.ZipFile(DL / "projectscore" / "essentiality_matrices.zip") as z:
    with z.open("EssentialityMatrices/01_corrected_logFCs.tsv") as fh:
        ps = pd.read_csv(fh, sep="\t", index_col=0)
t_ps = ps.T.apply(pd.to_numeric, errors="coerce")
t_ps = t_ps.loc[:, ~t_ps.columns.duplicated(keep=False)].sort_index()
out["ps_n_lines"] = int(t_ps.shape[0])
put_pairs("ps", t_ps)


def norm(x):
    return re.sub("[^A-Z0-9]", "", str(x).upper())


name2model = {}
for mid, r in model.sort_index().iterrows():
    for nm in (r.CellLineName, r.StrippedCellLineName):
        if isinstance(nm, str):
            name2model.setdefault(norm(nm), mid)
# Project Score names that DepMap writes differently. A2780ADR and A2780cis are drug-resistant derivatives of A2780
# and count with their parent line; the two HT-29 entries are separate screens of HT-29.
PS_ALIAS = {"HT-29v1.0": "HT-29", "HT-29v1.1": "HT-29", "U251": "U-251 MG", "OVCAR-3": "NIH:OVCAR-3",
            "SCC90": "UPCI-SCC-090", "NCI-H3118": "H3118", "A2780ADR": "A2780", "A2780cis": "A2780"}
# hTERT-RPE-1 itself is not a DepMap model, but the Broad screened single-cell sublines of it (RPE1-ss*), so it
# counts as having a Broad screen.
PS_BROAD_RELATED = {"hTERT-RPE-1"}
mapped = pd.Series({c: name2model.get(norm(PS_ALIAS.get(c, c))) for c in t_ps.index})
unmapped = sorted(c for c in t_ps.index if mapped[c] is None)
if sorted(set(unmapped) - PS_BROAD_RELATED):
    raise RuntimeError(f"Project Score lines without a DepMap match: {sorted(set(unmapped) - PS_BROAD_RELATED)}")
if not all(name2model.get(norm(v)) for v in PS_ALIAS.values()):
    raise RuntimeError("a Project Score alias does not name a DepMap model")
out["ps_n_unmapped"] = len(unmapped)
out["ps_n_alias"] = len(PS_ALIAS)
nonav = [c for c in t_ps.index if c not in PS_BROAD_RELATED and mapped[c] not in av_models]
out["ps_nonav_n_lines"] = int(len(nonav))
put_pairs("psnonav", t_ps.loc[nonav])
for g in G3:
    t, nl = spearman_row(t_ps, g)
    put_rank(f"ps_row_{g}", t, [x for x in G3 if x != g])
    out[f"ps_row_{g}_n_partners"] = int(len(t))
    if g == FOCAL:
        t.to_csv(RES / "ps_tmem60_row.tsv", sep="\t", index=False, float_format="%.6g")
del ps, t_ps

# ---------------------------------------------------------------- 4a. RNAi (DEMETER2 combined)
d2 = pd.read_csv(DL / "demeter2" / "D2_combined_gene_dep_scores.csv", index_col=0)
d2.index = strip_cols(d2.index)
d2 = d2.T
put_pairs("rnai", d2[[g for g in G3]])
del d2

# ---------------------------------------------------------------- 4b. tumour organoid CRISPR screens
with zipfile.ZipFile(DL / "organoids" / "41586_2026_10830_MOESM3_ESM.zip") as z:
    with z.open("supplementary_table_6_revision.csv") as fh:
        org = pd.read_csv(fh, sep=r"\s+", usecols=["sample_ID", "gene", "LFC"])
O = org.pivot_table(index="sample_ID", columns="gene", values="LFC", aggfunc="mean").sort_index()
del org
out["org_n_samples"] = int(O.shape[0])
put_pairs("org", O)
t, nl = spearman_row(O, FOCAL)
put_rank("org_row", t, PARTNERS)
out["org_row_n_partners"] = int(len(t))
del O

# ---------------------------------------------------------------- 5. HuRI yeast two-hybrid partners
hg = pd.read_csv(HGNC, sep="\t", usecols=["symbol", "ensembl_gene_id"], dtype=str).dropna()
e2s = dict(zip(hg.ensembl_gene_id, hg.symbol))
hu = pd.read_csv(DL / "huri" / "HuRI.tsv", sep="\t", header=None, names=["a", "b"])
hu["A"] = hu.a.map(e2s)
hu["B"] = hu.b.map(e2s)
out["huri_n_pairs"] = int(len(hu))
partners = {}
for g in G3:
    p = set(hu.loc[hu.A == g, "B"].dropna()) | set(hu.loc[hu.B == g, "A"].dropna())
    p.discard(g)
    partners[g] = p
    out[f"huri_{g}_n_partners"] = int(len(p))
out["huri_TMEM60_TMEM203"] = "TMEM203" in partners["TMEM60"]
out["huri_TMEM60_JKAMP"] = "JKAMP" in partners["TMEM60"]
out["huri_TMEM203_JKAMP"] = "JKAMP" in partners["TMEM203"]
t = rows[FOCAL]
hp = t[t.gene.isin(partners[FOCAL])].sort_values("rank")
out["huri_TMEM60_partners_in_depmap"] = int(len(hp))
out["huri_TMEM60_best_ranks"] = [[g, int(r)] for g, r in zip(hp.gene.head(3), hp["rank"].head(3))]
others = t[~t.gene.isin(partners[FOCAL])]
out["huri_TMEM60_mwu_p_greater"] = float(stats.mannwhitneyu(hp.rho, others.rho, alternative="greater").pvalue)
hp.to_csv(RES / "huri_tmem60_partners_depmap_rank.tsv", sep="\t", index=False, float_format="%.6g")

(RES / "numbers_01.json").write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
print(json.dumps(out, indent=1, sort_keys=True))
print("DONE", flush=True)
