"""Step 02: which cell compartments carry SenMayo, CDKN2A, CDKN1A, and GLB1 transcripts in Tabula Sapiens (10 GB; SLURM),
and which SenMayo genes are myeloid-expressed.

Raw counts of every cell are normalized to counts per million; for each tissue with at least 1,500 cells, the share of
each metric's summed normalized expression held by myeloid, lymphoid, stromal or endothelial, and parenchymal or
epithelial cells (assigned from the cell-type name), and the fraction of cells that are myeloid. Cells carrying only
the generic label "leukocyte" are immune cells of unresolved lineage; they are kept in the tissue totals but assigned
to neither the myeloid nor the lymphoid compartment, and an organ in which most immune cells are unresolved is left out
of the summaries. Summaries are medians over the remaining solid organs (blood, bone marrow, lymph node, spleen, and
thymus excluded); the myeloid medians are also given over all solid organs (ts_sens_allsolid_*).
The same share is computed for each gene of the senescence score: the myeloid share of its transcripts in each
summarized organ, and the median over the organs in which the gene is detected. A gene counts as myeloid-expressed when
that median is at least MYELOID_SHARE_MIN (one half); step 03 drops these genes in a sensitivity score.
Outputs: results/ts_shares_by_tissue.tsv, results/ts_senmayo_gene_myeloid_share.tsv, results/numbers_02.json.
"""
import re

import anndata as ad
import h5py
import numpy as np
import pandas as pd

from common import (MYELOID_SHARE_MIN, RESULTS, SENESCENCE, TS_GENE_SHARE, TS_H5AD, TS_MAX_UNRESOLVED_IMMUNE,
                    TS_MIN_CELLS, TS_NONSOLID, dump, pct)

SETS = {"SenMayo": SENESCENCE, "CDKN2A": ["CDKN2A"], "CDKN1A": ["CDKN1A"], "GLB1": ["GLB1"]}
COMPS = ["Myeloid", "Lymphoid", "Immune_unresolved", "Stromal_Endothelial", "Parenchymal_Epithelial"]


def compartment(cell_type):
    s = str(cell_type).lower()
    if s == "leukocyte":   # generic immune label without a lineage (most such cells are in the tongue)
        return "Immune_unresolved"
    if re.search(r"macrophage|kupffer|microglia|monocyte|myeloid|dendritic|granulocyte|neutrophil|basophil|mast|"
                 r"langerhans|hofbauer", s):
        return "Myeloid"
    # word-anchored so that names such as "myofibroblast cell", "club cell", "goblet cell", "tuft cell", and
    # "fat cell" are not read as T or B cells
    if re.search(r"\bt cell|\bb cell|\bnk cell|natural killer|lymphocyte|plasma cell|plasmablast|thymocyte|\bcd4|"
                 r"\bcd8|regulatory t|t follicular|innate lymphoid", s):
        return "Lymphoid"
    if re.search(r"endothelial|fibroblast|stromal|mesenchymal|pericyte|smooth muscle|adventitial|adipocyte|"
                 r"\bfat cell|chondrocyte|stellate|myofibroblast", s):
        return "Stromal_Endothelial"
    return "Parenchymal_Epithelial"


a = ad.read_h5ad(TS_H5AD, backed="r")
obs = a.obs[["cell_type", "tissue_in_publication"]].copy()
sym = np.array([s.upper() for s in a.raw.var["feature_name"].astype(str)])
a.file.close()
cols = {k: np.isin(sym, v) for k, v in SETS.items()}
found = {k: int(v.sum()) for k, v in cols.items()}
if found != {k: len(v) for k, v in SETS.items()}:
    raise RuntimeError(f"genes not found (or found twice) in Tabula Sapiens: {found}")
gmap = np.full(len(sym), -1)   # column of the raw matrix -> index of the senescence-score gene (-1 for other genes)
for j, gname in enumerate(SENESCENCE):
    gmap[np.flatnonzero(sym == gname)[0]] = j
G = len(SENESCENCE)

with h5py.File(TS_H5AD, "r") as f:
    X = f["raw/X"]
    indptr = X["indptr"][:]
    N = len(indptr) - 1
    tot = np.zeros(N)
    val = {k: np.zeros(N) for k in SETS}
    gmat = np.zeros((N, G))
    step = 20000
    for s in range(0, N, step):
        e = min(N, s + step)
        lo, hi = indptr[s], indptr[e]
        d = X["data"][lo:hi].astype(np.float64)
        ix = X["indices"][lo:hi]
        rows = np.repeat(np.arange(e - s), np.diff(indptr[s:e + 1]))
        tot[s:e] = np.bincount(rows, weights=d, minlength=e - s)
        for k in SETS:
            mk = cols[k][ix]
            val[k][s:e] = np.bincount(rows[mk], weights=d[mk], minlength=e - s)
        gi = gmap[ix]
        mk = gi >= 0
        gmat[s:e] = np.bincount(rows[mk] * G + gi[mk], weights=d[mk], minlength=(e - s) * G).reshape(e - s, G)
if len(obs) != N:
    raise RuntimeError("cell count mismatch between obs and raw/X")

obs["comp"] = obs.cell_type.astype(str).map(compartment)
obs["tis"] = obs.tissue_in_publication.astype(str)
tot = np.maximum(tot, 1)
rows, grows = [], []
for t, g in obs.groupby("tis", observed=True):
    if len(g) < TS_MIN_CELLS:
        continue
    ii = np.where(obs.tis.to_numpy() == t)[0]
    cc = obs.comp.to_numpy()[ii]
    n_imm = int(np.isin(cc, ["Myeloid", "Lymphoid", "Immune_unresolved"]).sum())
    unres = float((cc == "Immune_unresolved").sum() / n_imm) if n_imm else 0.0
    for k in SETS:
        v = val[k][ii] / tot[ii] * 1e6
        T = v.sum()
        if T <= 0:
            print(f"warning: no {k} expression in {t}; skipped")
            continue
        rows.append(dict(tissue=t, n_cells=len(ii), metric=k, cellfrac_myeloid=(cc == "Myeloid").mean(),
                         immune_unresolved_frac=unres, **{f"share_{c}": v[cc == c].sum() / T for c in COMPS}))
    gv = gmat[ii] / tot[ii, None] * 1e6
    gT = gv.sum(axis=0)
    gM = gv[cc == "Myeloid"].sum(axis=0)
    for j, gname in enumerate(SENESCENCE):
        grows.append(dict(tissue=t, gene=gname, share_Myeloid=gM[j] / gT[j] if gT[j] > 0 else np.nan))
df = pd.DataFrame(rows).sort_values(["metric", "tissue"])
df["solid"] = ~df.tissue.str.contains(TS_NONSOLID, case=False)
df["summarized"] = df.solid & (df.immune_unresolved_frac <= TS_MAX_UNRESOLVED_IMMUNE)
df.to_csv(RESULTS / "ts_shares_by_tissue.tsv", sep="\t", index=False, float_format="%.6g")

solid = df[df.summarized]
dropped = sorted(df[df.solid & ~df.summarized].tissue.unique())
print("solid organs left out (immune cells mostly unresolved):", dropped)
n = {"ts_n_cells": int(N), "ts_n_tissues": int(df.tissue.nunique()), "ts_n_solid": int(solid.tissue.nunique()),
     "ts_n_solid_unresolved_dropped": len(dropped),
     "ts_n_cells_immune_unresolved": int((obs.comp == "Immune_unresolved").sum()),
     "ts_myeloid_cellfrac_pct": pct(solid.drop_duplicates("tissue").cellfrac_myeloid.median())}
for k, g in solid.groupby("metric"):
    n[f"ts_{k}_myeloid_share_pct"] = pct(g.share_Myeloid.median())
    n[f"ts_{k}_lymphoid_share_pct"] = pct(g.share_Lymphoid.median())
    n[f"ts_{k}_immune_share_pct"] = pct((g.share_Myeloid + g.share_Lymphoid).median())
    n[f"ts_{k}_stromal_share_pct"] = pct(g.share_Stromal_Endothelial.median())
    n[f"ts_{k}_parenchymal_share_pct"] = pct(g.share_Parenchymal_Epithelial.median())
    n[f"ts_{k}_n_myeloid_share_above_cellfrac"] = int((g.share_Myeloid > g.cellfrac_myeloid).sum())
# sensitivity: keep every solid organ, including those whose immune cells are mostly unresolved (those cells count as
# not myeloid)
allsolid = df[df.solid]
n["ts_sens_allsolid_n_solid"] = int(allsolid.tissue.nunique())
n["ts_sens_allsolid_myeloid_cellfrac_pct"] = pct(allsolid.drop_duplicates("tissue").cellfrac_myeloid.median())
for k, g in allsolid.groupby("metric"):
    n[f"ts_sens_allsolid_{k}_myeloid_share_pct"] = pct(g.share_Myeloid.median())

# per-gene myeloid share: median over the summarized solid organs in which the gene is detected; a gene is
# myeloid-expressed when the median is at least MYELOID_SHARE_MIN
gs = pd.DataFrame(grows)
gs = gs[gs.tissue.isin(solid.tissue.unique())]
gm = (gs.groupby("gene").share_Myeloid.agg(median_myeloid_share="median", n_organs_detected="count").reset_index()
      .sort_values(["median_myeloid_share", "gene"], ascending=[False, True], na_position="last").reset_index(drop=True))
undetected = gm[gm.n_organs_detected == 0].gene.tolist()
if undetected:
    print(f"warning: no transcripts in any summarized organ for {undetected}; not counted as myeloid-expressed")
partial = gm[(gm.n_organs_detected > 0) & (gm.n_organs_detected < solid.tissue.nunique())]
for _, x in partial.iterrows():
    print(f"note: {x.gene} detected in {x.n_organs_detected} of {solid.tissue.nunique()} organs; median over those")
gm["rank"] = np.arange(1, len(gm) + 1)
gm["myeloid_expressed"] = gm.median_myeloid_share >= MYELOID_SHARE_MIN   # NaN compares False
gm.to_csv(TS_GENE_SHARE, sep="\t", index=False, float_format="%.6g")
me = gm[gm.myeloid_expressed]
print(f"myeloid-expressed ({len(me)} of {len(gm)}):", ", ".join(me.gene))
n["n_myeloid_expressed"] = int(len(me))
n["n_senescence_not_myeloid_expressed"] = int(len(gm) - len(me))
n["ts_n_genes_undetected"] = len(undetected)
n["ts_myeloid_expressed_median_gene_share_pct"] = pct(me.median_myeloid_share.median())
n["ts_other_median_gene_share_pct"] = pct(gm[~gm.myeloid_expressed].median_myeloid_share.median())
dump(n, "numbers_02.json")
print(n)
