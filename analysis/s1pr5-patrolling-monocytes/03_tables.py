"""S1P receptor 5 (S1PR5) in human and mouse blood monocytes and NK cells.

Loads every dataset as a genes x cell-type table in its own unit (nTPM, TPM, RPKM, CPM, or linear array intensity) and
computes, within each cell type, the percentile rank of every one-to-one human-mouse ortholog expressed in the dataset.
Writes:
  results/expression_long.tsv   S1PR5 and control genes in the mapped cell types of every dataset
  results/ratio_to_nk.tsv       S1PR5 in each monocyte type divided by NK cells of the same dataset
  results/aida_s1pr5_all.tsv    S1PR5 in every AIDA cell type (mean over donors of counts per million)
  results/input_counts.tsv      number of one-to-one orthologs and the donors and cells of each single-cell dataset
"""
import gzip
import io
import re

import numpy as np
import pandas as pd

from common import IN, PB, RES, log, mgi_one_to_one, pb_summary, pct_rank

HG = ["S1PR5", "S1PR1", "S1PR4", "NR4A1", "CX3CR1", "CCR2", "NKG7"]
MG = {"S1PR5": "S1pr5", "S1PR1": "S1pr1", "S1PR4": "S1pr4", "NR4A1": "Nr4a1", "CX3CR1": "Cx3cr1", "CCR2": "Ccr2",
      "NKG7": "Nkg7"}

# dataset -> {shared label: dataset label}
CT = {
    "HPA": {"non-classical monocyte": "non-classical monocyte", "intermediate monocyte": "intermediate monocyte",
            "classical monocyte": "classical monocyte", "NK": "NK-cell"},
    "Monaco": {"non-classical monocyte": "non-classical monocyte", "intermediate monocyte": "intermediate monocyte",
               "classical monocyte": "classical monocyte", "NK": "NK-cell"},
    "Schmiedel": {"non-classical monocyte": "non-classical monocyte", "classical monocyte": "classical monocyte",
                  "NK": "NK-cell"},
    "Haemopedia (human)": {"non-classical monocyte": "MonoNonClassical", "classical monocyte": "Mono", "NK": "NK"},
    "AIDA": {"non-classical monocyte": "CD16+_Monocyte", "classical monocyte": "CD14+_Monocyte", "NK": "CD16+_NK",
             "NK CD56bright": "CD56+_NK"},
    "OneK1K": {"non-classical monocyte": "CD16 Mono", "classical monocyte": "CD14 Mono", "NK": "NK",
               "NK CD56bright": "NK_CD56bright"},
    "Hao": {"non-classical monocyte": "CD16 Mono", "classical monocyte": "CD14 Mono", "NK": "NK",
            "NK CD56bright": "NK_CD56bright"},
    "ImmGen RNA-seq": {"non-classical monocyte": "Mo.6C-II-.Bl", "classical monocyte": "Mo.6C+II-.Bl",
                       "NK": "NK.27-11b+.Sp", "NK (CD27+)": "NK.27+11b+.Sp"},
    "ImmGen array": {"non-classical monocyte": "Mo.6C-II-.Bl", "classical monocyte": "Mo.6C+II-.Bl", "NK": "NK.Sp"},
    "Flu lung (mouse)": {"non-classical monocyte": "non-classical monocyte", "classical monocyte": "classical monocyte",
                         "NK": "natural killer cell"},
}
UNIT = {"HPA": "nTPM", "Monaco": "nTPM", "Schmiedel": "TPM", "Haemopedia (human)": "RPKM", "AIDA": "CPM",
        "OneK1K": "CPM", "Hao": "CPM", "ImmGen RNA-seq": "CPM", "ImmGen array": "intensity", "Flu lung (mouse)": "CPM"}
SPECIES = {k: ("mouse" if k.startswith(("ImmGen", "Flu")) else "human") for k in CT}

orth = mgi_one_to_one()
UH, UM = set(orth.hsym), set(orth.msym)
log(f"MGI one-to-one orthologs: {len(orth)}")
TAB, RANK, EXTRA = {}, {}, {}


def add(ds, tab, extra=None):
    """tab: genes x dataset cell types, indexed by symbol (human or mouse)."""
    tab = tab.groupby(level=0).mean()
    for col in CT[ds].values():
        if col not in tab.columns:
            raise KeyError(f"{ds}: cell type {col} missing")
    TAB[ds] = tab
    RANK[ds] = pct_rank(tab.dropna(axis=1, how="all"), UH if SPECIES[ds] == "human" else UM)
    EXTRA[ds] = extra or {}
    log(f"{ds}: {tab.shape[0]} genes, {tab.shape[1]} cell types, rank universe {RANK[ds].shape[0]} genes")


# Human Protein Atlas release 26 and the datasets it redistributes
hpa_map = {}
for ds, fn, val in [("HPA", "rna_immune_cell.tsv.zip", "nTPM"), ("Monaco", "rna_immune_cell_monaco.tsv.zip", "nTPM"),
                    ("Schmiedel", "rna_immune_cell_schmiedel.tsv.zip", "TPM")]:
    d = pd.read_csv(IN / "hpa" / fn, sep="\t")
    hpa_map.update(dict(zip(d["Gene"], d["Gene name"])))
    add(ds, d.pivot_table(index="Gene name", columns="Immune cell", values=val, aggfunc="mean"))

# Haemopedia human (RPKM, Ensembl IDs mapped to symbols with the HPA table)
h = pd.read_csv(IN / "haemopedia" / "GSE115736_Haemopedia-Human-RNASeq_rpkm.txt.gz", sep="\t", index_col=0)
h = h.T.groupby([c.rsplit(".", 1)[0] for c in h.columns]).mean().T
h = h[h.index.isin(hpa_map.keys())]
h.index = [hpa_map[e] for e in h.index]
add("Haemopedia (human)", h)

# Single-cell pseudobulk: mean over donor groups (at least 10 cells) of counts per million
for ds, name in [("AIDA", "aida"), ("OneK1K", "onek1k"), ("Hao", "hao"), ("Flu lung (mouse)", "flu")]:
    s, info = pb_summary(name)
    info = info.set_index("celltype")
    add(ds, s["mean_cpm"], {"pooled_cpm": s["pooled_cpm"], "frac_detected": s["frac"],
                            "donor_groups": info.donor_groups.to_dict(), "cells": info.cells.to_dict(),
                            "all_donors": info.all_donors.to_dict(), "all_cells": info.all_cells.to_dict()})

# ImmGen ultra-low-input RNA-seq: counts per million, mean of replicates
im = pd.read_csv(IN / "immgen" / "GSE109125_Genes_count_table.tsv.gz", sep="\t")
im = im.groupby("GeneSymbol").sum(numeric_only=True)
cpm = im / im.sum(axis=0) * 1e6
reps = pd.Series([c.split("#")[0] for c in cpm.columns], index=cpm.columns)
add("ImmGen RNA-seq", cpm.T.groupby(reps).mean().T, {"donor_groups": reps.value_counts().to_dict()})

# ImmGen microarrays: RMA values as deposited (linear scale), highest probe set per gene, mean of replicates
title, gsm, lines = None, None, []
with gzip.open(IN / "immgen_array" / "GSE15907_series_matrix.txt.gz", "rt", errors="replace") as fh:
    on = False
    for line in fh:
        if line.startswith("!Sample_title"):
            title = [t.strip('"\n') for t in line.rstrip("\n").split("\t")[1:]]
        elif line.startswith("!Sample_geo_accession"):
            gsm = [t.strip('"\n') for t in line.rstrip("\n").split("\t")[1:]]
        elif line.startswith("!series_matrix_table_begin"):
            on = True
        elif line.startswith("!series_matrix_table_end"):
            break
        elif on:
            lines.append(line)
X = pd.read_csv(io.StringIO("".join(lines)), sep="\t", index_col=0)
X.columns = [c.strip('"') for c in X.columns]
X.index = X.index.astype(str)
ann = []
with gzip.open(IN / "immgen_array" / "GPL6246.annot.gz", "rt", errors="replace") as fh:
    on = False
    for line in fh:
        if line.startswith("!platform_table_begin"):
            on = True
            continue
        if line.startswith("!platform_table_end"):
            break
        if on:
            ann.append(line)
A = pd.read_csv(io.StringIO("".join(ann)), sep="\t", dtype=str)[["ID", "Gene symbol"]].dropna()
A = A[~A["Gene symbol"].str.contains("///") & A["ID"].isin(X.index)]
assert np.nanmax(X.values) > 1000, "series matrix is expected on the linear scale"
lin = X.loc[A["ID"]].copy()
lin["sym"] = A["Gene symbol"].values
lin = lin.groupby("sym").max()
pops = pd.Series({g: re.sub(r"#\d+$", "", t) for g, t in zip(gsm, title)})
pops = pops[lin.columns]
add("ImmGen array", lin.T.groupby(pops).mean().T, {"donor_groups": pops.value_counts().to_dict()})

# ---- expression_long.tsv
rows = []
for ds, cmap in CT.items():
    tab, rk, extra = TAB[ds], RANK[ds], EXTRA[ds]
    genes = HG if SPECIES[ds] == "human" else [MG[g] for g in HG]
    for lab, col in cmap.items():
        for hg, g in zip(HG, genes):
            if g not in tab.index:
                log(f"  {ds}: {g} not measured")
                continue
            r = dict(dataset=ds, species=SPECIES[ds], celltype=lab, label=col, gene=hg, symbol=g, unit=UNIT[ds],
                     value=float(tab.at[g, col]),
                     pct_rank=float(rk.at[g, col]) if (g in rk.index and col in rk.columns) else np.nan)
            for k, v in extra.items():
                r[k] = float(v.at[g, col]) if isinstance(v, pd.DataFrame) else v.get(col, np.nan)
            rows.append(r)
L = pd.DataFrame(rows).sort_values(["species", "dataset", "celltype", "gene"]).reset_index(drop=True)
L.to_csv(RES / "expression_long.tsv", sep="\t", index=False, float_format="%.6g")
log(f"wrote {len(L)} rows to results/expression_long.tsv")

# ---- ratio_to_nk.tsv
rows = []
for ds, cmap in CT.items():
    s5 = "S1PR5" if SPECIES[ds] == "human" else "S1pr5"
    nk = float(TAB[ds].at[s5, cmap["NK"]])
    for lab in ["non-classical monocyte", "intermediate monocyte", "classical monocyte"]:
        if lab in cmap:
            x = float(TAB[ds].at[s5, cmap[lab]])
            rows.append(dict(dataset=ds, species=SPECIES[ds], celltype=lab, s1pr5=x, nk_s1pr5=nk, ratio=x / nk))
R = pd.DataFrame(rows)
R.to_csv(RES / "ratio_to_nk.tsv", sep="\t", index=False, float_format="%.6g")
log(R.to_string())

# ---- every AIDA cell type
a = TAB["AIDA"].loc["S1PR5"].sort_values(ascending=False)
info = EXTRA["AIDA"]
A = pd.DataFrame({"celltype": a.index, "s1pr5_cpm": a.values,
                  "frac_detected": [float(info["frac_detected"].at["S1PR5", c]) for c in a.index],
                  "donor_groups": [info["donor_groups"].get(c, np.nan) for c in a.index]})
A.to_csv(RES / "aida_s1pr5_all.tsv", sep="\t", index=False, float_format="%.6g")
log(A.to_string())

# ---- input sizes: one-to-one orthologs (rank universe) and donors and cells of each single-cell dataset
rows = [dict(key="n_orthologs", value=len(orth))]
for name in ["aida", "onek1k", "hao", "flu"]:
    g = pd.read_csv(PB / name / "groups.tsv", sep="\t", dtype={"donor": str})
    rows.append(dict(key=f"{name}_donors", value=int(g.donor.nunique())))
    rows.append(dict(key=f"{name}_cells", value=int(g.n_cells.sum())))
pd.DataFrame(rows).to_csv(RES / "input_counts.tsv", sep="\t", index=False)
log(pd.DataFrame(rows).to_string())
