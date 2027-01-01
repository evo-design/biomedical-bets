"""Asialoglycoprotein receptor subunits (ASGR1, ASGR2) in human and mouse blood cells, with liver controls.

Loads every dataset as a genes x cell-type table in its own unit (nTPM, TPM, RPKM, CPM, or linear array intensity) and
computes, within each cell type, the percentile rank of every one-to-one human-mouse ortholog expressed in the dataset.
Writes:
  results/expression_long.tsv      ASGR1, ASGR2, and control genes in the mapped cell types of every dataset
  results/mouse_myeloid.tsv        Asgr1 and Asgr2 in every mouse monocyte, macrophage, dendritic-cell, and granulocyte
                                   population of ImmGen (RNA-seq and arrays) and Haemopedia
  results/contrast_background.tsv  for each pair of a human and a mouse classical-monocyte profile, the human-minus-mouse
                                   rank difference of ASGR1 and ASGR2 and how many orthologs have a difference as large
  results/rank_pairs_onek1k_immgen.tsv  per-ortholog ranks in OneK1K CD14 monocytes and ImmGen Ly6C-high blood
                                   monocytes (for the figure)
  results/hpa_liver_ihc.tsv        HPA tissue, single-cell, and immunohistochemistry rows for ASGR1 and ASGR2
"""
import gzip
import io
import re

import numpy as np
import pandas as pd

from common import IN, RES, load_pb, log, mgi_one_to_one, pb_summary, pct_rank

HG = ["ASGR1", "ASGR2", "CD14", "CSF1R", "ALB"]
MG = {"ASGR1": "Asgr1", "ASGR2": "Asgr2", "CD14": "Cd14", "CSF1R": "Csf1r", "ALB": "Alb"}

# dataset -> {shared label: dataset label}
CT = {
    "HPA": {"classical monocyte": "classical monocyte", "intermediate monocyte": "intermediate monocyte",
            "non-classical monocyte": "non-classical monocyte", "myeloid DC": "myeloid DC", "pDC": "plasmacytoid DC",
            "neutrophil": "neutrophil", "naive CD4 T": "naive CD4 T-cell", "naive B": "naive B-cell", "NK": "NK-cell"},
    "Monaco": {"classical monocyte": "classical monocyte", "intermediate monocyte": "intermediate monocyte",
               "non-classical monocyte": "non-classical monocyte", "myeloid DC": "myeloid DC",
               "pDC": "plasmacytoid DC", "neutrophil": "neutrophil", "naive CD4 T": "naive CD4 T-cell",
               "naive B": "naive B-cell", "NK": "NK-cell"},
    "Schmiedel": {"classical monocyte": "classical monocyte", "non-classical monocyte": "non-classical monocyte",
                  "naive CD4 T": "naive CD4 T-cell", "naive B": "naive B-cell", "NK": "NK-cell"},
    "Haemopedia (human)": {"classical monocyte": "Mono", "non-classical monocyte": "MonoNonClassical",
                           "myeloid DC": "myDC", "pDC": "pDC", "neutrophil": "Neut", "CD4 T": "CD4T",
                           "naive B": "NveB", "NK": "NK"},
    "GSE60424": {"classical monocyte": "Monocytes", "neutrophil": "Neutrophils", "CD4 T": "CD4", "B": "B-cells",
                 "NK": "NK"},
    "AIDA": {"classical monocyte": "CD14+_Monocyte", "non-classical monocyte": "CD16+_Monocyte", "cDC2": "cDC2",
             "pDC": "pDC", "naive CD4 T": "CD4+_T_naive", "naive B": "naive_B", "NK": "CD16+_NK"},
    "OneK1K": {"classical monocyte": "CD14 Mono", "non-classical monocyte": "CD16 Mono", "cDC2": "cDC2", "pDC": "pDC",
               "naive CD4 T": "CD4 Naive", "naive B": "B naive", "NK": "NK"},
    "Hao": {"classical monocyte": "CD14 Mono", "non-classical monocyte": "CD16 Mono", "cDC2": "cDC2", "pDC": "pDC",
            "naive CD4 T": "CD4 Naive", "naive B": "B naive", "NK": "NK"},
    "ImmGen RNA-seq": {"classical monocyte": "Mo.6C+II-.Bl", "non-classical monocyte": "Mo.6C-II-.Bl",
                       "cDC2": "DC.4+.Sp", "pDC": "DC.pDC.Sp", "neutrophil": "GN.Sp", "naive CD4 T": "T.4.Nve.Sp",
                       "naive B": "B.Fo.Sp", "NK": "NK.27+11b+.Sp"},
    "ImmGen array": {"classical monocyte": "Mo.6C+II-.Bl", "non-classical monocyte": "Mo.6C-II-.Bl",
                     "cDC2": "DC.4+.Sp.ST", "pDC": "DC.pDC.8+.Sp", "neutrophil": "GN.Bl", "naive CD4 T": "T.4Nve.Sp",
                     "naive B": "B.Fo.Sp", "NK": "NK.Sp"},
    "Haemopedia (mouse)": {"classical monocyte": "MonoPB", "monocyte (marrow)": "MonoBM",
                           "inflammatory monocyte": "InfMono", "macrophage": "Mac", "cDC2": "cDC2", "pDC": "pDC",
                           "neutrophil": "NeutPB", "naive CD4 T": "NveCD4T", "naive B": "Fob", "NK": "NK"},
    "Cortada (mouse)": {"classical monocyte": "monocyte | blood", "monocyte (liver)": "monocyte | liver",
                        "dendritic cell": "dendritic cell | blood",
                        "granulocyte": "granulocyte | blood", "T": "T cell | blood", "B": "B cell | blood",
                        "NK": "natural killer cell | blood", "Kupffer cell": "Kupffer cell | liver",
                        "hepatocyte": "hepatocyte | liver"},
}
UNIT = {"HPA": "nTPM", "Monaco": "nTPM", "Schmiedel": "TPM", "Haemopedia (human)": "RPKM", "GSE60424": "CPM",
        "AIDA": "CPM", "OneK1K": "CPM", "Hao": "CPM", "ImmGen RNA-seq": "CPM", "ImmGen array": "intensity",
        "Haemopedia (mouse)": "TPM", "Cortada (mouse)": "CPM"}
SPECIES = {k: ("mouse" if k.startswith(("ImmGen", "Haemopedia (mouse)", "Cortada")) else "human") for k in CT}
MYELOID = re.compile(r"^(Mo|MF|DC|GN)\.")
HAEMO_MYELOID = ["MonoPB", "MonoBM", "InfMono", "Mac", "MacCult", "cDC1", "cDC2", "pDC", "NeutPB", "NeutBM", "Eo",
                 "Baso"]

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

# GSE60424: normalized counts rescaled to counts per million; healthy controls only
with gzip.open(IN / "gse60424" / "GSE60424_series_matrix.txt.gz", "rt") as fh:
    meta = {}
    for line in fh:
        if line.startswith("!Sample_title"):
            meta["title"] = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
        elif line.startswith("!Sample_characteristics_ch1"):
            vals = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            meta[vals[0].split(":")[0]] = [v.split(": ", 1)[1] if ": " in v else v for v in vals]
meta = pd.DataFrame(meta)
x = pd.read_csv(IN / "gse60424" / "GSE60424_GEOSubmit_FC1to11_normalized_counts.txt.gz", sep="\t", index_col=0)
cpm = x / x.sum(axis=0) * 1e6
healthy = meta[meta.diseasestatus == "Healthy Control"]
cols = {c: healthy.title[healthy.celltype == c].tolist() for c in healthy.celltype.unique()}
g60 = pd.DataFrame({c: cpm[v].mean(axis=1) for c, v in cols.items()})
g60 = g60[g60.index.isin(hpa_map.keys())]
g60.index = [hpa_map[e] for e in g60.index]
add("GSE60424", g60, {"donor_groups": {c: len(v) for c, v in cols.items()}})

# Single-cell pseudobulk: mean over donor groups (at least 10 cells) of counts per million
for ds, name in [("AIDA", "aida"), ("OneK1K", "onek1k"), ("Hao", "hao"), ("Cortada (mouse)", "cortada")]:
    s, info = pb_summary(name)
    info = info.set_index("celltype")
    add(ds, s["mean_cpm"], {"pooled_cpm": s["pooled_cpm"], "frac_detected": s["frac"],
                            "donor_groups": info.donor_groups.to_dict(), "cells": info.cells.to_dict(),
                            "all_donors": info.all_donors.to_dict(), "all_cells": info.all_cells.to_dict()})

# Raw counts of Asgr1 and Asgr2 summed over all cells of each mouse-atlas cell type
counts, det, groups, genes = load_pb("cortada")
raw = []
for lab, col in CT["Cortada (mouse)"].items():
    rows = np.where(groups.celltype.values == col)[0]
    for g in ["Asgr1", "Asgr2", "Alb"]:
        j = np.where(genes.symbol.values == g)[0]
        assert len(j) == 1, g
        raw.append(dict(celltype=lab, label=col, symbol=g, umis=int(counts[rows][:, j].sum()),
                        cells_detected=int(det[rows][:, j].sum()), cells=int(groups.n_cells.values[rows].sum())))
raw = pd.DataFrame(raw)
raw.to_csv(RES / "cortada_counts.tsv", sep="\t", index=False)
log(raw.to_string())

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

# Haemopedia mouse (TPM, Ensembl IDs mapped to MGI symbols)
m = pd.read_csv(IN / "haemopedia" / "GSE116177_Haemopedia-Mouse-RNASeq_tpm.txt.gz", sep="\t", index_col=0)
mrk = pd.read_csv(IN / "mgi" / "MRK_ENSEMBL.rpt", sep="\t", header=None, usecols=[1, 5], names=["sym", "ens"])
e2s = dict(zip(mrk.ens, mrk.sym))
m = m[m.index.isin(e2s.keys())]
m.index = [e2s[e] for e in m.index]
popm = pd.Series([c.rsplit("-", 1)[0] for c in m.columns], index=m.columns)
add("Haemopedia (mouse)", m.T.groupby(popm).mean().T, {"donor_groups": popm.value_counts().to_dict()})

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

# ---- mouse_myeloid.tsv: every mouse myeloid population
rows = []
for ds, cols in [("ImmGen RNA-seq", [c for c in TAB["ImmGen RNA-seq"].columns if MYELOID.match(c)]),
                 ("ImmGen array", [c for c in TAB["ImmGen array"].columns if MYELOID.match(c)]),
                 ("Haemopedia (mouse)", [c for c in HAEMO_MYELOID if c in TAB["Haemopedia (mouse)"].columns])]:
    for col in cols:
        rows.append(dict(dataset=ds, population=col,
                         Asgr1=float(TAB[ds].at["Asgr1", col]), Asgr2=float(TAB[ds].at["Asgr2", col]),
                         Asgr1_rank=float(RANK[ds].at["Asgr1", col]), Asgr2_rank=float(RANK[ds].at["Asgr2", col])))
M = pd.DataFrame(rows)
M.to_csv(RES / "mouse_myeloid.tsv", sep="\t", index=False, float_format="%.6g")
log(f"mouse myeloid populations: {len(M)} ({M.dataset.value_counts().to_dict()})")

# ---- contrast_background.tsv: human-minus-mouse rank difference in classical monocytes
# For each pairing, the background is every one-to-one ortholog measured in both datasets and above zero in at least
# one cell type of either dataset, so genes silent throughout the mouse (or human) dataset stay in, tied at the bottom
# of its ranks. Both classical-monocyte columns are ranked afresh within that shared set.
o = orth.set_index("hsym").msym
rows, pairs = [], None
for hd in [d for d in CT if SPECIES[d] == "human"]:
    hv = TAB[hd].loc[TAB[hd].index.isin(UH), CT[hd]["classical monocyte"]]
    for md in [d for d in CT if SPECIES[d] == "mouse"]:
        mv = TAB[md].loc[TAB[md].index.isin(UM), CT[md]["classical monocyte"]]
        hs = [g for g in hv.index if g in o.index and o[g] in mv.index and (g in RANK[hd].index or o[g] in RANK[md].index)]
        dd = pd.DataFrame({"hsym": hs, "msym": [o[g] for g in hs], "human_value": hv[hs].values,
                           "mouse_value": mv[[o[g] for g in hs]].values})
        nan = dd.human_value.isna() | dd.mouse_value.isna()
        if nan.any():
            log(f"  {hd} x {md}: {int(nan.sum())} orthologs without a classical-monocyte value dropped")
        dd = dd[~nan].reset_index(drop=True)
        dd["human_rank"] = dd.human_value.rank(pct=True)
        dd["mouse_rank"] = dd.mouse_value.rank(pct=True)
        dd["delta"] = dd.human_rank - dd.mouse_rank
        r = dict(human=hd, mouse=md, n_genes=len(dd))
        for g in ["ASGR1", "ASGR2"]:
            dg = float(dd.loc[dd.hsym == g, "delta"].iloc[0])
            r[f"{g}_human_rank"] = float(dd.loc[dd.hsym == g, "human_rank"].iloc[0])
            r[f"{g}_mouse_rank"] = float(dd.loc[dd.hsym == g, "mouse_rank"].iloc[0])
            r[f"{g}_delta"] = dg
            r[f"{g}_n_ge"] = int((dd.delta >= dg).sum())  # includes the gene itself
            r[f"{g}_frac_ge"] = r[f"{g}_n_ge"] / len(dd)
        rows.append(r)
        if hd == "OneK1K" and md == "ImmGen RNA-seq":
            pairs = dd
B = pd.DataFrame(rows)
B.to_csv(RES / "contrast_background.tsv", sep="\t", index=False, float_format="%.6g")
pairs.sort_values("hsym").to_csv(RES / "rank_pairs_onek1k_immgen.tsv", sep="\t", index=False, float_format="%.6g")
log(B[["human", "mouse", "n_genes", "ASGR1_delta", "ASGR1_n_ge", "ASGR2_delta", "ASGR2_n_ge"]].to_string())

# ---- HPA liver and protein controls
tc = pd.read_csv(IN / "hpa" / "rna_tissue_consensus.tsv.zip", sep="\t")
tcp = tc.pivot_table(index="Gene name", columns="Tissue", values="nTPM", aggfunc="mean")
tcr = pct_rank(tcp, UH)
sc = pd.read_csv(IN / "hpa" / "rna_single_cell_type.tsv.zip", sep="\t")
scp = sc.pivot_table(index="Gene name", columns="Cell type", values="nCPM", aggfunc="mean")
scr = pct_rank(scp, UH)
ihc = pd.read_csv(IN / "hpa" / "normal_ihc_data.tsv.zip", sep="\t")
rows = []
for g in ["ASGR1", "ASGR2"]:
    for t in ["liver", "bone marrow", "spleen", "lymph node"]:
        rows.append(dict(source="HPA tissue consensus (nTPM)", gene=g, item=t, value=float(tcp.at[g, t]),
                         pct_rank=float(tcr.at[g, t]), level=""))
    for c in ["hepatocytes", "monocytes", "kupffer cells", "macrophages"]:
        rows.append(dict(source="HPA single-cell type (nCPM)", gene=g, item=c, value=float(scp.at[g, c]),
                         pct_rank=float(scr.at[g, c]), level=""))
    sub = ihc[(ihc["Gene name"] == g) & ihc["Tissue"].isin(["Liver", "Bone marrow", "Spleen", "Lymph node"])]
    for _, r in sub.iterrows():
        rows.append(dict(source=f"HPA IHC ({r['Reliability']})", gene=g, item=f"{r['Tissue']}: {r['Cell type']}",
                         value=np.nan, pct_rank=np.nan, level=r["Level"]))
P = pd.DataFrame(rows)
P.to_csv(RES / "hpa_liver_ihc.tsv", sep="\t", index=False, float_format="%.6g")
log(P.to_string())

# cohort sizes (all cells and donors in each pseudobulk) and the number of one-to-one orthologs, so that the numbers
# step needs only results/
Z = []
for name in ["aida", "onek1k", "hao", "cortada"]:
    g = pd.read_csv(IN / "pb" / name / "groups.tsv", sep="\t", dtype={"donor": str})
    Z += [dict(key=f"{name}_donors", value=int(g.donor.nunique())), dict(key=f"{name}_cells", value=int(g.n_cells.sum()))]
Z.append(dict(key="n_orthologs", value=len(mgi_one_to_one())))
pd.DataFrame(Z).to_csv(RES / "sizes.tsv", sep="\t", index=False)

