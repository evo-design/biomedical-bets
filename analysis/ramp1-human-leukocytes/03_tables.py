"""Expression of the CGRP receptor subunits in human and mouse blood cells across eleven datasets.

Writes results/expression_long.tsv: one row per dataset, cell type, and gene, with the dataset's own unit (nTPM, TPM,
RPKM, CPM, or linear array intensity), the percentile rank of the gene within that cell type among one-to-one
human-mouse orthologs expressed in the dataset, and, for the single-cell datasets, the fraction of cells with at least
one count, the number of donor groups, and the number of cells. Cell types are mapped to shared labels (see CT below).
Also writes results/cohort_counts.json: donors and cells of each single-cell cohort and the number of one-to-one
orthologs, so that 04_numbers.py needs only results/.
"""
import gzip
import io
import json
import re

import numpy as np
import pandas as pd

from common import IN, PB, RES, log, mgi_one_to_one, pb_summary, pct_rank

HG = ["RAMP1", "CALCRL", "CALCR", "RAMP2", "RAMP3", "CSF3R", "CD14", "CSF1R", "CCR7", "FOXP3", "NKG7", "XCR1"]
MG = {"RAMP1": "Ramp1", "CALCRL": "Calcrl", "CALCR": "Calcr", "RAMP2": "Ramp2", "RAMP3": "Ramp3", "CSF3R": "Csf3r",
      "CD14": "Cd14", "CSF1R": "Csf1r", "CCR7": "Ccr7", "FOXP3": "Foxp3", "NKG7": "Nkg7", "XCR1": "Xcr1"}

# dataset -> {shared label: dataset label}. In the single-cell cohorts, gamma-delta, cytotoxic CD4, and effector CD8 T
# cells (AIDA CD8+_T_GZMB+, OneK1K and Hao CD8 TEM) are kept as a check outside the naive and regulatory T-cell
# comparison, and so are the rare groups that carry both RAMP1 and CALCRL outside the compared types: circulating
# hematopoietic stem and progenitor cells (HSPC), innate lymphoid cells (ILC), AXL+ SIGLEC6+ dendritic cells (ASDC),
# and the dendritic cells that AIDA leaves without a subtype (DC, cDC).
CT = {
    "HPA": {"neutrophil": "neutrophil", "classical monocyte": "classical monocyte",
            "non-classical monocyte": "non-classical monocyte", "naive CD4 T": "naive CD4 T-cell",
            "naive CD8 T": "naive CD8 T-cell", "Treg": "T-reg", "memory CD4 T": "memory CD4 T-cell",
            "memory CD8 T": "memory CD8 T-cell", "naive B": "naive B-cell", "NK": "NK-cell",
            "myeloid DC": "myeloid DC", "pDC": "plasmacytoid DC", "basophil": "basophil", "eosinophil": "eosinophil"},
    "Monaco": {"neutrophil": "neutrophil", "classical monocyte": "classical monocyte",
               "non-classical monocyte": "non-classical monocyte", "naive CD4 T": "naive CD4 T-cell",
               "naive CD8 T": "naive CD8 T-cell", "Treg": "T-reg", "naive B": "naive B-cell", "NK": "NK-cell",
               "myeloid DC": "myeloid DC", "pDC": "plasmacytoid DC", "basophil": "basophil"},
    "Schmiedel": {"classical monocyte": "classical monocyte", "non-classical monocyte": "non-classical monocyte",
                  "naive CD4 T": "naive CD4 T-cell", "naive CD8 T": "naive CD8 T-cell", "Treg": "Naive T-reg",
                  "memory Treg": "Memory T-reg", "activated naive CD4 T": "Naive CD4 T-cell activated",
                  "activated naive CD8 T": "Naive CD8 T-cell activated", "naive B": "naive B-cell", "NK": "NK-cell"},
    "Haemopedia (human)": {"neutrophil": "Neut", "classical monocyte": "Mono", "non-classical monocyte": "MonoNonClassical",
                           "CD4 T": "CD4T", "CD8 T": "CD8T", "naive B": "NveB", "NK": "NK", "myeloid DC": "myDC",
                           "pDC": "pDC", "eosinophil": "Eo"},
    "GSE60424": {"neutrophil": "Neutrophils", "classical monocyte": "Monocytes", "CD4 T": "CD4", "CD8 T": "CD8",
                 "B": "B-cells", "NK": "NK", "whole blood": "Whole Blood"},
    "AIDA": {"classical monocyte": "CD14+_Monocyte", "non-classical monocyte": "CD16+_Monocyte",
             "naive CD4 T": "CD4+_T_naive", "naive CD8 T": "CD8+_T_naive", "Treg": "Treg", "naive B": "naive_B",
             "NK": "CD16+_NK", "NK CD56bright": "CD56+_NK", "cDC1": "cDC1", "cDC2": "cDC2", "pDC": "pDC",
             "gd T": "gdT", "cytotoxic CD4 T": "CD4+_T_cyt", "effector CD8 T": "CD8+_T_GZMB+",
             "ILC": "ILC", "DC (no subtype)": "DC", "cDC (no subtype)": "cDC"},
    "OneK1K": {"classical monocyte": "CD14 Mono", "non-classical monocyte": "CD16 Mono", "naive CD4 T": "CD4 Naive",
               "naive CD8 T": "CD8 Naive", "Treg": "Treg", "naive B": "B naive", "NK": "NK",
               "NK CD56bright": "NK_CD56bright", "cDC1": "cDC1", "cDC2": "cDC2", "pDC": "pDC",
               "gd T": "gdT", "cytotoxic CD4 T": "CD4 CTL", "effector CD8 T": "CD8 TEM",
               "HSPC": "HSPC", "ILC": "ILC", "ASDC": "ASDC"},
    "Hao": {"classical monocyte": "CD14 Mono", "non-classical monocyte": "CD16 Mono", "naive CD4 T": "CD4 Naive",
            "naive CD8 T": "CD8 Naive", "Treg": "Treg", "naive B": "B naive", "NK": "NK",
            "NK CD56bright": "NK_CD56bright", "cDC1": "cDC1", "cDC2": "cDC2", "pDC": "pDC",
            "gd T": "gdT", "cytotoxic CD4 T": "CD4 CTL", "effector CD8 T": "CD8 TEM",
            "HSPC": "HSPC", "ILC": "ILC", "ASDC": "ASDC"},
    "ImmGen RNA-seq": {"neutrophil": "GN.Sp", "neutrophil (marrow)": "GN.BM", "neutrophil (elicited)": "GN.Thio.PC",
                       "classical monocyte": "Mo.6C+II-.Bl", "non-classical monocyte": "Mo.6C-II-.Bl",
                       "naive CD4 T": "T.4.Nve.Sp", "naive CD8 T": "T.8.Nve.Sp", "Treg": "Treg.4.25hi.Sp",
                       "naive B": "B.Fo.Sp", "NK": "NK.27+11b+.Sp", "NK (CD27-)": "NK.27-11b+.Sp",
                       "cDC1": "DC.8+.Sp", "cDC2": "DC.4+.Sp", "pDC": "DC.pDC.Sp"},
    "ImmGen array": {"neutrophil": "GN.Bl", "neutrophil (marrow)": "GN.BM", "neutrophil (elicited)": "GN.Thio.PC",
                     "classical monocyte": "Mo.6C+II-.Bl", "non-classical monocyte": "Mo.6C-II-.Bl",
                     "naive CD4 T": "T.4Nve.Sp", "naive CD8 T": "T.8Nve.Sp", "Treg": "T.4FP3+25+.Sp",
                     "naive B": "B.Fo.Sp", "NK": "NK.Sp", "cDC1": "DC.8+.Sp.ST", "cDC2": "DC.4+.Sp.ST",
                     "pDC": "DC.pDC.8+.Sp"},
    "Haemopedia (mouse)": {"neutrophil": "NeutPB", "neutrophil (marrow)": "NeutBM", "classical monocyte": "MonoPB",
                           "inflammatory monocyte": "InfMono", "naive CD4 T": "NveCD4T", "naive CD8 T": "NveCd8T",
                           "Treg": "RegT", "naive B": "Fob", "NK": "NK", "cDC2": "cDC2", "pDC": "pDC"},
}
UNIT = {"HPA": "nTPM", "Monaco": "nTPM", "Schmiedel": "TPM", "Haemopedia (human)": "RPKM", "GSE60424": "CPM",
        "AIDA": "CPM", "OneK1K": "CPM", "Hao": "CPM", "ImmGen RNA-seq": "CPM", "ImmGen array": "intensity",
        "Haemopedia (mouse)": "TPM"}
SPECIES = {k: ("mouse" if k.startswith(("ImmGen", "Haemopedia (mouse)")) else "human") for k in CT}

orth = mgi_one_to_one()
UH, UM = set(orth.hsym), set(orth.msym)
log(f"MGI one-to-one orthologs: {len(orth)}")
rows = []


def add(ds, tab, extra=None):
    """tab: genes x dataset cell types, indexed by symbol (human or mouse)."""
    species = SPECIES[ds]
    tab = tab.groupby(level=0).mean()
    rk = pct_rank(tab.dropna(axis=1, how="all"), UH if species == "human" else UM)
    genes = HG if species == "human" else [MG[g] for g in HG]
    for lab, col in CT[ds].items():
        if col not in tab.columns:
            raise KeyError(f"{ds}: cell type {col} missing")
        for hg, g in zip(HG, genes):
            if g not in tab.index:
                log(f"  {ds}: {g} not measured")
                continue
            r = dict(dataset=ds, species=species, celltype=lab, label=col, gene=hg, symbol=g, unit=UNIT[ds],
                     value=float(tab.at[g, col]), pct_rank=float(rk.at[g, col]) if (g in rk.index and col in rk.columns) else np.nan)
            if extra is not None:
                for k, v in extra.items():
                    r[k] = float(v.at[g, col]) if isinstance(v, pd.DataFrame) else v.get(col, np.nan)
            rows.append(r)
    log(f"{ds}: {tab.shape[0]} genes, {len(CT[ds])} cell types, rank universe {rk.shape[0]} genes")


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
n60 = {c: len(v) for c, v in cols.items()}
log(f"GSE60424 healthy samples per cell type: {n60}")
add("GSE60424", g60, {"donor_groups": n60})

# Single-cell pseudobulk (AIDA, OneK1K, Hao): mean over donor groups of counts per million
for ds, name in [("AIDA", "aida"), ("OneK1K", "onek1k"), ("Hao", "hao")]:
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

# ImmGen microarrays: RMA values as deposited (already on the linear 2^ scale), highest probe set per gene, mean of
# replicates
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

L = pd.DataFrame(rows)
L = L.sort_values(["species", "dataset", "celltype", "gene"]).reset_index(drop=True)
L.to_csv(RES / "expression_long.tsv", sep="\t", index=False, float_format="%.6g")
log(f"wrote {len(L)} rows to results/expression_long.tsv")

# cohort sizes and the ortholog count used by 04_numbers.py
cc = {"n_orthologs": int(len(orth))}
for name in ["aida", "onek1k", "hao"]:
    g = pd.read_csv(PB / name / "groups.tsv", sep="\t", dtype={"donor": str})
    cc[f"{name}_donors"] = int(g.donor.nunique())
    cc[f"{name}_cells"] = int(g.n_cells.sum())
with open(RES / "cohort_counts.json", "w") as fh:
    json.dump(cc, fh, indent=1)
log(f"wrote results/cohort_counts.json: {cc}")
