"""Sorted-cell bulk RNA: EREG in human and mouse monocytes, the activation genes that separate two human references, and
whole blood fixed at the draw.

Writes results/sorted_monocytes.tsv (EREG and controls per resource), results/haemopedia_samples.tsv,
results/immgen_ereg.tsv, results/monaco_over_hpa.tsv (every gene with at least 10 nTPM in Monaco classical monocytes,
ranked by the Monaco-over-HPA ratio), and results/wholeblood_expectation.tsv.

    python3 analysis/monocyte-ereg-handling/02_bulk.py
"""
import re

import numpy as np
import pandas as pd

from common import EREG_HS, EREG_MM, IN, RES, log

# ---------------- Haemopedia ----------------
hh = pd.read_csv(IN / "haemopedia/GSE115736_Haemopedia-Human-RNASeq_rpkm.txt.gz", sep="\t", index_col=0)
hm = pd.read_csv(IN / "haemopedia/GSE116177_Haemopedia-Mouse-RNASeq_tpm.txt.gz", sep="\t", index_col=0)
ct_h = hh.columns.str.replace(r"\.\d+$", "", regex=True)
ct_m = hm.columns.str.replace(r"-\d+$", "", regex=True)
hmed = hh.T.groupby(ct_h.values).median().T
mmed = hm.T.groupby(ct_m.values).median().T
rows = []
for c in hh.columns:
    if re.match(r"Mono\.\d", c):
        rows.append({"species": "human", "sample": c, "cell_type": "Mono", "ereg": float(hh.loc[EREG_HS, c])})
for c in hm.columns:
    rows.append({"species": "mouse", "sample": c, "cell_type": re.sub(r"-\d+$", "", c), "ereg": float(hm.loc[EREG_MM, c])})
pd.DataFrame(rows).sort_values(["species", "sample"]).to_csv(RES / "haemopedia_samples.tsv", sep="\t", index=False)
log("Haemopedia human Mono EREG median RPKM", round(float(hmed.loc[EREG_HS, "Mono"]), 2),
    "| mouse Ereg TPM max", round(float(hm.loc[EREG_MM].max()), 3), hm.loc[EREG_MM].idxmax())

# symbols for the human Haemopedia table (Ensembl ids) from the HPA tables, which carry both
def hpa(name, val):
    d = pd.read_csv(IN / "hpa" / name, sep="\t")
    return d, d.pivot_table(index="Gene name", columns="Immune cell", values=val, aggfunc="max")


d_own, own = hpa("rna_immune_cell.tsv.zip", "nTPM")
_, mon = hpa("rna_immune_cell_monaco.tsv.zip", "nTPM")
_, sch = hpa("rna_immune_cell_schmiedel.tsv.zip", "TPM")
sym = d_own.drop_duplicates("Gene").set_index("Gene")["Gene name"]
hmono = hmed["Mono"].copy()
hmono.index = hmono.index.map(sym)
hmono = hmono[hmono.index.notna()].groupby(level=0).max()
own, mon, sch = own["classical monocyte"], mon["classical monocyte"], sch["classical monocyte"]

# ---------------- ImmGen ULI (mouse) ----------------
u = pd.read_csv(IN / "immgen/GSE109125_Genes_count_table.tsv.gz", sep="\t", index_col=0)
u = u.groupby(level=0).sum()
cpm = u / u.sum(axis=0) * 1e6
pop = cpm.columns.str.replace(r"#\d+$", "", regex=True)
pc = cpm.T.groupby(pop.values).mean().T
im = pc.loc["Ereg"].rename("ereg_cpm").to_frame()
im["n_reps"] = pd.Series(pop).value_counts().reindex(im.index).values
im.sort_values("ereg_cpm", ascending=False).to_csv(RES / "immgen_ereg.tsv", sep="\t")
log("ImmGen Ereg CPM: Ly6C-hi blood", round(float(pc.loc["Ereg", "Mo.6C+II-.Bl"]), 2), "Ly6C-lo blood",
    round(float(pc.loc["Ereg", "Mo.6C-II-.Bl"]), 2), "max", round(float(pc.loc["Ereg"].max()), 2), pc.loc["Ereg"].idxmax())

# ---------------- sorted classical monocytes, one table ----------------
genes = ["EREG", "FOS", "IL1B", "CXCL8", "CCL3", "CD14", "CD4", "FCN1", "VCAN", "CSF1R"]
S = pd.DataFrame({"hpa_blood_ntpm": own.reindex(genes), "monaco_ntpm": mon.reindex(genes),
                  "schmiedel_tpm": sch.reindex(genes), "haemopedia_rpkm": hmono.reindex(genes)})
S.index.name = "gene"
S.to_csv(RES / "sorted_monocytes.tsv", sep="\t")
log(S.round(2).to_string())

# ---------------- Monaco over HPA: which genes separate the two sorted references ----------------
j = pd.concat([own.rename("hpa"), mon.rename("monaco")], axis=1).dropna()
j = j[j.monaco >= 10].copy()
j["log2_ratio"] = np.log2((j.monaco + 1) / (j.hpa + 1))
j = j.sort_values(["log2_ratio"], ascending=False, kind="mergesort")
j["rank"] = np.arange(1, len(j) + 1)
j.index.name = "gene"
j.to_csv(RES / "monaco_over_hpa.tsv", sep="\t")
log("Monaco-over-HPA: genes", len(j), "EREG rank", int(j.loc["EREG", "rank"]), "top 12", j.index[:12].tolist())

# ---------------- whole blood fixed at the draw (GTEx v8 medians) ----------------
g = pd.read_csv(IN / "gtex/GTEx_v8_gene_median_tpm.gct.gz", sep="\t", skiprows=2)
wb = g.drop_duplicates("Description").set_index("Description")["Whole Blood"]
markers = ["CD14", "FCN1", "VCAN", "CSF1R"]
out = []
for src, s in (("Monaco", mon), ("Schmiedel", sch), ("Haemopedia", hmono)):
    for gene in ("EREG", "CD4"):
        for mk in markers:
            exp_ = s[gene] / s[mk] * wb[mk]
            out.append({"source": src, "gene": gene, "marker": mk, "sorted_gene": float(s[gene]),
                        "sorted_marker": float(s[mk]), "wb_marker": float(wb[mk]), "wb_gene": float(wb[gene]),
                        "expected": float(exp_), "observed_over_expected": float(wb[gene] / exp_)})
O = pd.DataFrame(out)
O.to_csv(RES / "wholeblood_expectation.tsv", sep="\t", index=False)
log("GTEx whole blood EREG median TPM", round(float(wb["EREG"]), 3))
log(O.groupby(["source", "gene"]).observed_over_expected.median().unstack().round(3).to_string())
