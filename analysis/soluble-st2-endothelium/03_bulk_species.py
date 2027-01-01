"""Bulk lung and kidney IL1RL1 in human, mouse, rat, and rhesus macaque, relative to the endothelial gene CDH5.

Two comparisons:
  1. GTEx v8 (human, medians from the portal API, TPM) against Tabula Muris Senis bulk RNA-seq (mouse, GSE132040,
     counts per million; all ages pooled, as in the source table). Different pipelines, so only ratios to an endothelial
     gene within each dataset are compared, and the neighboring gene IL18R1 is shown as a control.
  2. Bgee 16.0, which processes every study through one pipeline (TPM): the nine-tissue study of mouse, rat, and rhesus
     macaque (GSE41637; 3 libraries per tissue and species) and the Illumina Body Map 2.0 of human tissues (GSE30611;
     2 libraries per tissue from one donor each). Exploratory.

Outputs
  results/bulk_gtex_tms.tsv   dataset, tissue, n, median of each gene, IL1RL1/CDH5 and IL1RL1/IL18R1 (ratio of medians)
  results/bulk_bgee.tsv       species, tissue, library, TPM of each gene, IL1RL1/CDH5 (per library)
"""
import pandas as pd

from common import IN, MOUSE_SYMBOL, ORTHO, RES, log

# 1. GTEx medians against Tabula Muris Senis bulk
gm = pd.read_csv(RES / "gtex_gene_medians.tsv", sep="\t", index_col=0)
# human sample counts come from the GTEx matrix itself (step 02, all Hardy strata pooled)
hardy = pd.read_csv(RES / "gtex_hardy.tsv", sep="\t").set_index(["tissue", "gene", "stratum"])
N_HUMAN = {"lung": int(hardy.loc[("Lung", "IL1RL1", "all"), "n"]),
           "kidney": int(hardy.loc[("Kidney - Cortex", "IL1RL1", "all"), "n"])}
meta = pd.read_csv(IN / "tms_bulk" / "GSE132040_MACA_Bulk_metadata.csv.gz")
meta["tissue"] = meta["source name"].str.rsplit("_", n=1).str[0]
cnt = pd.read_csv(IN / "tms_bulk" / "GSE132040_190214_A00111_0269_AHH3J3DSXX_190214_A00111_0270_BHHMFWDSXX.csv.gz",
                  index_col=0)
cnt.columns = [c.split(".")[0] for c in cnt.columns]
cnt = cnt[~cnt.index.str.startswith("__")]
cpm = cnt / cnt.sum(axis=0) * 1e6
rows = []
for human_t, mouse_t, label in [("Lung", "Lung", "lung"), ("Kidney_Cortex", "Kidney", "kidney")]:
    r = {s: gm.loc[human_t, s] for s in ["IL1RL1", "IL18R1", "CDH5", "PECAM1"]}
    rows.append(dict(dataset="GTEx v8", species="human", tissue=label, n=N_HUMAN[label], **r))
    samples = [s for s in meta.loc[meta.tissue == mouse_t, "Sample name"] if s in cpm.columns]
    r = {s: float(cpm.loc[MOUSE_SYMBOL[s], samples].median()) for s in MOUSE_SYMBOL}
    rows.append(dict(dataset="Tabula Muris Senis", species="mouse", tissue=label, n=len(samples), **r))
b1 = pd.DataFrame(rows)
b1["IL1RL1_per_CDH5"] = b1.IL1RL1 / b1.CDH5
b1["IL1RL1_per_PECAM1"] = b1.IL1RL1 / b1.PECAM1
b1["IL1RL1_per_IL18R1"] = b1.IL1RL1 / b1.IL18R1
b1.to_csv(RES / "bulk_gtex_tms.tsv", sep="\t", index=False, float_format="%.6g")
log(b1.round(4).to_string())

# 2. Bgee common pipeline
TISSUES = {"lung": "lung", "adult mammalian kidney": "kidney"}
rows = []
for sp, exp in [("Homo_sapiens", "GSE30611"), ("Mus_musculus", "GSE41637"), ("Rattus_norvegicus", "GSE41637"),
                ("Macaca_mulatta", "GSE41637")]:
    ids = ORTHO[sp]
    d = pd.read_csv(IN / "bgee" / f"{sp}_RNA-Seq_read_counts_TPM_{exp}.tsv.gz", sep="\t",
                    usecols=["Library ID", "Gene ID", "Anatomical entity name", "TPM"])
    d = d[d["Gene ID"].isin(ids.values()) & d["Anatomical entity name"].isin(TISSUES)]
    inv = {v: k for k, v in ids.items()}
    d = d.assign(gene=d["Gene ID"].map(inv))
    p = d.pivot_table(index=["Anatomical entity name", "Library ID"], columns="gene", values="TPM", aggfunc="first")
    if p.isna().any().any() or set(p.columns) != set(ids):
        raise SystemExit(f"{sp}: missing genes or libraries in Bgee {exp}")
    for (tis, lib), v in p.iterrows():
        rows.append(dict(species=sp, study=exp, tissue=TISSUES[tis], library=lib, **v.to_dict()))
b2 = pd.DataFrame(rows).sort_values(["species", "tissue", "library"])
b2["IL1RL1_per_CDH5"] = b2.IL1RL1 / b2.CDH5
b2.to_csv(RES / "bulk_bgee.tsv", sep="\t", index=False, float_format="%.6g")
log(b2.round(4).to_string())
