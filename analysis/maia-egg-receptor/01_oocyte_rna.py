"""Step 1: FCRL3 and reference genes in human oocyte, granulosa, and cumulus RNA; HPA cell types and IHC; GDS3256.

Oocyte sets: GSE107746 (single follicle-stage oocytes, log2(FPKM+1); columns ending in O), GSE95477 (GV and MII
oocytes, RPKM), GSE155179 (MII oocytes, featureCounts; TPM from featureCounts gene lengths), and GSE158802 (GV and
in vitro matured MII oocytes, counts; TPM with the GSE155179 gene lengths, matched by Ensembl id). GSE107746 also gives
follicle-matched granulosa pools (columns ending in G). Cumulus and mural granulosa cells come from recount3 (SRP075354,
SRP021912; TPM = coverage / union-exon length, scaled per sample).

Outputs (results/): oocyte_samples.tsv (per sample, focus genes), oocyte_summary.tsv (per set and gene: n, number
>= 1 unit, mean, max, percentile of the mean among all genes), somatic_follicle.tsv, hpa_cell_types.tsv,
hpa_ovary_ihc.tsv, gds3256_probes.tsv.
"""
import gzip
import re
import tarfile

import numpy as np
import pandas as pd

from common import ALIAS, DL, FOCUS, ONE, g026_genes, write_tsv

GEO = DL / "geo"
G026 = g026_genes()
ENS2SYM = {k.split(".")[0]: v[0] for k, v in G026.items()}


def sym_index(m):
    m = m.copy()
    m.index = [ENS2SYM.get(i, i) for i in m.index]
    return m.groupby(level=0).sum()


def key_for(m, gene):
    if gene in m.index:
        return gene
    return next((a for a in ALIAS.get(gene, []) if a in m.index), None)


sets = {}  # name -> (genes x samples matrix with symbol index, sample -> group, unit)

# GSE107746: per-follicle oocytes and granulosa pools, log2(FPKM + 1)
d = pd.read_csv(GEO / "GSE107746_Folliculogenesis_FPKM.log2.txt.gz", sep="\t", index_col=0)
d = (2 ** d - 1).groupby(level=0).sum()
oc = [c for c in d.columns if c.endswith("O")]
gc = [c for c in d.columns if c.endswith("G")]
assert len(oc) == 80, f"GSE107746: expected 80 oocyte columns, found {len(oc)}"
sets["GSE107746"] = (d[oc], {c: c.split("_follicle")[0] for c in oc}, "FPKM")
gran107 = d[gc]

# GSE95477: per-oocyte RPKM
d = pd.read_csv(GEO / "GSE95477_Differentially_Expressed_Genes_and_RPKM_Values.csv.gz", index_col=0, na_values=["#N/A"])
rc = [c for c in d.columns if c.endswith(".rpkm") and " - " in c]
m = d[rc].apply(pd.to_numeric, errors="coerce").fillna(0).groupby(level=0).sum()
sets["GSE95477"] = (m, {c: c.split(" - ")[0] for c in rc}, "RPKM")

# GSE155179: featureCounts per MII oocyte (gene lengths from the same files)
cnt, lens = {}, None
with tarfile.open(GEO / "GSE155179_RAW.tar") as tar:
    for mem in sorted(tar.getmembers(), key=lambda x: x.name):
        if not mem.name.endswith("_counts.txt.gz"):
            continue
        t = pd.read_csv(gzip.open(tar.extractfile(mem)), sep="\t", comment="#")
        t["ens"] = t.Geneid.str.split(".").str[0]
        t = t.drop_duplicates("ens").set_index("ens")
        if lens is None:
            lens = t.Length.astype(float)
        cnt[mem.name.split("_")[1]] = t.iloc[:, -1].astype(float)
c155 = pd.DataFrame(cnt)


def tpm(counts):
    counts = counts[~counts.index.duplicated()]
    L = lens.reindex(counts.index)
    keep = L.notna()
    rpk = counts[keep].div(L[keep] / 1000.0, axis=0)
    return sym_index(rpk / rpk.sum(axis=0) * 1e6)


sets["GSE155179"] = (tpm(c155), {c: ("MII older" if c.startswith("OO") else "MII younger") for c in c155.columns}, "TPM")

# GSE158802: counts with versioned Ensembl ids; stage from the series matrix
c = pd.read_csv(GEO / "GSE158802_counts.tsv.gz", sep="\t", index_col=0)
c.index = c.index.str.split(".").str[0]
smap = pd.read_csv(GEO / "GSE158802_samples.tsv.gz", sep="\t", header=None, names=["pid", "src"])
src2pid = dict(zip(smap.src, smap.pid))
with gzip.open(GEO / "GSE158802_series_matrix.txt.gz", "rt") as fh:
    lines = [ln.rstrip("\n").split("\t") for ln in fh if ln.startswith("!Sample_")]
srcs = [x.strip('"') for x in next(ln for ln in lines if ln[0] == "!Sample_source_name_ch1")[1:]]
stage = next([x.strip('"').split(": ")[1] for x in ln[1:]] for ln in lines
             if ln[0] == "!Sample_characteristics_ch1" and ln[1].strip('"').startswith("maturation stage"))
grp = {src2pid[s]: st for s, st in zip(srcs, stage) if s in src2pid and src2pid[s] in c.columns}
missing = [s for s in srcs if s not in src2pid or src2pid[s] not in c.columns]
if missing:
    print("WARNING: GSE158802 samples without a count column:", missing)
sets["GSE158802"] = (tpm(c[list(grp)]), grp, "TPM")

# per-sample table and per-set summaries
samp_rows, summ_rows = [], []
for name, (m, grp, unit) in sets.items():
    cols = [k for k in grp if k in m.columns]
    sub = m[cols]
    means = sub.mean(axis=1)
    for col in cols:
        r = {"dataset": name, "sample": col, "group": grp[col], "unit": unit}
        for g in FOCUS:
            k = key_for(sub, g)
            r[g] = float(sub.at[k, col]) if k else np.nan
        samp_rows.append(r)
    for g in FOCUS:
        k = key_for(sub, g)
        if k is None:
            print(f"WARNING: {g} absent from {name}")
            continue
        v = sub.loc[k].astype(float)
        summ_rows.append({"dataset": name, "unit": unit, "gene": g, "n": len(cols), "n_ge1": int((v >= ONE).sum()),
                          "n_gt0": int((v > 0).sum()), "mean": v.mean(), "median": v.median(), "max": v.max(),
                          "pct_of_mean": 100 * (means < means[k]).mean()})
samples = pd.DataFrame(samp_rows)
write_tsv(samples, "oocyte_samples.tsv")
write_tsv(pd.DataFrame(summ_rows), "oocyte_summary.tsv")

# somatic follicle cells: GSE107746 granulosa pools and recount3 cumulus / mural granulosa
rows = []
for g in ["FCRL3", "CYP19A1", "AMH", "CD19", "PTPRC"]:
    v = gran107.loc[g].astype(float)
    rows.append({"source": "GSE107746 granulosa pools", "cell": "granulosa", "gene": g, "n": v.size,
                 "n_gt0": int((v > 0).sum()), "n_ge1": int((v >= ONE).sum()), "median": v.median(), "max": v.max()})
L = pd.Series({k.split(".")[0]: v[1] for k, v in G026.items()})
for s in ["SRP075354", "SRP021912"]:
    cs = pd.read_csv(DL / "recount3" / f"sra.gene_sums.{s}.G026.gz", sep="\t", comment="#", index_col=0)
    cs.index = cs.index.str.split(".").str[0]
    md = pd.read_csv(DL / "recount3" / f"sra.sra.{s}.MD.gz", sep="\t", dtype=str)
    attr = dict(zip(md.external_id, md.sample_attributes.fillna("").str.lower()))
    rpk = cs.div(L.reindex(cs.index), axis=0)
    t = sym_index(rpk / rpk.sum() * 1e6)
    kind = {r: ("mural granulosa" if "mural" in attr[r] else "cumulus" if "cumulus" in attr[r] else "other")
            for r in cs.columns}
    for cell in sorted(set(kind.values())):
        cols = [k for k, v in kind.items() if v == cell]
        for g in ["FCRL3", "CYP19A1", "AMH", "CD19", "PTPRC"]:
            v = t.loc[g, cols].astype(float)
            rows.append({"source": f"recount3 {s}", "cell": cell, "gene": g, "n": v.size, "n_gt0": int((v > 0).sum()),
                         "n_ge1": int((v >= ONE).sum()), "median": v.median(), "max": v.max()})
write_tsv(pd.DataFrame(rows), "somatic_follicle.tsv")

# HPA v26 single-cell types and ovary immunohistochemistry
hpa = pd.read_csv(DL / "hpa" / "rna_single_cell_type.tsv.zip", sep="\t")
keep = ["oocytes", "granulosa cells", "b-cells", "nk-cells", "plasma cells", "late primary spermatocytes"]
h = hpa[hpa["Gene name"].isin(["FCRL3", "IZUMO1R", "ZP2", "CR2"]) & hpa["Cell type"].isin(keep)]
write_tsv(h.rename(columns={"Gene name": "gene", "Cell type": "cell_type"})[["gene", "cell_type", "nCPM"]]
          .sort_values(["gene", "cell_type"]), "hpa_cell_types.tsv")
ihc = pd.read_csv(DL / "hpa" / "normal_ihc_data.tsv.zip", sep="\t")
ihc = ihc[ihc["Gene name"].isin(["FCRL3", "ZP2", "ZP3"]) & (ihc["Tissue"] == "Ovary")]
write_tsv(ihc.rename(columns={"Gene name": "gene", "Cell type": "cell_type"})[["gene", "cell_type", "Level", "Reliability"]]
          .sort_values(["gene", "cell_type"]), "hpa_ovary_ihc.tsv")

# GDS3256 (the oocyte array cited for oocyte FCRL3 mRNA): three pools of 10 MII oocytes and three reference pools
with gzip.open(GEO / "GDS3256_full.soft.gz", "rt") as fh:
    txt = fh.read()
subsets = dict(re.findall(r"!subset_description = (\w+)\n!subset_sample_id = ([\w,]+)", txt))
tab = txt.split("!dataset_table_begin\n")[1].split("!dataset_table_end")[0]
from io import StringIO  # noqa: E402
t = pd.read_csv(StringIO(tab), sep="\t", dtype=str)
t = t[t.IDENTIFIER.isin(["FCRL3", "ZP2", "IZUMO1R", "FOLR4", "CD19"])]
rows = []
for _, r in t.iterrows():
    for grp_name, ids in subsets.items():
        for s in ids.split(","):
            rows.append({"probe": r.ID_REF, "gene": r.IDENTIFIER, "group": grp_name, "sample": s, "signal": float(r[s])})
write_tsv(pd.DataFrame(rows).sort_values(["gene", "probe", "group", "sample"]), "gds3256_probes.tsv")
