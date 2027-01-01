"""Whole-organ FOLR1 in lung and kidney of mouse, rat, and human, and how unusual the mouse pattern is.

  Mouse  Tabula Muris Senis bulk RNA-seq (GSE132040): counts per million over gene counts (HTSeq summary rows such as
         __no_feature excluded from the library size), every lung and kidney sample.
  Rat    Rat BodyMap (GSE53960): FPKM of Folr1 in every lung and kidney sample, as deposited.
  Human  GTEx v8 gene TPM: every lung and kidney cortex sample; Human Protein Atlas consensus nTPM.
  Background: 1:1 mouse-human orthologs (MGI homology classes with exactly one gene per species) expressed in either
         organ in both species (HPA consensus >= 10 nTPM; mouse median CPM >= 10); among those with human lung >= kidney,
         how many have mouse lung/kidney <= 1/50 (and <= 1/10).

Writes results/bulk_samples.tsv (one row per sample), results/bulk_summary.tsv, results/background_orthologs.tsv,
results/background_summary.tsv.
"""
import gzip
import io
import tarfile
import zipfile

import numpy as np
import pandas as pd

from common import IN, RES, log

rows, summ = [], []

# ---------------------------------------------------------------- mouse
d = IN / "gse132040"
cnt = pd.read_csv(d / "GSE132040_190214_A00111_0269_AHH3J3DSXX_190214_A00111_0270_BHHMFWDSXX.csv.gz", index_col=0)
meta = pd.read_csv(d / "GSE132040_MACA_Bulk_metadata.csv.gz")
organ_of = meta.set_index("Sample name")["source name"].astype(str).str.rsplit("_", n=1).str[0]
age_of = meta.set_index("Sample name")["characteristics: age"]
samp = pd.Series([c.split(".")[0] for c in cnt.columns], index=cnt.columns)
organ = samp.map(organ_of)
if organ.isna().any():
    raise SystemExit(f"{int(organ.isna().sum())} count columns without metadata")
special = [i for i in cnt.index if str(i).startswith("__")]
genes_only = cnt.drop(index=special)
lib = genes_only.sum(axis=0)
mcpm = genes_only.div(lib, axis=1) * 1e6
log("mouse special rows", special)
for o in ["Lung", "Kidney"]:
    cols = organ.index[organ == o]
    for c in cols:
        rows.append({"species": "mouse", "organ": o.lower(), "sample": samp[c], "age": str(age_of[samp[c]]),
                     "value": float(mcpm.at["Folr1", c]), "unit": "CPM"})
# the same with all HTSeq rows in the library size (the normalization in an earlier public analysis), for comparison
alt = cnt.loc["Folr1"] / cnt.sum(axis=0) * 1e6
for o in ["Lung", "Kidney"]:
    summ.append({"species": "mouse_allrows", "organ": o.lower(), "n": int((organ == o).sum()),
                 "median": float(alt[organ.index[organ == o]].median())})

# ---------------------------------------------------------------- rat
with tarfile.open(IN / "gse53960" / "GSE53960_RAW.tar") as tf:
    for m in sorted(tf.getmembers(), key=lambda m: m.name):
        parts = m.name.split("_")
        if parts[2] not in ("Lng", "Kdn"):
            continue
        t = pd.read_csv(io.BytesIO(gzip.decompress(tf.extractfile(m).read())), sep="\t")
        hit = t[t.iloc[:, 0].astype(str) == "Folr1"]
        if len(hit) != 1:
            raise SystemExit(f"{m.name}: {len(hit)} Folr1 rows")
        rows.append({"species": "rat", "organ": {"Lng": "lung", "Kdn": "kidney"}[parts[2]],
                     "sample": m.name.split(".")[0], "age": parts[4] + " weeks", "value": float(hit.iloc[0, 1]),
                     "unit": "FPKM"})

# ---------------------------------------------------------------- human GTEx
attr = pd.read_csv(IN / "gtex" / "GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt", sep="\t",
                   usecols=["SAMPID", "SMTSD"])
tissue_of = attr.set_index("SAMPID").SMTSD
with gzip.open(IN / "gtex" / "GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz", "rt") as fh:
    fh.readline(); fh.readline()
    header = fh.readline().rstrip("\n").split("\t")
    for line in fh:
        if line.startswith("ENSG00000110195."):
            vals = line.rstrip("\n").split("\t")
            break
    else:
        raise SystemExit("FOLR1 not found in GTEx")
if vals[1] != "FOLR1":
    raise SystemExit(f"unexpected symbol {vals[1]}")
g = pd.Series(np.array(vals[2:], dtype=float), index=header[2:])
for o, t in [("lung", "Lung"), ("kidney", "Kidney - Cortex")]:
    for s in g.index[g.index.map(tissue_of) == t]:
        rows.append({"species": "human", "organ": o, "sample": s, "age": "", "value": float(g[s]), "unit": "TPM"})

samples = pd.DataFrame(rows).sort_values(["species", "organ", "sample"])
samples.to_csv(RES / "bulk_samples.tsv", sep="\t", index=False, float_format="%.6g")
for (sp_, o), s in samples.groupby(["species", "organ"]):
    summ.append({"species": sp_, "organ": o, "n": len(s), "median": float(s.value.median()),
                 "min": float(s.value.min()), "max": float(s.value.max())})

# ---------------------------------------------------------------- HPA consensus
with zipfile.ZipFile(IN / "hpa" / "rna_tissue_consensus.tsv.zip") as z:
    hpa = pd.read_csv(z.open("rna_tissue_consensus.tsv"), sep="\t")
hpa = hpa[hpa.Tissue.isin(["lung", "kidney"])].pivot_table(index="Gene name", columns="Tissue", values="nTPM",
                                                            aggfunc="first")
for o in ["lung", "kidney"]:
    summ.append({"species": "human_hpa", "organ": o, "n": np.nan, "median": float(hpa.at["FOLR1", o])})
summary = pd.DataFrame(summ)
summary.to_csv(RES / "bulk_summary.tsv", sep="\t", index=False, float_format="%.6g")
log(summary.to_string())

# ---------------------------------------------------------------- background over 1:1 orthologs
hom = pd.read_csv(IN / "mgi" / "HOM_MouseHumanSequence.rpt.gz", sep="\t", usecols=[0, 2, 3])
hom.columns = ["key", "tax", "symbol"]
n = hom.groupby(["key", "tax"]).size().unstack()
one = n.index[(n.get(9606) == 1) & (n.get(10090) == 1)]
o2o = hom[hom.key.isin(one)].pivot(index="key", columns="tax", values="symbol").dropna()
o2o.columns = ["human", "mouse"]
o2o = o2o[~o2o.human.duplicated(keep=False) & ~o2o.mouse.duplicated(keep=False)]
lung_cols, kid_cols = organ.index[organ == "Lung"], organ.index[organ == "Kidney"]
m_lung, m_kid = mcpm[lung_cols].median(axis=1), mcpm[kid_cols].median(axis=1)
bg = o2o.assign(h_lung=o2o.human.map(hpa["lung"]), h_kidney=o2o.human.map(hpa["kidney"]),
                m_lung=o2o.mouse.map(m_lung), m_kidney=o2o.mouse.map(m_kid)).dropna()
bg = bg[((bg.h_lung >= 10) | (bg.h_kidney >= 10)) & ((bg.m_lung >= 10) | (bg.m_kidney >= 10))].copy()
bg["h_ratio"] = bg.h_lung / bg.h_kidney
bg["m_ratio"] = bg.m_lung / bg.m_kidney
bg = bg.sort_values("human")
bg.to_csv(RES / "background_orthologs.tsv", sep="\t", index=False, float_format="%.6g")
hge = bg[bg.h_ratio >= 1]
out = [{"set": "expressed_one_to_one", "n": len(bg), "genes": ""},
       {"set": "human_lung_ge_kidney", "n": len(hge), "genes": ""}]
for thr, lab in [(1 / 50, "mouse_ratio_le_1_50"), (1 / 10, "mouse_ratio_le_1_10")]:
    s = hge[hge.m_ratio <= thr].sort_values("m_ratio")
    out.append({"set": lab, "n": len(s), "genes": ",".join(s.human)})
f = bg[bg.human == "FOLR1"].iloc[0]
out.append({"set": "folr1_mouse_ratio_rank", "n": int((hge.m_ratio <= f.m_ratio).sum()), "genes": "FOLR1"})
pd.DataFrame(out).to_csv(RES / "background_summary.tsv", sep="\t", index=False)
log(pd.DataFrame(out).to_string())
