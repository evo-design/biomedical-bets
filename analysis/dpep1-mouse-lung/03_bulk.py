"""DPEP1 in bulk RNA of whole organs.

1. Cardoso-Moreira et al. 2019 (one laboratory and protocol for all species): median RPKM of DPEP1 in adult hearts of
   mouse (P63), rat (P112), rhesus macaque (P1095 to P8030), and human (young adult to senior). Rat and macaque gene
   IDs are the Ensembl Compara 116 one-to-one orthologs of human DPEP1.
2. GTEx v8 (human, median TPM over samples) against Tabula Muris Senis bulk (mouse, GSE132040; median counts per
   million over samples aged 3 to 18 months) in lung, heart (GTEx left ventricle), and kidney (GTEx kidney cortex).
   Counts per million use each sample's total of gene counts (rows beginning "__" and ERCC spike-ins excluded).
Writes results/cm2019_heart.tsv, results/gtex_tms.tsv, and the per-sample values behind each median.
"""
import gzip
import re

import numpy as np
import pandas as pd

from common import IN, RES, log

# ---------------------------------------------------------------- Cardoso-Moreira 2019, adult heart
CM = {  # species: (file, adult-stage regex, DPEP1 gene id)
    "Mouse": ("Mouse", r"^P63$", "ENSMUSG00000019278"),
    "Rat": ("Rat", r"^P112$", "ENSRNOG00000015880"),
    "Rhesus macaque": ("Rhesus", r"^P(1095|3285|5475|8030)$", "ENSMMUG00000014910"),
    "Human": ("Human", r"^(youngAdult|youngMidAge|olderMidAge|senior|Senior)$", "ENSG00000015413"),
}
rows, samples = [], []
for sp, (f, adult, gid) in CM.items():
    with open(IN / "cm2019" / f"{f}.RPKM.txt") as fh:
        hdr = [h.strip('"') for h in fh.readline().split()]
        vals = None
        for line in fh:
            if line[:line.index(" ")].strip('"') == gid:
                vals = line.split()[1:]
                break
    if vals is None or len(vals) != len(hdr):
        raise SystemExit(f"{sp}: {gid} missing or malformed in {f}.RPKM.txt")
    v = [(h, float(x)) for h, x in zip(hdr, vals) if h.split(".")[0] == "Heart" and re.match(adult, h.split(".")[1])]
    if not v:
        raise SystemExit(f"{sp}: no adult heart samples")
    rows.append(dict(species=sp, gene_id=gid, n=len(v), median_rpkm=float(np.median([x for _, x in v])),
                     min_rpkm=min(x for _, x in v), max_rpkm=max(x for _, x in v)))
    samples += [dict(species=sp, sample=h, rpkm=x) for h, x in v]
cm = pd.DataFrame(rows)
cm.to_csv(RES / "cm2019_heart.tsv", sep="\t", index=False, float_format="%.6g")
pd.DataFrame(samples).to_csv(RES / "cm2019_heart_samples.tsv", sep="\t", index=False, float_format="%.6g")
log(cm.to_string())

# ---------------------------------------------------------------- GTEx v8, three tissues
TISSUES = {"Lung": "Lung", "Heart - Left Ventricle": "Heart", "Kidney - Cortex": "Kidney"}
att = pd.read_csv(IN / "gtex" / "GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt", sep="\t",
                  usecols=["SAMPID", "SMTSD"], dtype=str)
samp = att[att.SMTSD.isin(TISSUES)].set_index("SAMPID")["SMTSD"]
vals = None
with gzip.open(IN / "gtex" / "GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz", "rt") as f:
    f.readline()
    f.readline()
    hdr = f.readline().rstrip("\n").split("\t")
    for line in f:
        if line.startswith("ENSG00000015413."):
            vals = line.rstrip("\n").split("\t")
            break
if vals is None or vals[1] != "DPEP1":
    raise SystemExit("DPEP1 (ENSG00000015413) not found in the GTEx matrix")
gt = pd.DataFrame([dict(organ=TISSUES[samp[s]], sample=s, value=float(v))
                   for s, v in zip(hdr[2:], vals[2:]) if s in samp.index])

# ---------------------------------------------------------------- Tabula Muris Senis bulk, three organs
meta = pd.read_csv(IN / "tms" / "GSE132040_MACA_Bulk_metadata.csv.gz")
meta["organ"] = meta["source name"].astype(str).str.rsplit("_", n=1).str[0]
meta["age"] = pd.to_numeric(meta["characteristics: age"], errors="coerce")
meta["col"] = meta["Sample name"].astype(str) + ".gencode.vM19"
cnt = pd.read_csv(IN / "tms" / "GSE132040_190214_A00111_0269_AHH3J3DSXX_190214_A00111_0270_BHHMFWDSXX.csv.gz",
                  index_col=0)
cnt = cnt[~cnt.index.astype(str).str.startswith("__") & ~cnt.index.astype(str).str.startswith("ERCC-")]
if "Dpep1" not in cnt.index:
    raise SystemExit("Dpep1 missing from the Tabula Muris Senis counts")
lib = cnt.sum(axis=0)
tm = []
for organ in ("Lung", "Heart", "Kidney"):
    cols = [c for c in meta[(meta.organ == organ) & meta.age.isin([3, 6, 9, 12, 15, 18])].col if c in cnt.columns]
    if not cols:
        raise SystemExit(f"no Tabula Muris Senis samples for {organ}")
    tm += [dict(organ=organ, sample=c, value=float(cnt.at["Dpep1", c] / lib[c] * 1e6)) for c in cols]
tm = pd.DataFrame(tm)

ps = pd.concat([gt.assign(species="Human", unit="TPM"), tm.assign(species="Mouse", unit="CPM")])
ps.to_csv(RES / "gtex_tms_samples.tsv", sep="\t", index=False, float_format="%.6g")
summ = ps.groupby(["organ", "species", "unit"]).value.agg(n="size", median="median").reset_index()
wide = summ.pivot(index="organ", columns="species", values="median")
summ["mouse_over_human"] = summ.organ.map(wide.Mouse / wide.Human)
summ = summ.set_index("organ").loc[["Lung", "Heart", "Kidney"]].reset_index()
summ.to_csv(RES / "gtex_tms.tsv", sep="\t", index=False, float_format="%.6g")
log(summ.to_string())
