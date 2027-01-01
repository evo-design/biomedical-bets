"""Paired cytokine effects in bulk RNA-seq of human islets, and sorted alpha and beta cells.

    python 01_bulk.py

Datasets (all interleukin-1 beta plus interferon gamma against the same donor's untreated islets):
  GSE310965  20 donors, 18 h; the authors' batch-corrected normalized values (log2-like scale), so a paired change is
             the difference of the deposited values (cytokine minus vehicle)
  GSE251911  19 donors, 24 h; raw counts -> CPM, change = log2(CPM + 0.5) difference
  GSE35296   5 islet preparations, 48 h; Cufflinks transcript RPKM summed per gene through the hg19 refGene table,
             change = log2(RPKM + 0.1) difference
Background: among expressed genes (GSE310965 mean deposited value > log2 10; GSE251911 mean CPM >= 1; GSE35296 mean
RPKM >= 1), the percentile of each gene's median change (0 = largest fall) and the share of genes changing in the
same direction in at least as many pairs.

Writes results/bulk_pairs.tsv (one row per dataset x gene x pair), results/bulk_summary.tsv, results/bulk_background.tsv,
and results/sorted_gpr119.tsv.
"""
import glob
import gzip
import os
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

A = Path(__file__).resolve().parent
R = A / "results"
R.mkdir(exist_ok=True)
DL = DATA / "islet-cytokine-sstr2" / "dl"
GENES = ["GPR119", "SSTR2", "IRF1", "STAT1", "CXCL10", "GCG", "INS", "SST", "ARX", "MAFA"]
ENS = dict(GPR119="ENSG00000147262", SSTR2="ENSG00000180616", IRF1="ENSG00000125347", STAT1="ENSG00000115415",
           CXCL10="ENSG00000169245", GCG="ENSG00000115263", INS="ENSG00000254647", SST="ENSG00000157005",
           ARX="ENSG00000004848", MAFA="ENSG00000182759")

pair_rows, bg_rows = [], []


def record(name, lfc, expressed):
    """lfc: genes x pairs (treated minus control). expressed: boolean Series over lfc.index."""
    for g in GENES:
        if g not in lfc.index:
            raise SystemExit(f"{name}: {g} missing")
        for k, v in lfc.loc[g].items():
            pair_rows.append(dict(dataset=name, gene=g, pair=k, change=float(v)))
    v = lfc[expressed].dropna()
    med = v.median(axis=1)
    dn = (v < 0).sum(axis=1)
    up = (v > 0).sum(axis=1)
    for g in ["GPR119", "SSTR2"]:
        if g not in v.index:
            raise SystemExit(f"{name}: {g} not among expressed genes")
        bg_rows.append(dict(dataset=name, gene=g, expressed_genes=len(v), pairs=v.shape[1],
                            median_change=round(float(med[g]), 4),
                            percentile=round(float((med <= med[g]).mean() * 100), 2),
                            share_down_in_at_least_as_many=round(float((dn >= dn[g]).mean() * 100), 2),
                            share_up_in_at_least_as_many=round(float((up >= up[g]).mean() * 100), 2)))


# ---------------------------------------------------------------- GSE310965 (deposited normalized workbook)
df = pd.read_excel(DL / "geo" / "GSE310965_Salmon_Batch-Corrected_Normalized_Counts_PIC_and_Vehicle.xlsx")
df = df.set_index(df.columns[0])
df = df[~df.index.duplicated(keep="first")]
veh = sorted(c for c in df.columns if str(c).endswith("_VEH"))
pairs = [(v, v.replace("_VEH", "_PIC")) for v in veh if v.replace("_VEH", "_PIC") in df.columns]
if len(pairs) != 20:
    raise SystemExit(f"GSE310965: expected 20 vehicle/cytokine pairs, found {len(pairs)}")
num = df[[c for p in pairs for c in p]].apply(pd.to_numeric, errors="coerce")
if num.values.max() > 40:
    raise SystemExit("GSE310965: values are not on the expected log2-like scale")
lfc = pd.DataFrame({k: num[p] - num[v] for k, (v, p) in enumerate(pairs)})
record("GSE310965", lfc, num.mean(axis=1) > np.log2(10))
print("GSE310965 pairs", len(pairs))

# ---------------------------------------------------------------- GSE251911 (raw counts)
r = pd.read_csv(DL / "geo" / "GSE251911_CYT_RNA-seq_Raw_Count_Matrix.txt.gz", sep="\t", index_col=0)
r.index = [i.split(".")[0] for i in r.index]
cpm = r / r.sum(axis=0) * 1e6
inv = {v: k for k, v in ENS.items()}
cpm.index = [inv.get(i, i) for i in cpm.index]
ids = sorted(set(re.match(r"(Islet_\d+)_", c).group(1) for c in r.columns))
P = [(f"{i}_24Hr_Untreated", f"{i}_24Hr_Cytokines") for i in ids
     if f"{i}_24Hr_Untreated" in r.columns and f"{i}_24Hr_Cytokines" in r.columns]
if len(P) != 19:
    raise SystemExit(f"GSE251911: expected 19 pairs, found {len(P)}")
l2 = np.log2(cpm + 0.5)
lfc = pd.DataFrame({k: l2[c] - l2[u] for k, (u, c) in enumerate(P)})
record("GSE251911", lfc, cpm[[c for p in P for c in p]].mean(axis=1) >= 1)
print("GSE251911 pairs", len(P))

# ---------------------------------------------------------------- GSE35296 (Cufflinks RPKM per transcript)
ref = pd.read_csv(DL / "ucsc" / "hg19_refGene.txt.gz", sep="\t", header=None, usecols=[1, 12])
t2g = dict(zip(ref[1], ref[12]))
vals = {}
files = sorted(glob.glob(str(DL / "geo" / "GSE35296" / "GSM*.gtf.gz")))
if len(files) != 10:
    raise SystemExit(f"GSE35296: expected 10 GTF files, found {len(files)}")
pat = re.compile(r'transcript_id "([^"]+)".*RPKM ([0-9.eE+-]+)')
for f in files:
    s = os.path.basename(f).split("_", 1)[1].replace(".gtf.gz", "")
    acc = {}
    with gzip.open(f, "rt") as h:
        for line in h:
            m = pat.search(line)
            if not m:
                continue
            g = t2g.get(m.group(1))
            if g is None:
                continue
            acc[g] = acc.get(g, 0.0) + float(m.group(2))
    if not acc:
        raise SystemExit(f"{f}: no transcript RPKM parsed")
    vals[s] = pd.Series(acc)
rp = pd.DataFrame(vals).fillna(0)
P = [(f"ID{d}_ctl", f"ID{d}_cyt") for d in range(1, 6)]
l2 = np.log2(rp + 0.1)
lfc = pd.DataFrame({k: l2[c] - l2[u] for k, (u, c) in enumerate(P)})
record("GSE35296", lfc, rp.mean(axis=1) >= 1)
print("GSE35296 pairs", len(P))

pairs_df = pd.DataFrame(pair_rows)
pairs_df.round(5).to_csv(R / "bulk_pairs.tsv", sep="\t", index=False)
pd.DataFrame(bg_rows).to_csv(R / "bulk_background.tsv", sep="\t", index=False)

# ---------------------------------------------------------------- per dataset x gene summaries, and ratios
w = pairs_df.pivot_table(index=["dataset", "pair"], columns="gene", values="change")
w["GPR119_minus_GCG"] = w.GPR119 - w.GCG
w["GPR119_minus_ARX"] = w.GPR119 - w.ARX
w["SSTR2_minus_INS"] = w.SSTR2 - w.INS
rows = []
for ds, x in w.groupby(level="dataset"):
    for g in w.columns:
        v = x[g].dropna()
        p = wilcoxon(v).pvalue if len(v) >= 5 and (v != 0).any() else np.nan
        rows.append(dict(dataset=ds, gene=g, pairs=len(v), up=int((v > 0).sum()), down=int((v < 0).sum()),
                         median_change=round(float(v.median()), 4), wilcoxon_p=float(f"{p:.3g}")))
summ = pd.DataFrame(rows)
summ.to_csv(R / "bulk_summary.tsv", sep="\t", index=False)
print(summ[summ.gene.isin(["GPR119", "SSTR2", "GCG", "INS", "GPR119_minus_GCG", "SSTR2_minus_INS", "IRF1"])]
      .to_string(index=False))

# ---------------------------------------------------------------- sorted human alpha and beta cells
x = pd.read_excel(DL / "geo" / "GSE67543_rna.seq.tpm.xlsx").set_index("GeneName")
aa = [c for c in x.columns if c.startswith("Adult Alpha")]
ab = [c for c in x.columns if c.startswith("Adult Beta")]
so = pd.DataFrame([dict(cell="alpha", sample=c, gene=g, tpm=float(x.loc[g, c])) for g in ["GPR119", "SSTR2"] for c in aa]
                  + [dict(cell="beta", sample=c, gene=g, tpm=float(x.loc[g, c])) for g in ["GPR119", "SSTR2"] for c in ab])
so.round(4).to_csv(R / "sorted_gpr119.tsv", sep="\t", index=False)
print("bulk done")
