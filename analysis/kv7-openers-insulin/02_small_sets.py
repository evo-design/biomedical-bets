"""Tables from the smaller public datasets: Baron inDrop (human and mouse), sorted human and mouse cells, and the
sorted-cell ortholog background. Writes tables to results/.
"""
import gzip
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

A = Path(__file__).resolve().parent
OUT = A / "results"
OUT.mkdir(exist_ok=True)
DL = DATA / "kv7-openers-insulin" / "dl"
# Upper-case symbols; mouse symbols are upper-cased to match (Ins1 and Ins2 kept apart).
GENES = ["KCNQ1", "KCNQ2", "KCNQ3", "KCNQ4", "KCNQ5", "KCNJ11", "ABCC8", "INS", "INS1", "INS2", "GCG", "SST"]

# ---------------------------------------------------------------- Baron et al. 2016 (inDrop, human and mouse)
rows = []
for p in sorted((DL / "geo" / "GSE84133").glob("GSM*_umifm_counts.csv.gz")):
    sample = p.name.split("_")[1]
    species = "human" if sample.startswith("human") else "mouse"
    d = pd.read_csv(p, index_col=0)
    lab = d["assigned_cluster"].to_numpy()
    X = d.drop(columns=["barcode", "assigned_cluster"])
    X.columns = [c.upper() for c in X.columns]
    if X.columns.duplicated().any():
        X = X.T.groupby(level=0).sum().T
    tot = X.sum(axis=1).to_numpy()
    for ct in sorted(set(lab)):
        m = lab == ct
        r = dict(species=species, sample=sample, cell_type=ct, cells=int(m.sum()), total=float(tot[m].sum()))
        for g in GENES:
            if g in X.columns:
                v = X[g].to_numpy()[m]
                r[g] = int(v.sum())
                r[g + "_det"] = int((v > 0).sum())
        rows.append(r)
pd.DataFrame(rows).sort_values(["species", "sample", "cell_type"]).to_csv(OUT / "baron_bytype.tsv", sep="\t", index=False)

# ---------------------------------------------------------------- sorted bulk
x = pd.read_excel(DL / "geo" / "GSE67543_rna.seq.tpm.xlsx")
x = x[~x["GeneName"].duplicated(keep=False)].set_index("GeneName")
ha = [c for c in x.columns if str(c).startswith("Adult Alpha")]
hb = [c for c in x.columns if str(c).startswith("Adult Beta")]
m = pd.read_table(DL / "geo" / "GSE80673_Huising_mouse_deltaVSbetaVSalpha_STAR_mm10_RPKM.txt.gz", index_col=0)
m = m[~m.index.duplicated(keep=False)]
mb = [c for c in m.columns if "Chy" in c]
yfp = [c for c in m.columns if "YFP" in c]
ma = [c for c in yfp if m.loc["Gcg", c] > m.loc["Sst", c]]
md = [c for c in yfp if c not in ma]
srt = []
for ct, cols in [("alpha", ha), ("beta", hb)]:
    for c in cols:
        for g in ["KCNQ1", "KCNQ2", "KCNQ3", "KCNQ4", "KCNQ5", "KCNJ11", "ABCC8", "INS", "GCG"]:
            srt.append(dict(dataset="GSE67543", species="human", unit="TPM", cell_type=ct, sample=c, gene=g,
                            value=float(x.loc[g, c])))
for ct, cols in [("alpha", ma), ("beta", mb), ("delta", md)]:
    for c in cols:
        for g in ["Kcnq1", "Kcnq2", "Kcnq3", "Kcnq4", "Kcnq5", "Kcnj11", "Abcc8", "Ins2", "Gcg", "Sst"]:
            srt.append(dict(dataset="GSE80673", species="mouse", unit="RPKM", cell_type=ct, sample=c, gene=g.upper(),
                            value=float(m.loc[g, c])))
pd.DataFrame(srt).sort_values(["dataset", "cell_type", "gene", "sample"]).to_csv(OUT / "sorted_bulk.tsv", sep="\t",
                                                                                 index=False)

# ---------------------------------------------------------------- ortholog background in the sorted cells
# One-to-one MGI orthologs present once in both sorted tables. Expressed: at least 5 TPM in some human alpha or beta
# sample and at least 1 RPKM in some mouse alpha or beta sample. Non-overlap: every sample of one cell type above every
# sample of the other.
with gzip.open(DL / "mgi" / "HOM_MouseHumanSequence.rpt.gz", "rt") as fh:
    hom = pd.read_table(fh, usecols=[0, 2, 3])
hom.columns = ["key", "tax", "sym"]
cnt = hom.groupby(["key", "tax"]).size().unstack()
ok = cnt.index[(cnt.get(9606) == 1) & (cnt.get(10090) == 1)]
o = hom[hom.key.isin(ok)].pivot(index="key", columns="tax", values="sym").dropna()
o.columns = ["human", "mouse"]
o = o[~o.human.duplicated(keep=False) & ~o.mouse.duplicated(keep=False)]
t = o[o.human.isin(x.index) & o.mouse.isin(m.index)].copy().sort_values("human").reset_index(drop=True)
HA, HB = x.loc[t.human, ha].to_numpy(float), x.loc[t.human, hb].to_numpy(float)
MA, MB = m.loc[t.mouse, ma].to_numpy(float), m.loc[t.mouse, mb].to_numpy(float)
t["h_alpha_min"], t["h_alpha_max"], t["h_alpha_med"] = HA.min(1), HA.max(1), np.median(HA, 1)
t["h_beta_min"], t["h_beta_max"], t["h_beta_med"] = HB.min(1), HB.max(1), np.median(HB, 1)
t["m_alpha_min"], t["m_alpha_max"], t["m_alpha_med"] = MA.min(1), MA.max(1), np.median(MA, 1)
t["m_beta_min"], t["m_beta_max"], t["m_beta_med"] = MB.min(1), MB.max(1), np.median(MB, 1)
t["expressed"] = (np.maximum(HA.max(1), HB.max(1)) >= 5) & (np.maximum(MA.max(1), MB.max(1)) >= 1)
t["h_beta_gt_alpha"] = HB.min(1) > HA.max(1)
t["h_alpha_gt_beta"] = HA.min(1) > HB.max(1)
t["m_alpha_gt_beta"] = MA.min(1) > MB.max(1)
t["m_beta_gt_alpha"] = MB.min(1) > MA.max(1)
t["human_log2_beta_over_alpha"] = np.log2((t.h_beta_med + 1) / (t.h_alpha_med + 1))
t["mouse_log2_beta_over_alpha"] = np.log2((t.m_beta_med + 1) / (t.m_alpha_med + 1))
t.to_csv(OUT / "sorted_orthologs.tsv.gz", sep="\t", index=False, compression={"method": "gzip", "mtime": 0})
print("done")
