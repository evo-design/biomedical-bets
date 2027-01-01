"""Tables from the smaller public datasets: Baron inDrop (human and mouse), sorted human and mouse cells, two full-length
human single-cell studies, Tabula Muris Smart-seq2 pancreas, two cytokine studies of human islets, and the ortholog
background. Writes tables to results/.
"""
import gzip
import io
import re
import sys
import zipfile
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

A = Path(__file__).resolve().parent
OUT = A / "results"
OUT.mkdir(exist_ok=True)
DL = DATA / "prkcb-human-beta" / "dl"
GENES = ["PRKCB", "PRKCA", "PRKCD", "PRKCE", "TXNIP", "INS", "GCG", "IRF1", "PTPRC"]


def series_matrix(path):
    """Sample titles and characteristics of a GEO series matrix, one row per sample."""
    rows = {}
    with gzip.open(path, "rt", errors="replace") as fh:
        for line in fh:
            if not line.startswith("!Sample_title") and not line.startswith("!Sample_characteristics_ch1"):
                continue
            p = line.rstrip("\n").split("\t")
            v = [x.strip('"') for x in p[1:]]
            if p[0] == "!Sample_title":
                rows["title"] = v
            else:
                key = v[0].split(":")[0].strip()
                rows[key] = [x.split(": ", 1)[1] if ": " in x else x for x in v]
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- Baron et al. 2016 (inDrop, human and mouse)
rows, gw = [], {}
for p in sorted((DL / "geo" / "GSE84133").glob("GSM*_umifm_counts.csv.gz")):
    sample = p.name.split("_")[1]
    species = "human" if sample.startswith("human") else "mouse"
    d = pd.read_csv(p, index_col=0)
    lab = d["assigned_cluster"].to_numpy()
    X = d.drop(columns=["barcode", "assigned_cluster"])
    X.columns = [c.upper() for c in X.columns]
    if X.columns.duplicated().any():
        X = X.T.groupby(level=0).sum().T
    tot = X.sum(1).to_numpy()
    for ct in sorted(set(lab)):
        m = lab == ct
        r = dict(species=species, sample=sample, cell_type=ct, cells=int(m.sum()), total=float(tot[m].sum()))
        for g in GENES:
            if g in X.columns:
                v = X[g].to_numpy()[m]
                r[g] = int(v.sum())
                r[g + "_det"] = int((v > 0).sum())
        rows.append(r)
        if ct == "beta":
            gw[(species, sample)] = X.loc[m].sum(0)
bt = pd.DataFrame(rows).sort_values(["species", "sample", "cell_type"])
bt.to_csv(OUT / "baron_bytype.tsv", sep="\t", index=False)
beta_gw = pd.DataFrame({"human": sum(v for (s, _), v in gw.items() if s == "human"),
                        "mouse": sum(v for (s, _), v in gw.items() if s == "mouse")})
beta_gw.index.name = "symbol_upper"
beta_gw.sort_index().to_csv(OUT / "baron_beta_genomewide.tsv.gz", sep="\t", compression={"method": "gzip", "mtime": 0})

# ---------------------------------------------------------------- sorted bulk
x = pd.read_excel(DL / "geo" / "GSE67543_rna.seq.tpm.xlsx")
x = x[~x["GeneName"].duplicated(keep=False)].set_index("GeneName")
srt = []
for ct, pre in [("alpha", "Adult Alpha"), ("beta", "Adult Beta")]:
    for c in [c for c in x.columns if str(c).startswith(pre)]:
        for g in ["PRKCB", "PRKCA", "PRKCD", "PRKCE", "INS", "GCG"]:
            srt.append(dict(dataset="GSE67543", species="human", unit="TPM", cell_type=ct, sample=c, gene=g, value=float(x.loc[g, c])))
m = pd.read_table(DL / "geo" / "GSE80673_Huising_mouse_deltaVSbetaVSalpha_STAR_mm10_RPKM.txt.gz", index_col=0)
m = m[~m.index.duplicated(keep=False)]
beta_cols = [c for c in m.columns if "Chy" in c]
yfp = [c for c in m.columns if "YFP" in c]
alpha_cols = [c for c in yfp if m.loc["Gcg", c] > m.loc["Sst", c]]
delta_cols = [c for c in yfp if c not in alpha_cols]
for ct, cols in [("alpha", alpha_cols), ("beta", beta_cols), ("delta", delta_cols)]:
    for c in cols:
        for g in ["Prkcb", "Prkca", "Prkcd", "Prkce", "Ins2", "Gcg", "Sst"]:
            srt.append(dict(dataset="GSE80673", species="mouse", unit="RPKM", cell_type=ct, sample=c, gene=g.upper(), value=float(m.loc[g, c])))
pd.DataFrame(srt).sort_values(["dataset", "cell_type", "gene", "sample"]).to_csv(OUT / "sorted_bulk.tsv", sep="\t", index=False)

# ---------------------------------------------------------------- full-length human single cells
fl = []
# Xin et al. 2016: RPKM with Entrez gene IDs; columns Sample_k match series-matrix titles "... sample k".
y = pd.read_table(DL / "geo" / "GSE81608_human_islets_rpkm.txt.gz", index_col=0)
y.index = y.index.astype(str)
sm = series_matrix(DL / "geo" / "GSE81608_series_matrix.txt.gz")
sm["col"] = "Sample_" + sm["title"].str.extract(r"sample (\d+)$", expand=False)
sm = sm.set_index("col").loc[list(y.columns)]
entrez = {"PRKCB": "5579", "PRKCA": "5578", "PRKCD": "5580", "PRKCE": "5581", "TXNIP": "10628"}
for (ct, dz), s in sm.groupby(["cell subtype", "condition"]):
    r = dict(study="Xin 2016", unit="RPKM", cell_type=ct, disease=dz, cells=len(s), donors=s["donor id"].nunique())
    for g, e in entrez.items():
        v = y.loc[e, s.index].to_numpy(dtype=float)
        r[g + "_level"] = float(v.mean())
        r[g + "_det"] = int((v > 0).sum())
    fl.append(r)
# Lawlor et al. 2017: RSEM expected counts with Ensembl IDs; pooled CPM, detected = at least one expected count.
z = pd.read_csv(DL / "geo" / "GSE86469_GEO.islet.single.cell.processed.data.RSEM.raw.expected.counts.csv.gz", index_col=0)
sm = series_matrix(DL / "geo" / "GSE86469_series_matrix.txt.gz").set_index("title").loc[list(z.columns)]
ens = {"PRKCB": "ENSG00000166501", "PRKCA": "ENSG00000154229", "PRKCD": "ENSG00000163932", "PRKCE": "ENSG00000171132",
       "TXNIP": "ENSG00000117289"}  # TXNIP under its older Ensembl ID in this table
tot = z.sum(0)
for (ct, dz), s in sm.groupby(["cell type", "disease"]):
    r = dict(study="Lawlor 2017", unit="CPM", cell_type=ct, disease=dz, cells=len(s), donors=s["islet unos id"].nunique())
    for g, e in ens.items():
        v = z.loc[e, s.index].to_numpy(dtype=float)
        r[g + "_level"] = float(v.sum() / tot[s.index].sum() * 1e6)
        r[g + "_det"] = int((v >= 1).sum())
    fl.append(r)
pd.DataFrame(fl).to_csv(OUT / "fulllength.tsv", sep="\t", index=False)

# ---------------------------------------------------------------- Tabula Muris, Smart-seq2 of FACS-sorted pancreas cells
ann = pd.read_csv(DL / "figshare" / "annotations_FACS.csv", index_col=0)
ann = ann[ann.tissue == "Pancreas"]
with zipfile.ZipFile(DL / "figshare" / "FACS.zip") as zf:
    a = pd.read_csv(io.BytesIO(zf.read("FACS/Pancreas-counts.csv")), index_col=0)
cells = [c for c in a.columns if c in ann.index]
a = a[cells]
cls = ann.loc[cells, "cell_ontology_class"].fillna("NA").to_numpy()
mouse = np.array([c.split(".")[2] for c in cells])
tot = a.sum(0).to_numpy()
tm = []
for k in sorted(set(cls)):
    msk = cls == k
    r = dict(cell_type=k, cells=int(msk.sum()), mice=len(set(mouse[msk])), total=float(tot[msk].sum()))
    for g in ["Prkcb", "Prkca", "Txnip"]:
        v = a.loc[g].to_numpy()[msk]
        r[g.upper()] = float(v.sum())
        r[g.upper() + "_det"] = int((v > 0).sum())
    tm.append(r)
pd.DataFrame(tm).to_csv(OUT / "tm_facs_pancreas.tsv", sep="\t", index=False)

# ---------------------------------------------------------------- cytokine studies of human islets
wb = openpyxl.load_workbook(DL / "geo" / "GSE310965_Salmon_Batch-Corrected_Normalized_Counts_PIC_and_Vehicle.xlsx", read_only=True)
it = wb.active.iter_rows(values_only=True)
hdr = next(it)
keep = {}
allrows = []
for r in it:
    allrows.append(r)
    if r[0] in GENES + ["STAT1", "CXCL10"]:
        keep[r[0]] = r[1:]
cy = pd.DataFrame(keep, index=list(hdr[1:])).T
donors = sorted({c.rsplit("_", 1)[0] for c in cy.columns})
cyt = []
for g in cy.index:
    for dn in donors:
        cyt.append(dict(study="GSE310965", donor=dn, gene=g, control=float(cy.loc[g, f"{dn}_VEH"]),
                        treated=float(cy.loc[g, f"{dn}_PIC"])))
full = pd.DataFrame([r[1:] for r in allrows], index=[r[0] for r in allrows], columns=list(hdr[1:])).astype(float)
floor = float(full.min().min())
bz = pd.read_table(DL / "geo" / "GSE205853_Bulk_RNASeq_count.matrix.txt.gz", index_col=0)
bz.index = bz.index.str.split(".").str[0]
cpm = bz / bz.sum(0) * 1e6
ensb = {"PRKCB": "ENSG00000166501", "PRKCA": "ENSG00000154229", "TXNIP": "ENSG00000117289", "IRF1": "ENSG00000125347",
        "CXCL10": "ENSG00000169245", "STAT1": "ENSG00000115415"}
for c in cpm.columns:
    dn, cond = c.split("_")[0], c.split("_")[1]
    if cond != "2cyt-hi":
        continue
    u = [x for x in cpm.columns if x.startswith(dn + "_untreated")]
    for g, e in ensb.items():
        cyt.append(dict(study="GSE205853", donor=dn, gene=g, control=float(cpm.loc[e, u[0]]), treated=float(cpm.loc[e, c])))
cyt = pd.DataFrame(cyt)
cyt["diff"] = np.where(cyt.study == "GSE310965", cyt.treated - cyt.control,
                       np.log2(cyt.treated + 1) - np.log2(cyt.control + 1))
cyt.sort_values(["study", "gene", "donor"]).to_csv(OUT / "cytokine_pairs.tsv", sep="\t", index=False)
pd.DataFrame([dict(study="GSE310965", matrix_floor=floor, genes=len(full))]).to_csv(OUT / "cytokine_floor.tsv", sep="\t", index=False)

# ---------------------------------------------------------------- ortholog background (Baron human vs mouse beta cells)
with gzip.open(DL / "mgi" / "HOM_MouseHumanSequence.rpt.gz", "rt") as fh:
    hom = pd.read_table(fh, usecols=[0, 2, 3])
hom.columns = ["key", "tax", "sym"]
cnt = hom.groupby(["key", "tax"]).size().unstack()
ok = cnt.index[(cnt.get(9606) == 1) & (cnt.get(10090) == 1)]
o = hom[hom.key.isin(ok)].pivot(index="key", columns="tax", values="sym").dropna()
o.columns = ["human", "mouse"]
o = o[~o.human.duplicated(keep=False) & ~o.mouse.duplicated(keep=False)]
hb = beta_gw["human"]
mb = beta_gw["mouse"]
hcpm = hb / hb.sum() * 1e6
mcpm = mb / mb.sum() * 1e6
df = o.assign(h=o.human.str.upper().map(hcpm), m=o.mouse.str.upper().map(mcpm)).dropna()
df = df.assign(log2_mouse_over_human=np.log2((df.m + 1) / (df.h + 1)))
df.sort_values(["log2_mouse_over_human", "human"], ascending=[False, True]).to_csv(OUT / "baron_ortholog_beta.tsv", sep="\t", index=False)
print("done")
