"""CA4 in choroidal endothelium of two human choroid datasets from one laboratory and in adult human brain endothelium.

Choroid: Voigt et al. 2019 (GEO GSE135922; 14 samples from 7 donors, macular and peripheral punches; donors 4-7 enriched
for CD31+ cells) and Voigt et al. 2022 (GSE183320; 21 donors, CD31-enriched). Brain: Walchli et al. 2024 (GSE256493),
the 11 adult temporal-lobe samples (sorted or unsorted endothelium, 10x) from 9 patients (GEO sample titles
TL_patient1 to TL_patient10; patients 9 and 10 each gave two libraries), cells with at least 500 counts.

The two choroid datasets share libraries: each 2019 sample is matched to the 2022 sample with which it shares the most
cell barcodes (first 16 bases), and a share above half of the 2019 sample's barcodes marks the same library, hence the
same donor (results/voigt_shared_libraries.tsv). The 2019 tables carry no disease status; a 2019 donor whose library
recurs in the 2022 data takes the 2022 status, and the others are recorded as "not given".

The 2019 files hold Seurat log-normalized values, log1p(count / N x 10,000). Counts are recovered per cell as
expm1(value) / (smallest nonzero expm1(value) of that cell), and the step stops if fewer than 98% of recovered nonzero
values are within 0.02 of an integer.

Endothelial cells are called without CA4, with two marker sets:
  call A: at least 2 of PECAM1, CDH5, VWF, CLDN5, EGFL7, FLT1 detected and no PTPRC; arterial = any of GJA5, GJA4,
          HEY1, SEMA3G, FBLN5; venous = ACKR1 (DARC in the 2019 hg19 files)
  call B: at least 2 of CDH5, VWF, ESAM, EMCN, ERG, TIE1, no PTPRC and no RPE or melanocyte marker (RPE65, BEST1, PMEL,
          MLANA, TYRP1); arterial = any of GJA5, GJA4, HEY1, SEMA3G, FBLN5, BMX; venous = ACKR1 or SELP
Capillary-type = endothelial cell with no arterial and no venous read; artery-or-vein = endothelial cell with either.
Also summed: endothelial cells (call B) within each author cluster (2019) and every author cell label (2022).

Outputs: results/independent_samples.tsv, one row per sample x call x class with summed counts and CP10K (the donor
column is the patient for the brain samples); results/voigt_shared_libraries.tsv.
"""
import gzip

import numpy as np
import pandas as pd

from common import DL, RES

CALLS = {
    "A": dict(ec=["PECAM1", "CDH5", "VWF", "CLDN5", "EGFL7", "FLT1"], art=["GJA5", "GJA4", "HEY1", "SEMA3G", "FBLN5"],
              ven=["ACKR1"], excl=[]),
    "B": dict(ec=["CDH5", "VWF", "ESAM", "EMCN", "ERG", "TIE1"], art=["GJA5", "GJA4", "HEY1", "SEMA3G", "FBLN5", "BMX"],
              ven=["ACKR1", "SELP"], excl=["RPE65", "BEST1", "PMEL", "MLANA", "TYRP1"]),
}
KEEP = sorted({x for c in CALLS.values() for k in c.values() for x in k} | {"CA4", "PTPRC", "PLVAP"})
ALIAS = {"ACKR1": "DARC"}
# GEO sample titles of the Walchli adult temporal-lobe samples (patient of each library)
WALCHLI_PATIENT = {"GSM8101534": "TL_patient1", "GSM8101535": "TL_patient2", "GSM8101536": "TL_patient3",
                   "GSM8101537": "TL_patient4", "GSM8101538": "TL_patient5", "GSM8101539": "TL_patient6",
                   "GSM8101597": "TL_patient7", "GSM8101593": "TL_patient9", "GSM8101594": "TL_patient9",
                   "GSM8101598": "TL_patient10", "GSM8101599": "TL_patient10"}
rows = []


def take(names, getcol, n):
    """DataFrame of KEEP genes (zeros if a gene is absent, recorded in 'absent')."""
    idx = {}
    for i, nm in enumerate(names):
        idx.setdefault(nm, i)
    out, absent = {}, []
    for gname in KEEP:
        j = idx.get(gname, idx.get(ALIAS.get(gname, ""), None))
        if j is None:
            absent.append(gname)
            out[gname] = np.zeros(n)
        else:
            out[gname] = getcol(j)
    return pd.DataFrame(out), absent


def classes(c, call):
    p = CALLS[call]
    ec = ((c[p["ec"]] > 0).sum(axis=1) >= 2) & (c["PTPRC"] == 0)
    if p["excl"]:
        ec &= (c[p["excl"]] > 0).sum(axis=1) == 0
    art = (c[p["art"]] > 0).any(axis=1)
    ven = (c[p["ven"]] > 0).any(axis=1)
    return {"EC_all": ec.to_numpy(), "EC_capillary_type": (ec & ~art & ~ven).to_numpy(),
            "EC_artery_or_vein": (ec & (art | ven)).to_numpy()}


def add(meta, call, cls, mask, c, tot):
    t = float(tot[mask].sum())
    r = dict(meta, call=call, cls=cls, n_cells=int(mask.sum()), total_counts=t)
    for gname in ("CA4", "CDH5", "PLVAP"):
        s = float(c.loc[mask, gname].sum())
        r[gname + "_counts"] = s
        r[gname] = s / t * 1e4 if t > 0 else np.nan
    rows.append(r)


# ---- Voigt 2022 ----
bc22 = {}
META22 = ["barcode", "disease_status", "MMP9_rs4810482", "celltype", "library", "age", "sex", "PMI"]
for f in sorted((DL / "voigt2022").glob("GSM*_counts.csv.gz")):
    d = pd.read_csv(f)
    lab = d["library"].iloc[0]
    status = d["disease_status"].iloc[0]
    celltype = d["celltype"].astype(str).to_numpy()
    d_bc = d["barcode"].astype(str).str[:16]
    num = d.drop(columns=META22)
    del d
    tot = num.to_numpy(np.float64).sum(axis=1)
    c, absent = take(list(num.columns), lambda j: num.iloc[:, j].to_numpy(np.float64), len(num))
    if absent:
        raise SystemExit(f"{f.name}: genes absent {absent}")
    del num
    meta = dict(dataset="Voigt2022", sample=lab, donor=lab.split("_")[1], region="choroid", enriched=True, status=status)
    bc22[lab] = (set(d_bc), status)
    for call in CALLS:
        for cls, m in classes(c, call).items():
            add(meta, call, cls, m, c, tot)
    for lb in sorted(set(celltype)):
        add(meta, "author", f"author_label_{lb}", celltype == lb, c, tot)
    print(f.name, "cells", len(tot), flush=True)


# ---- Voigt 2019 ----
shared = []
for f in sorted((DL / "voigt2019").glob("GSM*_expression.tsv.gz")):
    d = pd.read_csv(f, sep=" ", quotechar='"', index_col=0)
    lab = d["library"].iloc[0]
    clus = d["final_cluster_labels"].astype(str).to_numpy()
    bc = set(d["barcode"].astype(str).str[:16])
    best = max(bc22, key=lambda k: len(bc & bc22[k][0]))
    frac = len(bc & bc22[best][0]) / len(bc)
    same = frac > 0.5
    shared.append(dict(sample_2019=lab, file=f.name, n_barcodes=len(bc), best_2022=best,
                       shared_barcodes=len(bc & bc22[best][0]), shared_fraction=round(frac, 4), same_library=same))
    names = list(d.columns[3:])
    e = np.expm1(d.iloc[:, 3:].to_numpy(np.float64))
    del d
    unit = np.where(e > 0, e, np.inf).min(axis=1)
    cnt = e / unit[:, None]
    del e
    nz = cnt > 0
    integ = float(np.mean(np.abs(cnt[nz] - np.round(cnt[nz])) < 0.02))
    if integ < 0.98:
        raise SystemExit(f"{f.name}: recovered counts are not integral ({integ:.4f})")
    cnt = np.round(cnt)
    tot = cnt.sum(axis=1)
    c, absent = take(names, lambda j: cnt[:, j], len(cnt))
    del cnt
    meta = dict(dataset="Voigt2019", sample=lab, donor=lab.split("_donor_")[1].split("_")[0],
                region=lab.split("_")[0], enriched="_enriched_" in f.name,
                status=bc22[best][1] if same else "not given", same_library_2022=best if same else "")
    for call in CALLS:
        for cls, m in classes(c, call).items():
            add(meta, call, cls, m, c, tot)
    ecB = classes(c, "B")["EC_all"]
    for cl in sorted(set(clus[ecB]), key=lambda x: int(x) if x.isdigit() else 999):
        add(meta, "B", f"author_cluster_{cl}", ecB & (clus == cl), c, tot)
    print(f.name, "cells", len(tot), "integrality", round(integ, 4), "absent", absent, "shared barcodes with", best,
          round(frac, 4), flush=True)
pd.DataFrame(shared).to_csv(RES / "voigt_shared_libraries.tsv", sep="\t", index=False)


# ---- Walchli 2024, adult temporal lobe ----
def read_mtx(path):
    with gzip.open(path, "rt") as fh:
        skip = 0
        for line in fh:
            skip += 1
            if not line.startswith("%"):
                ng, nc, nnz = map(int, line.split())
                break
    m = pd.read_csv(path, sep=" ", header=None, skiprows=skip, names=["g", "c", "v"],
                    dtype={"g": np.int32, "c": np.int32, "v": np.float64})
    if len(m) != nnz:
        raise RuntimeError(f"{path}: {len(m)} entries, header says {nnz}")
    return m, ng, nc


for f in sorted((DL / "walchli2024").glob("GSM*_matrix.mtx.gz")):
    s = f.name.replace("_matrix.mtx.gz", "")
    feats = pd.read_csv(DL / "walchli2024" / f"{s}_features.tsv.gz", sep="\t", header=None)
    m, ng, nc = read_mtx(f)
    if ng != len(feats):
        raise RuntimeError(f"{s}: feature count mismatch")
    tot = np.bincount(m.c.to_numpy() - 1, weights=m.v.to_numpy(), minlength=nc)
    names = feats[1].astype(str).tolist()
    idx = {}
    for i, nm in enumerate(names):
        idx.setdefault(nm, i)
    want = {idx[x] + 1: x for x in KEEP if x in idx}
    sub = m[m.g.isin(list(want))]
    c = pd.DataFrame({x: np.zeros(nc) for x in KEEP})
    for gi, x in want.items():
        q = sub[sub.g == gi]
        c.loc[q.c.to_numpy() - 1, x] = q.v.to_numpy()
    keep = tot >= 500
    c = c[keep].reset_index(drop=True)
    tot = tot[keep]
    meta = dict(dataset="Walchli2024_adult_brain", sample=s, donor=WALCHLI_PATIENT[s.split("_")[0]],
                region="temporal lobe", enriched=True, status="adult brain")
    for call in CALLS:
        for cls, mk in classes(c, call).items():
            add(meta, call, cls, mk, c, tot)
    print(s, "cells >= 500 counts", int(keep.sum()), "absent", [x for x in KEEP if x not in idx], flush=True)

R = pd.DataFrame(rows).sort_values(["dataset", "sample", "call", "cls"]).reset_index(drop=True)
R.to_csv(RES / "independent_samples.tsv", sep="\t", index=False, float_format="%.6g")
print("rows", len(R))
