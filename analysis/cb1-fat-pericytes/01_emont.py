"""Pseudobulk the Emont et al. 2022 white-fat snRNA-seq data (GEO GSE176171) by the authors' cell labels.

For each species (Hs, Mm) the 10x count matrix is streamed once and summed into units of donor x depot x cell type
(the authors' cell_type__custom), for every gene. Per-nucleus counts of a few genes (the bet's genes and markers) are
kept too, for detection fractions and for the authors' cell subtypes (cell_subtype__custom).

    python3 analysis/cb1-fat-pericytes/01_emont.py Hs|Mm

Writes WORK/emont_<sp>_units.tsv, WORK/emont_<sp>_counts.npz (units x genes) and WORK/emont_<sp>_nuclei.parquet.
Memory about 6 GB; about 2 (Hs) and 4 (Mm) minutes.
"""
import sys
import time

import numpy as np
import pandas as pd

from common import DL, WORK, read_mtx_stream

sp = sys.argv[1]
assert sp in ("Hs", "Mm")
t0 = time.time()
G = DL / "gse176171"
FOCUS_HS = ["CNR1", "ENPP1", "CNR2", "PECAM1", "VWF", "RGS5", "KCNJ8", "MYH11", "ADIPOQ", "PLIN1", "MRC1", "F13A1",
            "PDGFRA", "PTPRC",
            # endothelial zonation markers: capillary (CA4, BTNL9), venular (ACKR1, SELP), arterial (GJA5)
            "CA4", "BTNL9", "ACKR1", "SELP", "GJA5"]
MM_SYMBOL = {"CA4": "Car4"}   # mouse symbols that are not the human symbol in title case
FOCUS = FOCUS_HS if sp == "Hs" else [MM_SYMBOL.get(g, g[0] + g[1:].lower()) for g in FOCUS_HS]

bars = pd.read_csv(G / f"GSE176171_{sp}10X.counts.barcodes.tsv.gz", header=None)[0].astype(str).to_numpy()
feats = pd.read_csv(G / f"GSE176171_{sp}10X.counts.features.tsv.gz", header=None, sep="\t")
cols = ["cell_id", "donor_id", "biosample_id", "fat__type", "cell_type__custom", "cell_subtype__custom",
        "species__ontology_label", "library_preparation_protocol__ontology_label", "diet__type", "sex__ontology_label",
        "bmi", "n_umis"]
meta = pd.read_csv(G / "GSE176171_cell_metadata.tsv.gz", sep="\t", usecols=cols, low_memory=False)
meta = meta.set_index("cell_id")
assert meta.index.is_unique
missing = ~pd.Index(bars).isin(meta.index)
if missing.any():
    print(f"WARNING: {int(missing.sum())} barcodes have no metadata and are left out", flush=True)
m = meta.reindex(bars)
keys = m[["donor_id", "fat__type", "cell_type__custom"]].astype(str)
ok = ~missing
units = keys[ok].drop_duplicates().sort_values(list(keys.columns)).reset_index(drop=True)
units["unit"] = np.arange(len(units))
cell_unit = np.full(len(bars), -1, dtype=np.int64)
merged = keys.reset_index(drop=True).merge(units, on=list(keys.columns), how="left")
cell_unit[ok] = merged["unit"].to_numpy()[ok].astype(np.int64)
nU, nG, nC = len(units), len(feats), len(bars)
sym = feats[1].astype(str).to_numpy()
fidx = np.array([int(np.where(sym == g)[0][0]) for g in FOCUS])
fpos = np.full(nG, -1, dtype=np.int64)
fpos[fidx] = np.arange(len(fidx))
print(sp, "nuclei", nC, "genes", nG, "units", nU, flush=True)

counts = np.zeros(nU * nG, dtype=np.float64)
cell_tot = np.zeros(nC, dtype=np.float64)
focus = np.zeros(nC * len(FOCUS), dtype=np.float64)
for (nr, nc, nnz), r, c, v in read_mtx_stream(G / f"GSE176171_{sp}10X.counts.mtx.gz", nrows_expected=nG):
    assert nc == nC
    cell_tot += np.bincount(c, weights=v, minlength=nC)
    u = cell_unit[c]
    k = u >= 0
    counts += np.bincount(u[k] * nG + r[k], weights=v[k], minlength=nU * nG)
    f = fpos[r]
    kf = f >= 0
    focus += np.bincount(c[kf] * len(FOCUS) + f[kf], weights=v[kf], minlength=nC * len(FOCUS))
    print(f"  {time.time() - t0:.0f}s", flush=True)

agree = float(np.mean(np.isclose(cell_tot[ok], m["n_umis"].to_numpy()[ok])))
print("share of nuclei whose matrix total equals the metadata n_umis:", round(agree, 4), flush=True)
counts = counts.reshape(nU, nG)
mm = m[ok].copy()
mm["unit"] = cell_unit[ok]
g = mm.groupby("unit")
units["n_nuclei"] = g.size().reindex(units.unit).to_numpy()
units["lib"] = counts.sum(axis=1)
for col in ["biosample_id", "diet__type", "sex__ontology_label", "bmi", "library_preparation_protocol__ontology_label"]:
    units[col] = g[col].first().reindex(units.unit).to_numpy()
units.to_csv(WORK / f"emont_{sp}_units.tsv", sep="\t", index=False)
np.savez_compressed(WORK / f"emont_{sp}_counts.npz", counts=counts.astype(np.float32), gene_id=feats[0].astype(str).to_numpy(),
                    gene_sym=sym)
nuc = pd.DataFrame(focus.reshape(nC, len(FOCUS)).astype(np.int32), columns=FOCUS)
nuc.insert(0, "total", cell_tot.astype(np.int64))
for col in ["cell_subtype__custom", "cell_type__custom", "fat__type", "biosample_id", "donor_id"]:
    nuc.insert(0, col, m[col].astype(str).to_numpy())
nuc = nuc[ok].reset_index(drop=True)
nuc.to_parquet(WORK / f"emont_{sp}_nuclei.parquet", index=False)
print("done", f"{time.time() - t0:.0f}s", flush=True)
