"""Extract plasma cells, their UMI counts and clone labels from each single-cell cohort.

    python 01_extract.py GSE193531
    python 01_extract.py GSE232988 <decompressed GSE232988 h5ad>
    python 01_extract.py GSE293872

Writes WORK/<cohort>_pcs.npz (cells x genes, UMIs), WORK/<cohort>_genes.tsv and WORK/<cohort>_cells.tsv.gz with
columns donor, stage and state (clone, normal, or na), plus results/<cohort>_clone_calls.tsv for GSE293872.

Clone labels
  GSE193531  the authors' per-cell normal or neoplastic call (Boiarsky et al. 2022); every cell in the file is a plasma cell.
  GSE232988  the authors' cell type "Plasma Cells" without their low-quality flag; clone = cells of an expanded BCR
             clonotype, normal = cells of non-expanded clonotypes (authors' isExpandedClonotype). Expanded clonotypes
             of healthy volunteers are benign and set to na.
  GSE293872  no BCR contigs are public, so plasma cells are gated on RNA and the clone is the most frequent pair of
             light-chain isotype and dominant light-chain V gene among a patient's plasma cells. Normal plasma cells
             carry the other isotype, or the same isotype with a different V gene and under 10% of light-chain V
             reads from the clone's V gene. Patients whose clone covers under 30% of plasma cells are set to na; in
             healthy marrows every assigned plasma cell counts as normal.
"""
import glob
import gzip
import os
import re
import sys

import numpy as np
import pandas as pd
import scipy.io as sio
import scipy.sparse as sp

from common import GEO, WORK, RES, is_ig

WORK.mkdir(parents=True, exist_ok=True)
RES.mkdir(parents=True, exist_ok=True)


def save(name, X, genes, cells):
    X = sp.csr_matrix(X)
    X.sort_indices()
    sp.save_npz(WORK / f"{name}_pcs.npz", X)
    pd.DataFrame({"gene": genes}).to_csv(WORK / f"{name}_genes.tsv", sep="\t", index=False)
    cells[["donor", "stage", "state"]].to_csv(WORK / f"{name}_cells.tsv.gz", sep="\t", index=False)
    print(name, "plasma cells", X.shape[0], "genes", X.shape[1])
    print(pd.crosstab(cells.stage, cells.state).to_string(), flush=True)


def gse193531():
    meta = pd.read_csv(GEO / "GSE193531_cell-level-metadata.csv.gz")
    with gzip.open(GEO / "GSE193531_umi-count-matrix.csv.gz", "rt") as fh:
        header = fh.readline().rstrip("\n").split(",")[1:]
        m = meta.set_index("index").loc[header].reset_index()
        genes, rows, cols, vals = [], [], [], []
        for gi, line in enumerate(fh):
            name, rest = line.split(",", 1)
            v = np.array(rest.split(","), dtype=np.float64)
            if len(v) != len(header):
                raise ValueError(f"row {name}: {len(v)} values, expected {len(header)}")
            nz = np.nonzero(v)[0]
            genes.append(name)
            rows.append(np.full(len(nz), gi, np.int32))
            cols.append(nz.astype(np.int32))
            vals.append(v[nz])
    vals = np.concatenate(vals)
    assert np.allclose(vals, np.round(vals)), "GSE193531 matrix is not integer counts"
    X = sp.csr_matrix((vals.astype(np.int32), (np.concatenate(cols), np.concatenate(rows))), shape=(len(header), len(genes)))
    tot = np.asarray(X.sum(1)).ravel()
    dev = float(np.abs(tot - m.n_counts.to_numpy()).max())
    print("GSE193531 max |cell total - metadata n_counts|:", dev)
    assert dev < 1e-6, "cell totals differ from the authors' n_counts"
    cells = pd.DataFrame({"donor": m.sample_ID.astype(str), "stage": m.disease_stage.astype(str),
                          "state": m.normal_or_neoplastic.map({"neoplastic": "clone", "normal": "normal"}).fillna("na")})
    save("GSE193531", X, np.array(genes), cells)


def gse232988(h5ad):
    import h5py
    dec = lambda a: np.array([x.decode() if isinstance(x, bytes) else x for x in a])  # noqa: E731
    f = h5py.File(h5ad, "r")
    cats = f["obs/__categories"]
    obs = pd.DataFrame()
    for k in ["batch", "cellType", "cohort", "isExpandedClonotype"]:
        codes = f["obs"][k][:]
        v = dec(cats[k][:])[np.where(codes < 0, 0, codes)].astype(object)
        v[codes < 0] = "nan"
        obs[k] = v
    obs["lowq"] = f["obs/isLowQuality"][:].astype(bool)
    # one sample per donor: every batch belongs to one cohort (31 healthy, 28 MGUS, 32 smouldering, 32 myeloma)
    assert (obs.groupby("batch").cohort.nunique() == 1).all()
    print("batches by cohort:", obs.groupby("batch").cohort.first().value_counts().to_dict())
    rows = np.where((obs.cellType == "Plasma Cells").to_numpy() & ~obs.lowq.to_numpy())[0]
    genes = dec(f["raw/var/_index"][:])
    indptr = f["raw/X/indptr"][:]
    dl, il, ptr = [], [], [0]
    for r in np.split(rows, np.where(np.diff(rows) != 1)[0] + 1):
        s, e = indptr[r[0]], indptr[r[-1] + 1]
        dl.append(f["raw/X/data"][s:e])
        il.append(f["raw/X/indices"][s:e])
        ptr.extend((indptr[r[0]:r[-1] + 2] - s + ptr[-1])[1:].tolist())
    data = np.concatenate(dl)
    assert np.allclose(data, np.round(data)), "raw/X is not integer counts"
    X = sp.csr_matrix((data.astype(np.int32), np.concatenate(il), np.array(ptr)), shape=(len(rows), len(genes)))
    po = obs.iloc[rows].reset_index(drop=True)
    cells = pd.DataFrame({"donor": po.batch.astype(str), "stage": po.cohort.astype(str),
                          "state": po.isExpandedClonotype.map({"True": "clone", "False": "normal"}).fillna("na")})
    cells.loc[(cells.stage == "HV") & (cells.state == "clone"), "state"] = "na"
    save("GSE232988", X, genes, cells)


PCM = ["MZB1", "JCHAIN", "SDC1", "TNFRSF17", "XBP1", "PRDM1", "IRF4"]


def gse293872():
    mats, metas, genes0 = [], [], None
    calls = []
    for mf in sorted(glob.glob(str(GEO / "GSE293872" / "*_gex_matrix.mtx.gz"))):
        pre = mf.replace("_matrix.mtx.gz", "")
        sample = os.path.basename(mf).split("_")[1]
        feats = pd.read_csv(f"{pre}_features.tsv.gz", sep="\t", header=None)
        bc = pd.read_csv(f"{pre}_barcodes.tsv.gz", sep="\t", header=None)[0].to_numpy()
        genes = feats[1].astype(str).to_numpy()
        if genes0 is None:
            genes0 = genes
        assert (genes == genes0).all(), f"{sample}: feature order differs"
        X = sp.csr_matrix(sio.mmread(mf).T.tocsr())
        assert X.shape == (len(bc), len(genes)), f"{sample}: shape {X.shape}"
        g = {x: i for i, x in enumerate(genes)}
        col = lambda name: np.asarray(X[:, g[name]].todense()).ravel()  # noqa: E731
        tot = np.asarray(X.sum(1)).ravel()
        isig = is_ig(genes)
        ismt = np.array([x.startswith("MT-") for x in genes])
        igf = np.asarray(X[:, isig].sum(1)).ravel() / np.maximum(tot, 1)
        mtf = np.asarray(X[:, ismt].sum(1)).ravel() / np.maximum(tot, 1)
        npcm = sum((col(m) > 0).astype(int) for m in PCM)
        # plasma-cell gate: depth, mitochondrial share, immunoglobulin share, plasma-cell markers, and no B-cell,
        # T-cell, monocyte or red-cell signal
        gate = ((tot >= 500) & (mtf < 0.20) & (igf >= 0.20) & (npcm >= 2) & (col("MS4A1") <= 1) & (col("CD3E") == 0)
                & ((col("LYZ") + col("CD14")) == 0) & (col("HBB") / np.maximum(tot, 1) < 0.01))
        kap = col("IGKC")
        lam = sum(col(x) for x in genes if re.match(r"^IGLC\d$", x))
        iso = np.where(kap > lam, "K", np.where(lam > kap, "L", ""))
        vidx = [i for i, x in enumerate(genes) if re.match(r"^IG[KL]V", x)]
        V = X[:, vidx].toarray()
        order = np.argsort(-V, axis=1, kind="stable")
        top, sec = V[np.arange(len(V)), order[:, 0]], V[np.arange(len(V)), order[:, 1]]
        topv = np.where((top >= 2) & (top > sec), genes[vidx][order[:, 0]], "")
        sel = np.where(gate)[0]
        m = pd.DataFrame({"iso": iso[sel], "topv": topv[sel]})
        combo = m.iso + ":" + m.topv
        assigned = ((m.iso != "") & (m.topv != "")).to_numpy()
        vc = combo[assigned].value_counts()
        clone = vc.index[0] if len(vc) else ""
        ciso, cv = clone.split(":") if clone else ("", "")
        lv_tot = V.sum(1)
        cvi = vidx.index(g[cv]) if cv else None
        share = V[sel, cvi] / np.maximum(lv_tot[sel], 1) if cv else np.zeros(len(sel))
        is_clone = assigned & (m.iso == ciso).to_numpy() & (m.topv == cv).to_numpy()
        is_norm = assigned & ((m.iso != ciso).to_numpy() | ((m.iso == ciso).to_numpy() & (m.topv != cv).to_numpy() & (share < 0.10)))
        state = np.where(is_clone, "clone", np.where(is_norm, "normal", "na"))
        stage = re.sub(r"\d+$", "", sample)
        frac = is_clone.sum() / max(len(sel), 1)
        calls.append([sample, stage, len(bc), len(sel), int(assigned.sum()), clone, frac,
                      (vc.iloc[1] / assigned.sum()) if len(vc) > 1 else np.nan, int(is_clone.sum()), int(is_norm.sum())])
        mats.append(X[sel])
        metas.append(pd.DataFrame({"donor": sample, "stage": stage, "state": state, "iso": m.iso, "clone_iso": ciso}))
    C = pd.DataFrame(calls, columns=["sample", "stage", "barcodes", "plasma_cells", "assigned", "top_pair", "top_pair_share",
                                     "second_pair_share", "clone_cells", "normal_cells"])
    C["status"] = np.where(C.stage == "HA", "healthy",
                           np.where(C.top_pair_share >= 0.30, "clone called", "excluded (clone under 30% of plasma cells)"))
    C.sort_values("sample").to_csv(RES / "GSE293872_clone_calls.tsv", sep="\t", index=False, float_format="%.4f")
    print(C.to_string(index=False), flush=True)
    cells = pd.concat(metas, ignore_index=True)
    healthy = cells.stage == "HA"
    cells.loc[healthy & cells.state.isin(["clone", "normal"]), "state"] = "normal"
    excluded = C.loc[C.status.str.startswith("excluded"), "sample"].tolist()
    print("patients excluded (clone under 30% of plasma cells):", excluded)
    cells.loc[cells.donor.isin(excluded), "state"] = "na"
    save("GSE293872", sp.vstack(mats).tocsr(), genes0, cells)
    # opposite-isotype sensitivity labels: normal plasma cells restricted to the light-chain isotype the clone lacks
    opp = cells.copy()
    keep = (cells.iso != cells.clone_iso) & cells.iso.isin(["K", "L"])
    opp.loc[(opp.state == "normal") & ~keep & ~healthy, "state"] = "na"
    opp[["donor", "stage", "state"]].to_csv(WORK / "GSE293872_cells_opposite_isotype.tsv.gz", sep="\t", index=False)


if __name__ == "__main__":
    which = sys.argv[1]
    if which == "GSE193531":
        gse193531()
    elif which == "GSE232988":
        gse232988(sys.argv[2])
    elif which == "GSE293872":
        gse293872()
    else:
        raise SystemExit(f"unknown cohort {which}")
