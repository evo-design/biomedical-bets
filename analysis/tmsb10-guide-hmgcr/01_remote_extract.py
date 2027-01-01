"""Read the rows this analysis needs from two large public h5ad files by HTTP range requests, without downloading them.

  CD4  primary human CD4 T cells, genome-scale CRISPRi Perturb-seq (Zhu, Dann et al. 2026), pseudobulk per guide, donor
       and culture condition (GWCD4i.pseudobulk_merged.h5ad, public S3 bucket). Rows: 60 random non-targeting
       pseudobulks per donor and condition (seed 69) plus every pseudobulk of the focus guides. Columns: panel genes.
  JURKAT  Jurkat essential-gene CRISPRi Perturb-seq raw single cells (Nadig et al. 2025; GSE264667 copy on Hugging
       Face, pinned revision). Rows: every TMSB10, HMGCR and AAR2 cell plus 1,500 random non-targeting cells (seed 69).
  LABELS  guide-pair identifiers (obs categories) of the TMSB10, HMGCR and AAR2 perturbations in the K562 essential, RPE1,
       HepG2 and Jurkat single-cell files of the same Hugging Face repository.

Outputs (cached; delete them to re-read): DATA/tmsb10-guide-hmgcr/remote/cd4_rows.tsv, jurkat_rows.tsv,
obs_labels.tsv.
usage: python3 -I 01_remote_extract.py
"""
import re
import sys
import time
from pathlib import Path

import fsspec
import h5py
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

OUT = DATA / "tmsb10-guide-hmgcr" / "remote"
OUT.mkdir(parents=True, exist_ok=True)

CD4_URL = "https://genome-scale-tcell-perturb-seq.s3.amazonaws.com/marson2025_data/GWCD4i.pseudobulk_merged.h5ad"
JUR_URL = ("https://huggingface.co/datasets/arcinstitute/Replogle-Nadig-Preprint/resolve/"
           "833d2be9f604dd656ebaddf875d9ad3fbf5dda0d/GSE264667_jurkat_raw_singlecell_01.h5ad")
PANEL = ["TMSB10", "HMGCR", "HMGCS1", "LDLR", "INSIG1", "SQLE", "FDPS", "LSS", "MVD", "SREBF2", "DHCR7", "FDFT1", "IDI1",
         "MSMO1", "TLK1", "AAR2", "CLIP1", "ACAT2", "TRABD2A", "ACTB"]
CD4_FOCUS = ["TMSB10-1", "TMSB10-2", "HMGCR-1", "HMGCR-2", "TLK1-1", "TLK1-2", "AAR2-1", "AAR2-2", "CLIP1-1", "CLIP1-2",
             "TRABD2A-1", "TRABD2A-2"]


def cat(ds):
    """Decode an AnnData categorical or string column."""
    if isinstance(ds, h5py.Group):
        return ds["categories"].asstr()[:][ds["codes"][:]]
    return ds.asstr()[:] if ds.dtype.kind == "O" else ds[:]


def cd4():
    out = OUT / "cd4_rows.tsv"
    if out.exists() and out.stat().st_size > 0:
        print("have", out)
        return
    t0 = time.time()
    fs = fsspec.filesystem("https", client_kwargs={"timeout": None})
    with fs.open(CD4_URL, "rb", block_size=1 << 18, cache_type="blockcache") as fh, h5py.File(fh, "r") as h:
        obs = pd.DataFrame({k: cat(h["obs"][k]) for k in ["guide_id", "perturbed_gene_name", "donor_id",
                                                           "culture_condition", "guide_type", "n_cells", "total_counts"]})
        vn = cat(h["var"]["gene_name"])
        gidx = {g: int(np.where(vn == g)[0][0]) for g in PANEL if (vn == g).any()}
        missing = [g for g in PANEL if g not in gidx]
        if missing:
            print("WARNING genes absent from CD4 var:", missing, flush=True)
        ntc = obs.guide_type.astype(str).str.lower().str.contains("non").values
        rng = np.random.default_rng(69)
        rows = []
        for (_, _), g in obs[ntc].groupby(["donor_id", "culture_condition"], sort=True):
            rows += sorted(rng.choice(g.index.values, size=min(60, len(g)), replace=False).tolist())
        foc = obs.index[obs.guide_id.isin(CD4_FOCUS).values].tolist()
        rows = sorted(set(rows) | set(foc))
        indptr = h["X"]["indptr"][:]
        ind_ds, dat_ds = h["X"]["indices"], h["X"]["data"]
        cols = {v: k for k, v in gidx.items()}
        recs = []
        for k, r in enumerate(rows):
            a, b = int(indptr[r]), int(indptr[r + 1])
            ii, dd = ind_ds[a:b], dat_ds[a:b]
            x = dict.fromkeys(gidx, 0.0)
            for i, d in zip(ii, dd):
                if int(i) in cols:
                    x[cols[int(i)]] = float(d)
            x["row"] = int(r)
            recs.append(x)
            if k % 200 == 0:
                print("cd4 read", k, "of", len(rows), f"{time.time() - t0:.0f}s", flush=True)
    m = pd.DataFrame(recs).set_index("row")
    tab = obs.loc[m.index].join(m)
    tab["is_ntc"] = ntc[tab.index.values]
    tab.sort_index().to_csv(out, sep="\t")
    print("cd4 rows", len(tab), f"{time.time() - t0:.0f}s", flush=True)


def jurkat():
    out = OUT / "jurkat_rows.tsv"
    if out.exists() and out.stat().st_size > 0:
        print("have", out)
        return
    t0 = time.time()
    rng = np.random.default_rng(69)
    fs = fsspec.filesystem("https", block_size=1 << 16)
    with fs.open(JUR_URL, "rb", cache_type="none") as fh, h5py.File(fh, "r") as f:
        names = cat(f["obs"]["gene"])
        vn = cat(f["var"]["gene_name"])
        genes = [g for g in PANEL if (vn == g).any()]
        print("Jurkat genes absent:", [g for g in PANEL if g not in genes], flush=True)
        gi = [int(np.where(vn == g)[0][0]) for g in genes]
        X = f["X"]
        groups = {"TMSB10": np.where(names == "TMSB10")[0], "HMGCR": np.where(names == "HMGCR")[0],
                  "AAR2": np.where(names == "AAR2")[0],
                  "NTC": np.sort(rng.choice(np.where(names == "non-targeting")[0], 1500, replace=False))}
        recs = []
        for k, idx in groups.items():
            for i in idx:
                r = X[int(i), :]
                recs.append([k, int(i), float(r.sum())] + [float(v) for v in r[gi]])
            print("jurkat", k, len(idx), f"{time.time() - t0:.0f}s", flush=True)
    pd.DataFrame(recs, columns=["group", "cell", "total"] + genes).to_csv(out, sep="\t", index=False)


RN = "https://huggingface.co/datasets/arcinstitute/Replogle-Nadig-Preprint/resolve/833d2be9f604dd656ebaddf875d9ad3fbf5dda0d/"
LABEL_FILES = {"K562 essential": RN + "K562_essential_normalized_singlecell_01.h5ad",
               "RPE1": RN + "rpe1_normalized_singlecell_01.h5ad",
               "HepG2": RN + "GSE264667_hepg2_raw_singlecell_01.h5ad",
               "Jurkat": JUR_URL}


def labels():
    """Guide-pair identifiers (obs categories) of the TMSB10, HMGCR and AAR2 perturbations in each single-cell file."""
    out = OUT / "obs_labels.tsv"
    if out.exists() and out.stat().st_size > 0:
        print("have", out)
        return
    rows = []
    fs = fsspec.filesystem("https", block_size=1 << 20)
    for ds, url in LABEL_FILES.items():
        with fs.open(url, "rb") as fh, h5py.File(fh, "r") as f:
            obs = f["obs"]
            for k in sorted(obs.keys()):
                node = obs[k]
                cats = None
                if isinstance(node, h5py.Group) and "categories" in node:
                    cats = node["categories"][:]
                elif "__categories" in obs and k in obs["__categories"]:
                    cats = obs["__categories"][k][:]
                if cats is None:
                    continue
                for c in cats:
                    c = c.decode() if isinstance(c, bytes) else str(c)
                    if "TMSB10" in c or "HMGCR" in c or re.search(r"(^|_)AAR2(_|$)", c):
                        rows.append((ds, k, c))
        print("labels", ds, flush=True)
    pd.DataFrame(rows, columns=["dataset", "column", "value"]).to_csv(out, sep="\t", index=False)


if __name__ == "__main__":
    cd4()
    jurkat()
    labels()
