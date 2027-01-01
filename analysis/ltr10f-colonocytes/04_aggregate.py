"""Collect per-library counts into compact tables (step 04).

Reads DATA/ltr10f-colonocytes/counts/<dataset>/*.npz and writes DATA/ltr10f-colonocytes/agg/:
  cells.parquet   one row per labelled cell with fragments: dataset, library, donor, sample_class, group and per-cell
                  counts (insertions on chr1-22/X, blacklist, promoters, TSS core and flanks, AP-1 sites, LTR10F, LTR10A
                  and their flanks, short fragments)
  lg.tsv          one row per (library, cell group) with the number of cells
  lg_mats.npz     per (library, group) row: insertions summed by LTR subfamily, per LTR10A/F copy, per LTR10A/F copy
                  flanks, per shuffle replicate (LTR10F- and LTR10A-matched sets), per gene promoter, per 1-Mb bin, and
                  the fragment-length histogram
  pooled_shuf.npz per (dataset, sample class, group): insertions in each shuffled region (pooled over libraries)
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

BASE = DATA / "ltr10f-colonocytes"
OUT = BASE / "agg"
OUT.mkdir(parents=True, exist_ok=True)
DATASETS = ["becker", "gse273194", "gse184462", "tcga"]

copies = pd.read_csv(BASE / "regions/ltr_copies.tsv.gz", sep="\t")
sub_codes, sub_names = pd.factorize(copies.subfamily, sort=True)
focus_idx = np.flatnonzero(copies.subfamily.isin(["LTR10F", "LTR10A"]).to_numpy())
focus_ids = copies.copy_id.to_numpy()[focus_idx]
flank = pd.read_csv(BASE / "regions/flank_windows.tsv.gz", sep="\t")
fl_codes = pd.Index(focus_ids).get_indexer(flank.copy_id)
if (fl_codes < 0).any():
    raise SystemExit("flank window without a matching LTR10A/F copy")
shuf = pd.read_csv(BASE / "regions/shuffles.tsv.gz", sep="\t")
shuf_sub = shuf.copy_id.str.split("|").str[0].to_numpy()
shuf_key = {s: np.flatnonzero(shuf_sub == s) for s in ["LTR10F", "LTR10A"]}
shuf_rep = shuf.rep.to_numpy()
libs = pd.read_csv(BASE / "labels/libraries.tsv", sep="\t")

pooled = {}
cells, lg, mats = [], [], {k: [] for k in ["subfam", "copy", "flank", "shufF", "shufA", "promgene", "bins",
                                            "fraglen"]}
for ds in DATASETS:
    for r in libs[libs.dataset == ds].itertuples(index=False):
        f = BASE / "counts" / ds / f"{r.library}.npz"
        if not f.exists():
            raise FileNotFoundError(f)
        z = np.load(f, allow_pickle=False)
        groups = z["groups"].astype(str)
        cg = z["cell_group"]
        c = pd.DataFrame({"dataset": ds, "library": r.library, "donor": r.donor, "sample": r.sample,
                          "sample_class": r.sample_class, "barcode": z["barcode"].astype(str), "group": groups[cg]})
        for k in z.files:
            if k.startswith("c_"):
                c[k[2:]] = z[k]
        c = c[c.n_frag > 0]
        cells.append(c)
        ng = len(groups)
        ncell = np.bincount(cg[z["c_n_frag"] > 0], minlength=ng)
        for gi, g in enumerate(groups):
            lg.append((ds, r.library, r.donor, r.sample, r.sample_class, g, int(ncell[gi])))
        L = z["g_ltr"].astype(np.int64)
        sf = np.zeros((ng, len(sub_names)), np.int64)
        for gi in range(ng):
            sf[gi] = np.bincount(sub_codes, weights=L[gi], minlength=len(sub_names))
        mats["subfam"].append(sf)
        mats["copy"].append(L[:, focus_idx])
        W = z["g_flankwin"].astype(np.int64)
        fc = np.zeros((ng, len(focus_idx)), np.int64)
        for gi in range(ng):
            fc[gi] = np.bincount(fl_codes, weights=W[gi], minlength=len(focus_idx))
        mats["flank"].append(fc)
        S = z["g_shuf"].astype(np.int64)
        for s, key in (("LTR10F", "shufF"), ("LTR10A", "shufA")):
            ii = shuf_key[s]
            m = np.zeros((ng, 100), np.int64)
            for gi in range(ng):
                m[gi] = np.bincount(shuf_rep[ii], weights=S[gi, ii], minlength=100)
            mats[key].append(m)
        for gi, g in enumerate(groups):
            key = (ds, r.sample_class, g)
            pooled[key] = pooled.get(key, 0) + S[gi]
        mats["promgene"].append(z["g_promgene"].astype(np.int32))
        mats["bins"].append(z["g_bins"].astype(np.int64))
        mats["fraglen"].append(z["g_fraglen"].astype(np.int64))
        print(ds, r.library, "cells", len(c), json.loads(str(z["meta"])), flush=True)

cells = pd.concat(cells, ignore_index=True)
cells.to_parquet(OUT / "cells.parquet", index=False)
lg = pd.DataFrame(lg, columns=["dataset", "library", "donor", "sample", "sample_class", "group", "n_cells"])
lg.to_csv(OUT / "lg.tsv", sep="\t", index=False)
np.savez_compressed(OUT / "lg_mats.npz", subfam_names=np.array(sub_names).astype(str), copy_ids=focus_ids.astype(str),
                    **{k: np.vstack(v) for k, v in mats.items()})
pk = sorted(pooled)
np.savez_compressed(OUT / "pooled_shuf.npz", keys=np.array(["|".join(map(str, k)) for k in pk]).astype(str),
                    counts=np.vstack([pooled[k] for k in pk]).astype(np.int32))
print("cells", len(cells), "library-groups", len(lg), flush=True)
