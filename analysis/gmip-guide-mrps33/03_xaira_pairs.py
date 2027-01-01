"""X-Atlas/Orion HCT116 single cells (109 parquet files, 46.6 GB): summed UMIs per guide pair for a few genes.

Only cells passing the dataset's guide filter are used. For every guide pair (the `guide_target` label, which names
the pair, e.g. PDLIM2_P2-1|PDLIM2_P2-2) the script sums the cells' total UMIs (sum of all their gene counts) and the
UMIs of the focus genes below. 07_orion_xaira_summary.py turns these sums into log2 ratios against non-targeting cells.

Output: DATA/gmip-guide-mrps33/work/xaira_pairs.tsv (one row per guide pair, sorted by label)
"""
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

A = Path(__file__).resolve().parent
sys.path.insert(0, str(A.parents[1] / "shared"))
from paths import DATA  # noqa: E402

XD = DATA / "gmip-guide-mrps33" / "dl" / "xaira"
WORK = DATA / "gmip-guide-mrps33" / "work"
WORK.mkdir(parents=True, exist_ok=True)
FOCUS = ["MRPS33", "ARL2", "ELF3", "PDLIM2", "GMIP", "MT-CO1", "MT-CO3", "MT-ND3"]

G = pd.read_parquet(XD / "gene_metadata.parquet")
tok = {}
for g in FOCUS:
    t = G.loc[G.gene_name == g, "gene_token_id"]
    if len(t) != 1:
        raise SystemExit(f"{g}: {len(t)} gene_metadata rows")
    tok[g] = int(t.iloc[0])
files = [XD / f"HCT116_Batch{i}.parquet" for i in range(1, 110)]
TEST = len(sys.argv) > 1 and sys.argv[1] == "--test"   # first file only, written to xaira_pairs_test.tsv
missing = [f for f in files if not f.exists()]
if missing:
    raise SystemExit(f"missing {len(missing)} HCT116 files, e.g. {missing[0]}")

acc = {}   # guide_target -> [gene_target, n_cells, total, focus...]
t0 = time.time()
n_mismatch = 0
COLS = ["gene_token_id", "gene_expression", "guide_target", "gene_target", "total_counts", "pass_guide_filter"]
for fi, f in enumerate(files[:1] if TEST else files):
    ncell_file = 0
    for batch in pq.ParquetFile(f).iter_batches(batch_size=4000, columns=COLS):   # batches keep memory under ~2 GB
        t = pa.Table.from_batches([batch])
        t = t.filter(np.asarray(t.column("pass_guide_filter").to_numpy()) == 1)
        n = t.num_rows
        if n == 0:
            continue
        ncell_file += n
        toks = t.column("gene_token_id").combine_chunks()
        vals = t.column("gene_expression").combine_chunks()
        parent = pc.list_parent_indices(toks).to_numpy()
        if not np.array_equal(parent, pc.list_parent_indices(vals).to_numpy()):
            raise SystemExit(f"{f.name}: token and value lists are not aligned")
        tv = pc.list_flatten(toks).to_numpy()
        vv = pc.list_flatten(vals).to_numpy()
        rs = np.bincount(parent, weights=vv, minlength=n)
        n_mismatch += int((np.abs(rs - t.column("total_counts").to_numpy()) > 0.5).sum())
        cols = {}
        for g in FOCUS:
            m = tv == tok[g]
            cols[g] = np.bincount(parent[m], weights=vv[m], minlength=n)
        del toks, vals, tv, vv, parent
        df = pd.DataFrame({"guide_target": t.column("guide_target").to_pylist(),
                           "gene_target": t.column("gene_target").to_pylist(), "n_cells": 1.0, "total_umis": rs, **cols})
        s = df.groupby(["guide_target", "gene_target"], sort=False).sum()
        for (gt, gene), row in zip(s.index, s.to_numpy(dtype=np.float64)):
            if gt in acc:
                if acc[gt][0] != gene:
                    raise SystemExit(f"{gt}: gene_target {acc[gt][0]} vs {gene}")
                acc[gt][1] += row
            else:
                acc[gt] = [gene, row.copy()]
    print(f"{fi + 1}/109 {f.name} cells {ncell_file} pairs {len(acc)} t={time.time() - t0:.0f}s", flush=True)
if n_mismatch:
    print(f"WARNING: {n_mismatch} cells whose summed gene counts differ from total_counts by more than 0.5", flush=True)
out = pd.DataFrame([[gt, v[0]] + list(v[1]) for gt, v in acc.items()],
                   columns=["perturbation", "gene_target", "n_cells", "total_umis"] + FOCUS)
out["n_cells"] = out.n_cells.astype(int)
out = out.sort_values("perturbation").reset_index(drop=True)
out.to_csv(WORK / ("xaira_pairs_test.tsv" if TEST else "xaira_pairs.tsv"), sep="\t", index=False, float_format="%.1f")
print("done", len(out), "pairs;", int(out.n_cells.sum()), "cells;",
      int(out.loc[out.gene_target == "Non-Targeting", "n_cells"].sum()), "non-targeting cells", flush=True)
