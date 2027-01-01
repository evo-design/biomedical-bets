"""Extract the GTEx v8 gene TPM matrix into a compact float32 log2(TPM + 1) matrix (genes x samples).

Keeps RNA-seq samples of the analysis freeze (SMAFRZE == RNASEQ) and genes with TPM >= 0.5 in at least 5% of them,
plus every compartment marker gene. Writes WORK/gtex_log2tpm1.npy, WORK/gtex_genes.tsv and WORK/gtex_samples.tsv.
"""
import gzip
import time

import numpy as np
import pandas as pd

from common import COMP, GCT, SATTR, WORK, need

t0 = time.time()
WORK.mkdir(parents=True, exist_ok=True)
KEEP = {g for v in COMP.values() for g in v}
sa = pd.read_csv(need(SATTR), sep="\t", low_memory=False)
keep_ids = set(sa.loc[sa["SMAFRZE"] == "RNASEQ", "SAMPID"])
rows, syms, gids = [], [], []
with gzip.open(need(GCT), "rt") as f:
    f.readline()
    f.readline()
    hdr = f.readline().rstrip("\n").split("\t")
    cols = np.array([i for i in range(2, len(hdr)) if hdr[i] in keep_ids]) - 2
    names = [hdr[i + 2] for i in cols]
    for n, line in enumerate(f, 1):
        t1 = line.find("\t")
        t2 = line.find("\t", t1 + 1)
        sym = line[t1 + 1:t2]
        vals = np.array(line[t2 + 1:].split("\t"), dtype=np.float32)[cols]
        if (vals >= 0.5).mean() >= 0.05 or sym in KEEP:
            rows.append(np.log2(vals + 1.0).astype(np.float32))
            syms.append(sym)
            gids.append(line[:t1])
        if n % 10000 == 0:
            print(f"{n} genes scanned, {len(rows)} kept, {time.time() - t0:.0f}s", flush=True)
E = np.vstack(rows)
missing = KEEP - set(syms)
if missing:
    raise RuntimeError(f"marker genes missing from the matrix: {sorted(missing)}")
np.save(WORK / "gtex_log2tpm1.npy", E)
pd.DataFrame({"gene_id": gids, "symbol": syms}).to_csv(WORK / "gtex_genes.tsv", sep="\t", index=False)
pd.Series(names, name="SAMPID").to_csv(WORK / "gtex_samples.tsv", sep="\t", index=False)
print(f"saved matrix {E.shape} ({len(names)} samples) in {time.time() - t0:.0f}s", flush=True)
