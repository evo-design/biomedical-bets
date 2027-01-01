"""Convert the GSE223748 beta matrix to float32 .npy and parse the sample characteristics of the series matrix.

Writes WORK/beta_f32.npy (CpGs x samples), WORK/cpgs.txt, WORK/cols.txt (sample columns, Sentrix IDs) and
WORK/meta.tsv (one row per GEO sample with every characteristic and the Sentrix ID parsed from the title).
"""
import gzip
import time

import numpy as np
import pandas as pd

from common import BETA, SERIES, WORK, need

t0 = time.time()
WORK.mkdir(parents=True, exist_ok=True)
rows, char_rows = {}, []
with gzip.open(need(SERIES), "rt") as f:
    for line in f:
        if not line.startswith("!Sample_"):
            continue
        parts = line.rstrip("\n").split("\t")
        key, vals = parts[0], [v.strip('"') for v in parts[1:]]
        if key == "!Sample_characteristics_ch1":
            char_rows.append(vals)
        elif key not in rows:
            rows[key] = vals
meta = pd.DataFrame({"gsm": rows["!Sample_geo_accession"], "title": rows["!Sample_title"],
                     "tissue": rows["!Sample_source_name_ch1"], "organism": rows["!Sample_organism_ch1"]})
for cr in char_rows:
    for i, v in enumerate(cr):
        if ": " in v:
            k, val = v.split(": ", 1)
            if k not in meta.columns:
                meta[k] = None
            meta.at[i, k] = val
meta["sentrix"] = meta["title"].str.extract(r"(\d{10,13}_R\d\dC\d\d)\s*$")[0]
print("meta", meta.shape, "sentrix missing", meta["sentrix"].isna().sum(), flush=True)
with gzip.open(need(BETA), "rt") as f:
    hdr = f.readline().rstrip("\n").split(",")
cols = [c.strip('"') for c in hdr[1:]]
chunks, cpgs = [], []
for ch in pd.read_csv(BETA, index_col=0, chunksize=2000, dtype={c: np.float32 for c in hdr[1:]}):
    cpgs.extend(ch.index.tolist())
    chunks.append(ch.values.astype(np.float32))
    print(len(cpgs), round(time.time() - t0), flush=True)
B = np.vstack(chunks)
del chunks
print("beta", B.shape, "nan fraction", np.isnan(B).mean(), flush=True)
np.save(WORK / "beta_f32.npy", B)
pd.Series(cpgs).to_csv(WORK / "cpgs.txt", index=False, header=False)
pd.Series(cols).to_csv(WORK / "cols.txt", index=False, header=False)
meta.to_csv(WORK / "meta.tsv", sep="\t", index=False)
matched = pd.Index(cols).isin(meta["sentrix"]).sum()
if matched != len(cols):
    raise RuntimeError(f"only {matched} of {len(cols)} beta columns match a sample in the series matrix")
print("done", round(time.time() - t0), flush=True)
