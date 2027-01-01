"""Step 01: extract the SenMayo, score, comparison, and control genes from the GTEx v8 sample-level TPM file (1.6 GB;
run through SLURM). The first row of each gene symbol is kept. SenMayo symbols that GTEx v8 names differently (CCL3L1,
called CCL3L3 in GENCODE v26) are read under their GTEx name, checked against the Ensembl gene, and renamed.
Output: WORK/gtex_selected_genes_tpm.parquet (samples x genes)."""
import gzip

import numpy as np
import pandas as pd

from common import GTEX_ALIASES, GTEX_SELECTED, GTEX_TPM, NEEDED

gtex_name = {g: GTEX_ALIASES[g][0] if g in GTEX_ALIASES else g for g in NEEDED}
to_ours = {v: k for k, v in gtex_name.items()}
need = set(to_ours)
rows, ids = {}, {}
with gzip.open(GTEX_TPM, "rt") as fh:
    fh.readline(); fh.readline()
    samples = fh.readline().rstrip("\n").split("\t")[2:]
    for line in fh:
        a = line.find("\t"); b = line.find("\t", a + 1)
        sym = line[a + 1:b]
        if sym in need and sym not in rows:
            rows[sym] = np.array(line[b + 1:].rstrip("\n").split("\t"), dtype=np.float64)
            ids[sym] = line[:a].split(".")[0]
missing = need - set(rows)
if missing:
    raise RuntimeError(f"genes missing from the GTEx TPM file: {sorted(missing)}")
for ours, (theirs, ensg) in GTEX_ALIASES.items():
    if ours in NEEDED and ids[theirs] != ensg:
        raise RuntimeError(f"{theirs} in GTEx is {ids[theirs]}, expected {ensg} for {ours}")
    if ours in NEEDED:
        print(f"{ours}: read as GTEx v8 {theirs} ({ensg})")
tpm = pd.DataFrame({to_ours[s]: v for s, v in rows.items()}, index=samples)
tpm = tpm[sorted(tpm.columns)]
tpm.index.name = "SAMPID"
tpm.to_parquet(GTEX_SELECTED)
print(tpm.shape, "samples x genes")
