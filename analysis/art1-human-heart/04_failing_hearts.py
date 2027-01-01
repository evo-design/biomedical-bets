"""ART1 in failing and non-failing human left ventricles (MAGNet, GEO GSE141910; TPM computed by NCBI from the raw
reads). NPPA and NPPB, which rise in heart failure, are positive controls for the disease groups."""
import gzip

import numpy as np
import pandas as pd

from common import IN, RES, log

NCBI = {417: "ART1", 419: "ART3", 7139: "TNNT2", 4878: "NPPA", 4879: "NPPB"}
tpm = pd.read_csv(IN / "geo" / "GSE141910_norm_counts_TPM_GRCh38.p13_NCBI.tsv.gz", sep="\t", index_col=0)
lines = gzip.open(IN / "geo" / "GSE141910_series_matrix.txt.gz", "rt").read().split("\n")
gsm = [x.strip('"') for x in [l for l in lines if l.startswith("!Sample_geo_accession")][0].split("\t")[1:]]
etio = None
for l in lines:
    if l.startswith("!Sample_characteristics_ch1"):
        vals = [v.strip('"') for v in l.split("\t")[1:]]
        if any(v.lower().startswith("etiology") for v in vals):
            etio = [v.split(":", 1)[1].strip() for v in vals]
if etio is None:
    raise SystemExit("no etiology field in the series matrix")
lab = pd.Series(etio, index=gsm)
missing = [c for c in lab.index if c not in tpm.columns]
if missing:  # NCBI did not compute TPM for every deposited run; those samples are left out (count is written)
    log(f"WARNING: {len(missing)} of {len(lab)} samples of the series matrix are missing from the NCBI TPM table")
    if len(missing) > 20:
        raise SystemExit("too many samples missing from the TPM table")
lab = lab.drop(missing)
pd.DataFrame({"n_series": [len(lab) + len(missing)], "n_missing_from_tpm": [len(missing)]}).to_csv(
    RES / "magnet_samples.tsv", sep="\t", index=False)
ps = tpm.loc[list(NCBI), list(lab.index)].T.astype(float)
ps.columns = [NCBI[c] for c in ps.columns]
ps.insert(0, "etiology", lab.values)
ps.sort_index().to_csv(RES / "magnet_samples_tpm.tsv", sep="\t", index_label="sample")
rows = []
for gid, g in NCBI.items():
    for e, sub in lab.groupby(lab):
        x = tpm.loc[gid, list(sub.index)].astype(float)
        rows.append(dict(gene=g, etiology=e, n=len(x), median=float(np.median(x)), max=float(x.max()),
                         n_ge1=int((x >= 1).sum()), n_ge5=int((x >= 5).sum())))
res = pd.DataFrame(rows)
res.to_csv(RES / "magnet_failing_hearts.tsv", sep="\t", index=False)
log(res.to_string())
