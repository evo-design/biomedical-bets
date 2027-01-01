"""GTEx v8: ART1 and controls in every left ventricle, atrial appendage, and skeletal muscle sample. Streams the gene
TPM matrix once and keeps the selected genes. Writes the per-sample table and a summary per tissue, including the
Spearman correlation of ART1 with a fast skeletal muscle marker score (mean log2(TPM + 1) of MYH1, MYH2, ACTN3, TNNT3,
and MYLPF) within each heart tissue, a check for contamination by skeletal muscle."""
import gzip

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from common import IN, RES, log

GENES = ["ART1", "ART3", "ART4", "ART5", "TNNT2", "MYH1", "MYH2", "ACTN3", "TNNT3", "MYLPF"]
FAST = ["MYH1", "MYH2", "ACTN3", "TNNT3", "MYLPF"]
TISSUES = {"Heart - Left Ventricle": "Left ventricle", "Heart - Atrial Appendage": "Atrial appendage",
           "Muscle - Skeletal": "Skeletal muscle"}
att = pd.read_csv(IN / "gtex" / "GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt", sep="\t",
                  usecols=["SAMPID", "SMTSD"], dtype=str)
samp = att[att.SMTSD.isin(TISSUES)].set_index("SAMPID")["SMTSD"]
rows = {}
with gzip.open(IN / "gtex" / "GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz", "rt") as f:
    f.readline()
    f.readline()
    hdr = f.readline().rstrip("\n").split("\t")
    idx = [i for i, s in enumerate(hdr) if s in samp.index]
    for line in f:
        p = line.split("\t", 2)
        if p[1] in GENES:
            if p[1] in rows:
                raise SystemExit(f"duplicate gene symbol {p[1]} in the GTEx matrix")
            v = line.rstrip("\n").split("\t")
            rows[p[1]] = [float(v[i]) for i in idx]
            if len(rows) == len(GENES):
                break
missing = set(GENES) - set(rows)
if missing:
    raise SystemExit(f"genes missing from the GTEx matrix: {missing}")
df = pd.DataFrame(rows, index=[hdr[i] for i in idx])[GENES]
df.insert(0, "tissue", samp.reindex(df.index).map(TISSUES).values)
df = df.sort_index()
df.to_csv(RES / "gtex_samples.tsv.gz", sep="\t", index_label="sample", compression={"method": "gzip", "mtime": 0})
out = []
for t in TISSUES.values():
    g = df[df.tissue == t]
    score = np.log2(g[FAST] + 1).mean(axis=1)
    rho, p = spearmanr(g.ART1, score)
    out.append(dict(tissue=t, n=len(g), ART1_median=g.ART1.median(), ART1_p95=g.ART1.quantile(0.95), ART1_max=g.ART1.max(),
                    n_ART1_ge1=int((g.ART1 >= 1).sum()), n_ART1_ge5=int((g.ART1 >= 5).sum()), ART3_median=g.ART3.median(),
                    TNNT2_median=g.TNNT2.median(), rho_ART1_fast=rho, p_ART1_fast=p))
res = pd.DataFrame(out)
res.to_csv(RES / "gtex_summary.tsv", sep="\t", index=False)
log(res.T.to_string())
