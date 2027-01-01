"""IL1RL1 in GTEx v8 lung and kidney cortex by circumstance of death (Hardy scale).

Soluble ST2 is induced by mechanical stretch and stress, and many GTEx lung donors were on a ventilator before death,
so the human level could be an artifact of ventilation. Hardy 0 = ventilator case; 1-2 = fast death (violent, or
sudden natural); 3-4 = intermediate or slow death. The gene rows are pulled from the 1.6 GB gene TPM matrix with zcat and
grep (about two minutes).

Outputs
  results/gtex_hardy.tsv          tissue, gene, stratum, n, median, quartiles, Mann-Whitney p against ventilator cases
  results/gtex_lung_kidney_samples.tsv   per-sample IL1RL1 TPM and stratum for lung and kidney cortex (for the figure)
"""
import subprocess

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

from common import HUMAN, IN, RES, log

G = IN / "gtex"
GCT = G / "GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz"
genes = {HUMAN[s]: s for s in ["IL1RL1", "CDH5", "IL18R1"]}
pat = "^(Name|" + "|".join(g + r"\." for g in genes) + ")"
res = subprocess.run(f"gzip -dc '{GCT}' | grep -E '{pat}'", shell=True, check=True, capture_output=True, text=True)
lines = [l.split("\t") for l in res.stdout.rstrip("\n").split("\n")]
hdr = lines[0]
if hdr[0] != "Name" or len(lines) != 1 + len(genes):
    raise SystemExit(f"unexpected rows from the GTEx matrix: {[l[0] for l in lines]}")
mat = pd.DataFrame({genes[l[0].split(".")[0]]: np.array(l[2:], dtype=float) for l in lines[1:]}, index=hdr[2:])

attr = pd.read_csv(G / "GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt", sep="\t", usecols=["SAMPID", "SMTSD"],
                   dtype=str).set_index("SAMPID")["SMTSD"]
subj = pd.read_csv(G / "GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt", sep="\t", dtype=str).set_index("SUBJID")
mat["tissue"] = attr.reindex(mat.index).values
mat["hardy"] = subj["DTHHRDY"].reindex(["-".join(s.split("-")[:2]) for s in mat.index]).values


def stratum(h):
    if pd.isna(h):
        return "unknown"
    h = int(float(h))
    return {0: "ventilator", 1: "fast", 2: "fast", 3: "slow", 4: "slow"}[h]


mat["stratum"] = [stratum(h) for h in mat["hardy"]]
rows, keep = [], []
for tis in ["Lung", "Kidney - Cortex"]:
    d = mat[mat.tissue == tis]
    keep.append(d[["tissue", "stratum", "IL1RL1", "CDH5"]])
    for g in ["IL1RL1", "CDH5", "IL18R1"]:
        vent = d.loc[d.stratum == "ventilator", g]
        for s in ["all", "ventilator", "fast", "slow"]:
            v = d[g] if s == "all" else d.loc[d.stratum == s, g]
            p = mannwhitneyu(v, vent).pvalue if s in ("fast", "slow") else float("nan")
            rows.append(dict(tissue=tis, gene=g, stratum=s, n=len(v), median=float(np.median(v)),
                             q25=float(np.percentile(v, 25)), q75=float(np.percentile(v, 75)), mw_p_vs_ventilator=p))
out = pd.DataFrame(rows)
out.to_csv(RES / "gtex_hardy.tsv", sep="\t", index=False, float_format="%.6g")
samples = pd.concat(keep)
samples.index.name = "sample"
samples.sort_index().to_csv(RES / "gtex_lung_kidney_samples.tsv", sep="\t", float_format="%.6g")
log(out[out.gene == "IL1RL1"].round(3).to_string())
