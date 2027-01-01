"""Species ratio of ratios and within-dataset ranks for ITGB6.

R = (heart/skeletal muscle in an animal dataset) / (heart/skeletal muscle in a human reference), computed for every
one-to-one ortholog expressed at >= 1 TPM (or CPM, nTPM) in heart or muscle on both sides, with a 0.1 pseudocount.
ITGB6's percentile among all such genes says whether its species difference is unusual.

Outputs
  results/ratio_of_ratios.tsv     dataset x human reference: genes compared, R for ITGB6, R over the genome median,
                                  percentile and z score of ITGB6's log2 R
  results/itgb6_percentiles.tsv   per dataset: ITGB6's percentile among genes detected (> 0) in heart and in muscle,
                                  counting only human genes with a one-to-one mouse ortholog (Ensembl 116 BioMart), so
                                  that human and animal datasets rank ITGB6 over the same gene set
"""
import numpy as np
import pandas as pd

from common import IN, ITGB6, RES, log, ratio_of_ratios, read_table

by = pd.read_csv(RES / "itgb6_by_dataset.tsv", sep="\t")
animal = by[by.species != "Homo_sapiens"].dataset.tolist() + ["Homo_sapiens_GSE30611"]
refs = ["Bgee_GTEx", "GTEx_recount3", "HPA_GTEx_nTPM"]
T = {k: read_table(k) for k in by.dataset}

rows = []
for ref in refs:
    for key in animal + [r for r in refs + ["HPA_own_nTPM"] if r != ref]:
        lr = ratio_of_ratios(T[key], T[ref])
        if ITGB6 not in lr.index:
            raise SystemExit(f"{key} vs {ref}: ITGB6 fails the expression filter")
        v = lr[ITGB6]
        rows.append(dict(dataset=key, species=by.set_index("dataset").species[key], reference=ref, n_genes=len(lr),
                         log2R=v, R=2 ** v, R_over_genome_median=2 ** (v - lr.median()), pct=100 * (lr < v).mean(),
                         z=(v - lr.median()) / lr.std()))
rr = pd.DataFrame(rows)
rr.to_csv(RES / "ratio_of_ratios.tsv", sep="\t", index=False)
log(rr[rr.reference == "Bgee_GTEx"].round(2).to_string(index=False))

# common gene set for the within-dataset percentiles: human genes with a one-to-one mouse ortholog. The animal tables
# are already restricted to one-to-one human orthologs; the human tables also hold genes without one (many of them
# noncoding), which would otherwise change the human percentiles.
hm = pd.read_csv(IN / "ensembl" / "human_mouse_orthologs_ens116.tsv", sep="\t")
H1 = set(hm.loc[hm["Mouse homology type"] == "ortholog_one2one", "Gene stable ID"].dropna())
if ITGB6 not in H1:
    raise SystemExit("ITGB6 has no one-to-one mouse ortholog in the BioMart table")
log("human genes with a one-to-one mouse ortholog:", len(H1))
pct = []
for key in by.dataset:
    t = T[key]
    r = dict(dataset=key, species=by.set_index("dataset").species[key])
    for c in ["heart", "skm"]:
        x = t[c][(t[c] > 0) & t.index.isin(H1)]
        r[f"{c}_value"] = t.loc[ITGB6, c]
        r[f"{c}_pct"] = 100 * float((x < t.loc[ITGB6, c]).mean())
        r[f"{c}_n_genes"] = len(x)
    pct.append(r)
pct = pd.DataFrame(pct)
pct.to_csv(RES / "itgb6_percentiles.tsv", sep="\t", index=False)
log(pct.round(1).to_string(index=False))
