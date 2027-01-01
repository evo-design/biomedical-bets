"""ALK2 share in bulk liver RNA of five non-human species from one study (GEO GSE325522; raw counts of many organs of
cynomolgus macaque, dog, pig, mouse, and rat, processed together).

Streams the long-format count table (sample, species, tissue, Ensembl gene, raw count) and keeps liver tissue rows of ACVR1,
BMPR1A, PRKAB1, and PRKAB2. ALK2 share per sample = ACVR1 / (ACVR1 + BMPR1A) raw counts; median per species.
Control: PRKAB1 / (PRKAB1 + PRKAB2). Writes results/gse325522_liver.tsv and results/gse325522_summary.tsv.
"""
import gzip

import pandas as pd

from common import D, RES

# Ensembl gene IDs per species (macaque ENSMFAG, dog ENSCAFG, mouse ENSMUSG, rat ENSRNOG, pig ENSSSCG): the gene of
# each symbol in each species, checked by Ensembl REST lookup (release 116). Rat ENSRNOG00000078859 (LOC134486262,
# chromosome 3, no human ortholog) is not Prkab1 and is not counted.
IDS = {
    "ACVR1": ["ENSMUSG00000026836", "ENSRNOG00000005033", "ENSMFAG00000042305", "ENSCAFG00845026311", "ENSSSCG00000015874"],
    "BMPR1A": ["ENSMUSG00000021796", "ENSRNOG00000052469", "ENSMFAG00000040345", "ENSCAFG00845006910", "ENSSSCG00000010360"],
    "PRKAB1": ["ENSMUSG00000029513", "ENSRNOG00000001142", "ENSMFAG00000002388", "ENSCAFG00845028956",
               "ENSSSCG00000009840"],
    "PRKAB2": ["ENSMUSG00000038205", "ENSRNOG00000018166", "ENSMFAG00000040178", "ENSCAFG00845008839",
               "ENSSSCG00000006703"],
}
id2g = {i: g for g, ids in IDS.items() for i in ids}
keep = []
with gzip.open(D / "gse325522" / "GSE325522_zoomap_rcnt_all_samples1.csv.gz", "rt") as fh:
    hdr = fh.readline().strip().split(",")
    if hdr != ["sid", "species", "tnm", "egid", "rcnt"]:
        raise SystemExit(f"unexpected header {hdr}")
    for line in fh:
        sid, sp, tnm, egid, rc = line.rstrip("\n").split(",")
        if egid in id2g and tnm == "Liver":   # liver tissue (not the sorted sinusoidal endothelial cells)
            keep.append((sid, sp, tnm, id2g[egid], float(rc)))
K = pd.DataFrame(keep, columns=["sid", "species", "tissue", "gene", "count"])
if K.empty:
    raise SystemExit("no liver rows kept")
W = K.groupby(["species", "tissue", "sid", "gene"])["count"].sum().unstack("gene").reset_index()
for g in ("ACVR1", "BMPR1A", "PRKAB1", "PRKAB2"):
    if g not in W.columns or W[g].isna().any():
        raise SystemExit(f"{g} missing for some liver samples: {sorted(W[W.get(g, pd.Series(dtype=float)).isna()]['species'].unique()) if g in W.columns else 'all'}")
W["share"] = W["ACVR1"] / (W["ACVR1"] + W["BMPR1A"])
W["prkab1_share"] = W["PRKAB1"] / (W["PRKAB1"] + W["PRKAB2"])
W = W.sort_values(["species", "sid"])
W.to_csv(RES / "gse325522_liver.tsv", sep="\t", index=False, float_format="%.6g")
S = (W.groupby("species").agg(n=("sid", "size"), median=("share", "median"), min=("share", "min"),
                              max=("share", "max"), prkab1_median=("prkab1_share", "median")).reset_index())
S.to_csv(RES / "gse325522_summary.tsv", sep="\t", index=False, float_format="%.6g")
print(sorted(W["tissue"].unique()))
print(S.round(3).to_string(index=False))
