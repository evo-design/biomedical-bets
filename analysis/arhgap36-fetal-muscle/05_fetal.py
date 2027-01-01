#!/usr/bin/env python3
"""Human fetal cell atlas (Cao et al. 2020; GEO GSE156793, table S6 = mean expression per cell type, in counts per
million): rank of fetal skeletal muscle cells among the 172 annotated cell types for ARHGAP36 and the fetal muscle
comparators. Outputs: results/fetal_celltypes.tsv (all cell types for these genes), results/fetal_ranks.tsv."""
import pandas as pd

from common import DL, FETAL_COMPARATORS, RES

B = DL / "gse156793"
gm = pd.read_csv(B / "GSE156793_S2_Metadata_genes.txt.gz")
GENES = ["ARHGAP36"] + FETAL_COMPARATORS
ids = gm[gm.gene_short_name.isin(GENES)]
if sorted(ids.gene_short_name) != sorted(GENES):
    raise SystemExit(f"gene table: expected one row per gene, found {ids.gene_short_name.tolist()}")
keep = [ch[ch.index.isin(ids.gene_id)] for ch in
        pd.read_csv(B / "GSE156793_S6_gene_expression_celltype.txt.gz", index_col=0, chunksize=5000)]
s6 = pd.concat(keep)
s6.index = s6.index.map(dict(zip(ids.gene_id, ids.gene_short_name)))
s6 = s6.loc[GENES].T
s6.index.name = "cell_type"
s6.sort_index().to_csv(RES / "fetal_celltypes.tsv", sep="\t", float_format="%.6g")
TARGET = "Muscle-Skeletal muscle cells"
rows = []
for gname in GENES:
    s = s6[gname].sort_values(ascending=False, kind="mergesort")
    nxt = s.drop(TARGET)
    rows.append({"gene": gname, "n_cell_types": len(s), "rank_skeletal_muscle": list(s.index).index(TARGET) + 1,
                 "cpm_skeletal_muscle": s[TARGET], "top_other_cell_type": nxt.index[0], "top_other_cpm": nxt.iloc[0],
                 "ratio_to_top_other": s[TARGET] / nxt.iloc[0]})
r = pd.DataFrame(rows)
r.to_csv(RES / "fetal_ranks.tsv", sep="\t", index=False, float_format="%.6g")
print(r.to_string())
print(s6.ARHGAP36.sort_values(ascending=False).head(12).to_string())
