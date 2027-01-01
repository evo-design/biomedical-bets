"""Tabula Muris (2018) FACS Smart-seq2 single cells of mouse bone marrow and spleen: cytidine deaminase (Cda) and
lineage markers per annotated cell type.

Counts come from FACS.zip (figshare), cell types from annotations_facs.csv (cell_ontology_class). Per cell type with at
least 30 cells: mean CPM over cells, the percentile rank of that mean among one-to-one orthologs (ties at their mean
rank), and the fraction of cells with at least one read. Writes results/tabula_muris_long.tsv."""
import zipfile

import pandas as pd

from common import IN, MOUSE_GENES, RES, log, orthologs, pct_rank

U = orthologs()
UM = set(U.msym)
an = pd.read_csv(IN / "tabula_muris" / "annotations_facs.csv", low_memory=False)
rows = []
with zipfile.ZipFile(IN / "tabula_muris" / "FACS.zip") as z:
    for tissue in ("Marrow", "Spleen"):
        with z.open(f"FACS/{tissue}-counts.csv") as f:
            X = pd.read_csv(f, index_col=0)
        a = an[an.tissue == tissue].set_index("cell")
        cells = [c for c in X.columns if c in a.index]
        log(tissue, "counts", X.shape, "annotated cells", len(cells))
        X = X[cells]
        cls = a.loc[cells, "cell_ontology_class"].astype(str)
        cpm = X / X.sum(axis=0) * 1e6
        pb = cpm.T.groupby(cls.values).mean().T
        det = (X > 0).T.groupby(cls.values).mean().T
        n = cls.value_counts()
        keep = [c for c in pb.columns if n[c] >= 30]
        r = pct_rank(pb[keep], UM)
        for g in MOUSE_GENES:
            if g not in pb.index:
                log(f"[{tissue}] gene {g} not measured")
                continue
            for c in keep:
                rows.append(dict(dataset=f"Tabula Muris FACS {tissue}", species="mouse", celltype=c, gene=g,
                                 value=float(pb.at[g, c]), unit="mean CPM", pct_rank=float(r.at[g, c]),
                                 n_universe=int(r.shape[0]), n_cells=int(n[c]), detection=float(det.at[g, c])))
T = pd.DataFrame(rows)
T.to_csv(RES / "tabula_muris_long.tsv", sep="\t", index=False, float_format="%.6g")
log("wrote tabula_muris_long.tsv", T.shape)
log(T[T.gene == "Cda"][["dataset", "celltype", "n_cells", "value", "pct_rank", "detection"]].to_string())
