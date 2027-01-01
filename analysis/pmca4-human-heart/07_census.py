"""PMCA4 share in human and mouse cardiomyocytes of CZ CELLxGENE Census (release 2025-11-08), by dataset, assay, and
suspension type (whole cells or nuclei).

Pseudobulk share per group = summed ATP2B4 counts / (summed ATP2B4 + ATP2B1 counts) over the cardiomyocytes of one
dataset, assay, and suspension type, for groups of at least 50 cells. Control: MYH7 / (MYH6 + MYH7).
Writes results/census_groups.tsv and results/census_summary.tsv.
"""
import pandas as pd

from common import D, RES

C = D / "census"
ds = pd.read_csv(C / "datasets.tsv", sep="\t")
groups = []
for org in ("homo_sapiens", "mus_musculus"):
    x = pd.read_csv(C / f"cells_{org}.tsv.gz", sep="\t", dtype={"donor_id": str})
    for (dsid, assay, susp), g in x.groupby(["dataset_id", "assay", "suspension_type"], sort=True):
        if len(g) < 50:
            continue
        a1, a4, m6, m7 = (float(g[k].sum()) for k in ("ATP2B1", "ATP2B4", "MYH6", "MYH7"))
        groups.append(dict(organism=org, dataset_id=dsid, assay=assay, suspension_type=susp, n_cells=len(g),
                           n_donors=g["donor_id"].nunique(), ATP2B1=a1, ATP2B4=a4,
                           share=a4 / (a4 + a1) if a1 + a4 > 0 else float("nan"),
                           myh7_share=m7 / (m7 + m6) if m6 + m7 > 0 else float("nan")))
G = pd.DataFrame(groups).merge(ds, on="dataset_id", how="left")
G = G.sort_values(["organism", "suspension_type", "share"])
G.to_csv(RES / "census_groups.tsv", sep="\t", index=False, float_format="%.6g")
rows = []
for keys, g in [(("all",), None)] + [((s,), s) for s in ("cell", "nucleus")]:
    for org in ("homo_sapiens", "mus_musculus"):
        sub = G[(G.organism == org) & ((G.suspension_type == g) if g else True)]
        if len(sub) == 0:
            continue
        rows.append(dict(organism=org, suspension_type=keys[0], n_groups=len(sub), median=sub["share"].median(),
                         min=sub["share"].min(), max=sub["share"].max(), myh7_median=sub["myh7_share"].median(),
                         n_cells=int(sub["n_cells"].sum())))
S = pd.DataFrame(rows)
S.to_csv(RES / "census_summary.tsv", sep="\t", index=False, float_format="%.6g")
pd.set_option("display.width", 250)
print(G[["organism", "suspension_type", "assay", "n_cells", "share", "myh7_share", "dataset_title"]].round(3)
      .to_string(index=False, max_colwidth=50))
print(S.round(3).to_string(index=False))
