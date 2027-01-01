"""Share of cells with at least one IL1RL1 read, by cell type, in human and mouse lung and kidney (CELLxGENE).

Inputs are the cached responses of the CELLxGENE gene expression service (fetch_cellxgene.py): all normal-tissue
datasets of each organism pooled ('all'), and single datasets. 'pc' is the fraction of cells of a cell type in a tissue
with at least one read of the gene; cell-type labels are those of the CELLxGENE cell ontology, with ontology roll-up.

Outputs
  results/sc_celltypes.tsv     species, tissue, cell type, ontology id, cells, fraction IL1RL1+ (all datasets pooled),
                               for every cell type with at least 100 cells in lung or kidney
  results/sc_key.tsv           the cell types shown in the figure, human and mouse side by side
  results/sc_datasets.tsv      the same fractions within single datasets, for endothelial cell types and mast cells
                               (plus the surgical lung atlas's cells left at the generic endothelial label)
  results/sc_hlca_endothelial_markers.tsv  marker genes of those generic-label cells and of the atlas's capillary cells
  results/sc_mast_mouse.tsv    mouse mast cells in every tissue with at least 100 of them (positive control)
"""
import json

import pandas as pd

from common import IN, RES, log

CX = IN / "cellxgene"
GENE = {"human": "ENSG00000115602", "mouse": "ENSMUSG00000026069"}
TISSUE = {"UBERON:0002048": "lung", "UBERON:0002113": "kidney"}


def load(name):
    return json.loads((CX / f"{name}.json").read_text())


def table(d, sp, min_cells):
    es = d["expression_summary"].get(GENE[sp], {})
    lab = d["term_id_labels"]["cell_types"]
    out = []
    for tid, tname in TISSUE.items():
        for ct, info in lab.get(tid, {}).items():
            a = info["aggregated"]
            n = a["total_count"]
            if n < min_cells:
                continue
            e = es.get(tid, {}).get(ct, {}).get("aggregated")
            npos = e["n"] if e else 0
            out.append(dict(species=sp, tissue=tname, cell_type=a["name"], cl=ct, cells=n, positive=npos,
                            frac=npos / n))
    return pd.DataFrame(out)


allct = pd.concat([table(load(f"wmg_{sp}_all"), sp, 100) for sp in ["human", "mouse"]])
allct = allct.sort_values(["species", "tissue", "frac"], ascending=[True, True, False])
allct.to_csv(RES / "sc_celltypes.tsv", sep="\t", index=False, float_format="%.6g")

KEY = [("lung", "CL:4028003", "aerocyte (aCap)"), ("lung", "CL:4028002", "general capillary (gCap)"),
       ("lung", "CL:2000016", "all lung capillary"), ("kidney", "CL:0002188", "glomerular endothelium"),
       ("lung", "CL:0000767", "basophil"), ("lung", "CL:0000097", "mast cell")]
rows = []
for tis, cl, label in KEY:
    for sp in ["human", "mouse"]:
        r = allct[(allct.species == sp) & (allct.tissue == tis) & (allct.cl == cl)]
        rows.append(dict(label=label, tissue=tis, cl=cl, species=sp, cells=int(r.cells.iloc[0]) if len(r) else 0,
                         positive=int(r.positive.iloc[0]) if len(r) else 0,
                         frac=float(r.frac.iloc[0]) if len(r) else float("nan")))
key = pd.DataFrame(rows)
key.to_csv(RES / "sc_key.tsv", sep="\t", index=False, float_format="%.6g")
log(key.to_string())

# single datasets
DS = {"53d208b0-2cfd-4366-9866-c3c6114081bc": ("human", "Tabula Sapiens"),
      "eb499fd8-7000-419f-8854-926b9b61b11f": ("human", "LungMAP CellRef"),
      "8c42cfd0-0b0a-46d5-910c-fc833d83c45e": ("human", "Human Lung Cell Atlas (surgical, 10x)"),
      "9ea768a2-87ab-46b6-a73d-c4e915f25af3": ("human", "Mature kidney (deceased donors)"),
      "dea717d4-7bc0-4e46-950f-fd7e1cc8df7d": ("human", "Adult human kidney v1.5"),
      "0bae7ebf-eb54-46a6-be9a-3461cecefa4c": ("human", "Living donor kidney"),
      "0b4a15a7-4e9e-4555-9733-2423e5c66469": ("human", "Normal adult kidney"),
      "48b37086-25f7-4ecd-be66-f5bb378e3aea": ("mouse", "Tabula Muris Senis (10x)"),
      "047d57f2-4d14-45de-aa98-336c6f583750": ("mouse", "Murine lung development"),
      "42bb7f78-cef8-4b0d-9bba-50037d64d8c1": ("mouse", "Healthy mouse kidney")}
ENDO = "capillary|endothelial cell$|glomerular endothelial|aerocyte|mast cell"
rows = []
for did, (sp, name) in DS.items():
    t = table(load(f"wmg_{sp}_{did}"), sp, 50)
    t = t[t.cell_type.str.contains(ENDO)]
    t.insert(0, "dataset", name)
    t.insert(1, "dataset_id", did)
    rows.append(t)
# The surgical Human Lung Cell Atlas leaves many lung endothelial cells at the generic label "endothelial cell"
# (CL:0000115) with no subtype. They are the CL:0000115 roll-up minus its vascular-tree roll-up (CL:0002139, which holds
# every endothelial subtype present in this dataset), and their marker genes are compared with the cells labeled capillary.
HLCA = "8c42cfd0-0b0a-46d5-910c-fc833d83c45e"
MARK = {"IL1RL1": "ENSG00000115602", "EDNRB": "ENSG00000136160", "HPGD": "ENSG00000164120", "CA4": "ENSG00000167434",
        "APLNR": "ENSG00000134817", "IL18R1": "ENSG00000115604"}
d = load(f"wmg_human_{HLCA}")
lung = d["term_id_labels"]["cell_types"]["UBERON:0002048"]
endo = {ct for ct, info in lung.items() if "endothelial" in info["aggregated"]["name"]}
SUB = ["CL:0002144", "CL:0002543", "CL:1000413", "CL:0002138"]   # capillary, vein, artery, lymphatic
assert endo == {"CL:0000115", "CL:0002139", "CL:0000071", *SUB}, endo
tot = lambda ct: lung[ct]["aggregated"]["total_count"]  # noqa: E731
assert tot("CL:0002139") == sum(tot(ct) for ct in SUB)


def npos(gid, ct):
    e = d["expression_summary"].get(gid, {}).get("UBERON:0002048", {}).get(ct, {}).get("aggregated")
    return e["n"] if e else 0


GENERIC = "endothelial cell, generic label only"
mk = []
for g, gid in MARK.items():
    mk.append(dict(group=GENERIC, gene=g, cells=tot("CL:0000115") - tot("CL:0002139"),
                   positive=npos(gid, "CL:0000115") - npos(gid, "CL:0002139")))
    mk.append(dict(group="capillary endothelial cell", gene=g, cells=tot("CL:0002144"), positive=npos(gid, "CL:0002144")))
mk = pd.DataFrame(mk)
mk["frac"] = mk.positive / mk.cells
mk.to_csv(RES / "sc_hlca_endothelial_markers.tsv", sep="\t", index=False, float_format="%.6g")
log(mk.to_string())
g1 = mk[(mk.group == GENERIC) & (mk.gene == "IL1RL1")].iloc[0]
rows.append(pd.DataFrame([dict(dataset="Human Lung Cell Atlas (surgical, 10x)", dataset_id=HLCA, species="human",
                               tissue="lung", cell_type=GENERIC, cl="CL:0000115", cells=int(g1.cells),
                               positive=int(g1.positive), frac=g1.frac)]))
ds = pd.concat(rows).sort_values(["species", "tissue", "dataset", "cell_type"])
ds.to_csv(RES / "sc_datasets.tsv", sep="\t", index=False, float_format="%.6g")
log(ds[["dataset", "tissue", "cell_type", "cells", "frac"]].round(3).to_string())

# positive control: mouse mast cells in every tissue
d = load("wmg_mouse_all")
es = d["expression_summary"][GENE["mouse"]]
lab = d["term_id_labels"]["cell_types"]
rows = []
for tid, cts in lab.items():
    if "CL:0000097" in cts and cts["CL:0000097"]["aggregated"]["total_count"] >= 100:
        n = cts["CL:0000097"]["aggregated"]["total_count"]
        e = es.get(tid, {}).get("CL:0000097", {}).get("aggregated")
        rows.append(dict(tissue_id=tid, cells=n, positive=e["n"] if e else 0))
mast = pd.DataFrame(rows).sort_values("tissue_id")
mast["frac"] = mast.positive / mast.cells
mast.to_csv(RES / "sc_mast_mouse.tsv", sep="\t", index=False, float_format="%.6g")
log(mast.to_string(), "pooled", mast.positive.sum() / mast.cells.sum())
