#!/usr/bin/env python3
"""Pool the per-group CELLxGENE counts into the tables behind the page.

Cells are annotated with a CNS tissue class (Uberon), a neuron flag (Cell Ontology) and adulthood (per development
stage); see onto.py. "Adult normal brain" means tissue class brain, disease normal, adult stage. Pooled values over a
set of cells: fraction positive = cells with >= 1 count / cells; pooled CP10K = mean over cells of count / total * 1e4.

Inputs:  DATA/dll3-opcs/cxg_groups/*.parquet (01_cxg_extract.py), cellxgene_datasets.tsv, DATA/dll3-opcs/obo/
Outputs (results/):
  cxg_opc_pooled.tsv          adult normal brain OPCs and all neurons: every gene, pooled
  cxg_celltypes_brain.tsv     adult normal brain cell types (Cell Ontology term), every gene, pooled
  cxg_contexts_cns.tsv        adult normal CNS contexts (cell type x tissue class) with >= 200 cells, DLL3
  cxg_collections.tsv         per collection: adult brain OPCs, neurons, and all other cells, DLL3 with Wilson intervals
  cxg_datasets_paired.tsv     per dataset with >= 50 OPCs and >= 50 other cells: OPC, other-cell and neuron DLL3
  cxg_glioma.tsv              glioma datasets: malignant-labelled vs OPC-labelled cells, DLL3
  cxg_ratio_bootstrap.tsv     OPC / neuron pooled CP10K ratio, dataset-level bootstrap (2,000 resamples, seed 1)
  cxg_unclassified_stages.tsv development stage labels seen in CNS normal cells that were not classed as adult
  cxg_stage.tsv               normal brain OPCs and neurons by stage band (prenatal; child, birth to 17 years; adult), DLL3
  numbers_cxg.json
"""
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths import DATA  # noqa: E402
from onto import Ontology, tissue_class, is_neuron, is_adult  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
RES.mkdir(exist_ok=True)
SRC = DATA / "dll3-opcs" / "cxg_groups"
OBO = DATA / "dll3-opcs" / "obo"
GN = ["DLL3", "EGFR", "PDGFRA", "OLIG2", "GPR17", "MOG", "AQP4", "SNAP25", "P2RY12", "CLDN5"]
OPC = "CL:0002453"
GLIOMA = "glioblastoma|glioma|astrocytoma|oligodendroglioma"

man = pd.read_csv(HERE / "cellxgene_datasets.tsv", sep="\t")
parts, skipped = [], []
for ds in man.dataset_id:
    meta = json.load(open(SRC / f"{ds}.json"))
    if "skipped" in meta:
        skipped.append((ds, meta["skipped"]))
        continue
    parts.append(pd.read_parquet(SRC / f"{ds}.parquet"))
for ds, why in skipped:
    print(f"WARNING skipped dataset {ds}: {why}", flush=True)
G = pd.concat(parts, ignore_index=True)
G = G.merge(man[["dataset_id", "collection_name"]], on="dataset_id", how="left")
if G.collection_name.isna().any():
    raise SystemExit("datasets without a collection")
ub = Ontology(OBO / "uberon-basic.obo", rels=("is_a", "part_of"))
cl = Ontology(OBO / "cl-basic.obo", rels=("is_a",))
G["cns"] = G.tissue_ontology_term_id.map({t: tissue_class(ub, t) for t in G.tissue_ontology_term_id.unique()})
G["neuron"] = G.cell_type_ontology_term_id.map({c: is_neuron(cl, c) for c in G.cell_type_ontology_term_id.unique()})
G["adult"] = G.development_stage.map({s: is_adult(s) for s in G.development_stage.unique()})
G["normal"] = G.disease == "normal"
print("groups", len(G), "cells", int(G.n_cells.sum()), flush=True)

unc = G[(G.cns != "") & G.normal & ~G.adult].groupby("development_stage").n_cells.sum().reset_index()
unc.sort_values("development_stage").to_csv(RES / "cxg_unclassified_stages.tsv", sep="\t", index=False)


def stage_band(label):
    """adult / child (birth to 17 years) / prenatal / '' for a development_stage label."""
    s = str(label)
    if is_adult(s):
        return "adult"
    if re.search(r"post-fertilization|Carnegie stage|LMP month", s):
        return "prenatal"
    m = re.match(r"^(\d+)-year-old human stage$", s)
    if (m and int(m.group(1)) < 18) or re.search(r"newborn|-month-old|under-1-year-old|^child stage", s):
        return "child"
    return ""


G["band"] = G.development_stage.map({s: stage_band(s) for s in G.development_stage.unique()})
odd = G[(G.cns == "brain") & G.normal & (G.band == "")]
if len(odd):
    print("WARNING development stages without a band (excluded from cxg_stage.tsv):",
          sorted(odd.development_stage.unique()), flush=True)


def pool(x, genes=GN):
    """Pooled values over a set of groups. Genes absent from a dataset's feature list drop that dataset."""
    out = {"n_cells": int(x.n_cells.sum()), "n_datasets": int(x.dataset_id.nunique()),
           "n_collections": int(x.collection_name.nunique()), "mean_total": float(x.sum_total.sum() / x.n_cells.sum())}
    for g in genes:
        y = x[x[f"nnz_{g}"].notna()]
        n = y.n_cells.sum()
        out[f"n_{g}"] = int(n)
        out[f"nnz_{g}"] = int(y[f"nnz_{g}"].sum())
        out[f"frac_{g}"] = float(y[f"nnz_{g}"].sum() / n) if n else np.nan
        out[f"cp10k_{g}"] = float(y[f"cp10k_{g}"].sum() / n) if n else np.nan
    return pd.Series(out)


def wilson(k, n, z=1.959963984540054):
    p = k / n
    den = 1 + z * z / n
    c = (p + z * z / (2 * n)) / den
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return c - h, c + h


A = G[(G.cns == "brain") & G.normal & G.adult]
is_opc = A.cell_type_ontology_term_id == OPC
P = pd.DataFrame({"adult_brain_OPC": pool(A[is_opc]), "adult_brain_neuron": pool(A[A.neuron])}).T
P.index.name = "set"
P.to_csv(RES / "cxg_opc_pooled.tsv", sep="\t", float_format="%.6g")
print(P[["n_cells", "nnz_DLL3", "frac_DLL3", "cp10k_DLL3", "n_datasets", "n_collections"]].to_string(), flush=True)

# OPCs and neurons of normal brain by stage band
B = G[(G.cns == "brain") & G.normal & (G.band != "")]
ST = []
for band in ("prenatal", "child", "adult"):
    x = B[B.band == band]
    for nm, sel in (("OPC", x.cell_type_ontology_term_id == OPC), ("neuron", x.neuron)):
        r = pool(x[sel], genes=["DLL3"])
        r["band"], r["set"] = band, nm
        ST.append(r)
ST = pd.DataFrame(ST)[["band", "set", "n_cells", "n_datasets", "n_collections", "mean_total", "nnz_DLL3", "frac_DLL3",
                       "cp10k_DLL3"]]
ST.to_csv(RES / "cxg_stage.tsv", sep="\t", index=False, float_format="%.6g")
print(ST.to_string(), flush=True)

# cell types in adult normal brain
ct = A.groupby(["cell_type_ontology_term_id", "cell_type"]).apply(pool, include_groups=False).reset_index()
ct["neuron"] = ct.cell_type_ontology_term_id.map(lambda c: is_neuron(cl, c))
ct = ct.sort_values(["cp10k_DLL3", "cell_type_ontology_term_id"], ascending=[False, True])
ct.to_csv(RES / "cxg_celltypes_brain.tsv", sep="\t", index=False, float_format="%.6g")
big = ct[ct.n_cells >= 1000].reset_index(drop=True)
print(big[["cell_type", "n_cells", "n_datasets", "frac_DLL3", "cp10k_DLL3"]].head(12).to_string(), flush=True)

# CNS contexts (cell type x tissue class) with >= 200 cells
C = G[(G.cns != "") & G.normal & G.adult]
cx = C.groupby(["cell_type_ontology_term_id", "cell_type", "cns"]).apply(pool, include_groups=False).reset_index()
cx = cx[cx.n_cells >= 200]
cx["neuron"] = cx.cell_type_ontology_term_id.map(lambda c: is_neuron(cl, c))
cx = cx.sort_values(["cp10k_DLL3", "cell_type_ontology_term_id", "cns"], ascending=[False, True, True])
cx.to_csv(RES / "cxg_contexts_cns.tsv", sep="\t", index=False, float_format="%.6g")
print(cx[["cell_type", "cns", "n_cells", "n_datasets", "cp10k_DLL3"]].head(12).to_string(), flush=True)

# per collection
rows = []
for coll, x in A.groupby("collection_name"):
    o, nn, ot = x[x.cell_type_ontology_term_id == OPC], x[x.neuron], x[x.cell_type_ontology_term_id != OPC]
    if o.n_cells.sum() == 0:
        continue
    r = {"collection_name": coll, "opc_n": int(o.n_cells.sum()), "opc_pos": int(o.nnz_DLL3.sum()),
         "other_n": int(ot.n_cells.sum()), "other_pos": int(ot.nnz_DLL3.sum()),
         "other_cp10k": float(ot.cp10k_DLL3.sum() / ot.n_cells.sum()),
         "opc_cp10k": float(o.cp10k_DLL3.sum() / o.n_cells.sum()), "opc_datasets": int(o.dataset_id.nunique()),
         "neuron_n": int(nn.n_cells.sum()), "neuron_pos": int(nn.nnz_DLL3.sum()),
         "neuron_cp10k": float(nn.cp10k_DLL3.sum() / nn.n_cells.sum()) if nn.n_cells.sum() else np.nan}
    r["opc_frac"] = r["opc_pos"] / r["opc_n"]
    r["opc_lo"], r["opc_hi"] = wilson(r["opc_pos"], r["opc_n"])
    r["other_frac"] = r["other_pos"] / r["other_n"]
    r["other_lo"], r["other_hi"] = wilson(r["other_pos"], r["other_n"])
    if r["neuron_n"]:
        r["neuron_frac"] = r["neuron_pos"] / r["neuron_n"]
        r["neuron_lo"], r["neuron_hi"] = wilson(r["neuron_pos"], r["neuron_n"])
    rows.append(r)
CO = pd.DataFrame(rows).sort_values("opc_n", ascending=False)
CO.to_csv(RES / "cxg_collections.tsv", sep="\t", index=False, float_format="%.6g")
print(CO[["collection_name", "opc_n", "opc_frac", "neuron_n", "neuron_frac"]].to_string(), flush=True)

# per dataset, OPC vs neurons of the same dataset
rows = []
for ds, x in A.groupby("dataset_id"):
    o, nn, ot = x[x.cell_type_ontology_term_id == OPC], x[x.neuron], x[x.cell_type_ontology_term_id != OPC]
    if o.n_cells.sum() >= 50 and ot.n_cells.sum() >= 50:
        nn_n = int(nn.n_cells.sum())
        rows.append({"dataset_id": ds, "collection_name": x.collection_name.iloc[0],
                     "opc_n": int(o.n_cells.sum()), "opc_frac": float(o.nnz_DLL3.sum() / o.n_cells.sum()),
                     "opc_cp10k": float(o.cp10k_DLL3.sum() / o.n_cells.sum()),
                     "other_n": int(ot.n_cells.sum()), "other_frac": float(ot.nnz_DLL3.sum() / ot.n_cells.sum()),
                     "other_cp10k": float(ot.cp10k_DLL3.sum() / ot.n_cells.sum()), "neuron_n": nn_n,
                     "neuron_frac": float(nn.nnz_DLL3.sum() / nn_n) if nn_n >= 50 else np.nan,
                     "neuron_cp10k": float(nn.cp10k_DLL3.sum() / nn_n) if nn_n >= 50 else np.nan})
DP = pd.DataFrame(rows).sort_values("dataset_id")
DP.to_csv(RES / "cxg_datasets_paired.tsv", sep="\t", index=False, float_format="%.6g")

# glioma datasets: malignant-labelled vs OPC-labelled cells within dataset
Gl = G[G.disease.str.contains(GLIOMA, case=False)].copy()
Gl["cls"] = np.where(Gl.cell_type.str.contains("malignant|neoplastic", case=False), "malignant",
                     np.where(Gl.cell_type_ontology_term_id == OPC, "OPC", "other"))
gl = pd.DataFrame([dict(dataset_id=k[0], cls=k[1], **pool(x, genes=["DLL3"]).to_dict())
                   for k, x in Gl.groupby(["dataset_id", "cls"])])
gl = gl.merge(man[["dataset_id", "collection_name"]], on="dataset_id", how="left").sort_values(["dataset_id", "cls"])
gl.to_csv(RES / "cxg_glioma.tsv", sep="\t", index=False, float_format="%.6g")
print(gl[["dataset_id", "cls", "n_cells", "cp10k_DLL3", "frac_DLL3"]].to_string(), flush=True)

# dataset-level bootstrap of the OPC / neuron ratio
per_ds = A.assign(opc=is_opc).groupby("dataset_id").apply(lambda x: pd.Series({
    "on": x.n_cells[x.opc].sum(), "ow": x.cp10k_DLL3[x.opc].sum(),
    "nn": x.n_cells[x.neuron].sum(), "nw": x.cp10k_DLL3[x.neuron].sum()}), include_groups=False)
rng = np.random.default_rng(1)
arr = per_ds.to_numpy()
boots = []
for _ in range(2000):
    s = arr[rng.integers(0, len(arr), len(arr))].sum(0)
    boots.append((s[1] / s[0]) / (s[3] / s[2]))
BT = pd.DataFrame({"ratio": boots})
BT.describe(percentiles=[0.025, 0.5, 0.975]).to_csv(RES / "cxg_ratio_bootstrap.tsv", sep="\t", float_format="%.6g")

# numbers
o, n = P.loc["adult_brain_OPC"], P.loc["adult_brain_neuron"]
rank = {g: int((ct[ct.n_cells >= 1000].sort_values(f"cp10k_{g}", ascending=False).cell_type_ontology_term_id.tolist()
               ).index(OPC)) + 1 for g in GN}
ctx_top5 = cx.head(5)[["cell_type", "cns", "n_cells", "n_datasets", "cp10k_DLL3"]].to_dict("records")
first_neu = cx[cx.neuron].iloc[0]
nonopc = big[big.cell_type_ontology_term_id != OPC].iloc[0]


def ct_val(term, col):
    return float(ct.loc[ct.cell_type_ontology_term_id == term, col].iloc[0])


expected = {"PDGFRA": OPC, "MOG": "CL:0000128", "AQP4": "CL:0000127", "P2RY12": "CL:0000129", "CLDN5": "CL:0000115"}
controls = {}
for g, term in expected.items():
    top = big.sort_values(f"cp10k_{g}", ascending=False).iloc[0]
    controls[g] = {"expected": term, "top": top.cell_type_ontology_term_id, "top_name": top.cell_type,
                   # a subtype of the expected cell type (e.g. capillary endothelial cell) also counts
                   "recovered": bool(term in cl.ancestors(cl.resolve(top.cell_type_ontology_term_id)))}
snap_top = big.sort_values("cp10k_SNAP25", ascending=False).iloc[0]
controls["SNAP25"] = {"top": snap_top.cell_type_ontology_term_id, "top_name": snap_top.cell_type,
                      "recovered": bool(snap_top.neuron)}
prog = cx[(cx.cell_type == "progenitor cell")]
num = {
    "opc_n": int(o.n_cells), "opc_pos": int(o.nnz_DLL3), "opc_frac": float(o.frac_DLL3), "opc_cp10k": float(o.cp10k_DLL3),
    "opc_datasets": int(o.n_datasets), "opc_collections": int(o.n_collections), "opc_mean_total": float(o.mean_total),
    "neuron_n": int(n.n_cells), "neuron_pos": int(n.nnz_DLL3), "neuron_frac": float(n.frac_DLL3),
    "neuron_cp10k": float(n.cp10k_DLL3), "neuron_datasets": int(n.n_datasets), "neuron_mean_total": float(n.mean_total),
    "opc_neuron_ratio": float(o.cp10k_DLL3 / n.cp10k_DLL3),
    "opc_neuron_ratio_boot_lo": float(np.percentile(boots, 2.5)), "opc_neuron_ratio_boot_hi": float(np.percentile(boots, 97.5)),
    "opc_neuron_frac_ratio": float(o.frac_DLL3 / n.frac_DLL3),
    "opc_EGFR_frac": float(o.frac_EGFR), "opc_EGFR_cp10k": float(o.cp10k_EGFR),
    "opc_PDGFRA_frac": float(o.frac_PDGFRA), "opc_PDGFRA_cp10k": float(o.cp10k_PDGFRA),
    "opc_OLIG2_cp10k": float(o.cp10k_OLIG2), "opc_GPR17_cp10k": float(o.cp10k_GPR17),
    "opc_EGFR_over_DLL3_cp10k": float(o.cp10k_EGFR / o.cp10k_DLL3),
    "celltypes_ge1000": int(len(big)), "opc_rank_DLL3_celltypes_ge1000": rank["DLL3"],
    "opc_rank_by_gene": rank,
    "second_celltype": {"name": nonopc.cell_type, "n_cells": int(nonopc.n_cells), "n_datasets": int(nonopc.n_datasets),
                        "cp10k": float(nonopc.cp10k_DLL3)},
    "opc_over_second_celltype": float(o.cp10k_DLL3 / nonopc.cp10k_DLL3),
    "contexts_ge200": int(len(cx)), "contexts_top5": ctx_top5,
    "first_neuronal_context": {"name": first_neu.cell_type, "cns": first_neu.cns, "n_cells": int(first_neu.n_cells),
                               "cp10k": float(first_neu.cp10k_DLL3),
                               "rank": int(cx.reset_index(drop=True).index[cx.reset_index(drop=True).neuron][0]) + 1},
    "astrocyte_frac": ct_val("CL:0000127", "frac_DLL3"), "oligodendrocyte_frac": ct_val("CL:0000128", "frac_DLL3"),
    "microglia_frac": ct_val("CL:0000129", "frac_DLL3"),
    "astrocyte_cp10k": ct_val("CL:0000127", "cp10k_DLL3"), "oligodendrocyte_cp10k": ct_val("CL:0000128", "cp10k_DLL3"),
    "microglia_cp10k": ct_val("CL:0000129", "cp10k_DLL3"),
    "collections_with_opc": int(len(CO)), "collection_opc_frac_min": float(CO.opc_frac.min()),
    "collection_opc_frac_max": float(CO.opc_frac.max()),
    "collections_opc_above_neuron": int((CO.opc_frac > CO.neuron_frac).sum()),
    "collections_with_both": int(CO.neuron_frac.notna().sum()),
    "collections_opc_above_other": int((CO.opc_frac > CO.other_frac).sum()),
    "collections_opc_cp10k_above_other": int((CO.opc_cp10k > CO.other_cp10k).sum()),
    "paired_datasets": int(len(DP)), "paired_opc_cp10k_above_other": int((DP.opc_cp10k > DP.other_cp10k).sum()),
    "paired_opc_frac_above_other": int((DP.opc_frac > DP.other_frac).sum()),
    "paired_with_neurons": int(DP.neuron_cp10k.notna().sum()),
    "paired_opc_cp10k_above_neuron": int((DP.opc_cp10k > DP.neuron_cp10k).sum()),
    "paired_median_ratio_neuron": float(np.median(
        DP.opc_cp10k[DP.neuron_cp10k > 0] / DP.neuron_cp10k[DP.neuron_cp10k > 0])),
    "hbca_opc_n": int(CO.loc[CO.collection_name == "Human Brain Cell Atlas v1.0", "opc_n"].sum()),
    "positive_controls": controls,
    "stage": {f"{r.band}_{r.set}": {"n_cells": int(r.n_cells), "n_datasets": int(r.n_datasets),
                                    "frac": float(r.frac_DLL3), "cp10k": float(r.cp10k_DLL3)} for r in ST.itertuples()},
    "skipped_datasets": [d for d, _ in skipped],
    "datasets_read": int(len(parts)),
}
if len(prog):
    pg = prog.iloc[0]
    num["progenitor_context"] = {"n_cells": int(pg.n_cells), "n_datasets": int(pg.n_datasets), "cp10k_DLL3": float(pg.cp10k_DLL3),
                                 "cp10k_PDGFRA": float(pg.cp10k_PDGFRA), "cp10k_OLIG2": float(pg.cp10k_OLIG2),
                                 "cp10k_GPR17": float(pg.cp10k_GPR17)}
gm = gl.pivot(index="dataset_id", columns="cls", values="cp10k_DLL3")
gn = gl.pivot(index="dataset_id", columns="cls", values="n_cells")
num["glioma"] = {ds: {"malignant_cp10k": float(gm.loc[ds, "malignant"]), "opc_cp10k": float(gm.loc[ds, "OPC"]),
                      "malignant_n": int(gn.loc[ds, "malignant"]), "opc_n": int(gn.loc[ds, "OPC"]),
                      "ratio": float(gm.loc[ds, "malignant"] / gm.loc[ds, "OPC"])}
                 for ds in gm.index if "malignant" in gm.columns and "OPC" in gm.columns
                 and pd.notna(gm.loc[ds, "malignant"]) and pd.notna(gm.loc[ds, "OPC"])}
for ds in sorted(set(gm.index) - set(num["glioma"])):
    print(f"WARNING: glioma dataset {ds} has no cells labeled malignant or neoplastic (or no OPCs); "
          "it is kept in cxg_glioma.tsv but left out of the malignant-versus-OPC comparison", flush=True)
json.dump(num, open(RES / "numbers_cxg.json", "w"), indent=1, sort_keys=True)
print(json.dumps({k: v for k, v in num.items() if not isinstance(v, (dict, list))}, indent=1), flush=True)
