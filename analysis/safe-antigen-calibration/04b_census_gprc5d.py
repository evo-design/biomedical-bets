#!/usr/bin/env python3
"""Sensitivity: the GPRC5D site scored in a later CELLxGENE Census release (2025-11-08).

The main analysis reads the dataset files of the Census 2023-12-15 release. Later releases relabel cells and add
datasets; tongue cells labelled "keratinocyte" in the earlier files carry other labels in 2025-11-08. This step
queries the 2025-11-08 Census for raw counts of GPRC5D and of the three tolerated antigens in every primary-tissue
cell of the three tissue groups of the GPRC5D site (skin of body, tongue, mucosa) and applies the main analysis's
rules: disease normal; adult by the group rule (every development stage of a dataset x tissue x cell type x life
stage x disease group adult; the Census has no author labels, so they are not part of the group); a dataset counted
for a gene only if it measured the gene; cell types pooled as Cell Ontology term x tissue group; eligible with at
least 200 cells; the same site mask. The best site context is compared with every tolerated-antigen threshold of
04_cxg_summary.py (computed on the 2023-12-15 files over all tissues; a full recomputation on the later release is
not done). The tolerated antigens' maxima within these three tissue groups of the later release are reported so
that a dataset that raises every gene's detection would show up. The trade-off count (tolerated-antigen cell types
at or above a site lower bound) uses the 2023-12-15 contexts, as in the main analysis. All epithelial cell types of
tongue are listed too, because the site mask (keratinocyte, basal cell, or hair-follicle cell types) does
not cover every label that replaced "keratinocyte" there.

Needs the cellxgene_census package and network access (BB_CENSUS_PYTHON); run after 04_cxg_summary.py.
"--reuse" re-analyses results/census2025_gprc5d_groups.tsv without querying again.
Writes results/census2025_gprc5d_groups.tsv, results/census2025_gprc5d_contexts.tsv, results/census2025_gprc5d.json.
"""
import json
import re
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths import DATA  # noqa: E402
from common import GENES, NEG, MIN_CELLS, CLASSES, THYMIC, wilson_lb, site_mask, life_stage, stage_class, Ontology  # noqa: E402

VER = "2025-11-08"
HERE = Path(__file__).resolve().parent
RES = HERE / "results"
DL = DATA / "safe-antigen-calibration"
GENE = "GPRC5D"
QGENES = [GENE] + NEG
TISSUES = ["skin of body", "tongue", "mucosa"]
COLS = ["soma_joinid", "dataset_id", "assay", "tissue_general", "tissue_ontology_term_id", "tissue", "tissue_type",
        "cell_type_ontology_term_id", "cell_type", "disease_ontology_term_id", "disease", "development_stage",
        "donor_id", "is_primary_data"]
KEY = ["dataset_id", "assay", "tissue_general", "tissue_ontology_term_id", "tissue", "cell_type_ontology_term_id",
       "cell_type", "disease_ontology_term_id", "disease", "development_stage", "donor_id"]
GROUPS = RES / "census2025_gprc5d_groups.tsv"
REUSE = len(sys.argv) > 1 and sys.argv[1] == "--reuse"


def query():
    import cellxgene_census
    import tiledbsoma
    t0 = time.time()
    fids = [GENES[g] for g in QGENES]
    with cellxgene_census.open_soma(census_version=VER) as census:
        hs = census["census_data"]["homo_sapiens"]
        fl = ", ".join(f"'{f}'" for f in fids)
        var = hs.ms["RNA"].var.read(value_filter=f"feature_id in [{fl}]", column_names=["soma_joinid", "feature_id"]
                                    ).concat().to_pandas()
        if sorted(var.feature_id) != sorted(fids):
            raise SystemExit(f"var table of {VER} has {sorted(var.feature_id)}, expected {sorted(fids)}")
        vj = {g: int(var.soma_joinid[var.feature_id == GENES[g]].iloc[0]) for g in QGENES}
        pres = cellxgene_census.get_presence_matrix(census, "Homo sapiens", "RNA")
        dsets = census["census_info"]["datasets"].read(column_names=["soma_joinid", "dataset_id", "collection_name"]
                                                       ).concat().to_pandas()
        tl = ", ".join(f"'{t}'" for t in TISSUES)
        vf = f"tissue_general in [{tl}] and is_primary_data == True"
        with hs.axis_query("RNA", obs_query=tiledbsoma.AxisQuery(value_filter=vf),
                           var_query=tiledbsoma.AxisQuery(coords=(sorted(vj.values()),))) as q:
            obs = q.obs(column_names=COLS).concat().to_pandas()
            parts = []
            for tb in q.X("raw").tables():
                d = tb.to_pandas()
                parts.append(d.loc[d.soma_data > 0, ["soma_dim_0", "soma_dim_1"]])
    pos = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame(columns=["soma_dim_0", "soma_dim_1"])
    print(f"Census {VER}: {len(obs)} primary cells in {TISSUES}, {len(pos)} nonzero entries for {QGENES}, "
          f"{time.time() - t0:.0f} s", flush=True)
    if len(obs) == 0:
        raise SystemExit("no cells returned")
    for g in QGENES:
        ids = set(pos.soma_dim_0[pos.soma_dim_1 == vj[g]].tolist())
        obs[f"nnz_{g}"] = obs.soma_joinid.isin(ids).astype(np.int64)
    obs = obs[obs.tissue_type == "tissue"].copy()
    for c in KEY:
        obs[c] = obs[c].astype(str)
    G = (obs.groupby(KEY).agg(n_cells=("soma_joinid", "size"), **{f"nnz_{g}": (f"nnz_{g}", "sum") for g in QGENES})
         .reset_index().sort_values(KEY).reset_index(drop=True))
    row = dict(zip(dsets.dataset_id, dsets.soma_joinid))
    for g in QGENES:
        G[f"measured_{g}"] = [bool(pres[int(row[d]), vj[g]]) for d in G.dataset_id]
    G["collection_name"] = G.dataset_id.map(dict(zip(dsets.dataset_id, dsets.collection_name)))
    G.to_csv(GROUPS, sep="\t", index=False)


def norm_stage(s):
    """Later HsapDv labels drop "human" ("56-year-old stage", "fifth decade stage"); map them to the labels that
    common.stage_class reads, so that the main analysis's adult rule applies unchanged."""
    s = re.sub(r"^(\d+)-year-old stage$", r"\1-year-old human stage", s)
    return re.sub(r"^(\w+) decade stage$", r"\1 decade human stage", s)


if REUSE:
    print("reusing", GROUPS, flush=True)
else:
    query()
G = pd.read_csv(GROUPS, sep="\t", dtype=str, keep_default_na=False)
G["n_cells"] = G.n_cells.astype(np.int64)
for g in QGENES:
    G[f"nnz_{g}"] = G[f"nnz_{g}"].astype(np.int64)
    G[f"measured_{g}"] = G[f"measured_{g}"].map({"True": True, "False": False})
    if G[f"measured_{g}"].isna().any():
        raise SystemExit(f"unexpected values in measured_{g}")
coll = dict(zip(G.dataset_id, G.collection_name))

# ---------------------------------------------------------------- the main analysis's rules
cl = Ontology(DL / "obo" / "cl-basic.obo")
cts = G.cell_type_ontology_term_id.unique()
flags = pd.DataFrame({"cell_type_ontology_term_id": cts})
for k, v in CLASSES.items():
    flags[f"is_{k}"] = [v in cl.ancestors(c) if c in cl.t else False for c in cts]
flags["cl_known"] = flags.cell_type_ontology_term_id.isin(list(cl.t))
G = G.merge(flags, on="cell_type_ontology_term_id", how="left")
G["life_stage"] = G.development_stage.map({s: life_stage(s) for s in G.development_stage.unique()})
sc = {s: stage_class(norm_stage(s)) for s in G.development_stage.unique()}
G["stage_adult"] = G.development_stage.map(sc) == "adult"
GKEY = ["dataset_id", "tissue_ontology_term_id", "cell_type_ontology_term_id", "life_stage", "disease_ontology_term_id"]
G["group_adult"] = G.groupby(GKEY).stage_adult.transform("all").astype(bool)
A = G[(G.disease == "normal") & (G.life_stage == "postnatal") & G.cl_known & G.group_adult]
print(f"adult normal: {int(A.n_cells.sum())} cells in {A.dataset_id.nunique()} datasets", flush=True)


def contexts(g):
    x = A[A[f"measured_{g}"]]
    C = (x.groupby(["cell_type_ontology_term_id", "tissue_general"])
         .agg(cell_type=("cell_type", "first"), n_cells=("n_cells", "sum"), nnz=(f"nnz_{g}", "sum"),
              n_datasets=("dataset_id", "nunique"), n_donors=("donor_id", "nunique")).reset_index())
    dp = (x[x[f"nnz_{g}"] > 0].groupby(["cell_type_ontology_term_id", "tissue_general"]).donor_id.nunique()
          .rename("n_donors_pos").reset_index())
    C = C.merge(dp, on=["cell_type_ontology_term_id", "tissue_general"], how="left").fillna({"n_donors_pos": 0})
    C["n_donors_pos"] = C.n_donors_pos.astype(int)
    C.insert(0, "gene", g)
    C["frac"] = C.nnz / C.n_cells
    C["lb"] = wilson_lb(C.nnz, C.n_cells)
    C = C.merge(flags, on="cell_type_ontology_term_id", how="left")
    thymic = C.cell_type_ontology_term_id.isin(THYMIC)
    C["eligible"] = (C.n_cells >= MIN_CELLS) & ~C.is_germ & ~C.is_trophoblast & ~thymic
    C["site"] = site_mask(GENE, C) if g == GENE else False
    return C.sort_values(["lb", "cell_type_ontology_term_id"], ascending=[False, True]).reset_index(drop=True)


CT = pd.concat([contexts(g) for g in QGENES], ignore_index=True)
CT.to_csv(RES / "census2025_gprc5d_contexts.tsv", sep="\t", index=False, float_format="%.6g")
C = CT[CT.gene == GENE]
S = C[C.eligible & C.site]
if S.empty:
    raise SystemExit("no eligible GPRC5D site context in the later release")
best = S.iloc[0]
tongue_epi = C[C.eligible & (C.tissue_general == "tongue") & C.is_epithelial]
tb = tongue_epi.iloc[0]

# ---------------------------------------------------------------- thresholds of 04_cxg_summary.py and trade-off
summ = json.load(open(RES / "cxg_summary.json"))
thr = {"primary": summ["primary"]["threshold_lb"]}
for k in ["adult_rule_cell", "without_threshold_donor", "without_threshold_study", "two_donor_threshold",
          "nonhematopoietic_threshold", "replicated_threshold"]:
    thr[k] = summ["sensitivity"][k]["threshold_lb"]
ctx23 = pd.read_csv(RES / "cxg_contexts.tsv", sep="\t")
negctx = ctx23[ctx23.gene.isin(NEG) & ctx23.eligible]
old = pd.read_csv(RES / "cxg_sites.tsv", sep="\t").set_index("gene").loc[GENE]
man = set(pd.read_csv(HERE / "cellxgene_datasets.tsv", sep="\t").dataset_id)


def ctx_block(r):
    x = A[(A.cell_type_ontology_term_id == r.cell_type_ontology_term_id) & (A.tissue_general == r.tissue_general)
          & A[f"measured_{GENE}"]]
    per_ds = (x.groupby("dataset_id").agg(n=("n_cells", "sum"), nnz=(f"nnz_{GENE}", "sum"),
                                          donors=("donor_id", "nunique"), assay=("assay", "first")).reset_index())
    return {"ctx": f"{r.cell_type} | {r.tissue_general}", "cell_type_ontology_term_id": r.cell_type_ontology_term_id,
            "nnz": int(r.nnz), "n": int(r.n_cells), "frac": float(r.frac), "lb": float(r.lb),
            "n_datasets": int(r.n_datasets), "n_donors": int(r.n_donors), "n_donors_pos": int(r.n_donors_pos),
            "below": {k: bool(r.lb <= v) for k, v in thr.items()},
            "n_neg_ctx_flagged": int((negctx.lb >= r.lb).sum()),
            "datasets": [{"dataset_id": d.dataset_id, "collection": coll[d.dataset_id], "assay": d.assay,
                          "n": int(d.n), "nnz": int(d.nnz), "n_donors": int(d.donors),
                          "in_main_pool": d.dataset_id in man} for d in per_ds.itertuples()]}


# background in the dataset behind the best site context: GPRC5D in its cells that are not keratinocytes or
# basal cells, and the tolerated antigens' detection there
bds = max(ctx_block(best)["datasets"], key=lambda d: d["nnz"])["dataset_id"]
xb = A[(A.dataset_id == bds)]
nonker = xb[~site_mask(GENE, xb)]
bg = {"dataset_id": bds, "collection": coll[bds], "in_main_pool": bds in man,
      "nonsite_cells": int(nonker.n_cells.sum()), "nonsite_nnz": int(nonker[f"nnz_{GENE}"].sum()),
      "n_donors": int(xb.donor_id.nunique()), "assays": sorted(xb.assay.unique().tolist()),
      "neg_nnz": {g: int(xb[f"nnz_{g}"].sum()) for g in NEG}, "neg_measured": {g: bool(xb[f"measured_{g}"].all())
                                                                                 for g in NEG},
      "cells": int(xb.n_cells.sum())}
bg["nonsite_frac"] = bg["nonsite_nnz"] / bg["nonsite_cells"]
negmax = {}
for g in NEG:
    x = CT[(CT.gene == g) & CT.eligible]
    b = x.iloc[0]
    negmax[g] = {"ctx": f"{b.cell_type} | {b.tissue_general}", "nnz": int(b.nnz), "n": int(b.n_cells),
                 "lb": float(b.lb), "n_eligible": len(x)}

tongue = A[A.tissue_general == "tongue"]
out = {"census_version": VER, "n_cells_primary_tissue": int(G.n_cells.sum()), "adult_normal_cells": int(A.n_cells.sum()),
       "adult_normal_datasets": int(A.dataset_id.nunique()),
       "adult_normal_datasets_new": int(len(set(A.dataset_id) - man)),
       "tongue_keratinocyte_label_present": bool((C[C.tissue_general == "tongue"].cell_type == "keratinocyte").any()),
       "tongue_datasets": sorted(tongue.dataset_id.unique().tolist()),
       "tongue_collections": sorted({coll[d] for d in tongue.dataset_id.unique()}),
       "tongue_donors": int(tongue.donor_id.nunique()),
       "site_best": ctx_block(best), "tongue_epithelial_best": ctx_block(tb),
       "site_contexts": [ctx_block(r) for r in S.itertuples()],
       "tongue_epithelial_contexts": [ctx_block(r) for r in tongue_epi.itertuples()],
       "best_site_dataset_background": bg, "neg_max_in_these_tissues": negmax,
       "thresholds": thr, "threshold_min_key": min(thr, key=thr.get), "threshold_min": min(thr.values()),
       "threshold_max": max(thr.values()), "n_neg_ctx": int(len(negctx)),
       "main_release_site": {"ctx": old.ctx, "nnz": int(old.nnz), "n": int(old.n_cells), "lb": float(old.lb)}}
for k in ["site_best", "tongue_epithelial_best"]:
    out[k]["below_all"] = all(out[k]["below"].values())
    out[k]["above_all"] = not any(out[k]["below"].values())
    out[k]["ratio_min_threshold_to_lb"] = out["threshold_min"] / out[k]["lb"]
json.dump(out, open(RES / "census2025_gprc5d.json", "w"), indent=1, sort_keys=True)
show = {k: out[k] for k in ["tongue_epithelial_best", "threshold_min", "threshold_min_key", "tongue_collections",
                            "tongue_donors", "tongue_keratinocyte_label_present", "best_site_dataset_background",
                            "neg_max_in_these_tissues", "adult_normal_cells", "adult_normal_datasets",
                            "adult_normal_datasets_new"]}
show["site_best"] = {k: v for k, v in out["site_best"].items()}
print(json.dumps(show, indent=1))
print(C[C.eligible & ((C.tissue_general == "tongue") | C.site)]
      [["cell_type", "tissue_general", "n_cells", "nnz", "n_datasets", "n_donors", "n_donors_pos", "lb", "site"]]
      .head(30).to_string())
