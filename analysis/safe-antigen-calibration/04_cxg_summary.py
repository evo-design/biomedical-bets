#!/usr/bin/env python3
"""First collection: calibrate the fraction-positive statistic in CELLxGENE adult normal cells.

Context = Cell Ontology cell type (as submitted) x CELLxGENE tissue_general. A gene's fraction in a context is the
share of cells with at least one count, pooled over the datasets that measured the gene, with a Wilson 95% lower bound.

Adult normal (primary rule): disease "normal" and every development stage of the cell's
group adult, where a group is all cells of one dataset sharing tissue, cell type, life stage, disease and author
label. Sensitivity: each cell's own development stage adult. Cell types must be Cell Ontology terms; class flags
(epithelial, neuron, ...) come from is_a ancestry in the pinned release.

Eligible contexts: at least 200 cells; not germ cells, trophoblast or thymic epithelium; not testis, placenta or
embryo. Site level = highest lower bound over the gene's site contexts (common.site_mask). Threshold =
highest lower bound that any safe negative (MAGEA4, CTAG1B, CTAG2) reaches in any eligible context. A site misses
when its level is at or below the threshold.

Sensitivities: per-cell adult rule; threshold from non-blood contexts; threshold reached in a second dataset; without
the donor and without the study that supply the threshold context's positive cells; threshold reached by a second
donor (donors with at least 50 cells in the context).

Outputs (results/): cxg_contexts.tsv, cxg_sites.tsv, cxg_negatives.tsv, cxg_site_datasets.tsv,
cxg_threshold_donors.tsv, cxg_threshold_study_donors.tsv, cxg_tradeoff.tsv, cxg_summary.json.
"""
import glob
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths import DATA  # noqa: E402
from common import (GENES, POS, NEG, DOUBTFUL, MIN_CELLS, THYMIC, CLASSES, wilson_lb, wilson_ub, site_mask,  # noqa: E402
                    life_stage, stage_class, Ontology)

HERE = Path(__file__).resolve().parent
DL = DATA / "safe-antigen-calibration"
RES = HERE / "results"
RES.mkdir(exist_ok=True)
GN = list(GENES)

# ---------------------------------------------------------------- group rows from the extraction
metas = [json.load(open(f)) for f in sorted(glob.glob(str(DL / "cxg_groups" / "*.json")))]
man = pd.read_csv(HERE / "cellxgene_datasets.tsv", sep="\t")
if len(metas) != len(man):
    raise SystemExit(f"{len(metas)} extracted datasets, {len(man)} listed")
M = pd.DataFrame(metas)
skipped = M[M.get("skipped", pd.Series(index=M.index, dtype=object)).notna()].dataset_id.tolist()
files = [DL / "cxg_groups" / f"{d}.parquet" for d in M.dataset_id if d not in skipped]
R = pd.concat([pd.read_parquet(f) for f in files], ignore_index=True)
print(f"datasets {len(M)}, skipped {len(skipped)}, group rows {len(R)}, cells {int(R.n_cells.sum())}", flush=True)
empty = M[(M.get("n_kept", 0) == 0) & ~M.dataset_id.isin(skipped)].dataset_id.tolist()
for c in ["tissue_ontology_term_id", "tissue", "cell_type_ontology_term_id", "cell_type", "disease_ontology_term_id",
          "disease", "development_stage", "assay", "author_label"]:
    R[c] = R[c].astype(str)

# ---------------------------------------------------------------- tissue_general (Census mapping, else Uberon)
tg = pd.read_csv(HERE / "census_tissue_general.tsv", sep="\t")
tmap = dict(zip(tg.tissue_ontology_term_id, tg.tissue_general))
gen_labels = set(tg.tissue_general)
ub = Ontology(DL / "obo" / "uberon-basic.obo", rels=("is_a", "part_of"))
lab2id = {v["name"]: k for k, v in ub.t.items() if v["name"] in gen_labels}
fallback = {}
for t in sorted(set(R.tissue_ontology_term_id) - set(tmap)):
    base = re.sub(r"\s*\(.*\)$", "", t)
    hits = [ub.name(a) for a in ub.ancestors(base) if ub.name(a) in gen_labels] if base in ub.t else []
    if hits:
        fallback[t] = max(hits, key=lambda h: len(ub.ancestors(lab2id[h])) if h in lab2id else 0)
    else:
        fallback[t] = "other"
        print(f"WARNING tissue term {t} has no tissue_general ancestor; set to 'other'", flush=True)
tmap.update(fallback)
R["tissue_general"] = R.tissue_ontology_term_id.map(tmap)
print("tissue terms mapped through Uberon:", len(fallback), flush=True)

# ---------------------------------------------------------------- cell-type flags
cl = Ontology(DL / "obo" / "cl-basic.obo")
for k, v in CLASSES.items():
    if v not in cl.t:
        raise SystemExit(f"CL class {k} {v} not in the ontology")
cts = R.cell_type_ontology_term_id.unique()
flags = pd.DataFrame({"cell_type_ontology_term_id": cts})
for k, v in CLASSES.items():
    flags[f"is_{k}"] = [v in cl.ancestors(c) if c in cl.t else False for c in cts]
flags["cl_known"] = flags.cell_type_ontology_term_id.isin(list(cl.t))
flags["cl_obsolete"] = [cl.t[c]["obsolete"] if c in cl.t else False for c in cts]
R = R.merge(flags, on="cell_type_ontology_term_id", how="left")

# ---------------------------------------------------------------- adult normal, group rule and cell rule
R["life_stage"] = R.development_stage.map({s: life_stage(s) for s in R.development_stage.unique()})
sc = {s: stage_class(s) for s in R.development_stage.unique()}
R["stage_adult"] = R.development_stage.map(sc) == "adult"
GKEY = ["dataset_id", "tissue_ontology_term_id", "cell_type_ontology_term_id", "life_stage", "disease_ontology_term_id",
        "author_label"]
ga = R.groupby(GKEY, observed=True).stage_adult.transform("all")
R["group_adult"] = ga.astype(bool)
# variant that judges a group by only its first 5 sorted stage labels (a shortcut some pipelines take); sensitivity only
first5 = (R.groupby(GKEY, observed=True).development_stage
          .agg(lambda s: all(sc[x] == "adult" for x in sorted(set(s))[:5])).rename("group_adult_first5").reset_index())
R = R.merge(first5, on=GKEY, how="left")
base = (R.disease == "normal") & (R.life_stage == "postnatal") & R.cl_known
SETS = {"group": base & R.group_adult, "cell": base & R.stage_adult, "first5": base & R.group_adult_first5}
for k, m in SETS.items():
    print(f"adult normal ({k} rule): {int(R.n_cells[m].sum())} cells, {R[m].dataset_id.nunique()} datasets", flush=True)


def contexts(mask):
    """Gene x context table pooled over datasets that measured the gene."""
    X = R[mask]
    out = []
    for g in GN:
        x = X[X[f"nnz_{g}"].notna()]
        a = (x.sort_values("dataset_id")
             .groupby(["cell_type_ontology_term_id", "tissue_general"], observed=True)
             .agg(cell_type=("cell_type", "first"), n_cells=("n_cells", "sum"), nnz=(f"nnz_{g}", "sum"),
                  n_datasets=("dataset_id", "nunique"))
             .reset_index())
        a.insert(0, "gene", g)
        out.append(a)
    C = pd.concat(out, ignore_index=True)
    C["nnz"] = C.nnz.astype(np.int64)
    C["frac"] = C.nnz / C.n_cells
    C["lb"] = wilson_lb(C.nnz, C.n_cells)
    C["ub"] = wilson_ub(C.nnz, C.n_cells)
    C = C.merge(flags, on="cell_type_ontology_term_id", how="left")
    thymic = C.cell_type_ontology_term_id.isin(THYMIC) | C.cell_type.str.contains("thymic epithelial", case=False)
    C["eligible"] = ((C.n_cells >= MIN_CELLS) & ~C.is_germ & ~C.is_trophoblast & ~thymic
                     & ~C.tissue_general.isin(["testis", "placenta", "embryo"]))
    return C.sort_values(["gene", "cell_type_ontology_term_id", "tissue_general"]).reset_index(drop=True)


def ctx_name(r):
    return f"{r.cell_type} | {r.tissue_general}"


def calibrate(C, neg_filter=None):
    """Site levels, negatives' maxima, threshold and misses for one context table."""
    sites, negs = [], []
    for g in POS:
        x = C[C.gene == g]
        S = x[x.eligible & site_mask(g, x)].sort_values(["lb", "cell_type_ontology_term_id"], ascending=[False, True])
        if S.empty:
            raise SystemExit(f"no eligible site context for {g}")
        b = S.iloc[0]
        sites.append({"gene": g, "ctx": ctx_name(b), "cell_type_ontology_term_id": b.cell_type_ontology_term_id,
                      "tissue_general": b.tissue_general, "nnz": int(b.nnz), "n_cells": int(b.n_cells), "frac": b.frac,
                      "lb": b.lb, "ub": b.ub, "n_datasets": int(b.n_datasets), "n_site_ctx": len(S),
                      "site_cells": int(S.n_cells.sum())})
    for g in NEG + ["WT1"]:
        x = C[(C.gene == g) & C.eligible]
        if neg_filter is not None:
            x = x[neg_filter(x)]
        x = x.sort_values(["lb", "cell_type_ontology_term_id"], ascending=[False, True])
        b = x.iloc[0]
        negs.append({"gene": g, "ctx": ctx_name(b), "cell_type_ontology_term_id": b.cell_type_ontology_term_id,
                     "tissue_general": b.tissue_general, "nnz": int(b.nnz), "n_cells": int(b.n_cells), "frac": b.frac,
                     "lb": b.lb, "n_datasets": int(b.n_datasets), "n_eligible": len(x),
                     "n_detected": int((x.nnz > 0).sum())})
    S, N = pd.DataFrame(sites), pd.DataFrame(negs)
    thr_row = N[N.gene.isin(NEG)].sort_values("lb", ascending=False).iloc[0]
    S["miss"] = S.lb <= thr_row.lb
    return S, N, thr_row


summ = {}
C = contexts(SETS["group"])
S, N, thr = calibrate(C)
C.to_csv(RES / "cxg_contexts.tsv", sep="\t", index=False, float_format="%.6g")
S.to_csv(RES / "cxg_sites.tsv", sep="\t", index=False, float_format="%.6g")
N.to_csv(RES / "cxg_negatives.tsv", sep="\t", index=False, float_format="%.6g")
summ["primary"] = {"threshold_gene": thr.gene, "threshold_ctx": thr.ctx, "threshold_nnz": int(thr.nnz),
                   "threshold_n": int(thr.n_cells), "threshold_frac": float(thr.frac), "threshold_lb": float(thr.lb),
                   "n_sites": len(S), "n_miss": int(S.miss.sum()), "misses": S[S.miss].gene.tolist(),
                   "n_miss_without_doubtful": int(S[~S.gene.isin(DOUBTFUL)].miss.sum()),
                   "n_sites_without_doubtful": int((~S.gene.isin(DOUBTFUL)).sum())}
wt1 = N[N.gene == "WT1"].iloc[0]
summ["wt1"] = {"ctx": wt1.ctx, "nnz": int(wt1.nnz), "n": int(wt1.n_cells), "frac": float(wt1.frac),
               "lb": float(wt1.lb), "n_datasets": int(wt1.n_datasets)}
rec = S[~S.miss]
summ["recovered_min_lb"] = float(rec.lb.min()) if len(rec) else None
summ["recovered_min_gene"] = rec.sort_values("lb").gene.iloc[0] if len(rec) else None
summ["wt1_above_lowest_recovered"] = bool(len(rec) and wt1.lb >= rec.lb.min())
summ["n_eligible_ctx_per_negative"] = {r.gene: int(r.n_eligible) for r in N.itertuples()}
summ["n_detected_ctx_per_negative"] = {r.gene: int(r.n_detected) for r in N.itertuples()}
summ["max_frac_per_negative"] = {r.gene: float(r.frac) for r in N.itertuples()}
summ["max_lb_per_negative"] = {r.gene: float(r.lb) for r in N.itertuples()}
summ["max_ctx_per_negative"] = {r.gene: r.ctx for r in N.itertuples()}
# counts of cells, datasets and contexts in the primary set
X = R[SETS["group"]]
summ["adult_normal_cells"] = int(X.n_cells.sum())
summ["adult_normal_datasets"] = int(X.dataset_id.nunique())
summ["n_datasets_listed"] = len(man)
summ["n_datasets_skipped_normalised"] = len(skipped)
summ["n_datasets_no_cells"] = len(empty)
summ["n_contexts_eligible"] = int(C[(C.gene == "CTAG2") & C.eligible].shape[0])

# ---------------------------------------------------------------- per-dataset detail of the threshold and the misses
X = R[SETS["group"]]
rows = []
for g, ctid, tgn in [(thr.gene, thr.cell_type_ontology_term_id, thr.tissue_general)] + \
        [(r.gene, r.cell_type_ontology_term_id, r.tissue_general) for r in S.itertuples()]:
    x = X[(X.cell_type_ontology_term_id == ctid) & (X.tissue_general == tgn) & X[f"nnz_{g}"].notna()]
    d = x.groupby("dataset_id").agg(n_cells=("n_cells", "sum"), nnz=(f"nnz_{g}", "sum")).reset_index()
    nd = x.groupby("dataset_id").donor_id.nunique().rename("n_donors").reset_index()
    pdn = (x[x[f"nnz_{g}"] > 0].groupby("dataset_id").donor_id.nunique().rename("n_donors_pos").reset_index())
    d = d.merge(nd, on="dataset_id").merge(pdn, on="dataset_id", how="left").fillna({"n_donors_pos": 0})
    d.insert(0, "gene", g)
    d.insert(1, "role", "threshold" if (g == thr.gene and ctid == thr.cell_type_ontology_term_id) else "site")
    rows.append(d)
D = pd.concat(rows, ignore_index=True)
D = D.merge(man[["dataset_id", "collection_name", "dataset_title"]], on="dataset_id", how="left")
D["frac"] = D.nnz / D.n_cells
D.sort_values(["role", "gene", "dataset_id"]).to_csv(RES / "cxg_site_datasets.tsv", sep="\t", index=False,
                                                     float_format="%.6g")
T = D[D.role == "threshold"]
x = X[(X.cell_type_ontology_term_id == thr.cell_type_ontology_term_id) & (X.tissue_general == thr.tissue_general)]
donors = x.groupby("donor_id").agg(n_cells=("n_cells", "sum"), nnz=(f"nnz_{thr.gene}", "sum")).reset_index()
donors = donors.sort_values("nnz", ascending=False)
donors.to_csv(RES / "cxg_threshold_donors.tsv", sep="\t", index=False)
summ["threshold_datasets"] = [{"dataset_id": r.dataset_id, "n": int(r.n_cells), "nnz": int(r.nnz),
                               "collection": r.collection_name} for r in T.itertuples()]
summ["threshold_n_donors"] = int(len(donors))
summ["threshold_n_donors_pos"] = int((donors.nnz > 0).sum())
summ["threshold_top_donor_share"] = float(donors.nnz.iloc[0] / donors.nnz.sum()) if donors.nnz.sum() else None

# ---------------------------------------------------------------- sensitivities
sens = {}
for k in ("cell", "first5"):
    Ck = contexts(SETS[k])
    Sk, Nk, tk = calibrate(Ck)
    sens[f"adult_rule_{k}"] = {"threshold_ctx": tk.ctx, "threshold_gene": tk.gene, "threshold_nnz": int(tk.nnz),
                               "threshold_n": int(tk.n_cells), "threshold_lb": float(tk.lb),
                               "n_miss": int(Sk.miss.sum()), "misses": Sk[Sk.miss].gene.tolist(),
                               "sites": {r.gene: [int(r.nnz), int(r.n_cells)] for r in Sk.itertuples()}}
# threshold from non-hematopoietic contexts only
Sh, Nh, th = calibrate(C, neg_filter=lambda x: ~x.is_hematopoietic)
sens["nonhematopoietic_threshold"] = {"threshold_ctx": th.ctx, "threshold_gene": th.gene, "threshold_nnz": int(th.nnz),
                                      "threshold_n": int(th.n_cells), "threshold_frac": float(th.frac),
                                      "threshold_lb": float(th.lb), "n_miss": int(Sh.miss.sum()),
                                      "misses": Sh[Sh.miss].gene.tolist()}
# threshold that must be reached in a second dataset: per negative context, the second-highest per-dataset lower
# bound among datasets with >= 50 cells in that context
X = R[SETS["group"]]
best = []
for g in NEG:
    x = X[X[f"nnz_{g}"].notna()]
    pdc = (x.groupby(["cell_type_ontology_term_id", "tissue_general", "dataset_id"], observed=True)
           .agg(n=("n_cells", "sum"), k=(f"nnz_{g}", "sum")).reset_index())
    pdc = pdc.merge(C[(C.gene == g)][["cell_type_ontology_term_id", "tissue_general", "eligible", "cell_type"]],
                    on=["cell_type_ontology_term_id", "tissue_general"])
    pdc = pdc[pdc.eligible & (pdc.n >= 50)].copy()
    pdc["lb"] = wilson_lb(pdc.k, pdc.n)
    sec = (pdc.sort_values("lb", ascending=False).groupby(["cell_type_ontology_term_id", "tissue_general"])
           .agg(n_ds=("lb", "size"), lb2=("lb", lambda s: s.iloc[1] if len(s) > 1 else np.nan),
                cell_type=("cell_type", "first")).reset_index())
    sec = sec.dropna(subset=["lb2"])
    b = sec.sort_values("lb2", ascending=False).iloc[0]
    best.append({"gene": g, "ctx": f"{b.cell_type} | {b.tissue_general}", "lb2": float(b.lb2)})
B = pd.DataFrame(best).sort_values("lb2", ascending=False)
thr_rep = float(B.lb2.iloc[0])
sens["replicated_threshold"] = {"threshold_lb": thr_rep, "threshold_gene": B.gene.iloc[0], "threshold_ctx": B.ctx.iloc[0],
                                "n_miss": int((S.lb <= thr_rep).sum()), "misses": S[S.lb <= thr_rep].gene.tolist()}
summ["sensitivity"] = sens

# ---------------------------------------------------------------- donor and study behind the threshold
# The threshold context's positive cells may come from few donors. Find the study (collection) and the donor that
# supply them, describe that donor's signal in every tissue of the study, and recompute the calibration without the
# donor, without the whole study, and with a threshold that at least two donors must reach.
top_donor = donors.donor_id.iloc[0]
thr_ds = T.sort_values("nnz", ascending=False).dataset_id.iloc[0]
thr_coll = man.set_index("dataset_id").loc[thr_ds, "collection_name"]
coll_ids = set(man[man.collection_name == thr_coll].dataset_id)
x = R[SETS["group"] & R.dataset_id.isin(coll_ids) & R[f"nnz_{thr.gene}"].notna()]
st = (x.groupby(["dataset_id", "tissue", "donor_id"]).agg(n_cells=("n_cells", "sum"), nnz=(f"nnz_{thr.gene}", "sum"))
      .reset_index().sort_values(["dataset_id", "donor_id"]))
st["frac"] = st.nnz / st.n_cells
st.to_csv(RES / "cxg_threshold_study_donors.tsv", sep="\t", index=False, float_format="%.6g")
td = st[st.donor_id == top_donor]
oth = st[st.donor_id != top_donor]
summ["threshold_study"] = {
    "collection": thr_coll, "top_donor_n_datasets": int(td.dataset_id.nunique()),
    "top_donor_by_tissue": {r.tissue: [int(r.nnz), int(r.n_cells)] for r in td.itertuples()},
    "other_donors_by_tissue": {t: [int(g.nnz.sum()), int(g.n_cells.sum()), int(g.donor_id.nunique()),
                                   int((g.nnz > 0).sum())] for t, g in oth.groupby("tissue")},
    "other_donors_detail": {f"{r.tissue}|{r.donor_id}": [int(r.nnz), int(r.n_cells)] for r in oth[oth.nnz > 0].itertuples()},
}
# the top donor's signal by cell type in the threshold dataset (cell types with >= 500 cells), and the other safe
# negatives in the same donor across the study
xt = x[(x.donor_id == top_donor) & (x.dataset_id == thr_ds)]
bc = (xt.groupby("cell_type", observed=True).agg(n=("n_cells", "sum"), k=(f"nnz_{thr.gene}", "sum")).reset_index())
bc = bc[bc.n >= 500].sort_values("cell_type")
summ["threshold_study"]["top_donor_cell_types"] = {r.cell_type: [int(r.k), int(r.n)] for r in bc.itertuples()}
summ["threshold_study"]["top_donor_cell_types_min_frac"] = float((bc.k / bc.n).min())
summ["threshold_study"]["top_donor_cell_types_max_frac"] = float((bc.k / bc.n).max())
summ["threshold_study"]["top_donor_n_cell_types_pos"] = int((bc.k > 0).sum())
xa = R[SETS["group"] & R.dataset_id.isin(coll_ids) & (R.donor_id == top_donor)]
summ["threshold_study"]["top_donor_other_negatives"] = {
    g: [int(xa[f"nnz_{g}"].sum()), int(xa.loc[xa[f"nnz_{g}"].notna(), "n_cells"].sum())] for g in NEG if g != thr.gene}
drop_donor = R.dataset_id.isin(coll_ids) & (R.donor_id == top_donor)
for key, mask in [("without_threshold_donor", SETS["group"] & ~drop_donor),
                  ("without_threshold_study", SETS["group"] & ~R.dataset_id.isin(coll_ids))]:
    Sx, Nx, tx = calibrate(contexts(mask))
    sens[key] = {"threshold_ctx": tx.ctx, "threshold_gene": tx.gene, "threshold_nnz": int(tx.nnz),
                 "threshold_n": int(tx.n_cells), "threshold_frac": float(tx.frac), "threshold_lb": float(tx.lb),
                 "n_miss": int(Sx.miss.sum()), "misses": Sx[Sx.miss].gene.tolist(),
                 "ca9_lb": float(Sx.set_index("gene").loc["CA9", "lb"])}
# a threshold that two donors must reach: per eligible safe-negative context, the second-highest per-donor lower
# bound among donors with at least 50 cells in the context
X = R[SETS["group"]]
best = []
for g in NEG:
    x = X[X[f"nnz_{g}"].notna()]
    pdn = (x.groupby(["cell_type_ontology_term_id", "tissue_general", "dataset_id", "donor_id"], observed=True)
           .agg(n=("n_cells", "sum"), k=(f"nnz_{g}", "sum")).reset_index())
    pdn = pdn.merge(C[(C.gene == g) & C.eligible][["cell_type_ontology_term_id", "tissue_general", "cell_type"]],
                    on=["cell_type_ontology_term_id", "tissue_general"])
    pdn = pdn[pdn.n >= 50].copy()
    pdn["lb"] = wilson_lb(pdn.k, pdn.n)
    pdn = pdn.sort_values(["lb", "dataset_id", "donor_id"], ascending=[False, True, True])
    for key, grp in pdn.groupby(["cell_type_ontology_term_id", "tissue_general"]):
        if len(grp) >= 2:
            a, b = grp.iloc[0], grp.iloc[1]
            best.append({"gene": g, "ctx": f"{a.cell_type} | {a.tissue_general}", "lb2": float(b.lb),
                         "donor1": [a.dataset_id, a.donor_id, int(a.k), int(a.n)],
                         "donor2": [b.dataset_id, b.donor_id, int(b.k), int(b.n)]})
B2 = sorted(best, key=lambda r: -r["lb2"])[0]
sens["two_donor_threshold"] = {"threshold_lb": B2["lb2"], "threshold_gene": B2["gene"], "threshold_ctx": B2["ctx"],
                               "donor1": B2["donor1"], "donor2": B2["donor2"],
                               "donor1_collection": man.set_index("dataset_id").loc[B2["donor1"][0], "collection_name"],
                               "donor2_collection": man.set_index("dataset_id").loc[B2["donor2"][0], "collection_name"],
                               "n_miss": int((S.lb <= B2["lb2"]).sum()), "misses": S[S.lb <= B2["lb2"]].gene.tolist()}
summ["sensitivity"] = sens
# sites: how many donors carry the positive cells of each site context
summ["site_donors_pos"] = {g: int(D[(D.role == "site") & (D.gene == g)].n_donors_pos.sum()) for g in POS}
summ["site_donors"] = {g: int(D[(D.role == "site") & (D.gene == g)].n_donors.sum()) for g in POS}

# ---------------------------------------------------------------- what flagging each site would cost
# If the flag threshold were set at a site's own level, how many eligible safe-negative contexts would be flagged too?
negctx = C[C.gene.isin(NEG) & C.eligible]
trade = []
for r in S.sort_values(["lb", "gene"], ascending=[False, True]).itertuples():
    trade.append({"gene": r.gene, "site_lb": r.lb, "n_neg_ctx_flagged": int((negctx.lb >= r.lb).sum()),
                  "n_neg_ctx": len(negctx), "n_neg_ctx_detected": int((negctx.nnz > 0).sum()),
                  "wt1_flagged": bool(wt1.lb >= r.lb)})
TR = pd.DataFrame(trade)
TR.to_csv(RES / "cxg_tradeoff.tsv", sep="\t", index=False, float_format="%.6g")
summ["tradeoff"] = {r.gene: int(r.n_neg_ctx_flagged) for r in TR.itertuples()}
summ["n_neg_ctx"] = int(len(negctx))

# ---------------------------------------------------------------- coverage of the missed sites
cov = {}
for r in S.itertuples():
    cov[r.gene] = {"n_site_ctx": int(r.n_site_ctx), "site_cells": int(r.site_cells), "n_datasets_best": int(r.n_datasets)}
summ["site_coverage"] = cov

# ---------------------------------------------------------------- DLL3 in adult brain OPCs (reference point only)
d = C[(C.gene == "DLL3") & (C.cell_type_ontology_term_id == "CL:0002453") & (C.tissue_general == "brain")]
if len(d):
    d = d.iloc[0]
    summ["dll3_opc_brain"] = {"nnz": int(d.nnz), "n": int(d.n_cells), "frac": float(d.frac), "lb": float(d.lb),
                              "n_datasets": int(d.n_datasets), "above_threshold": bool(d.lb > thr.lb)}

json.dump(summ, open(RES / "cxg_summary.json", "w"), indent=1, sort_keys=True)
pd.set_option("display.width", 250)
pd.set_option("display.max_colwidth", 70)
print(S.to_string(index=False))
print(N.to_string(index=False))
print(json.dumps(summ, indent=1, default=str))
