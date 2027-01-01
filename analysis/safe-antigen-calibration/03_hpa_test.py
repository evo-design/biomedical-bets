#!/usr/bin/env python3
"""Second collection: the same calibration in the Human Protein Atlas v26 single-cell data.

HPA re-processes public single-cell datasets with its own clustering and cell-type annotation. For each tissue, the
fraction of cells in a cluster with at least 1 read of a gene is computed from the per-cell read counts, with a Wilson
95% lower bound; clusters need at least 200 cells. Site clusters are matched by regular expressions on HPA's tissue
and cell-type labels; the threshold is the highest lower bound that any of the three safe negatives (MAGEA4, CTAG1B,
CTAG2) reaches in an eligible cluster (not testis, placenta or epididymis; not germ, sperm, oocyte, trophoblast,
thymic epithelial, Sertoli or Leydig cells). A secondary version uses HPA's cluster nCPM instead of the fraction.

Inputs: DATA/safe-antigen-calibration/hpa_extract/ (02_hpa_extract.sh). Outputs (results/): hpa_cluster_fractions.tsv,
hpa_sites.tsv, hpa_negatives.tsv, hpa_summary.json.
"""
import glob
import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths import DATA  # noqa: E402
from common import GENES, POS, NEG, wilson_lb  # noqa: E402

HERE = Path(__file__).resolve().parent
EX = DATA / "safe-antigen-calibration" / "hpa_extract"
RES = HERE / "results"
RES.mkdir(exist_ok=True)
MIN_CELLS = 200
e2g = {v: k for k, v in GENES.items()}

cl = pd.read_csv(EX / "cluster_rows.tsv", sep="\t")
cl.columns = ["ensg", "gene_name", "tissue", "cluster", "cell_type", "read_count", "ncpm"]
missing = set(GENES.values()) - set(cl.ensg)
if missing:
    raise SystemExit(f"genes missing from the HPA cluster file: {sorted(missing)}")
bad = cl.groupby("ensg").gene_name.unique()
for e, names in bad.items():
    if e2g[e] not in names:
        print(f"WARNING {e}: HPA gene name {list(names)} differs from {e2g[e]}", flush=True)
cl["gene"] = cl.ensg.map(e2g)

rows = []
for f in sorted(glob.glob(str(EX / "*.rows.tsv"))):
    tdir = os.path.basename(f)[: -len(".rows.tsv")]
    tissue = tdir.replace("_", " ")
    cd = pd.read_csv(EX / f"{tdir}.cell_data.tsv", sep="\t", usecols=["cell", "cluster"])
    with open(f) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        if header[0] != "ensg_id":
            raise SystemExit(f"{f}: unexpected header {header[:2]}")
        cells = header[1:]
        data = {}
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            data[e2g[parts[0]]] = np.asarray(parts[1:], dtype=np.float64)
    absent = [g for g in GENES if g not in data]
    if absent:
        print(f"WARNING {tissue}: genes absent from the read-count rows: {absent}", flush=True)
    clus = cd.set_index("cell")["cluster"].reindex(cells)
    if clus.isna().any():
        print(f"WARNING {tissue}: {int(clus.isna().sum())} cells without a cluster", flush=True)
    lab = clus.fillna(-1).astype(int).to_numpy()
    for c in np.unique(lab[lab >= 0]):
        m = lab == c
        for g in GENES:
            if g in data:
                rows.append({"tissue": tissue, "cluster": f"c-{c}", "n_cells": int(m.sum()), "gene": g,
                             "n_pos": int((data[g][m] > 0).sum())})
F = pd.DataFrame(rows)
if F.empty:
    raise SystemExit("no HPA cluster rows")
ann = cl[["tissue", "cluster", "cell_type"]].drop_duplicates()
F = F.merge(ann, on=["tissue", "cluster"], how="left")
if F.cell_type.isna().any():
    print("WARNING clusters without a cell-type label:",
          F[F.cell_type.isna()][["tissue", "cluster"]].drop_duplicates().values.tolist()[:20], flush=True)
F = F.merge(cl[["gene", "tissue", "cluster", "ncpm"]], on=["gene", "tissue", "cluster"], how="left")
F["frac"] = F.n_pos / F.n_cells
F["lb"] = wilson_lb(F.n_pos, F.n_cells)
F = F.sort_values(["gene", "tissue", "cluster"]).reset_index(drop=True)
F.to_csv(RES / "hpa_cluster_fractions.tsv", sep="\t", index=False, float_format="%.6g")

t = F.tissue.str.lower()
ct = F.cell_type.fillna("").str.lower()


def rx(s, p):
    return s.str.contains(p, regex=True)


SITE = {
    "CEACAM5": rx(t, r"colon|rectum") & rx(ct, r"enterocyte|colonocyte|goblet|epithelial|paneth|crypt|transit|tuft|"
                                                r"enteroendocrine|stem"),
    "CA9": (rx(t, r"liver") & rx(ct, r"cholangiocyte")) | (rx(t, r"gallbladder") & rx(ct, r"epithelial|cholangiocyte")),
    "ERBB2": rx(t, r"lung|bronchus") & rx(ct, r"alveolar|club|ciliated|basal|secretory|goblet|ionocyte|epithelial|"
                                            r"respiratory"),
    "MAGEA12": rx(t, r"brain") & rx(ct, r"neuron"),
    "TNFRSF17": rx(t, r"brain") & rx(ct, r"neuron"),
    "PSCA": rx(t, r"urinary bladder") & rx(ct, r"urothelial|epithelial|umbrella|basal|intermediate"),
    "MLANA": rx(ct, r"melanocyte"),
    "PMEL": rx(ct, r"melanocyte"),
    "CLDN18": rx(t, r"stomach") & rx(ct, r"gastric|mucus|foveolar|parietal|chief|neck|epithelial|enteroendocrine|pit"),
    "GPRC5D": rx(t, r"skin|tongue") & rx(ct, r"keratinocyte|basal|squamous|hair|follic"),
}
elig = ((F.n_cells >= MIN_CELLS) & ~rx(t, r"testis|placenta|epididymis")
        & ~rx(ct, r"sperm|germ|oocyte|trophoblast|thymic epithelial|sertoli|leydig"))

neg = []
for g in NEG + ["WT1"]:
    S = F[(F.gene == g) & elig].sort_values(["lb", "tissue", "cluster"], ascending=[False, True, True])
    b = S.iloc[0]
    bn = S.sort_values(["ncpm", "tissue", "cluster"], ascending=[False, True, True]).iloc[0]
    neg.append({"gene": g, "tissue": b.tissue, "cluster": b.cluster, "cell_type": b.cell_type, "n_pos": int(b.n_pos),
                "n_cells": int(b.n_cells), "frac": b.frac, "lb": b.lb, "max_ncpm": bn.ncpm,
                "max_ncpm_ctx": f"{bn.cell_type} | {bn.tissue}", "n_eligible": len(S)})
N = pd.DataFrame(neg)
thr = float(N[N.gene.isin(NEG)].lb.max())
thr_ncpm = float(N[N.gene.isin(NEG)].max_ncpm.max())
thr_ctx = N[N.gene.isin(NEG)].sort_values("lb", ascending=False).iloc[0]

pos = []
for g in POS:
    S_all = F[SITE[g] & (F.gene == g)].sort_values(["lb", "tissue", "cluster"], ascending=[False, True, True])
    S = S_all[S_all.n_cells >= MIN_CELLS]
    r = {"gene": g, "evaluable": not S.empty, "n_site_clusters": len(S)}
    if not S.empty:
        b = S.iloc[0]
        r.update({"tissue": b.tissue, "cluster": b.cluster, "cell_type": b.cell_type, "n_pos": int(b.n_pos),
                  "n_cells": int(b.n_cells), "frac": b.frac, "lb": b.lb, "site_max_ncpm": float(S.ncpm.max()),
                  "miss": bool(b.lb <= thr), "miss_ncpm": bool(S.ncpm.max() <= thr_ncpm)})
    if not S_all.empty:  # largest-score site cluster of any size (descriptive, for sites without a 200-cell cluster)
        b = S_all.iloc[0]
        r.update({"any_size_tissue": b.tissue, "any_size_cell_type": b.cell_type, "any_size_n_pos": int(b.n_pos),
                  "any_size_n_cells": int(b.n_cells), "any_size_frac": b.frac, "any_size_lb": b.lb})
    pos.append(r)
P = pd.DataFrame(pos)
ev = P[P.evaluable]
misses = ev[ev.miss.astype(bool)].gene.tolist()
misses_ncpm = ev[ev.miss_ncpm.astype(bool)].gene.tolist()
P.to_csv(RES / "hpa_sites.tsv", sep="\t", index=False, float_format="%.6g")
N.to_csv(RES / "hpa_negatives.tsv", sep="\t", index=False, float_format="%.6g")

# If the flag threshold were set at a site's own level, how many eligible safe-negative clusters would be flagged too?
negc = F[F.gene.isin(NEG) & elig]
TR = pd.DataFrame([{"gene": r.gene, "site_lb": r.lb, "n_neg_clusters_flagged": int((negc.lb >= r.lb).sum()),
                    "n_neg_clusters": len(negc)} for r in ev.sort_values(["lb", "gene"], ascending=[False, True]).itertuples()])
TR.to_csv(RES / "hpa_tradeoff.tsv", sep="\t", index=False, float_format="%.6g")

# DLL3 (reference point only): highest eligible brain cluster
D = F[(F.gene == "DLL3") & elig & rx(t, r"brain")].sort_values("lb", ascending=False)
dll3 = D.iloc[0][["tissue", "cluster", "cell_type", "n_pos", "n_cells", "frac", "lb"]].to_dict() if len(D) else {}

# source study of each HPA tissue (HPA's own dataset table)
src = pd.read_csv(DATA / "safe-antigen-calibration" / "hpa" / "rna_single_cell_datasets.tsv.zip", sep="\t")
src["tissue_l"] = src.Tissue.str.lower()
thr_src = src[src.tissue_l == str(thr_ctx.tissue).lower()]
out = {"threshold_lb": thr, "threshold_tissue_source": thr_src["Data source"].iloc[0] if len(thr_src) else "",
       "threshold_tissue_pubmed": int(thr_src.pubmed_id.iloc[0]) if len(thr_src) else None, "threshold_gene": thr_ctx.gene, "threshold_ctx": f"{thr_ctx.cell_type} | {thr_ctx.tissue}",
       "threshold_n_pos": int(thr_ctx.n_pos), "threshold_n_cells": int(thr_ctx.n_cells),
       "threshold_ncpm": thr_ncpm, "n_evaluable": int(len(ev)), "n_miss": len(misses), "misses": misses,
       "n_miss_ncpm": len(misses_ncpm), "misses_ncpm": misses_ncpm,
       "not_evaluable": P[~P.evaluable].gene.tolist(), "n_clusters": int(F[["tissue", "cluster"]].drop_duplicates().shape[0]),
       "n_tissues": int(F.tissue.nunique()), "n_cells_total": int(F.drop_duplicates(["tissue", "cluster"]).n_cells.sum()),
       "tradeoff": {r.gene: int(r.n_neg_clusters_flagged) for r in TR.itertuples()}, "n_neg_clusters": int(len(negc)),
       "dll3_brain_top": {k: (v.item() if hasattr(v, "item") else v) for k, v in dll3.items()}}
json.dump(out, open(RES / "hpa_summary.json", "w"), indent=1, sort_keys=True)
pd.set_option("display.width", 250)
print(N.to_string(index=False))
print(P.to_string(index=False))
print(json.dumps(out, indent=1))
