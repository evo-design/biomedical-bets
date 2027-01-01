"""Step 6. IL18BP and GBP1 in adult human beta cells from organ donors (no culture stimulus).

HPAP islets (Fasolino et al. 2022; CELLxGENE): donors without diabetes, with islet autoantibodies, or with type 1
diabetes. T2D48 islet beta cells (Bandesh et al. 2026; CELLxGENE): donors without diabetes, with prediabetes, or with
type 2 diabetes. Raw counts from .raw, read per donor.

(a) Author labels only (HPAP; beta_major and beta_minor): pooled CPM per disease state and per donor, with INS and GCG
    CPM per donor, to show how much of the type 1 diabetes value comes from each donor.
(b) Gated beta cells (author label where available, plus the gate in common.py), per donor with >= 20 gated cells:
    IL18BP and GBP1 CPM and positive fraction; group medians and maximum over donors without type 1 diabetes.

Outputs: results/hpap_labelled_beta.tsv (per donor and pooled), results/adult_rest_by_donor.tsv,
         results/adult_rest_summary.tsv
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import anndata as ad
import numpy as np
import pandas as pd

from common import DL, QC_MAIN, RES, Cells, log

MIN_CELLS = 20
GENES = ["IL18BP", "GBP1", "INS", "GCG"]
SETS = [
    ("HPAP", DL / "cxg" / "fasolino2022_islets.h5ad", "cell_label", ["beta_major", "beta_minor"], "disease_state",
     {"Control": "HPAP no diabetes", "AAB": "HPAP autoantibody+", "T1D": "HPAP type 1 diabetes"}),
    ("T2D48", DL / "cxg" / "t2d48_beta_cells.h5ad", None, None, "disease",
     {"normal": "T2D48 no diabetes", "prediabetes syndrome": "T2D48 prediabetes",
      "type 2 diabetes mellitus": "T2D48 type 2 diabetes"}),
]

lab_rows, rows = [], []
for name, path, label_col, labels, state_col, state_map in SETS:
    a = ad.read_h5ad(path, backed="r")
    if a.raw is None:
        raise SystemExit(f"{path}: no raw counts")
    X = a.raw.X
    sample = X[np.arange(2000)].data
    if sample.size == 0 or not np.allclose(sample, np.round(sample)):
        raise SystemExit(f"{path}: .raw.X is not integer counts")
    syms = a.raw.var["feature_name"].astype(str).to_numpy()
    gidx = {g: np.where(syms == g)[0] for g in GENES}
    obs = a.obs.reset_index(drop=True)
    keep = np.ones(len(obs), bool) if label_col is None else obs[label_col].isin(labels).to_numpy()
    for donor in sorted(obs.donor_id.astype(str).unique()):
        dmask = (obs.donor_id.astype(str) == donor).to_numpy()
        sel = np.where(keep & dmask)[0]
        state = state_map[str(obs.loc[dmask, state_col].iloc[0])]
        if len(sel) == 0:
            continue
        sub = X[sel]
        if name == "HPAP":  # (a) author labels, no gate
            tot = float(sub.sum())
            r = dict(donor=donor, group=state, n_cells=len(sel), umis=tot)
            for g in GENES:
                v = float(sub[:, gidx[g]].sum())
                r[f"{g}_umi"] = v
                r[f"{g}_cpm"] = v / tot * 1e6
            lab_rows.append(r)
        c = Cells(sub.T, syms, QC_MAIN)
        beta = c.beta()
        r = dict(dataset=name, donor=donor, group=state, n_labelled=len(sel))
        r.update(c.summary(beta, GENES))
        rows.append(r)
        log(f"{name} {donor} {state}: labelled {len(sel)} gated {r['n_cells']} IL18BP {r['IL18BP_cpm']:.3f} "
            f"GBP1 {r['GBP1_cpm']:.3f}")
    a.file.close()
    del a, X

L = pd.DataFrame(lab_rows)
pooled = L.groupby("group")[["n_cells", "umis"] + [f"{g}_umi" for g in GENES]].sum().reset_index()
for g in GENES:
    pooled[f"{g}_cpm"] = pooled[f"{g}_umi"] / pooled.umis * 1e6
pooled["donor"] = "pooled"
for grp in pooled.group:
    tot = L.loc[L.group == grp, "IL18BP_umi"].sum()
    L.loc[L.group == grp, "IL18BP_share_of_group"] = L.loc[L.group == grp, "IL18BP_umi"] / tot if tot > 0 else np.nan
L = pd.concat([L.sort_values(["group", "donor"]), pooled], ignore_index=True)
L.to_csv(RES / "hpap_labelled_beta.tsv", sep="\t", index=False, float_format="%.6g")

D = pd.DataFrame(rows)
D["evaluable"] = D.n_cells >= MIN_CELLS
D.sort_values(["dataset", "group", "donor"]).to_csv(RES / "adult_rest_by_donor.tsv", sep="\t", index=False,
                                                    float_format="%.6g")
E = D[D.evaluable]
S = []
for g in ["IL18BP", "GBP1"]:
    for grp, x in E.groupby("group"):
        S.append(dict(gene=g, group=grp, n_donors=len(x), median_cpm=x[f"{g}_cpm"].median(), max_cpm=x[f"{g}_cpm"].max(),
                      median_pos=x[f"{g}_pos"].median()))
    nt = E[E.group != "HPAP type 1 diabetes"]
    S.append(dict(gene=g, group="all without type 1 diabetes", n_donors=len(nt), median_cpm=nt[f"{g}_cpm"].median(),
                  max_cpm=nt[f"{g}_cpm"].max(), median_pos=nt[f"{g}_pos"].median(),
                  n_cells=int(nt.n_cells.sum()), max_group_median=max(
                      x[f"{g}_cpm"].median() for _, x in nt.groupby("group")),
                  n_donors_above_1cpm=int((nt[f"{g}_cpm"] > 1).sum())))
S = pd.DataFrame(S)
S.to_csv(RES / "adult_rest_summary.tsv", sep="\t", index=False, float_format="%.6g")
with pd.option_context("display.width", 250, "display.max_rows", 200):
    log(L.round(3).to_string())
    log(S.round(3).to_string())
log("DONE")
