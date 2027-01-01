"""Collect every number shown on the page into numbers.json (rounded in code as displayed).

    python3 analysis/cb1-fat-pericytes/05_numbers.py
"""
import json

import numpy as np
import pandas as pd

from common import A, MIN_NUCLEI, RES

P = pd.read_csv(RES / "emont_pairs.tsv", sep="\t")
V = pd.read_csv(RES / "emont_groups.tsv", sep="\t")
R = pd.read_csv(RES / "emont_rank.tsv", sep="\t").set_index("cell")
U = pd.read_csv(RES / "emont_units.tsv", sep="\t")
M = pd.read_csv(RES / "miranda_pool_celltype.tsv", sep="\t")
MP = pd.read_csv(RES / "miranda_pools.tsv", sep="\t")
S = pd.read_csv(RES / "sarvari_sample_celltype.tsv", sep="\t")
N = {}


def r(x, k=3):
    return float(np.round(float(x), k))


def pct(x, k=1):
    return float(np.round(100 * float(x), k))


# ---- Emont et al.: paired donor units
for sp, depot in [("Hs", "SAT"), ("Hs", "VAT"), ("Mm", "ING"), ("Mm", "PG")]:
    for cell in ["endothelial", "pericyte", "SMC", "ASPC", "macrophage"]:
        q = P[(P.min_nuclei == MIN_NUCLEI) & (P.species == sp) & (P.depot == depot) & (P.cell == cell)]
        if len(q) == 0:
            continue
        q = q.iloc[0]
        key = f"emont_{depot}_{cell}"
        N[key] = dict(n_pairs=int(q.n_pairs), cell_higher=int(q.cell_gt_adipocyte), adipocyte_higher=int(q.adipocyte_gt_cell),
                      ties=int(q.ties), adipocyte_median_cpm=r(q.adipocyte_median, 2), cell_median_cpm=r(q.cell_median, 1),
                      adipocyte_median_cpm_3=r(q.adipocyte_median, 3))
q10 = P[(P.min_nuclei == 10) & (P.cell == "endothelial")]
N["emont_min10_endothelial"] = {d: dict(n_pairs=int(x.n_pairs), cell_higher=int(x.cell_gt_adipocyte),
                                        adipocyte_higher=int(x.adipocyte_gt_cell)) for d, x in q10.set_index("depot").iterrows()}
N["emont_donors"] = {sp: int(U[U.species == sp].donor.nunique()) for sp in ["Hs", "Mm"]}
EP = pd.read_csv(RES / "emont_pooled.tsv", sep="\t")
N["emont_nuclei"] = {sp: int(EP[(EP.species == sp) & (EP.level == "type")].n_nuclei.sum()) for sp in ["Hs", "Mm"]}

# ---- Emont et al.: nuclei with any CNR1 read, reads per nucleus, and pooled CPM by vascular group (depots pooled)
G, G_raw = {}, {}
for sp in ["Hs", "Mm"]:
    for _, x in V[(V.species == sp) & (V.depot == "all")].iterrows():
        G_raw[f"{sp}_{x.group.replace(' ', '_')}"] = dict(reads_per_nucleus=x.reads / x.n_nuclei, detection=x.detection)
        G[f"{sp}_{x.group.replace(' ', '_')}"] = dict(n_nuclei=int(x.n_nuclei), n_positive=int(x.n_positive),
                                                     detection_pct=pct(x.detection, 2), detection_pct1=pct(x.detection, 1),
                                                     reads=int(x.reads), reads_per_nucleus=r(x.reads / x.n_nuclei, 4),
                                                     pooled_cpm=r(x.pooled_cpm, 1))
N["emont_groups"] = G
for sp, a, b in [("Hs", "pericyte", "adipocyte"), ("Hs", "stalk_endothelium", "adipocyte"), ("Hs", "smooth_muscle", "adipocyte"),
                 ("Mm", "adipocyte", "pericyte"), ("Mm", "adipocyte", "stalk_endothelium")]:
    x, y = G_raw[f"{sp}_{a}"], G_raw[f"{sp}_{b}"]   # ratios of unrounded values, rounded once
    N.setdefault("per_nucleus_ratio", {})[f"{sp}_{a}_over_{b}"] = dict(
        reads=int(round(x["reads_per_nucleus"] / y["reads_per_nucleus"])),
        detection=int(round(x["detection"] / y["detection"])))

# ---- Emont et al.: endothelial zonation markers by vascular group (share of nuclei with a read, pooled CPM)
ZM = pd.read_csv(RES / "emont_group_markers.tsv", sep="\t")
N["emont_group_markers"] = {f"{x.species}_{x.group.replace(' ', '_')}_{x.marker}": dict(
    detection_pct1=pct(x.detection, 1), pooled_cpm=r(x.pooled_cpm, 1)) for _, x in ZM.iterrows()}

# ---- Emont et al.: rank among one-to-one orthologs and background
for cell in ["endothelial", "pericyte"]:
    x = R.loc[cell]
    N[f"rank_{cell}"] = dict(rank=int(x["rank"]), tested=int(x.tested), n_consistent=int(x.n_consistent),
                             consistent_pct=pct(x.n_consistent / x.tested, 1), n_4fold_all=int(x.n_4fold_all_depots),
                             n_4fold_all_either_direction=int(x.n_4fold_all_depots_either),
                             pct_4fold_all=pct(x.n_4fold_all_depots / x.tested, 2), n_expressed=int(x.n_expressed_sat_ing),
                             n_reversed_4fold=int(x.n_reversed_4fold_sat_ing),
                             pct_reversed_4fold=pct(x.n_reversed_4fold_sat_ing / x.n_expressed_sat_ing, 2),
                             fold_SAT=r(2 ** x.gene_log2_SAT, 1), fold_ING=r(2 ** -x.gene_log2_ING, 1))

# ---- Miranda et al.: pools
N["miranda_pools"] = int(len(MP))
N["miranda_nuclei"] = int(MP.n_nuclei.sum())
N["miranda_groups"] = MP.group.value_counts().sort_index().astype(int).to_dict()
for rule in ["primary", "strict"]:
    x = M[(M.rule == rule) & (M.n_nuclei >= MIN_NUCLEI)]
    for metric in ["cpm", "corrected_cpm"]:
        p = x.pivot(index="pool", columns="cell", values=metric)
        for cell in ["endothelial", "mural"]:
            q = p[["adipocyte", cell]].dropna()
            N[f"miranda_{rule}_{metric}_{cell}"] = dict(n_pools=len(q), cell_higher=int((q[cell] > q.adipocyte).sum()),
                                                       adipocyte_median=r(q.adipocyte.median(), 2),
                                                       cell_median=r(q[cell].median(), 1))
x = M[M.rule == "primary"].groupby("cell")[["n_nuclei", "reads", "n_positive"]].sum()
N["miranda_typed"] = {c: dict(n_nuclei=int(v.n_nuclei), reads=int(v.reads), n_positive=int(v.n_positive),
                              detection_pct=pct(v.n_positive / v.n_nuclei, 2), detection_pct1=pct(v.n_positive / v.n_nuclei, 1),
                              reads_per_nucleus=r(v.reads / v.n_nuclei, 4)) for c, v in x.iterrows()}
# ratios of unrounded per-nucleus values, rounded once
rpn, det = x.reads / x.n_nuclei, x.n_positive / x.n_nuclei
N["miranda_per_nucleus_ratio"] = {c: dict(reads=int(round(rpn[c] / rpn["adipocyte"])),
                                          detection=int(round(det[c] / det["adipocyte"])))
                                  for c in ["endothelial", "mural"]}
N["miranda_rho_median"] = {c: r(M[(M.rule == "primary") & (M.cell == c)].rho.median(), 2)
                           for c in ["adipocyte", "endothelial", "mural"]}
N["miranda_ambient_cpm_median"] = r(MP.ambient_cpm_gene.median(), 2)
N["miranda_unassigned_pct"] = None  # filled below from the typing table
ty = pd.read_csv(RES / "miranda_typing.tsv", sep="\t").set_index("label")
N["miranda_unassigned_pct"] = pct(ty.loc["unassigned", "n_nuclei"] / ty.n_nuclei.sum(), 0)

# ---- Sarvari et al.: mouse epididymal fat
x = S.groupby("cell")[["n_nuclei", "reads", "n_positive"]].sum()
N["sarvari_typed"] = {c: dict(n_nuclei=int(v.n_nuclei), reads=int(v.reads), n_positive=int(v.n_positive),
                              detection_pct=pct(v.n_positive / v.n_nuclei, 2)) for c, v in x.iterrows()}
p = S[S.n_nuclei >= 10].pivot(index="sample", columns="cell", values="cpm")[["adipocyte", "endothelial"]].dropna()
N["sarvari_endothelial_pairs"] = dict(n_samples=len(p), adipocyte_higher=int((p.adipocyte > p.endothelial).sum()),
                                      adipocyte_median=r(p.adipocyte.median(), 1), endothelial_median=r(p.endothelial.median(), 1))
N["sarvari_samples"] = int(S["sample"].nunique())
N["sarvari_nuclei"] = int(pd.read_csv(RES / "sarvari_typing.tsv", sep="\t").n_nuclei.sum())
st = pd.read_csv(RES / "sarvari_typing.tsv", sep="\t").set_index("label")
N["sarvari_unassigned_pct"] = pct(st.loc["unassigned", "n_nuclei"] / st.n_nuclei.sum(), 0)

json.dump(N, open(A / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(N, indent=1, sort_keys=True)[:6000])

# ---- by obesity group (human pools) and by diet (mice)
x = M[(M.rule == "primary") & (M.n_nuclei >= MIN_NUCLEI)]
N["miranda_by_group"] = {}
for grp, y in x.groupby("group"):
    p = y.pivot(index="pool", columns="cell", values="cpm")
    N["miranda_by_group"][grp] = {c: dict(n_pools=int(p[["adipocyte", c]].dropna().shape[0]),
                                          cell_higher=int((p[c] > p.adipocyte).sum()), median=r(p[c].median(), 1))
                                  for c in ["endothelial", "mural"]}
    N["miranda_by_group"][grp]["adipocyte_median"] = r(p.adipocyte.median(), 2)
u = U[(U.species == "Mm") & (U.n_nuclei >= MIN_NUCLEI)]
N["emont_mouse_by_diet"] = {}
for (depot, diet), y in u.groupby(["depot", "diet"]):
    p = y.pivot_table(index="donor", columns="cell", values="cpm")[["adipocyte", "endothelial"]].dropna()
    N["emont_mouse_by_diet"][f"{depot}_{diet}"] = dict(n=len(p), adipocyte_higher=int((p.adipocyte > p.endothelial).sum()),
                                                       adipocyte_median=r(p.adipocyte.median(), 1))
json.dump(N, open(A / "numbers.json", "w"), indent=1, sort_keys=True)
