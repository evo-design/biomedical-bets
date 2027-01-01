"""Statistics on the Emont et al. pseudobulks: the bet's gene by cell type, paired donor comparisons, cell subtypes,
and the rank of the gene among one-to-one human-mouse orthologs for the species reversal, with the background rate.

    python3 analysis/cb1-fat-pericytes/04_emont_stats.py

Reads WORK/emont_* (01_emont.py) and the MGI orthology report. Writes small tables to RES/. Light (about 2 GB).
"""
import numpy as np
import pandas as pd

from common import CONTRASTS, DL, GENE, MIN_NUCLEI, OFFSET, WORK, wtsv

DEPOTS = {"Hs": ["SAT", "VAT"], "Mm": ["ING", "PG"]}
CELLS = ["adipocyte", "ASPC", "endothelial", "pericyte", "SMC", "LEC", "macrophage", "monocyte", "dendritic_cell",
         "t_cell", "nk_cell", "b_cell", "mast_cell", "mesothelium"]


def sym_of(sp, g):
    return g if sp == "Hs" else g[0] + g[1:].lower()


D = {}
for sp in ["Hs", "Mm"]:
    u = pd.read_csv(WORK / f"emont_{sp}_units.tsv", sep="\t")
    z = np.load(WORK / f"emont_{sp}_counts.npz", allow_pickle=True)
    cpm = z["counts"].astype(np.float64) / u["lib"].to_numpy()[:, None] * 1e6
    D[sp] = dict(u=u, counts=z["counts"].astype(np.float64), cpm=cpm, sym=z["gene_sym"].astype(str),
                 nuc=pd.read_parquet(WORK / f"emont_{sp}_nuclei.parquet"))

# 1. the gene in every unit
rows = []
for sp in ["Hs", "Mm"]:
    d = D[sp]
    gi = int(np.where(d["sym"] == sym_of(sp, GENE))[0][0])
    t = d["u"][["donor_id", "fat__type", "cell_type__custom", "n_nuclei", "lib", "diet__type", "sex__ontology_label"]].copy()
    t.insert(0, "species", sp)
    t["reads"] = d["counts"][:, gi]
    t["cpm"] = d["cpm"][:, gi]
    rows.append(t)
U = pd.concat(rows, ignore_index=True).sort_values(["species", "fat__type", "cell_type__custom", "donor_id"])
U = U.rename(columns={"fat__type": "depot", "cell_type__custom": "cell", "donor_id": "donor", "diet__type": "diet",
                      "sex__ontology_label": "sex"})
wtsv(U, "emont_units.tsv")

# 2. paired donor comparisons (adipocyte against each other cell type, units with enough nuclei)
P = []
for minimum in [MIN_NUCLEI, 10]:
    for sp in ["Hs", "Mm"]:
        for depot in DEPOTS[sp]:
            x = U[(U.species == sp) & (U.depot == depot) & (U.n_nuclei >= minimum)]
            pv = x.pivot_table(index="donor", columns="cell", values="cpm")
            for cell in CELLS:
                if cell == "adipocyte" or cell not in pv or "adipocyte" not in pv:
                    continue
                q = pv[["adipocyte", cell]].dropna()
                if len(q) == 0:
                    continue
                P.append(dict(min_nuclei=minimum, species=sp, depot=depot, cell=cell, n_pairs=len(q),
                              adipocyte_median=q.adipocyte.median(), cell_median=q[cell].median(),
                              cell_gt_adipocyte=int((q[cell] > q.adipocyte).sum()),
                              adipocyte_gt_cell=int((q.adipocyte > q[cell]).sum()), ties=int((q[cell] == q.adipocyte).sum())))
wtsv(pd.DataFrame(P), "emont_pairs.tsv")

# 3. pooled level and detection by cell type and by the authors' subtypes (all nuclei of a depot)
S = []
for sp in ["Hs", "Mm"]:
    nuc = D[sp]["nuc"]
    g = sym_of(sp, GENE)
    for level in ["cell_type__custom", "cell_subtype__custom"]:
        for (depot, lab), x in nuc.groupby(["fat__type", level]):
            S.append(dict(species=sp, level="type" if level == "cell_type__custom" else "subtype", depot=depot, label=lab,
                          cell_type=x.cell_type__custom.iloc[0] if level == "cell_subtype__custom" else lab,
                          n_nuclei=len(x), reads=int(x[g].sum()), pooled_cpm=1e6 * x[g].sum() / x.total.sum(),
                          detection=float((x[g] > 0).mean())))
wtsv(pd.DataFrame(S).sort_values(["species", "level", "depot", "label"]), "emont_pooled.tsv")

# 3b. vascular groups from the authors' subtypes, both depots pooled and per depot. The authors describe their blood
# endothelial clusters as arteriolar (hEndoA/mEndoA), stalk (hEndoS/mEndoS), and venular (hEndoV/mEndoV); the group
# names keep those labels, and the marker table below shows which vessel segment each resembles.
def vgroup(row):
    st, ct = row.cell_subtype__custom, row.cell_type__custom
    if ct == "endothelial":
        return {"A": "arteriolar endothelium", "V": "venular endothelium", "S": "stalk endothelium"}.get(st[5:6], "other")
    return {"adipocyte": "adipocyte", "pericyte": "pericyte", "SMC": "smooth muscle", "ASPC": "ASPC",
            "macrophage": "macrophage"}.get(ct, "other")


V = []
for sp in ["Hs", "Mm"]:
    nuc = D[sp]["nuc"]
    g = sym_of(sp, GENE)
    grp = nuc[["cell_subtype__custom", "cell_type__custom"]].drop_duplicates()
    grp["group"] = grp.apply(vgroup, axis=1)
    nuc = nuc.merge(grp, on=["cell_subtype__custom", "cell_type__custom"], how="left")
    for depot in ["all"] + DEPOTS[sp]:
        x0 = nuc if depot == "all" else nuc[nuc.fat__type == depot]
        for lab, x in x0.groupby("group"):
            if lab == "other":
                continue
            V.append(dict(species=sp, depot=depot, group=lab, subtypes=",".join(sorted(x.cell_subtype__custom.unique())),
                          n_nuclei=len(x), n_positive=int((x[g] > 0).sum()), detection=float((x[g] > 0).mean()),
                          reads=int(x[g].sum()), pooled_cpm=1e6 * x[g].sum() / x.total.sum()))
wtsv(pd.DataFrame(V).sort_values(["species", "depot", "group"]), "emont_groups.tsv")

# 3c. endothelial zonation markers by vascular group (both depots pooled): capillary (CA4, BTNL9), venular (ACKR1,
# SELP), and arterial (GJA5) markers, as pooled CPM and the share of nuclei with at least one read
MARKERS = {"Hs": ["CA4", "BTNL9", "ACKR1", "SELP", "GJA5", "VWF"], "Mm": ["Car4", "Btnl9", "Ackr1", "Selp", "Gja5", "Vwf"]}
ZM = []
for sp in ["Hs", "Mm"]:
    nuc = D[sp]["nuc"]
    grp = nuc[["cell_subtype__custom", "cell_type__custom"]].drop_duplicates()
    grp["group"] = grp.apply(vgroup, axis=1)
    nuc = nuc.merge(grp, on=["cell_subtype__custom", "cell_type__custom"], how="left")
    for lab, x in nuc.groupby("group"):
        if lab == "other":
            continue
        for hs, g in zip(MARKERS["Hs"], MARKERS[sp]):
            ZM.append(dict(species=sp, group=lab, marker=hs, symbol=g, n_nuclei=len(x), reads=int(x[g].sum()),
                           pooled_cpm=1e6 * x[g].sum() / x.total.sum(), detection=float((x[g] > 0).mean())))
wtsv(pd.DataFrame(ZM).sort_values(["species", "group", "marker"]), "emont_group_markers.tsv")

# 4. one-to-one orthologs (MGI) and the species-reversal score
hom = pd.read_csv(DL / "mgi" / "HOM_MouseHumanSequence.rpt", sep="\t", dtype=str)
hom = hom[hom["NCBI Taxon ID"].isin(["9606", "10090"])]
cnt = hom.groupby(["DB Class Key", "NCBI Taxon ID"]).size().unstack(fill_value=0)
one = cnt[(cnt["9606"] == 1) & (cnt["10090"] == 1)].index
h1 = hom[hom["DB Class Key"].isin(one)].pivot(index="DB Class Key", columns="NCBI Taxon ID", values="Symbol")
h1 = h1.rename(columns={"9606": "hs", "10090": "mm"}).reset_index(drop=True)
# a gene can sit in more than one homology class (for example human ABCA8 with mouse Abca8a and Abca8b); keep only
# pairs whose human and mouse symbols each occur once, so every gene counts once
n_cls = len(h1)
h1 = h1[~h1.hs.duplicated(keep=False) & ~h1.mm.duplicated(keep=False)].reset_index(drop=True)
print(f"one-to-one homology classes {n_cls}; dropped {n_cls - len(h1)} whose human or mouse gene is in another class")


def unique_index(sym):
    s = pd.Series(np.arange(len(sym)), index=sym)
    return s[~s.index.duplicated(keep=False)]


hx, mx = unique_index(D["Hs"]["sym"]), unique_index(D["Mm"]["sym"])
h1 = h1[h1.hs.isin(hx.index) & h1.mm.isin(mx.index)].sort_values("hs").reset_index(drop=True)
h1["hi"] = hx.loc[h1.hs].to_numpy()
h1["mi"] = mx.loc[h1.mm].to_numpy()
print("one-to-one orthologs in both feature tables:", len(h1))


def median_cpm(sp, depot, cell, idx):
    d = D[sp]
    k = ((d["u"].fat__type == depot) & (d["u"].cell_type__custom == cell) & (d["u"].n_nuclei >= MIN_NUCLEI)).to_numpy()
    return np.median(d["cpm"][k][:, idx], axis=0)


O = h1[["hs", "mm"]].copy()
R = []
for cell, sign in CONTRASTS:
    L = []
    for sp, depot in [("Hs", "SAT"), ("Hs", "VAT"), ("Mm", "ING"), ("Mm", "PG")]:
        idx = h1.hi.to_numpy() if sp == "Hs" else h1.mi.to_numpy()
        a, b = median_cpm(sp, depot, "adipocyte", idx), median_cpm(sp, depot, cell, idx)
        O[f"{cell}_{depot}_adip_cpm"] = a
        O[f"{cell}_{depot}_cell_cpm"] = b
        lr = np.log2((b + OFFSET) / (a + OFFSET))
        O[f"{cell}_{depot}_log2"] = lr
        L.append(sign * (1 if sp == "Hs" else -1) * lr)
    L = np.vstack(L)
    score = L.min(axis=0)
    rev = (-L).min(axis=0)                     # the opposite reversal, for the two-sided background
    O[f"{cell}_score"] = score
    gi = int(np.where(h1.hs.to_numpy() == GENE)[0][0])
    # background among genes expressed in both species (median >= 10 CPM in either cell type, SAT and ING)
    expr = ((np.maximum(O[f"{cell}_SAT_adip_cpm"], O[f"{cell}_SAT_cell_cpm"]) >= 10)
            & (np.maximum(O[f"{cell}_ING_adip_cpm"], O[f"{cell}_ING_cell_cpm"]) >= 10)).to_numpy()
    lh, lm = O[f"{cell}_SAT_log2"].to_numpy(), O[f"{cell}_ING_log2"].to_numpy()
    rev2 = expr & (np.sign(lh) != np.sign(lm)) & (np.abs(lh) >= 2) & (np.abs(lm) >= 2)
    R.append(dict(cell=cell, sign=sign, tested=len(score), rank=int(1 + np.sum(score > score[gi])), score=score[gi],
                  gene_log2_SAT=L[0, gi] * sign, gene_log2_VAT=L[1, gi] * sign, gene_log2_ING=-L[2, gi] * sign,
                  gene_log2_PG=-L[3, gi] * sign, n_consistent=int(np.sum(score > 0)), n_4fold_all_depots=int(np.sum(score >= 2)),
                  n_4fold_all_depots_either=int(np.sum(score >= 2) + np.sum(rev >= 2)),
                  n_expressed_sat_ing=int(expr.sum()), n_reversed_4fold_sat_ing=int(rev2.sum()),
                  gene_expressed=bool(expr[gi]), gene_reversed_4fold_sat_ing=bool(rev2[gi])))
    O[f"{cell}_expressed"] = expr
wtsv(pd.DataFrame(R), "emont_rank.tsv")
wtsv(O[[c for c in O.columns if not c.endswith("_cpm")]], "emont_orthologs.tsv")
print(pd.DataFrame(R).T.to_string())
