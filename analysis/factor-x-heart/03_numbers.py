"""Collect every number shown on the page into numbers.json (rounded as displayed)."""
import json

import numpy as np
import pandas as pd

from common import AN, RES


def r(x, nd):
    return float(round(float(x), nd))


def sig(x, n=2):
    """Round to n significant figures."""
    x = float(x)
    if x == 0:
        return 0.0
    return float(round(x, -int(np.floor(np.log10(abs(x)))) + n - 1))


N = {}

# --- Cardoso-Moreira adult heart
cm = pd.read_csv(RES / "cm_adult_heart_summary.tsv", sep="\t")
f10 = cm[cm.gene == "F10"].set_index("species")
N["cm_adult"] = {sp: {"n": int(f10.at[sp, "n"]), "rpkm": sig(f10.at[sp, "median_rpkm"], 3),
                      "rpkm_normalized": sig(f10.at[sp, "median_rpkm_normalized"], 3)} for sp in f10.index}
h, m, rt = (f10.at[s, "median_rpkm_normalized"] for s in ("human", "mouse", "rat"))
hr, mr, rr = (f10.at[s, "median_rpkm"] for s in ("human", "mouse", "rat"))
N["cm_fold"] = {"human_mouse_normalized": r(h / m, 0), "human_rat_normalized": r(h / rt, 0),
                "human_mouse_raw": r(hr / mr, 0), "human_rat_raw": r(hr / rr, 0)}
st = pd.read_csv(RES / "cm_heart_stages.tsv", sep="\t")
N["cm_stage"] = {}
for sp, d in st.groupby("species"):
    i = d.median_rpkm.idxmax()
    N["cm_stage"][sp] = {"max_rpkm": sig(d.at[i, "median_rpkm"], 3), "max_stage": d.at[i, "stage"],
                         "min_rpkm": sig(d.median_rpkm.min(), 2), "n_stages": int(len(d))}

# --- GTEx, Tabula Muris Senis, rat BodyMap
g = pd.read_csv(RES / "gtex_heart_samples.tsv", sep="\t")
gm = g.groupby("tissue").F10.agg(["median", "size"])
t = pd.read_csv(RES / "tms_samples.tsv", sep="\t")
th = t[t.organ == "Heart"]
rb = pd.read_csv(RES / "ratbodymap_heart.tsv", sep="\t")
ra = rb[rb.age_weeks >= 6]
lv, aa = gm.at["Heart - Left Ventricle", "median"], gm.at["Heart - Atrial Appendage", "median"]
N["bulk"] = {"gtex_lv_tpm": r(lv, 2), "gtex_lv_n": int(gm.at["Heart - Left Ventricle", "size"]),
             "gtex_aa_tpm": r(aa, 1), "gtex_aa_n": int(gm.at["Heart - Atrial Appendage", "size"]),
             "gtex_blood_tpm": r(gm.at["Whole Blood", "median"], 2), "gtex_liver_tpm": r(gm.at["Liver", "median"], 0),
             "tms_heart_tpm": r(th.F10.median(), 2), "tms_heart_n": int(len(th)),
             "tms_heart_max_tpm": r(th.F10.max(), 1),
             "rat_heart_tpm": r(ra.F10.median(), 3), "rat_heart_n": int(len(ra)),
             "rat_heart_2wk_tpm": r(rb[rb.age_weeks == 2].F10.median(), 2),
             "fold_lv_tms": r(lv / th.F10.median(), 1), "fold_aa_tms": r(aa / th.F10.median(), 0),
             "fold_lv_rat": r(lv / ra.F10.median(), 0), "fold_aa_rat": r(aa / ra.F10.median(), 0),
             "fold_aa_lv": r(aa / lv, 1)}
# sensitivity: mouse heart F10 TPM with every annotated feature in the denominator (01_bulk.py)
u = pd.read_csv(RES / "tms_tpm_universe_check.tsv", sep="\t")
N["bulk"]["tms_heart_tpm_all_features"] = r(u.F10_tpm_all_features.median(), 2)
N["bulk"]["tms_heart_tpm_all_features_ratio"] = r(u.F10_tpm_all_features.median() / u.F10_tpm_universe.median(), 2)

# --- Brawand and Merkin
b = pd.read_csv(RES / "brawand_heart.tsv", sep="\t").set_index("species")
N["brawand"] = {sp: {"median": float(b.at[sp, "fpkm_median"]), "min": float(b.at[sp, "fpkm_min"]),
                     "max": float(b.at[sp, "fpkm_max"])} for sp in b.index}
N["brawand"]["fold_human_mouse"] = r(b.at["human", "fpkm_median"] / b.at["mouse", "fpkm_median"], 0)
mk = pd.read_csv(RES / "merkin_heart.tsv", sep="\t")
pv = mk.pivot_table(index=["species", "individual"], columns="gene", values="fpkm")
med = pv.groupby(level="species").median()
ratio = (pv.F10 / pv.DCN).groupby(level="species").median()
N["merkin"] = {sp: {"F10": sig(med.at[sp, "F10"], 3), "n": int((pv.index.get_level_values(0) == sp).sum())}
               for sp in med.index}
N["merkin"]["fold_rhesus_mouse"] = r(med.at["rhesus", "F10"] / med.at["mouse", "F10"], 1)
N["merkin"]["log2_pc1_rhesus_mouse"] = r(np.log2((med.at["rhesus", "F10"] + 1) / (med.at["mouse", "F10"] + 1)), 2)
N["merkin"]["fold_per_dcn_rhesus_mouse"] = r(ratio["rhesus"] / ratio["mouse"], 0)

# --- GTEx correlations and liver bound
c = pd.read_csv(RES / "gtex_heart_correlations.tsv", sep="\t")
N["spearman"] = {("lv" if "Ventricle" in row.tissue else "aa") + "_" + row.marker: r(row.spearman, 2)
                 for row in c.itertuples()}
lb = pd.read_csv(RES / "gtex_liver_bound.tsv", sep="\t")
for row in lb.itertuples():
    k = "lv" if "Ventricle" in row.tissue else "aa"
    N[f"liver_bound_{k}"] = {"median_predicted_tpm": sig(row.median_predicted_F10, 1),
                             "max_predicted_tpm": sig(row.max_predicted_F10, 2),
                             "median_share_pct": sig(row.median_share_explained * 100, 1)}

# --- single cells
hc = pd.read_csv(RES / "human_heart_cells_by_prep.tsv", sep="\t")
ha = pd.read_csv(RES / "human_heart_cells.tsv", sep="\t")


def hv(prep, chamber, ct):
    d = hc[(hc.prep == prep) & (hc.chamber == chamber) & (hc.cell_type == ct)].iloc[0]
    return {"cp10k": r(d.F10_cp10k, 2), "pct": r(d.F10_frac * 100, 1), "n": int(d.n_cells)}


N["human_cells"] = {f"{p}_{ch.lower()}_{ct.replace(' ', '_')}": hv(p, ch, ct) for p in ("cells", "nuclei")
                    for ch in ("Atria", "Ventricles") for ct in ("fibroblast", "pericyte", "smooth muscle cell")}
for ch, ct in (("Atria", "regular atrial cardiac myocyte"), ("Ventricles", "regular ventricular cardiac myocyte")):
    d = ha[(ha.chamber == ch) & (ha.cell_type == ct)].iloc[0]
    N["human_cells"][f"all_{ch.lower()}_cardiomyocyte"] = {"cp10k": r(d.F10_cp10k, 2), "n": int(d.n_cells)}
endo = ha[ha.cell_type.str.contains("endothelial")]
imm = ha[ha.cell_type.str.contains("T cell|B cell|monocyte|macrophage|natural killer|dendritic|mast")]
N["human_cells"]["max_endothelial_cp10k"] = r(endo.F10_cp10k.max(), 2)
N["human_cells"]["max_immune_cp10k"] = r(imm.F10_cp10k.max(), 2)
N["human_cells"]["n_total"] = int(ha.n_cells.sum())
dn = pd.read_csv(RES / "human_heart_donors.tsv", sep="\t")
fib = dn[dn.group == "fibroblast"].pivot_table(index="donor_id", columns="chamber", values="F10_cp10k").dropna()
N["donors"] = {"n_fibroblast_pairs": int(len(fib)), "n_atria_higher": int((fib.Atria > fib.Ventricles).sum()),
               "median_fold_atria_ventricles": r((fib.Atria / fib.Ventricles).median(), 1)}
mc = pd.read_csv(RES / "mouse_heart_cells.tsv", sep="\t")


def mv(pl, ct):
    d = mc[(mc.platform == pl) & (mc.cell_type == ct)].iloc[0]
    return {"cp10k": float(round(d.F10_cp10k, 4)), "pct": r(d.F10_frac * 100, 1), "n": int(d.n_cells)}


N["mouse_cells"] = {"10x_fibroblast": mv("10x", "fibroblast of cardiac tissue"),
                    "ss2_fibroblast": mv("Smart-seq2", "fibroblast of cardiac tissue"),
                    "10x_smooth_muscle": mv("10x", "smooth muscle cell"),
                    "ss2_smooth_muscle": mv("Smart-seq2", "smooth muscle cell"),
                    "10x_leukocyte": mv("10x", "leukocyte"), "ss2_monocyte": mv("Smart-seq2", "monocyte"),
                    "ss2_t_cell": mv("Smart-seq2", "T cell"),
                    "n_10x": int(mc[mc.platform == "10x"].n_cells.sum()),
                    "n_ss2": int(mc[mc.platform == "Smart-seq2"].n_cells.sum())}
hf = N["human_cells"]["cells_atria_fibroblast"]["cp10k"]
N["fold_fibroblast_cells"] = {"atria_vs_ss2": r(hf / N["mouse_cells"]["ss2_fibroblast"]["cp10k"], 0),
                              "ventricles_vs_ss2": r(N["human_cells"]["cells_ventricles_fibroblast"]["cp10k"]
                                                     / N["mouse_cells"]["ss2_fibroblast"]["cp10k"], 0)}

# --- organ breadth
op = pd.read_csv(RES / "organ_pairs.tsv", sep="\t")
N["organs"] = {row.label: {"gtex_tpm": sig(row.gtex_F10, 3), "tms_tpm": sig(row.tms_F10, 2), "fold": sig(row.fold_F10, 2)}
               for row in op.itertuples()}
N["organs_n_fold_ge_4"] = int((op.fold_F10 >= 4).sum())
N["organs_n"] = int(len(op))

# --- cell classes (pooled means over cell types, weighted by cell number) for figure 2
HCLS = {"Fibroblasts": ["fibroblast"], "Smooth muscle": ["smooth muscle cell"], "Pericytes": ["pericyte"],
        "Cardiomyocytes": ["regular atrial cardiac myocyte", "regular ventricular cardiac myocyte"],
        "Adipocytes": ["epicardial adipocyte"], "Neural": ["neural cell"], "Mesothelial": ["mesothelial cell"],
        "Endothelial": list(endo.cell_type.unique()), "Immune": list(imm.cell_type.unique())}
MCLS = {"Fibroblasts": ["fibroblast of cardiac tissue"], "Smooth muscle": ["smooth muscle cell"],
        "Cardiomyocytes": ["cardiac muscle cell", "regular atrial cardiac myocyte", "regular ventricular cardiac myocyte"],
        "Endothelial": ["endothelial cell of coronary artery", "endocardial cell"],
        "Immune": ["leukocyte", "B cell", "T cell", "macrophage", "monocyte", "mast cell"],
        "Neural": ["cardiac neuron"], "Valve": ["cardiac valve cell"], "Erythrocytes": ["erythrocyte"]}
rows = []
for cls, cts in HCLS.items():
    for ch, d in ha[ha.cell_type.isin(cts)].groupby("chamber"):
        rows.append(dict(species="human", group=ch, cls=cls, n_cells=int(d.n_cells.sum()),
                         F10_cp10k=float((d.F10_cp10k * d.n_cells).sum() / d.n_cells.sum())))
for cls, cts in MCLS.items():
    for pl, d in mc[mc.cell_type.isin(cts)].groupby("platform"):
        rows.append(dict(species="mouse", group=pl, cls=cls, n_cells=int(d.n_cells.sum()),
                         F10_cp10k=float((d.F10_cp10k * d.n_cells).sum() / d.n_cells.sum())))
CL = pd.DataFrame(rows)
CL.to_csv(RES / "cell_classes.tsv", sep="\t", index=False)
N["cell_classes"] = {f"{r_.species}_{r_.group}_{r_.cls}".replace(" ", "_"): {"cp10k": float(round(r_.F10_cp10k, 4)),
                                                                           "n": int(r_.n_cells)} for r_ in CL.itertuples()}

json.dump(N, open(AN / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(N, indent=1, sort_keys=True))
