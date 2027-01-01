"""Step 3: rank surface genes by adipocyte selectivity in the HPA single-cell clusters and in Emont 2022 white fat.

Margin S (log2): HPA, S = log2((T + 10) / (M + 10)) with T the mean nCPM over the six clusters whose cell type is
"adipocytes" and M the highest nCPM in any other cluster of any tissue. Emont, S = log2((T + 0.1) / (M + 0.1)) with T
the mean CP10K over adipocyte nuclei and M the highest mean among the other author cell types with at least 100 nuclei.
Ranks are among the surface genes present in each data set (1 = most selective).

Also: calibration AUROC of five adipocyte markers, positive controls (the same rule for hepatocytes, plasma cells and
B cells), sensitivity of the ACVR1C rank to the pseudocount, the comparator and the exclusion of clusters behind the
blood-brain and blood-retina barriers, depot and per-sample margins in Emont, and the standing of surface proteins
proposed earlier for adipocyte targeting.
"""
import numpy as np
import pandas as pd

from common import (CALIBRATORS, EMONT_MIN_NUCLEI, EMONT_PSEUDO, EMONT_TARGET, HPA_PSEUDO, HPA_TARGET, INT,
                    NEGATIVE, RES, write_tsv)

FOCUS = ["ACVR1C", "TRARG1"]
# Surface proteins proposed for adipocyte targeting in earlier work (gene symbol, protein name used in the papers).
TARGETING = [("SLC7A10", "ASC-1"), ("SLC36A2", "PAT2"), ("P2RX5", "P2RX5"), ("CD36", "CD36"), ("PHB1", "prohibitin"),
             ("APMAP", "APMAP"), ("CD44", "CD44")]
# Clusters behind the blood-brain or blood-retina barrier, left out in one sensitivity variant.
BARRIER_TISSUES = ("brain", "eye", "retina", "spinal cord")

surf = pd.read_csv(RES / "surface_genes.tsv", sep="\t")
SURF = set(surf.gene)
ECD = surf.set_index("gene").ecd_len


def auroc(score, is_pos):
    r = pd.Series(score).rank().to_numpy()
    npos = int(is_pos.sum()); nneg = len(is_pos) - npos
    return float((r[is_pos].sum() - npos * (npos + 1) / 2) / (npos * nneg))


def rank_table(T, M, label, pseudo, universe):
    t = pd.DataFrame({"T": T, "max_other": M, "max_label": label})
    t["S"] = np.log2((t["T"] + pseudo) / (t["max_other"] + pseudo))
    s = t[t.index.isin(universe)].sort_values(["S", "T"], ascending=[False, False]).copy()
    s["rank"] = np.arange(1, len(s) + 1)
    return t, s


# ------------------------------------------------------------------------------------------------ HPA
X = pd.read_parquet(INT / "hpa_ncpm.parquet")
R = pd.read_parquet(INT / "hpa_reads.parquet")
gn = pd.read_parquet(INT / "hpa_genes.parquet").set_index("gene_id").gene_name
cl = pd.read_csv(RES / "hpa_clusters.tsv", sep="\t").set_index("key").loc[X.columns]
print("HPA genes", X.shape[0], "clusters", X.shape[1], "tissues", cl.tissue.nunique())
print("HPA tissues:", sorted(cl.tissue.unique()))
is_t = cl.cell_type.str.lower().eq(HPA_TARGET).to_numpy()
print("HPA adipocyte clusters:", cl.index[is_t].tolist())
names = gn.reindex(X.index).to_numpy()
Xv = X.to_numpy(dtype=np.float64)


def hpa_margin(target, comp, pseudo=HPA_PSEUDO, second=False):
    """Per gene name: T = mean over target clusters, M = highest (or second-highest) comparator cluster."""
    with np.errstate(invalid="ignore"):
        T = np.nanmean(Xv[:, target], axis=1)       # a gene x cluster pair absent from the file is not measured
    C = np.where(np.isnan(Xv[:, comp]), -np.inf, Xv[:, comp])
    order = np.argsort(-C, axis=1, kind="stable")
    j = order[:, 1] if second else order[:, 0]
    M = C[np.arange(len(C)), j]
    T = np.where(np.isfinite(M), T, np.nan)
    lab = cl.index[np.where(comp)[0][j]].to_numpy() + " (" + cl.cell_type.to_numpy()[np.where(comp)[0][j]] + ")"
    df = pd.DataFrame({"name": names, "T": T, "M": M, "lab": lab})
    # a few gene names map to two Ensembl IDs: average T, keep the highest comparator
    df = df.dropna(subset=["T"])
    df = df.sort_values("M", ascending=False).groupby("name").agg(T=("T", "mean"), M=("M", "first"), lab=("lab", "first"))
    return rank_table(df["T"], df["M"], df["lab"], pseudo, SURF)


hpa_all, hpa = hpa_margin(is_t, ~is_t)
hpa = hpa.join(ECD.rename("ecd_len"))
write_tsv(hpa.reset_index(names="gene"), RES / "hpa_surface_ranking.tsv")
print("HPA surface genes ranked", len(hpa), "with S > 0:", int((hpa.S > 0).sum()))
print(hpa.head(15).to_string())
cal = hpa.index.isin(CALIBRATORS)
print("HPA calibrator AUROC", auroc(hpa.S.to_numpy(), cal), hpa.loc[CALIBRATORS + [NEGATIVE], ["S", "rank"]].to_string())

# ACVR1C in every cluster (for the figure)
g_ids = gn[gn == "ACVR1C"].index
assert len(g_ids) == 1
a = pd.DataFrame({"key": X.columns, "tissue": cl.tissue.to_numpy(), "cell_type": cl.cell_type.to_numpy(),
                  "ncpm": X.loc[g_ids[0]].to_numpy(), "reads": R.loc[g_ids[0]].to_numpy(), "adipocyte": is_t})
write_tsv(a.sort_values(["ncpm", "key"], ascending=[False, True]), RES / "hpa_acvr1c_clusters.tsv")

# sensitivity variants for the HPA rank
barrier = cl.tissue.str.lower().str.contains("|".join(BARRIER_TISSUES)).to_numpy()
print("clusters behind barriers:", int(barrier.sum()), sorted(cl.tissue[barrier].unique()))
rows = []
variants = [("main", dict()), ("pseudocount 1", dict(pseudo=1.0)), ("pseudocount 50", dict(pseudo=50.0)),
            ("second-highest comparator", dict(second=True))]
for name, kw in variants:
    _, s = hpa_margin(is_t, ~is_t, **kw)
    rows.append((name, s.loc["ACVR1C", "S"], int(s.loc["ACVR1C", "rank"]), s.loc["ACVR1C", "max_label"],
                 int(s.loc["TRARG1", "rank"]), len(s), int((s.S > 0).sum())))
_, s = hpa_margin(is_t, ~is_t & ~barrier)
rows.append(("without brain and eye clusters", s.loc["ACVR1C", "S"], int(s.loc["ACVR1C", "rank"]),
             s.loc["ACVR1C", "max_label"], int(s.loc["TRARG1", "rank"]), len(s), int((s.S > 0).sum())))
sens = pd.DataFrame(rows, columns=["variant", "S_ACVR1C", "rank_ACVR1C", "top_comparator", "rank_TRARG1", "n_surface",
                                   "n_S_pos"])
write_tsv(sens, RES / "hpa_sensitivity.tsv")
print(sens.to_string())

# positive controls: the same rule with another target cell type
CTRL = [("hepatocytes", r"^hepatocytes$", r"$^", "ASGR1"), ("plasma cells", r"^plasma cells$", r"^b-cells$", "TNFRSF17"),
        ("B cells", r"^b-cells$", r"^plasma cells$", "CD19"), ("B cells", r"^b-cells$", r"^plasma cells$", "MS4A1")]
rows = []
for tname, treg, xreg, g in CTRL:
    tt = cl.cell_type.str.lower().str.contains(treg, regex=True).to_numpy()
    xx = cl.cell_type.str.lower().str.contains(xreg, regex=True).to_numpy() & ~tt
    if tt.sum() == 0:
        raise SystemExit(f"no HPA clusters for control target {tname}")
    _, s = hpa_margin(tt, ~tt & ~xx)
    rows.append((tname, g, int(tt.sum()), s.loc[g, "T"], s.loc[g, "max_other"], s.loc[g, "max_label"], s.loc[g, "S"],
                 int(s.loc[g, "rank"]), len(s), ";".join(s.index[:3])))
ctrl = pd.DataFrame(rows, columns=["target", "gene", "n_target_clusters", "T", "max_other", "max_label", "S", "rank",
                                   "n_surface", "top3"])
write_tsv(ctrl, RES / "hpa_positive_controls.tsv")
print(ctrl.to_string())

# ------------------------------------------------------------------------------------------------ Emont
em = pd.read_parquet(INT / "emont_type_mean.parquet")
fr = pd.read_parquet(INT / "emont_type_frac.parquet")
eg = pd.read_parquet(INT / "emont_genes.parquet").set_index("gene_id")
ct = pd.read_csv(RES / "emont_cell_types.tsv", sep="\t").set_index("cell_type")
# current symbols: the HPA v26 name for the same Ensembl gene where one exists (e.g. TUSC5 -> TRARG1)
cur = pd.Series(gn.reindex(em.index).to_numpy(), index=em.index).fillna(eg.sym.reindex(em.index))
renamed = (cur != eg.sym.reindex(em.index)).sum()
print("Emont genes", len(em), "renamed to current symbols", int(renamed), "TRARG1 row:",
      cur[cur == "TRARG1"].index.tolist())
comps = [t for t in ct.index if t != EMONT_TARGET and ct.loc[t, "nuclei"] >= EMONT_MIN_NUCLEI]
print("Emont target nuclei", int(ct.loc[EMONT_TARGET, "nuclei"]), "comparators", comps)


def emont_rank(mean, comps_, frac=None):
    m = mean.groupby(cur.reindex(mean.index).to_numpy()).sum()   # duplicate symbols: counts of both IDs summed
    T = m[EMONT_TARGET]
    M = m[comps_].max(axis=1)
    lab = m[comps_].idxmax(axis=1)
    _, s = rank_table(T, M, lab, EMONT_PSEUDO, SURF)
    if frac is not None:
        f = frac.groupby(cur.reindex(frac.index).to_numpy()).max()
        s["frac_T"] = f[EMONT_TARGET].reindex(s.index)
    return m, s


em_sym, emont = emont_rank(em, comps, fr)
emont = emont.join(ECD.rename("ecd_len"))
write_tsv(emont.reset_index(names="gene"), RES / "emont_surface_ranking.tsv")
print("Emont surface genes ranked", len(emont))
print(emont.head(12).to_string())
cal = emont.index.isin(CALIBRATORS)
print("Emont calibrator AUROC", auroc(emont.S.to_numpy(), cal))
named = FOCUS + CALIBRATORS + [NEGATIVE]
write_tsv(em_sym.loc[named, sorted(em_sym.columns)].reset_index(names="gene"), RES / "emont_named_type_means.tsv")

# depots
dm = pd.read_parquet(INT / "emont_depot_type_mean.parquet")
rows = []
for dep in sorted({c.split("|")[0] for c in dm.columns}):
    sub = dm[[c for c in dm.columns if c.startswith(dep + "|")]]
    sub.columns = [c.split("|", 1)[1] for c in sub.columns]
    cd = [t for t in sub.columns if t != EMONT_TARGET and ct.loc[t, f"nuclei_{dep}"] >= EMONT_MIN_NUCLEI]
    _, s = emont_rank(sub, cd)
    for g in FOCUS:
        rows.append((dep, g, s.loc[g, "T"], s.loc[g, "max_other"], s.loc[g, "max_label"], s.loc[g, "S"],
                     int(s.loc[g, "rank"]), len(s), int(ct.loc[EMONT_TARGET, f"nuclei_{dep}"])))
dep = pd.DataFrame(rows, columns=["depot", "gene", "T", "max_other", "max_type", "S", "rank", "n_surface",
                                  "adipocyte_nuclei"])
write_tsv(dep, RES / "emont_depots.tsv")
print(dep.to_string())

# per sample: samples with >= 100 adipocyte nuclei; comparators = other types with >= 50 nuclei in that sample
z = np.load(INT / "emont_per_sample.npz", allow_pickle=False)
types = list(z["types"]); samples = list(z["samples"]); n = z["n"]
smp = pd.read_csv(RES / "emont_samples.tsv", sep="\t").set_index("biosample_id")
ti = types.index(EMONT_TARGET)
rows = []
for i, sname in enumerate(samples):
    if n[i, ti] < 100:
        continue
    cs = [types[j] for j in range(len(types)) if j != ti and n[i, j] >= 50]
    if not cs:
        continue
    sub = pd.DataFrame(z["mean"][:, i, :], index=pd.Index(z["gene_id"], name="gene_id"), columns=types)
    _, s = emont_rank(sub, cs)
    rows.append((sname, smp.loc[sname, "donor_id"], smp.loc[sname, "fat__type"], int(n[i, ti]), len(cs),
                 s.loc["ACVR1C", "T"], s.loc["ACVR1C", "max_other"], s.loc["ACVR1C", "max_label"],
                 s.loc["ACVR1C", "S"], int(s.loc["ACVR1C", "rank"]), int(s.loc["TRARG1", "rank"]), len(s)))
ps = pd.DataFrame(rows, columns=["sample", "donor", "depot", "adipocyte_nuclei", "n_comparators", "T", "max_other",
                                 "max_type", "S", "rank", "rank_TRARG1", "n_surface"])
write_tsv(ps, RES / "emont_per_sample.tsv")
print(ps.to_string())

# ------------------------------------------------------------------------------------------------ targeting proteins
rows = []
for g, prot in TARGETING + [(c, c) for c in CALIBRATORS if c not in dict(TARGETING)] + [("ACVR1C", "ALK7")]:
    h = hpa_all.loc[g] if g in hpa_all.index else None
    e = emont.loc[g] if g in emont.index else None
    rows.append((g, prot, g in SURF, h["S"] if h is not None else np.nan,
                 int(hpa.loc[g, "rank"]) if g in hpa.index else np.nan, h["max_label"] if h is not None else "",
                 e["S"] if e is not None else np.nan, int(e["rank"]) if e is not None else np.nan,
                 e["max_label"] if e is not None else ""))
tg = pd.DataFrame(rows, columns=["gene", "protein", "in_surface_list", "hpa_S", "hpa_rank", "hpa_top_comparator",
                                 "emont_S", "emont_rank", "emont_top_comparator"])
write_tsv(tg, RES / "targeting_markers.tsv")
print(tg.to_string())

# ------------------------------------------------------------------------------------------------ RNA breadth of the
# type I receptors, to read the proteomics panel (step 4): share of HPA clusters with at least 10 nCPM
rows = []
for g in ["ACVRL1", "ACVR1", "BMPR1A", "ACVR1B", "TGFBR1", "BMPR1B", "ACVR1C"]:
    v = X.loc[gn[gn == g].index[0]].dropna()
    rows.append((g, len(v), int((v >= 10).sum()), float((v >= 10).mean()), float(v.median())))
br = pd.DataFrame(rows, columns=["gene", "n_clusters", "n_ge10", "frac_ge10", "median_ncpm"])
write_tsv(br, RES / "hpa_type1_rna_breadth.tsv")
print(br.to_string())
