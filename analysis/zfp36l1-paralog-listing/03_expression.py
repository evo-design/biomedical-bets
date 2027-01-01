"""ZFP36L1 and ZFP36L2 RNA in human oocytes, granulosa cells, and early embryos, and in mouse oocytes and embryos.

Datasets (all public):
  GSE107746  single human oocytes and granulosa cells by follicle stage (log2(FPKM + 1), back-transformed to FPKM);
             cell type and stage from the series matrix; four matrix columns without a series-matrix title are labeled
             from their column names (3 MII oocytes of preovulatory follicles, 1 primary-follicle granulosa sample)
  GSE95477   human GV and MII oocytes, 10 samples each (RPKM)
  GSE36552   human oocytes, zygotes, and preimplantation embryos (per-sample RPKM; duplicate symbols summed)
  GSE44183   human and mouse oocytes and early embryos (FPKM matrices)
  HPA        Human Protein Atlas single-cell type table (nCPM) and ovary single-cell clusters (read counts)
Writes results/expr_gse107746_stage.tsv, results/expr_gse107746_cells.tsv, results/expr_gse95477.tsv,
results/expr_gse36552_stage.tsv, results/expr_gse44183.tsv, results/expr_hpa.tsv, results/expr_hpa_clusters.tsv,
and results/expression_summary.json.
"""
import glob
import gzip
import io
import json
import os
import re
import zipfile

import numpy as np
import pandas as pd

from common import DATA, RES

GENES = ["ZFP36L1", "ZFP36L2", "ZFP36", "ZP3", "GDF9", "FIGLA", "GAPDH"]
STAGES = ["primordial", "primary", "secondary", "antral", "preovulatory"]
out = {}


def smrows(path, keys):
    d = {}
    for line in gzip.open(path, "rt"):
        k = line.split("\t", 1)[0]
        if k in keys and k not in d:
            d[k] = [x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]]
    return d


# ---------- GSE107746
G = DATA / "geo" / "GSE107746"
sm = smrows(G / "GSE107746_series_matrix.txt.gz", {"!Sample_title", "!Sample_source_name_ch1"})
t2src = dict(zip(sm["!Sample_title"], sm["!Sample_source_name_ch1"]))
X = pd.read_csv(G / "GSE107746_Folliculogenesis_FPKM.log2.txt.gz", sep="\t", index_col=0)
lab = []
for c in X.columns:
    s = t2src.get(c)
    if s is None:
        if re.match(r"Preovulatory_follicle_MII_\d+O$", c):
            s = "Oocyte from preovulatory follicle"
        elif re.match(r"Primary_follicle_.*G$", c):
            s = "Granulosa cells from primary follicle"
        else:
            raise ValueError(f"GSE107746 column without a label: {c}")
    s0 = s.lower()
    ct = "oocyte" if s0.startswith("oocyte") else ("granulosa" if "granulosa" in s0 else "other")
    st = next((k for k in STAGES if k in s0), None)
    lab.append({"col": c, "celltype": ct, "stage": st})
lab = pd.DataFrame(lab)
assert set(lab.celltype) <= {"oocyte", "granulosa"} and lab.stage.notna().all()
F = 2 ** X - 1
rows, cells = [], []
for g in GENES:
    for (ct, st), m in lab.groupby(["celltype", "stage"]):
        v = F.loc[g, list(m.col)]
        rows.append({"gene": g, "celltype": ct, "stage": st, "n": len(v), "mean_fpkm": v.mean(), "median_fpkm": v.median(),
                     "n_ge5": int((v >= 5).sum()), "max_fpkm": v.max()})
    for ct in ("oocyte", "granulosa"):
        v = F.loc[g, list(lab[lab.celltype == ct].col)]
        rows.append({"gene": g, "celltype": ct, "stage": "all", "n": len(v), "mean_fpkm": v.mean(), "median_fpkm": v.median(),
                     "n_ge5": int((v >= 5).sum()), "max_fpkm": v.max()})
for r in lab.itertuples():
    cells.append({"celltype": r.celltype, "stage": r.stage, "ZFP36L1": F.loc["ZFP36L1", r.col], "ZFP36L2": F.loc["ZFP36L2", r.col]})
S107 = pd.DataFrame(rows)
S107["stage"] = pd.Categorical(S107.stage, STAGES + ["all"], ordered=True)
S107 = S107.sort_values(["gene", "celltype", "stage"])
S107.to_csv(RES / "expr_gse107746_stage.tsv", sep="\t", index=False, float_format="%.6g")
C107 = pd.DataFrame(cells)
C107["stage"] = pd.Categorical(C107.stage, STAGES, ordered=True)
C107 = C107.sort_values(["celltype", "stage", "ZFP36L1", "ZFP36L2"]).reset_index(drop=True)
C107.to_csv(RES / "expr_gse107746_cells.tsv", sep="\t", index=False, float_format="%.6g")
oo = S107[(S107.celltype == "oocyte")]
for g in ("ZFP36L1", "ZFP36L2"):
    q = oo[(oo.gene == g) & (oo.stage != "all")]
    out[f"gse107746_{g}_oocyte_stage_mean"] = {r.stage: r.mean_fpkm for r in q.itertuples()}
    out[f"gse107746_{g}_oocyte_stage_n"] = {r.stage: r.n for r in q.itertuples()}
    a = oo[(oo.gene == g) & (oo.stage == "all")].iloc[0]
    out[f"gse107746_{g}_oocytes_ge5"] = int(a.n_ge5)
    out[f"gse107746_{g}_oocyte_max"] = float(a.max_fpkm)
    gr = S107[(S107.gene == g) & (S107.celltype == "granulosa")]
    out[f"gse107746_{g}_granulosa_stage_mean"] = {r.stage: r.mean_fpkm for r in gr.itertuples() if r.stage != "all"}
    out[f"gse107746_{g}_granulosa_all"] = {k: float(gr[gr.stage == "all"].iloc[0][k]) for k in ("mean_fpkm", "max_fpkm", "n_ge5", "n")}
out["gse107746_n_oocytes"] = int((lab.celltype == "oocyte").sum())
out["gse107746_n_granulosa"] = int((lab.celltype == "granulosa").sum())
r1 = out["gse107746_ZFP36L1_oocyte_stage_mean"]
r2 = out["gse107746_ZFP36L2_oocyte_stage_mean"]
out["gse107746_ratio_l2_l1_by_stage"] = {s: r2[s] / r1[s] for s in STAGES}
print(S107[S107.gene.isin(["ZFP36L1", "ZFP36L2", "ZP3"])].round(3).to_string(index=False))

# ---------- GSE95477
d = pd.read_csv(DATA / "geo" / "GSE95477" / "GSE95477_Differentially_Expressed_Genes_and_RPKM_Values.csv.gz",
                dtype={"Feature ID": str}, low_memory=False).set_index("Feature ID")
sc = [c for c in d.columns if c.endswith(".rpkm") and " - " in c]
assert len(sc) == 20, sc
x = d[sc].apply(pd.to_numeric, errors="coerce")
dups = set(x.index[x.index.duplicated()])
assert not dups & set(GENES), dups & set(GENES)
out["gse95477_duplicate_feature_ids"] = len(dups)
med = x.median(axis=1)
r95 = []
for g in GENES:
    v = x.loc[g]
    r95.append({"gene": g, "median_rpkm": v.median(), "mean_rpkm": v.mean(), "min_rpkm": v.min(), "max_rpkm": v.max(),
                "median_GV": v[[c for c in sc if " GV " in c]].median(), "median_MII": v[[c for c in sc if " MII " in c]].median(),
                "pctile_all_features": (med < med.loc[g]).mean() * 100})
r95 = pd.DataFrame(r95)
r95.to_csv(RES / "expr_gse95477.tsv", sep="\t", index=False, float_format="%.6g")
per = pd.DataFrame({"sample": [c.replace(".rpkm", "") for c in sc], "ZFP36L1": x.loc["ZFP36L1"].values, "ZFP36L2": x.loc["ZFP36L2"].values})
per.sort_values("sample").to_csv(RES / "expr_gse95477_samples.tsv", sep="\t", index=False, float_format="%.6g")
l1v, l2v = x.loc["ZFP36L1"], x.loc["ZFP36L2"]
out["gse95477_n"] = len(sc)
out["gse95477_median_l1"] = float(l1v.median())
out["gse95477_median_l2"] = float(l2v.median())
out["gse95477_ratio"] = float(l2v.median() / l1v.median())
out["gse95477_l2_gt_l1"] = int((l2v > l1v).sum())
out["gse95477_zp3_median"] = float(x.loc["ZP3"].median())
out["gse95477_gdf9_median"] = float(x.loc["GDF9"].median())
out["gse95477_zp3_pctile"] = float(r95.set_index("gene").loc["ZP3", "pctile_all_features"])
out["gse95477_gdf9_pctile"] = float(r95.set_index("gene").loc["GDF9", "pctile_all_features"])
out["gse95477_zfp36_median"] = float(x.loc["ZFP36"].median())
print(r95.round(3).to_string(index=False))

# ---------- GSE36552
G = DATA / "geo" / "GSE36552"
sm = smrows(G / "GSE36552_series_matrix.txt.gz", {"!Sample_title", "!Sample_geo_accession"})
acc2t = dict(zip(sm["!Sample_geo_accession"], sm["!Sample_title"]))
order = [("oocyte", "oocyte"), ("zygote", "zygote"), ("2-cell", "2-cell"), ("4-cell", "4-cell"), ("8-cell", "8-cell"),
         ("morula", "morula"), ("late blastocyst", "blastocyst")]
vals = {}
for f in sorted(glob.glob(str(G / "samples" / "*.expression.txt.gz"))):
    acc = os.path.basename(f).split("_")[0]
    t = acc2t[acc].lower()
    st = next((s for k, s in order if k in t), None)
    if st is None:
        continue  # embryonic stem cells
    df = pd.read_csv(f, sep="\t", header=None, skiprows=1, names=["sym", "reads", "length", "coverage", "rpkm"])
    s = df.groupby("sym")["rpkm"].sum()
    vals[(st, acc)] = s.reindex(GENES).fillna(0.0)
assert len(vals) == 90, len(vals)
E = pd.DataFrame(vals)
r36 = []
for _, st in order:
    cs = [c for c in E.columns if c[0] == st]
    for g in GENES:
        r36.append({"gene": g, "stage": st, "n": len(cs), "mean_rpkm": E.loc[g, cs].mean(), "sem_rpkm": E.loc[g, cs].std(ddof=1) / np.sqrt(len(cs))})
r36 = pd.DataFrame(r36)
r36.to_csv(RES / "expr_gse36552_stage.tsv", sep="\t", index=False, float_format="%.6g")
for g in ("ZFP36L1", "ZFP36L2"):
    out[f"gse36552_{g}"] = {r.stage: r.mean_rpkm for r in r36[r36.gene == g].itertuples()}
out["gse36552_n"] = {r.stage: r.n for r in r36[r36.gene == "ZFP36L1"].itertuples()}
print(r36[r36.gene.isin(["ZFP36L1", "ZFP36L2"])].round(3).to_string(index=False))

# ---------- GSE44183 (human and mouse)
r44 = []
for sp, genes in (("human", ["ZFP36L1", "ZFP36L2"]), ("mouse", ["Zfp36l1", "Zfp36l2"])):
    M = pd.read_csv(DATA / "geo" / "GSE44183" / f"GSE44183_{sp}_expression_mat.txt.gz", sep="\t", index_col=0)
    M = M[[c for c in M.columns if not c.lower().startswith("unnamed")]]
    labs = {c: re.sub(r"\s*\*$", "", re.sub(r"\s*#.*$", "", c)).strip().lower() for c in M.columns}
    if sp == "mouse":  # mouse columns are named like "m4cell 2" or "moocyte 1": drop the prefix and replicate
        labs = {c: re.sub(r"^m", "", re.sub(r"\s+(\d+|mixed)$", "", v)) for c, v in labs.items()}
    for g in genes:
        v = M.loc[g]
        if isinstance(v, pd.DataFrame):
            v = v.max(axis=0)
        for s in sorted(set(labs.values())):
            cs = [c for c in M.columns if labs[c] == s]
            r44.append({"species": sp, "gene": g, "stage": s, "n": len(cs), "mean_fpkm": v[cs].mean(), "max_fpkm": v[cs].max()})
r44 = pd.DataFrame(r44).sort_values(["species", "gene", "stage"])
r44.to_csv(RES / "expr_gse44183.tsv", sep="\t", index=False, float_format="%.6g")
mo = r44[r44.species == "mouse"]
early = mo[mo.stage.isin(["oocyte", "pronucleus"])]
out["gse44183_mouse_stages"] = sorted(mo.stage.unique())
out["gse44183_mouse_early_max"] = {g: float(early[early.gene == g].max_fpkm.max()) for g in ("Zfp36l1", "Zfp36l2")}
out["gse44183_human"] = {f"{r.gene}|{r.stage}": r.mean_fpkm for r in r44[r44.species == "human"].itertuples()}
print(r44.round(3).to_string(index=False))

# ---------- Human Protein Atlas single-cell type (nCPM) and ovary clusters (reads)
with zipfile.ZipFile(DATA / "hpa" / "rna_single_cell_type.tsv.zip") as z:
    h = pd.read_csv(z.open(z.namelist()[0]), sep="\t")
ov = ["oocytes", "granulosa cells", "ovarian stromal cells", "theca cells"]
hs = h[h["Gene name"].isin(GENES) & h["Cell type"].isin(ov)].pivot_table(index="Gene name", columns="Cell type", values="nCPM")
hs = hs.reindex(columns=[c for c in ov if c in hs.columns])
hs.to_csv(RES / "expr_hpa.tsv", sep="\t", float_format="%.6g")
oo_all = h[h["Cell type"] == "oocytes"].set_index("Gene name")["nCPM"]
out["hpa_oocyte"] = {g: float(hs.loc[g, "oocytes"]) for g in GENES}
out["hpa_granulosa"] = {g: float(hs.loc[g, "granulosa cells"]) for g in GENES}
out["hpa_stromal"] = {g: float(hs.loc[g, "ovarian stromal cells"]) for g in GENES}
out["hpa_ratio_oocyte_l2_l1"] = out["hpa_oocyte"]["ZFP36L2"] / out["hpa_oocyte"]["ZFP36L1"]
out["hpa_l1_oocyte_pctile"] = float((oo_all < oo_all["ZFP36L1"]).mean() * 100)
zp3 = h[h["Gene name"] == "ZP3"].set_index("Cell type")["nCPM"]
out["hpa_zp3_oocyte_is_max"] = bool(zp3.idxmax() == "oocytes")
print(hs.round(1).to_string())
crow = []
with zipfile.ZipFile(DATA / "hpa" / "rna_single_cell_cluster.tsv.zip") as z:
    with z.open(z.namelist()[0]) as fh:
        for line in io.TextIOWrapper(fh, encoding="utf-8"):
            p = line.rstrip("\n").split("\t")
            if p[2] == "ovary" and p[1] in GENES and p[4] == "oocytes":
                crow.append({"gene": p[1], "cluster": p[3], "cell_type": p[4], "reads": int(p[5]), "nCPM": float(p[6])})
cr = pd.DataFrame(crow).sort_values(["cluster", "gene"])
cr.to_csv(RES / "expr_hpa_clusters.tsv", sep="\t", index=False)
print(cr.to_string(index=False))
out["hpa_oocyte_clusters"] = {f"{r.cluster}|{r.gene}": {"reads": r.reads, "nCPM": r.nCPM} for r in cr.itertuples()}
json.dump(out, open(RES / "expression_summary.json", "w"), indent=1, sort_keys=True, default=float)
print("03_expression.py done")
