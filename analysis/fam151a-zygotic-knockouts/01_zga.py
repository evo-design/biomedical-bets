"""Human zygotic genome activation genes at the 8-cell stage (the "ZGA8" set) and the rank of FAM151A among them.

    python3 -I analysis/fam151a-zygotic-knockouts/01_zga.py

Definition (protein-coding genes, current HGNC symbols):
  - mean RPKM >= 5 over 8-cell blastomeres in Yan et al. 2013 (GEO GSE36552);
  - log2((mean 8-cell + 1) / (max(mean oocyte, mean zygote) + 1)) >= 3, i.e. at least 8-fold induction over the
    maternal (oocyte and zygote) level;
  - RPKM >= 1 in at least half of the embryonic day 3 cells of Petropoulos et al. 2016 (E-MTAB-3929), an independent
    dataset, so that the induction is not a property of one study.
Symbols are mapped to the HGNC complete set (approved symbol, else a unique previous symbol, else a unique alias;
where several source symbols map to one HGNC symbol, the highest value is kept); genes are ranked by log2 induction
and by 8-cell level (rank 1 = highest).

Writes results/zga8.tsv (the set, ranked), results/stage_means.tsv.gz (all genes), results/fam151a_cells.tsv (FAM151A in
every GSE36552 cell and in E-MTAB-3929 cells by day), and results/zga.json.
"""
import gzip
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "fam151a-zygotic-knockouts"
DL = DATA / SLUG / "dl"
OUT = REPO / "analysis" / SLUG / "results"
OUT.mkdir(exist_ok=True)
STAGES = ["oocyte", "zygote", "2cell", "4cell", "8cell", "morula", "blastocyst"]
CONTROLS = ["ZSCAN4", "DUXA", "LEUTX", "TPRX1", "KLF17", "ZNF280A", "TRIM43", "PRAMEF1"]

# ---------------------------------------------------------------- HGNC mapping
H = pd.read_csv(DL / "hgnc/hgnc_complete_set_2026-12-01.txt", sep="\t", dtype=str, low_memory=False)
pc = H[H.locus_group == "protein-coding gene"]
approved, allsym = set(pc.symbol), set(H.symbol)


def build_map(col):
    m = {}
    for sym, vals in zip(pc.symbol, pc[col].fillna("")):
        for v in vals.strip('"').split("|"):
            v = v.strip()
            if v:
                m.setdefault(v, set()).add(sym)
    return {k: next(iter(v)) for k, v in m.items() if len(v) == 1}


prev, alias = build_map("prev_symbol"), build_map("alias_symbol")


def to_pc(s):
    if s in approved:
        return s
    if s in allsym:
        return None          # an approved symbol of a gene that is not protein-coding
    return prev.get(s) or alias.get(s)


# ---------------------------------------------------------------- GSE36552 stage means
titles = accs = None
for line in gzip.open(DL / "gse36552/GSE36552_series_matrix.txt.gz", "rt"):
    if line.startswith("!Sample_title"):
        titles = [t.strip('"') for t in line.rstrip("\n").split("\t")[1:]]
    if line.startswith("!Sample_geo_accession"):
        accs = [t.strip('"') for t in line.rstrip("\n").split("\t")[1:]]
if not titles or len(titles) != len(accs):
    raise SystemExit("ERROR: could not read sample titles from the GSE36552 series matrix")


def stage_of(t):
    t = t.lower()
    for k, s in [("oocyte", "oocyte"), ("zygote", "zygote"), ("2-cell", "2cell"), ("4-cell", "4cell"), ("8-cell", "8cell"),
                 ("morula", "morula"), ("late blastocyst", "blastocyst")]:
        if k in t:
            return s
    return None


acc2stage = {a: stage_of(t) for a, t in zip(accs, titles)}
cols = {}
files = sorted((DL / "gse36552/cells").glob("*.expression.txt.gz"))
if len(files) < 100:
    raise SystemExit(f"ERROR: only {len(files)} GSE36552 expression files")
for f in files:
    acc = f.name.split("_")[0]
    st = acc2stage.get(acc)
    if st is None:
        continue                      # embryonic stem cells, not embryo cells
    df = pd.read_csv(f, sep="\t", skiprows=1, header=None, names=["gene", "reads", "length", "coverage", "rpkm"])
    cols[(st, acc)] = df.groupby("gene")["rpkm"].max()
mat = pd.DataFrame(cols).fillna(0.0)
ncell = {st: sum(1 for c in mat.columns if c[0] == st) for st in STAGES}
means = pd.DataFrame({st: mat.loc[:, [c for c in mat.columns if c[0] == st]].mean(axis=1) for st in STAGES})
means.index.name = "symbol"
means.sort_index().to_csv(OUT / "stage_means.tsv.gz", sep="\t", float_format="%.6g", compression={"method": "gzip", "mtime": 0})
fam = mat.loc["FAM151A"]
cells = pd.DataFrame({"dataset": "GSE36552", "group": [c[0] for c in fam.index], "cell": [c[1] for c in fam.index],
                      "rpkm": fam.values})

sm = means.copy()
sm["pc"] = [to_pc(s) for s in sm.index]
sm = sm[sm.pc.notna()].groupby("pc").max()

# ---------------------------------------------------------------- E-MTAB-3929: fraction of E3 cells with RPKM >= 1
sdrf = pd.read_csv(DL / "emtab3929/E-MTAB-3929.sdrf.txt", sep="\t", dtype=str)
day_of = dict(zip(sdrf["Source Name"], sdrf["Characteristics[developmental stage]"]))
e3 = {s for s, d in day_of.items() if d == "embryonic day 3"}
with open(DL / "emtab3929/rpkm.txt") as fh:
    hdr = fh.readline().rstrip("\n").split("\t")
    frac, fam_e = {}, None
    idx = None
    for line in fh:
        t = line.rstrip("\n").split("\t")
        if idx is None:
            names = hdr[-(len(t) - 1):]            # the header may lack a name for the gene column
            idx = [i + 1 for i, c in enumerate(names) if c in e3]
            if not idx:
                raise SystemExit("ERROR: no embryonic day 3 cells matched between rpkm.txt and the sdrf")
        v = np.array([float(t[i]) for i in idx])
        frac[t[0]] = float((v >= 1).mean())
        if t[0] == "FAM151A":
            fam_e = pd.DataFrame({"cell": names, "rpkm": [float(x) for x in t[1:]]})
if fam_e is None:
    raise SystemExit("ERROR: FAM151A not in E-MTAB-3929 rpkm.txt")
fam_e["group"] = [day_of.get(c, "") for c in fam_e.cell]
fam_e = fam_e[fam_e.group.str.startswith("embryonic day")].copy()
fam_e["group"] = "E" + fam_e.group.str.replace("embryonic day ", "", regex=False)
fam_e["dataset"] = "E-MTAB-3929"
cells = pd.concat([cells, fam_e[["dataset", "group", "cell", "rpkm"]]], ignore_index=True)
cells.sort_values(["dataset", "group", "cell"]).to_csv(OUT / "fam151a_cells.tsv", sep="\t", index=False, float_format="%.6g")

fr = pd.DataFrame({"frac": pd.Series(frac)})
fr["pc"] = [to_pc(s) for s in fr.index]
fr = fr[fr.pc.notna()].groupby("pc").frac.max()
sm["e3_frac"] = fr.reindex(sm.index)
sm["log2fold"] = np.log2((sm["8cell"] + 1) / (np.maximum(sm["oocyte"], sm["zygote"]) + 1))
Z = sm[(sm["8cell"] >= 5) & (sm.log2fold >= 3) & (sm.e3_frac >= 0.5)].copy()
Z["rank_fold"] = Z.log2fold.rank(ascending=False, method="min").astype(int)
Z["rank_8cell"] = Z["8cell"].rank(ascending=False, method="min").astype(int)
Z.index.name = "symbol"
Z = Z.sort_values(["rank_fold", "rank_8cell"])
Z[STAGES + ["log2fold", "e3_frac", "rank_fold", "rank_8cell"]].to_csv(OUT / "zga8.tsv", sep="\t", float_format="%.6g")

f = Z.loc["FAM151A"]
res = {"n_cells": ncell, "n_cells_e3": len(idx), "n_genes_mapped": int(len(sm)), "zga8_size": int(len(Z)),
       "fam151a": {"oocyte": float(f.oocyte), "zygote": float(f.zygote), "cell8": float(f["8cell"]),
                   "morula": float(f.morula), "blastocyst": float(f.blastocyst), "cell2": float(f["2cell"]),
                   "cell4": float(f["4cell"]), "log2fold": float(f.log2fold), "fold": float(2 ** f.log2fold),
                   "e3_frac": float(f.e3_frac), "rank_fold": int(f.rank_fold), "rank_8cell": int(f.rank_8cell),
                   "top_pct_fold": 100 * int(f.rank_fold) / len(Z)},
       "controls": {g: ({"rank_fold": int(Z.loc[g, "rank_fold"]), "cell8": float(Z.loc[g, "8cell"])} if g in Z.index
                        else None) for g in CONTROLS},
       "fam151a_e_mtab_by_day": {g: {"n": int(len(x)), "frac_ge1": float((x.rpkm >= 1).mean()),
                                     "median": float(x.rpkm.median())} for g, x in fam_e.groupby("group")}}
res["fam151a"]["frac_8cell_ge5"] = float((cells[(cells.dataset == "GSE36552") & (cells.group == "8cell")].rpkm >= 5).mean())
res["fam151a"]["max_maternal"] = max(res["fam151a"]["oocyte"], res["fam151a"]["zygote"])
json.dump(res, open(OUT / "zga.json", "w"), indent=1, sort_keys=True)
print(json.dumps(res, indent=1))
