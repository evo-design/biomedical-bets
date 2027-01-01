"""Summaries and every number shown on the page, from results/ (writes numbers.json and results/summary_*.tsv)."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

A = Path(__file__).resolve().parent
R = A / "results"


def clean(x):
    if isinstance(x, dict):
        return {str(k): clean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [clean(v) for v in x]
    if isinstance(x, (bool, np.bool_)):
        return bool(x)
    if isinstance(x, np.integer):
        return int(x)
    if isinstance(x, (np.floating, float)):
        x = float(x)
        return int(x) if x.is_integer() and abs(x) < 1e15 else float(f"{x:.8g}")
    return x


def pooled(sub, genes):
    """Cells, donors, counts, detected cells, and pooled CPM of each gene in a per-cell table."""
    r = dict(cells=len(sub), total=int(sub.total.sum()))
    for g in genes:
        r[g] = int(sub[g].sum())
        r[g + "_det"] = int((sub[g] > 0).sum())
        r[g + "_cpm"] = 1e6 * sub[g].sum() / sub.total.sum()
        r[g + "_frac_det"] = r[g + "_det"] / len(sub)
    return r


out = {}
summary = []  # one row per beta-cell group for the figure

# ---------------------------------------------------------------- 48-donor atlas, beta cells
t = pd.read_csv(R / "cxg_t2d48_percell.tsv.gz", sep="\t")
lab = {"normal": "normal", "prediabetes syndrome": "prediabetes", "type 2 diabetes mellitus": "t2d"}
out["t2d48"] = {"cells": len(t), "donors": t.donor_id.nunique()}
for dz, key in lab.items():
    s = t[t.disease == dz]
    r = pooled(s, ["PRKCB", "PRKCA", "PRKCD", "PRKCE", "TXNIP"])
    r["donors"] = s.donor_id.nunique()
    per = s.groupby("donor_id")["PRKCB"].sum()
    r["donors_with_PRKCB"] = int((per > 0).sum())
    r["PRKCA_over_PRKCB"] = r["PRKCA"] / r["PRKCB"]
    out["t2d48"][key] = r
    summary.append(dict(species="human", dataset="48-donor atlas", group={"normal": "no diabetes", "prediabetes": "prediabetes",
                                                                          "t2d": "type 2 diabetes"}[key],
                        cells=r["cells"], donors=r["donors"], PRKCB=r["PRKCB"], PRKCB_det=r["PRKCB_det"],
                        PRKCA_det=r["PRKCA_det"], PRKCB_frac=r["PRKCB_frac_det"], PRKCA_frac=r["PRKCA_frac_det"]))
out["t2d48"]["all_PRKCB"] = int(t.PRKCB.sum())

# ---------------------------------------------------------------- HPAP
h = pd.read_csv(R / "cxg_hpap_percell.tsv.gz", sep="\t")
out["hpap"] = {"cells": len(h), "donors": h.donor_id.nunique()}
for st in ["Control", "AAB", "T1D"]:
    s = h[(h.disease_state == st) & (h.cell_type == "type B pancreatic cell")]
    r = pooled(s, ["PRKCB", "PRKCA", "TXNIP"])
    r["donors"] = s.donor_id.nunique()
    out["hpap"][f"beta_{st}"] = r
    summary.append(dict(species="human", dataset="HPAP", group={"Control": "no diabetes", "AAB": "autoantibodies",
                                                                "T1D": "type 1 diabetes"}[st],
                        cells=r["cells"], donors=r["donors"], PRKCB=r["PRKCB"], PRKCB_det=r["PRKCB_det"],
                        PRKCA_det=r["PRKCA_det"], PRKCB_frac=r["PRKCB_frac_det"], PRKCA_frac=r["PRKCA_frac_det"]))

# ---------------------------------------------------------------- Baron inDrop
b = pd.read_csv(R / "baron_bytype.tsv", sep="\t")
bs = b.groupby(["species", "cell_type"]).sum(numeric_only=True)
out["baron"] = {}
for sp in ["human", "mouse"]:
    for ct in bs.loc[sp].index:
        r = bs.loc[(sp, ct)]
        out["baron"].setdefault(sp, {})[ct] = dict(cells=r.cells, PRKCB=r.PRKCB, PRKCB_det=r.PRKCB_det, PRKCA=r.PRKCA,
                                                   PRKCA_det=r.PRKCA_det, PRKCB_cpm=1e6 * r.PRKCB / r.total,
                                                   PRKCA_cpm=1e6 * r.PRKCA / r.total, TXNIP_cpm=1e6 * r.TXNIP / r.total)
    out["baron"][sp]["samples"] = int(b[b.species == sp]["sample"].nunique())
for sp, name in [("human", "Baron (human)"), ("mouse", "Baron (mouse)")]:
    r = out["baron"][sp]["beta"]
    summary.append(dict(species=sp, dataset=name, group="", cells=r["cells"], donors=out["baron"][sp]["samples"],
                        PRKCB=r["PRKCB"], PRKCB_det=r["PRKCB_det"], PRKCA_det=r["PRKCA_det"],
                        PRKCB_frac=r["PRKCB_det"] / r["cells"], PRKCA_frac=r["PRKCA_det"] / r["cells"]))
out["baron"]["mouse"]["beta"]["PRKCB_frac_det"] = out["baron"]["mouse"]["beta"]["PRKCB_det"] / out["baron"]["mouse"]["beta"]["cells"]
out["baron"]["mouse_over_human_beta_cpm"] = out["baron"]["mouse"]["beta"]["PRKCB_cpm"] / out["baron"]["human"]["beta"]["PRKCB_cpm"]
hb = b[(b.species == "human")].groupby("cell_type").sum(numeric_only=True)
hb["PRKCB_cpm"] = 1e6 * hb.PRKCB / hb.total
hb[["cells", "PRKCB", "PRKCB_det", "PRKCB_cpm"]].reset_index().to_csv(R / "summary_baron_human_types.tsv", sep="\t", index=False)

# ---------------------------------------------------------------- mouse atlas
m = pd.read_csv(R / "cxg_mouse_atlas_percell.tsv.gz", sep="\t")
out["mouse_atlas"] = {"libraries": m["dataset__design__sample"].nunique()}
for ct in ["alpha", "beta", "delta"]:
    s = m[m.cell_type_reannotatedIntegrated == ct]
    out["mouse_atlas"][ct] = pooled(s, ["Prkcb", "Prkca", "Txnip"])
r = out["mouse_atlas"]["beta"]
summary.append(dict(species="mouse", dataset="Mouse islet atlas", group="", cells=r["cells"], donors=out["mouse_atlas"]["libraries"],
                    PRKCB=r["Prkcb"], PRKCB_det=r["Prkcb_det"], PRKCA_det=r["Prkca_det"], PRKCB_frac=r["Prkcb_frac_det"],
                    PRKCA_frac=r["Prkca_frac_det"]))

# ---------------------------------------------------------------- Tabula Muris Smart-seq2
tm = pd.read_csv(R / "tm_facs_pancreas.tsv", sep="\t").set_index("cell_type")
r = tm.loc["type B pancreatic cell"]
out["tabula_muris"] = dict(cells=r.cells, mice=r.mice, PRKCB_det=r.PRKCB_det, PRKCB_cpm=1e6 * r.PRKCB / r.total,
                           PRKCA_cpm=1e6 * r.PRKCA / r.total, PRKCA_det=r.PRKCA_det, PRKCB_frac_det=r.PRKCB_det / r.cells)
summary.append(dict(species="mouse", dataset="Tabula Muris", group="", cells=r.cells, donors=r.mice, PRKCB=r.PRKCB,
                    PRKCB_det=r.PRKCB_det, PRKCA_det=r.PRKCA_det, PRKCB_frac=r.PRKCB_det / r.cells,
                    PRKCA_frac=r.PRKCA_det / r.cells))

# ---------------------------------------------------------------- full-length human single cells
fl = pd.read_csv(R / "fulllength.tsv", sep="\t")
out["fulllength"] = {}
for row in fl.itertuples():
    if str(row.cell_type).lower() != "beta":
        continue
    dz = "t2d" if "2" in str(row.disease) else "nd"
    key = ("xin" if row.study.startswith("Xin") else "lawlor")
    out["fulllength"].setdefault(key, {})[dz] = dict(cells=row.cells, donors=row.donors, PRKCB_det=row.PRKCB_det,
                                                     PRKCB_level=row.PRKCB_level, PRKCA_det=row.PRKCA_det,
                                                     PRKCA_level=row.PRKCA_level)
    summary.append(dict(species="human", dataset=row.study, group="no diabetes" if dz == "nd" else "type 2 diabetes",
                        cells=row.cells, donors=row.donors, PRKCB=np.nan, PRKCB_det=row.PRKCB_det, PRKCA_det=row.PRKCA_det,
                        PRKCB_frac=row.PRKCB_det / row.cells, PRKCA_frac=row.PRKCA_det / row.cells))
for k in ["xin", "lawlor"]:
    d = out["fulllength"][k]
    d["cells"] = d["nd"]["cells"] + d["t2d"]["cells"]
    d["PRKCB_det"] = d["nd"]["PRKCB_det"] + d["t2d"]["PRKCB_det"]
    d["donors"] = d["nd"]["donors"] + d["t2d"]["donors"]
pd.DataFrame(summary).to_csv(R / "summary_beta.tsv", sep="\t", index=False)

# ---------------------------------------------------------------- sorted bulk
sb = pd.read_csv(R / "sorted_bulk.tsv", sep="\t")
out["sorted"] = {}
for (ds, ct, g), s in sb.groupby(["dataset", "cell_type", "gene"]):
    out["sorted"].setdefault(ds, {}).setdefault(ct, {})[g] = dict(n=len(s), min=s.value.min(), max=s.value.max(),
                                                                 median=s.value.median())

# ---------------------------------------------------------------- cytokines
cy = pd.read_csv(R / "cytokine_pairs.tsv", sep="\t")
floor = pd.read_csv(R / "cytokine_floor.tsv", sep="\t").iloc[0]
out["cytokines"] = {}
for (st, g), s in cy.groupby(["study", "gene"]):
    d = dict(pairs=len(s), up=int((s["diff"] > 0).sum()), down=int((s["diff"] < 0).sum()), median_diff=s["diff"].median(),
             median_control=s.control.median())
    if len(s) >= 6:
        d["wilcoxon_p"] = float(wilcoxon(s["diff"]).pvalue)
    out["cytokines"].setdefault(st, {})[g] = d
out["cytokines"]["GSE310965"]["matrix_floor"] = float(floor.matrix_floor)

# ---------------------------------------------------------------- ortholog background
o = pd.read_csv(R / "baron_ortholog_beta.tsv", sep="\t")
base = o[o.m >= 10].sort_values(["log2_mouse_over_human", "human"], ascending=[False, True]).reset_index(drop=True)
rev = base[base.h <= 0.5]
out["background"] = dict(orthologs=len(o), mouse_beta_ge10=len(base), human_le_half=len(rev), share=len(rev) / len(base),
                         PRKCB_rank=int(base.index[base.human == "PRKCB"][0]) + 1,
                         PRKCB_human_cpm=float(o.loc[o.human == "PRKCB", "h"].iloc[0]),
                         PRKCB_mouse_cpm=float(o.loc[o.human == "PRKCB", "m"].iloc[0]),
                         PRKCA_rank=int(base.index[base.human == "PRKCA"][0]) + 1 if (base.human == "PRKCA").any() else None)
base.head(30).to_csv(R / "summary_background_top30.tsv", sep="\t", index=False)

(A / "numbers.json").write_text(json.dumps(clean(out), indent=1, sort_keys=True) + "\n")
print(json.dumps(clean(out), indent=1, sort_keys=True)[:4000])
