"""F8 detection in endothelial cells by organ and species, from the per-cell tables of 01_extract.py.

A cell is positive with at least one raw F8 count. Blood endothelial cells are the authors' cell types whose label
contains "endothel" (Tabula Sapiens and Tabula Muris Senis also "capillary", "vein endothelial", or "artery cell"),
excluding lymphatic endothelium, which is reported separately. Writes:
  results/ts_tms_endothelium.tsv     Tabula Sapiens (10x 3' v3 only) against Tabula Muris Senis (10x), per organ
  results/independent_endothelium.tsv  lung pair, muscle pair (Kedlian et al.) with the mouse muscle cell type of highest detection, mouse heart with liver and kidney controls,
                                       and the fat pair (Emont et al., nuclei; human Drop-seq whole cells left out)
"""
import pandas as pd

from common import IN, RES, log

C = IN / "cells"


def rd(label):
    return pd.read_parquet(C / f"{label}.parquet")


def ec_class(ct, broad=False):
    c = str(ct).lower()
    if "lymphatic" in c:
        return "lymphatic"
    keys = ["endothel", "capillary", "vein endothelial", "artery cell"] if broad else ["endothel"]
    if any(k in c for k in keys) and not (not broad and "lymph" in c):
        return "blood_EC"
    return None


def stat(sub):
    """Counts and F8 detection, with depth and marker checks: median raw counts per cell, PECAM1 and CDH5 detection,
    cells profiled as nuclei, and the range of F8 detection over donors with at least 20 cells."""
    pos = sub.F8 >= 1
    per_donor = pos.groupby(sub.donor_id, observed=True).agg(["size", "mean"])
    per_donor = per_donor[per_donor["size"] >= 20]
    return dict(n=len(sub), n_f8=int(pos.sum()), F_f8=float(pos.mean()) if len(sub) else float("nan"),
                n_donors=int(sub.donor_id.nunique()), median_total=float(sub.total.median()),
                F_pecam1=float((sub.PECAM1 >= 1).mean()), F_cdh5=float((sub.CDH5 >= 1).mean()),
                n_nucleus=int((sub.suspension_type == "nucleus").sum()), n_donors_20=int(len(per_donor)),
                donor_F_f8_min=float(per_donor["mean"].min()) if len(per_donor) else float("nan"),
                donor_F_f8_max=float(per_donor["mean"].max()) if len(per_donor) else float("nan"))


# ---------------------------------------------------------------- Tabula Sapiens against Tabula Muris Senis
HUMAN_TISSUE = {"heart": ["cardiac atrium", "cardiac ventricle"],
                "muscle": ["rectus abdominis muscle", "muscle of abdomen", "muscle tissue", "muscle of pelvic diaphragm"],
                "fat": ["adipose tissue", "subcutaneous adipose tissue"], "trachea": ["trachea"],
                "liver": ["liver"], "kidney": ["kidney"]}
MOUSE_TISSUE = {"heart": ["heart"], "muscle": ["limb muscle"], "fat": ["adipose tissue"], "trachea": ["trachea"],
                "liver": ["liver"], "kidney": ["kidney"]}
ts = rd("ts")
ts = ts[ts.assay == "10x 3' v3"]
tm = rd("tms")
rows = []
for sp, df, tmap in (("human", ts, HUMAN_TISSUE), ("mouse", tm, MOUSE_TISSUE)):
    ec = df.cell_type.map(lambda x: ec_class(x, broad=True))
    for organ, tissues in tmap.items():
        sub = df[df.tissue.isin(tissues) & (ec == "blood_EC")]
        if len(sub) == 0:
            raise SystemExit(f"{sp} {organ}: no endothelial cells")
        rows.append(dict(species=sp, organ=organ, **stat(sub)))
a = pd.DataFrame(rows)
a.to_csv(RES / "ts_tms_endothelium.tsv", sep="\t", index=False, float_format="%.6g")
log(a.to_string())


# ---------------------------------------------------------------- independent datasets
def blood(df):
    return df[df.cell_type.map(ec_class) == "blood_EC"]


rows = []
h, m = rd("lung_human"), rd("lung_mouse")
m = m[m.development_stage == "early adult stage"]
rows.append(dict(comparison="lung", species="human", group="lung blood EC", **stat(blood(h))))
rows.append(dict(comparison="lung", species="mouse", group="lung blood EC", **stat(blood(m))))
rows.append(dict(comparison="lung", species="mouse", group="lung lymphatic EC",
                 **stat(m[m.cell_type.astype(str).str.contains("lymphatic")])))
h, m = rd("muscle_human"), rd("muscle_mouse")
rows.append(dict(comparison="muscle", species="human", group="muscle blood EC", **stat(blood(h))))
rows.append(dict(comparison="muscle", species="mouse", group="muscle blood EC", **stat(blood(m))))
g = m.groupby("cell_type", observed=True)  # positive control: the mouse muscle cell type with the most F8 detection
top = max((stat(x) | {"cell_type": ct} for ct, x in g if len(x) >= 50), key=lambda d: d["F_f8"])
rows.append(dict(comparison="muscle", species="mouse", group="muscle top cell type: " + top.pop("cell_type"), **top))
mh = rd("heart_mouse")
mh = mh[mh.disease == "normal"]
for t in ("heart", "liver", "kidney"):
    rows.append(dict(comparison="mouse_heart", species="mouse", group=f"{t} blood EC", **stat(blood(mh[mh.tissue == t]))))
h, m = rd("fat_human"), rd("fat_mouse")
h = h[h.assay == "10x 3' v3"]
for t in sorted(h.tissue.unique()):
    rows.append(dict(comparison="fat", species="human", group=f"{t} blood EC", **stat(blood(h[h.tissue == t]))))
for t in sorted(m.tissue.unique()):
    rows.append(dict(comparison="fat", species="mouse", group=f"{t} blood EC", **stat(blood(m[m.tissue == t]))))
b = pd.DataFrame(rows)
b.to_csv(RES / "independent_endothelium.tsv", sep="\t", index=False, float_format="%.6g")
log(b.to_string())
