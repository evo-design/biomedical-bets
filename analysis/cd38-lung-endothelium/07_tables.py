"""CD38 summary tables and the background of reciprocal species patterns.

  results/human_pooled.tsv     GSE136831 and GSE135893: pooled CPM per cell group x disease (cells, donors, detection)
  results/human_donors.tsv     GSE136831 and GSE135893: per-donor CPM in alveolar type 2 cells and vascular endothelium
  results/mouse_pooled.tsv     Tabula Muris, Strunz et al., Angelidis et al.: pooled CPM per cell group x condition
  results/background.tsv       1:1 orthologs with human control AT2 >= 50 CPM (GSE136831): how many are <= 2 CPM in
                               mouse AT2 in both Tabula Muris assays, and how many of those also show the reciprocal
                               endothelial pattern (mouse endothelium >= 50 CPM in both assays, human vascular
                               endothelium <= 2 CPM), with two looser and stricter settings
  results/background_genes.tsv the per-gene values behind it
"""
import numpy as np
import pandas as pd

from common import IN, RES, cpm, log

VE = ["VE_Capillary_A", "VE_Capillary_B", "VE_Arterial", "VE_Venous", "VE_Peribronchial"]
rows, drows = [], []


def add(study, group, cond, s, tot, val, donor=None):
    r = {"study": study, "group": group, "condition": cond, "n_cells": len(s), "total": int(s[tot].sum()),
         "CD38": int(s[val].sum()), "CD38_pos": int((s[val] > 0).sum()), "cpm": cpm(s[val].sum(), s[tot].sum())}
    if donor:
        r["n_donors"] = int(s[donor].nunique())
    rows.append(r)


# ---------------------------------------------------------------- GSE136831
a = pd.read_csv(RES / "gse136831_cells.tsv.gz", sep="\t")
a["group"] = np.where(a.Manuscript_Identity.isin(VE), "VE_all", a.Manuscript_Identity)
for dz in ["Control", "COPD", "IPF"]:
    d = a[a.Disease_Identity == dz]
    for ident, s in d.groupby("Manuscript_Identity"):
        add("GSE136831", ident, dz, s, "nUMI", "CD38", "Subject_Identity")
    add("GSE136831", "VE_all", dz, d[d.group == "VE_all"], "nUMI", "CD38", "Subject_Identity")
    for (donor, grp), s in d[d.group.isin(["ATII", "VE_all"])].groupby(["Subject_Identity", "group"]):
        drows.append({"study": "GSE136831", "condition": dz, "donor": donor, "group": grp, "n_cells": len(s),
                      "cpm": cpm(s.CD38.sum(), s.nUMI.sum())})

# ---------------------------------------------------------------- GSE135893
h = pd.read_csv(RES / "gse135893_cells.tsv.gz", sep="\t")
for dz in ["Control", "IPF"]:
    d = h[h.Diagnosis == dz]
    for ct, s in d.groupby("celltype"):
        add("GSE135893", ct, dz, s, "total", "CD38", "Sample_Name")
    for (donor, ct), s in d[d.celltype.isin(["AT2", "Endothelial Cells"])].groupby(["Sample_Name", "celltype"]):
        drows.append({"study": "GSE135893", "condition": dz, "donor": donor,
                      "group": "ATII" if ct == "AT2" else "VE_all", "n_cells": len(s),
                      "cpm": cpm(s.CD38.sum(), s.total.sum())})
pd.DataFrame(rows).sort_values(["study", "group", "condition"]).to_csv(RES / "human_pooled.tsv", sep="\t",
                                                                       index=False, float_format="%.6g")
pd.DataFrame(drows).sort_values(["study", "condition", "donor", "group"]).to_csv(
    RES / "human_donors.tsv", sep="\t", index=False, float_format="%.6g")

# ---------------------------------------------------------------- mouse
mrows = []


def madd(study, group, cond, s):
    mrows.append({"study": study, "group": group, "condition": cond, "n_cells": int(s.n_cells.sum()),
                  "total": int(s.total.sum()), "Cd38": int(s.Cd38.sum()), "Cd38_pos": int(s.Cd38_pos.sum()),
                  "cpm": cpm(s.Cd38.sum(), s.total.sum())})


tm = pd.read_csv(RES / "tm_lung_by_type.tsv", sep="\t")
for assay in ["FACS", "droplet"]:
    t = tm[tm.assay == assay]
    for ct, grp in [("type II pneumocyte", "AT2"), ("endothelial cell", "endothelium"), ("B cell", "B cells")]:
        madd(f"Tabula Muris {assay}", grp, "adult", t[t.cell_type == ct])
st = pd.read_csv(RES / "strunz_by_type.tsv", sep="\t")
w = st[st.dataset == "WholeLung"]
blood = ["CECs", "VECs", "Vcam1+ VECs"]
for cond, sel in [("PBS", w.condition == "PBS"), ("bleomycin", w.condition != "PBS")]:
    madd("Strunz WholeLung", "AT2", cond, w[sel & (w.cell_type == "AT2 cells")])
    madd("Strunz WholeLung", "endothelium", cond, w[sel & w.cell_type.isin(blood)])
    madd("Strunz WholeLung", "B cells", cond, w[sel & (w.cell_type == "B-lymphocytes")])
hr = st[st.dataset == "HighResolution"]
madd("Strunz HighResolution", "AT2", "PBS", hr[(hr.condition == "d14_PBS") & (hr.cell_type == "AT2")])
madd("Strunz HighResolution", "AT2", "bleomycin", hr[(hr.condition != "d14_PBS") & (hr.cell_type == "AT2")])
madd("Strunz HighResolution", "activated AT2", "bleomycin",
     hr[(hr.condition != "d14_PBS") & (hr.cell_type == "AT2 activated")])
for cond, s in hr[(hr.condition != "d14_PBS") & (hr.cell_type == "AT2 activated")].groupby("condition"):
    madd("Strunz HighResolution", "activated AT2", cond, s)
an = pd.read_csv(RES / "angelidis_by_type.tsv", sep="\t")
endo = ["Capillary_endothelial_cells", "Vcam1+_endothelial_cells", "vascular_endothelial_cells"]
for age in ["3m", "24m"]:
    s = an[an.age == age]
    madd("Angelidis", "AT2", age, s[s.cell_type == "Type_2_pneumocytes"])
    madd("Angelidis", "endothelium", age, s[s.cell_type.isin(endo)])
    madd("Angelidis", "B cells", age, s[s.cell_type == "B_cells"])
mp = pd.DataFrame(mrows)
mp.to_csv(RES / "mouse_pooled.tsv", sep="\t", index=False, float_format="%.6g")
log(mp.to_string())

# ---------------------------------------------------------------- background over 1:1 orthologs
hom = pd.read_csv(IN / "mgi" / "HOM_MouseHumanSequence.rpt.gz", sep="\t", usecols=[0, 2, 3])
hom.columns = ["key", "tax", "symbol"]
n = hom.groupby(["key", "tax"]).size().unstack()
one = n.index[(n.get(9606) == 1) & (n.get(10090) == 1)]
o2o = hom[hom.key.isin(one)].pivot(index="key", columns="tax", values="symbol").dropna()
o2o.columns = ["human", "mouse"]
o2o = o2o[~o2o.human.duplicated(keep=False) & ~o2o.mouse.duplicated(keep=False)]
hg = pd.read_csv(RES / "gse136831_genes.tsv.gz", sep="\t")
hg = hg[~hg.gene.duplicated(keep=False)].set_index("gene")
h_at2 = hg.at2_counts / hg.at2_umis * 1e6
h_ve = hg.ve_counts / hg.ve_umis * 1e6
tg = pd.read_csv(RES / "tm_lung_genes.tsv.gz", sep="\t")
tg = tg[~tg.gene.duplicated(keep=False)].set_index("gene")
bg = o2o.assign(h_at2=o2o.human.map(h_at2), h_ve=o2o.human.map(h_ve))
for a_ in ["FACS", "droplet"]:
    for c in ["at2", "endo"]:
        bg[f"m_{a_}_{c}"] = bg.mouse.map(tg[f"{a_}_{c}_counts"] / tg[f"{a_}_{c}_total"] * 1e6)
bg = bg.dropna().sort_values("human")
bg.to_csv(RES / "background_genes.tsv", sep="\t", index=False, float_format="%.6g")
base = bg[bg.h_at2 >= 50]
rev = base[(base.m_FACS_at2 <= 2) & (base.m_droplet_at2 <= 2)]
out = [{"setting": "orthologs_with_values", "n": len(bg), "genes": ""},
       {"setting": "human_at2_ge_50", "n": len(base), "genes": ""},
       {"setting": "at2_gap", "n": len(rev), "genes": ""}]
for me, hv in [(50, 2), (20, 5), (100, 2)]:
    rr = rev[(rev.m_FACS_endo >= me) & (rev.m_droplet_endo >= me) & (rev.h_ve <= hv)]
    out.append({"setting": f"reciprocal_mouse_endo_ge_{me}_human_ve_le_{hv}", "n": len(rr),
                "genes": ",".join(rr.human)})
ob = pd.DataFrame(out)
ob.to_csv(RES / "background.tsv", sep="\t", index=False)
log(ob.to_string())
c = base[base.human == "CD38"]
log("CD38 row", c.to_string())
log("CD38 rank by log2(human AT2 / mouse AT2 mean):",
    int((np.log2((base.h_at2 + 1) / ((base.m_FACS_at2 + base.m_droplet_at2) / 2 + 1))
         >= np.log2((c.h_at2.iloc[0] + 1) / ((c.m_FACS_at2.iloc[0] + c.m_droplet_at2.iloc[0]) / 2 + 1))).sum()))
