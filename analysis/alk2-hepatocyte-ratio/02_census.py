"""ALK2 share of the two main BMP type I receptor transcripts in human and mouse hepatocytes of CZ CELLxGENE Census
(release 2025-11-08), by dataset, assay, and suspension type (whole cells or nuclei).

ALK2 share = summed ACVR1 counts / (summed ACVR1 + BMPR1A counts) over the hepatocytes of one dataset, assay, and
suspension type, for groups of at least 50 cells. Control: PRKAB1 / (PRKAB1 + PRKAB2), a known human-mouse switch in
liver (PRKAB2 in human, Prkab1 in mouse). Per donor: donors with at least 20 hepatocytes; in the donor summary, each
animal profiled in two groups counts once (the profile with more receptor counts is kept).
Writes results/census_groups.tsv, results/census_summary.tsv, and results/census_donors.tsv.
"""
import pandas as pd

from common import D, RES, share

C = D / "census"
ds = pd.read_csv(C / "datasets.tsv", sep="\t")
groups, donors = [], []
for org in ("homo_sapiens", "mus_musculus"):
    x = pd.read_csv(C / f"cells_{org}.tsv.gz", sep="\t", dtype={"donor_id": str})
    for (dsid, assay, susp), g in x.groupby(["dataset_id", "assay", "suspension_type"], sort=True):
        if len(g) < 50:
            continue
        s = {k: float(g[k].sum()) for k in ("ACVR1", "BMPR1A", "BMPR1B", "PRKAB1", "PRKAB2")}
        groups.append(dict(organism=org, dataset_id=dsid, assay=assay, suspension_type=susp, n_cells=len(g),
                           n_donors=g["donor_id"].nunique(), ACVR1=s["ACVR1"], BMPR1A=s["BMPR1A"], BMPR1B=s["BMPR1B"],
                           share=share(s["ACVR1"], s["BMPR1A"]), prkab1_share=share(s["PRKAB1"], s["PRKAB2"])))
        for dn, gd in g.groupby("donor_id", sort=True):
            if len(gd) < 20:
                continue
            a, b = float(gd["ACVR1"].sum()), float(gd["BMPR1A"].sum())
            donors.append(dict(organism=org, dataset_id=dsid, assay=assay, suspension_type=susp, donor_id=dn,
                               n_cells=len(gd), ACVR1=a, BMPR1A=b, share=share(a, b)))
G = pd.DataFrame(groups).merge(ds, on="dataset_id", how="left").sort_values(["organism", "suspension_type", "share"])
G.to_csv(RES / "census_groups.tsv", sep="\t", index=False, float_format="%.6g")
Dn = pd.DataFrame(donors).sort_values(["organism", "suspension_type", "dataset_id", "donor_id"])
# Each animal counts once per donor-level summary. Tabula Muris Senis profiled some mice with both 10x (donor labels
# such as "3-F-56", or "3-M-8/9" for a pool of mice 8 and 9) and Smart-seq2 ("3_56_F"). Among donor profiles with at
# least 20 receptor counts, a profile that shares an animal with a profile holding more receptor counts is set aside
# (column duplicate). Labels in other datasets are taken as distinct within their dataset.
TMS = {"48b37086-25f7-4ecd-be66-f5bb378e3aea", "98e5ea9f-16d6-47ec-a529-686e76515e39"}


def animals(dsid, dn):
    if dsid not in TMS:
        return {f"{dsid}:{dn}"}
    age, sex, ids = dn.split("-") if "-" in dn else (dn.split("_")[0], dn.split("_")[2], dn.split("_")[1])
    return {f"tms:{age}_{i}_{sex}" for i in ids.split("/")}


Dn["receptor_counts"] = Dn.ACVR1 + Dn.BMPR1A
Dn["duplicate"] = False
seen = set()
for i in Dn[Dn.receptor_counts >= 20].sort_values("receptor_counts", ascending=False, kind="stable").index:
    a = animals(Dn.at[i, "dataset_id"], Dn.at[i, "donor_id"])
    Dn.at[i, "duplicate"] = bool(a & seen)
    seen |= a
print("donor profiles set aside as repeat measurements of the same animal:")
print(Dn[Dn.duplicate][["organism", "dataset_id", "assay", "donor_id", "receptor_counts", "share"]].to_string(index=False))
Dn.to_csv(RES / "census_donors.tsv", sep="\t", index=False, float_format="%.6g")
rows = []
for susp in ("all", "cell", "nucleus"):
    for org in ("homo_sapiens", "mus_musculus"):
        sub = G[(G.organism == org) & ((G.suspension_type == susp) if susp != "all" else True)]
        if len(sub) == 0:
            continue
        dsub = Dn[(Dn.organism == org) & ((Dn.suspension_type == susp) if susp != "all" else True)]
        n_dup = int(((dsub.receptor_counts >= 20) & dsub.duplicate).sum())
        dsub = dsub[(dsub.receptor_counts >= 20) & ~dsub.duplicate]
        rows.append(dict(organism=org, suspension_type=susp, n_groups=len(sub), median=sub["share"].median(),
                         min=sub["share"].min(), max=sub["share"].max(), prkab1_median=sub["prkab1_share"].median(),
                         prkab1_min=sub["prkab1_share"].min(), prkab1_max=sub["prkab1_share"].max(),
                         n_cells=int(sub["n_cells"].sum()), n_datasets=sub["dataset_id"].nunique(),
                         n_donors_20=len(dsub), donor_median=dsub["share"].median(),
                         donors_above_half=int((dsub["share"] > 0.5).sum()), n_donors_duplicate=n_dup))
S = pd.DataFrame(rows)
S.to_csv(RES / "census_summary.tsv", sep="\t", index=False, float_format="%.6g")
pd.set_option("display.width", 250)
print(G[["organism", "suspension_type", "assay", "n_cells", "ACVR1", "BMPR1A", "share", "prkab1_share", "dataset_title"]]
      .round(3).to_string(index=False, max_colwidth=45))
print(S.round(3).to_string(index=False))

# Sensitivity: human hepatocytes labeled normal and not prenatal (most human cells come from biopsies of breast cancer
# liver metastases, and some from fetal liver)
x = pd.read_csv(C / "cells_homo_sapiens.tsv.gz", sep="\t", dtype={"donor_id": str})
pre = x["development_stage"].str.contains("Carnegie|week post-fertilization|embryo|fetal", case=False, na=False)
y = x[(x["disease"] == "normal") & ~pre]
if len(y) == 0:
    raise SystemExit("no normal postnatal human hepatocytes; check the disease and stage labels")
npn = []
for (dsid, assay, susp), g in y.groupby(["dataset_id", "assay", "suspension_type"], sort=True):
    if len(g) < 50:
        continue
    a, b = float(g["ACVR1"].sum()), float(g["BMPR1A"].sum())
    npn.append(dict(dataset_id=dsid, assay=assay, suspension_type=susp, n_cells=len(g), ACVR1=a, BMPR1A=b,
                    share=share(a, b), prkab1_share=share(float(g["PRKAB1"].sum()), float(g["PRKAB2"].sum()))))
NP = pd.DataFrame(npn).sort_values(["suspension_type", "share"])
NP.to_csv(RES / "census_normal_postnatal.tsv", sep="\t", index=False, float_format="%.6g")
print("normal postnatal human hepatocyte groups:")
print(NP.round(3).to_string(index=False))
