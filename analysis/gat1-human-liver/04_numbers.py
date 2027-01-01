"""Collect every number the page shows into numbers.json (reads only results/)."""
import json

import numpy as np
import pandas as pd

from common import AN, RES, SPECIES

N = {}
ad = pd.read_csv(RES / "dev_adult.tsv", sep="\t")
st = pd.read_csv(RES / "dev_stage_medians.tsv", sep="\t")
mx = pd.read_csv(RES / "dev_liver_max.tsv", sep="\t").set_index("species")
bv = pd.read_csv(RES / "bulk_values.tsv", sep="\t")
br = pd.read_csv(RES / "bulk_ratios.tsv", sep="\t")
mg = pd.read_csv(RES / "merkin_groups.tsv", sep="\t")
ages = pd.read_csv(RES / "bodymap_liver_by_age.tsv", sep="\t").set_index("age_weeks")
hct = pd.read_csv(RES / "hpa_cell_types.tsv", sep="\t")
ihc = pd.read_csv(RES / "hpa_ihc.tsv", sep="\t")
sc = pd.read_csv(RES / "sc_hepatocytes.tsv", sep="\t")
dn = pd.read_csv(RES / "sc_hepatocyte_donors.tsv", sep="\t")

# ---- developmental series, adult liver and brain ----
a1 = ad[ad.gene == "SLC6A1"].set_index("species")
N["dev_adult"] = {sp: {k: float(a1.loc[sp, k]) for k in ["liver_median", "liver_min", "liver_max", "brain_median",
                                                          "liver_over_brain"]} | {"liver_n": int(a1.loc[sp, "liver_n"]),
                                                                                  "brain_n": int(a1.loc[sp, "brain_n"])}
                  for sp in SPECIES}
for sp in SPECIES:
    N["dev_adult"][sp]["liver_over_brain_pct"] = 100 * N["dev_adult"][sp]["liver_over_brain"]
N["dev_fold_human_over"] = {sp: float(a1.loc["human", "liver_median"] / a1.loc[sp, "liver_median"])
                            for sp in ["rabbit", "opossum", "rat", "mouse"]}
N["dev_liver_max"] = {sp: {"stage": mx.loc[sp, "max_stage"], "stage_median": float(mx.loc[sp, "max_stage_median"]),
                           "max_sample": float(mx.loc[sp, "max_sample"]), "n_stages": int(mx.loc[sp, "n_stages"])}
                      for sp in SPECIES}
hs = st[(st.species == "human") & (st.gene == "SLC6A1") & (st.organ == "Liver")].set_index("stage")
early = hs[hs.index.str.endswith("wpc") & (hs.days < 84)]          # before 12 weeks post conception
mid = hs[hs.index.str.endswith("wpc") & (hs.days >= 84)]
post = hs[~hs.index.str.endswith("wpc") & (hs.index != "newborn")]
N["human_trajectory"] = {"before_12wpc_max": float(early["median"].max()), "wpc12_20_min": float(mid["median"].min()),
                         "wpc12_20_max": float(mid["median"].max()), "newborn": float(hs.loc["newborn", "median"]),
                         "infant_on_min": float(post["median"].min()), "infant_on_max": float(post["median"].max()),
                         "n_stages": int(len(hs))}
# samples behind each liver stage median plotted in Fig. 1B (human, macaque, rat, mouse)
fb = st[(st.gene == "SLC6A1") & (st.organ == "Liver") & st.species.isin(["human", "macaque", "rat", "mouse"])]
N["dev_liver_stage_n"] = {"min": int(fb.n.min()), "max": int(fb.n.max())}
# other transporters in adult liver of the developmental series (human and the two rodents)
N["dev_liver_transporters"] = {sp: {g: float(ad[(ad.species == sp) & (ad.gene == g)].liver_median.iloc[0])
                                    for g in ["SLC6A1", "SLC6A12", "SLC6A13"]} for sp in ["human", "rat", "mouse"]}


# ---- bulk datasets ----
def bval(ds, sp, organ, g):
    d = bv[(bv.dataset == ds) & (bv.species == sp) & (bv.organ == organ) & (bv.gene == g)]
    if len(d) != 1:
        raise SystemExit(f"bulk value missing: {ds} {sp} {organ} {g}")
    return float(d.value.iloc[0]), int(d.n.iloc[0])


N["bulk"] = {}
for ds, sp in [("GTEx_portal", "human"), ("HPA", "human"), ("HPA_GTEx", "human"), ("HPA_consensus", "human"),
               ("TMS", "mouse"), ("BodyMap", "rat"), ("Merkin", "macaque"), ("Merkin", "mouse"), ("Merkin", "rat"),
               ("Merkin", "cow")]:
    rec = {}
    for organ in ("liver", "brain"):
        v, n = bval(ds, sp, organ, "SLC6A1")
        rec[f"{organ}"] = v
        rec[f"n_{organ}"] = n
    for g in ("SLC6A12", "SLC6A13"):
        d = bv[(bv.dataset == ds) & (bv.species == sp) & (bv.organ == "liver") & (bv.gene == g)]
        if len(d):
            rec[f"liver_{g}"] = float(d.value.iloc[0])
    r = br[(br.dataset == ds) & (br.species == sp)]
    rec["liver_over_brain"] = float(r.liver_over_brain.iloc[0])
    rec["liver_over_brain_pct"] = 100 * rec["liver_over_brain"]
    N["bulk"][f"{ds}_{sp}"] = rec
N["merkin_liver_groups"] = {sp: sorted(float(x) for x in mg[(mg.gene == "SLC6A1") & (mg.species == sp)
                                                              & (mg.organ == "liver")].tpm)
                            for sp in ["macaque", "mouse", "rat", "cow"]}
N["bodymap_liver_fpkm_by_age"] = {str(a): float(ages.loc[a, "median_fpkm"]) for a in ages.index}
N["bodymap_n_per_age"] = int(ages.n.iloc[0])

# liver-to-brain ratios: primates (developmental series, Merkin, GTEx, HPA) against rodents
lb = [("dev", sp, N["dev_adult"][sp]["liver_over_brain"]) for sp in SPECIES]
lb += [(r.dataset, r.species, r.liver_over_brain) for r in br.itertuples() if r.dataset != "HPA_consensus"]
lbd = pd.DataFrame(lb, columns=["dataset", "species", "ratio"])
prim = lbd[lbd.species.isin(["human", "macaque"])].ratio
rod = lbd[lbd.species.isin(["rat", "mouse"])].ratio
N["liver_over_brain"] = {"primate_min": float(prim.min()), "primate_max": float(prim.max()),
                         "rodent_max": float(rod.max()), "primate_min_pct": float(100 * prim.min()),
                         "primate_max_pct": float(100 * prim.max()), "rodent_max_pct": float(100 * rod.max()),
                         "n_primate": int(len(prim)), "n_rodent": int(len(rod)),
                         "rodent_zero": int((rod == 0).sum())}

# HPA single-cell types and immunohistochemistry
hep = hct[hct["Cell type"] == "hepatocytes"].set_index("Gene name")["nCPM"]
N["hpa_hepatocyte_ncpm"] = {g: float(hep[g]) for g in ["SLC6A1", "SLC6A12", "SLC6A13"]}
N["hpa_ihc_hepatocytes"] = ihc[ihc["Cell type"] == "hepatocytes"].Level.iloc[0]
N["hpa_ihc_reliability"] = ihc[ihc["Cell type"] == "hepatocytes"].Reliability.iloc[0]

# ---- single cell: hepatocytes with one or more reads ----
KEEP = [("53d208b0", "10x 3' v3", "cell"), ("ddb22b3d", "10x 3' v2", "cell"), ("ddb22b3d", "10x 3' v3", "nucleus"),
        ("e84f2780", "10x 3' v3", "nucleus"), ("4546e757", "Smart-seq2", "cell"), ("6202a243", "10x 3' v2", "cell")]
N["sc"] = {}
for ds, assay, sus in KEEP:
    d = sc[(sc.dataset == ds) & (sc.assay == assay) & (sc.suspension == sus)].set_index("gene")
    if len(d) == 0:
        raise SystemExit(f"single-cell group missing: {ds} {assay} {sus}")
    dd = dn[(dn.dataset == ds) & (dn.assay == assay) & (dn.suspension == sus) & (dn.gene == "SLC6A1")]
    N["sc"][f"{ds}_{sus}"] = {"label": d.label.iloc[0], "species": d.species.iloc[0], "n_cells": int(d.n_cells.iloc[0]),
                              "n_donors": int(d.n_donors.iloc[0]),
                              "pct_SLC6A1": float(100 * d.loc["SLC6A1", "frac"]),
                              "pct_SLC6A13": float(100 * d.loc["SLC6A13", "frac"]),
                              "pct_SLC6A12": float(100 * d.loc["SLC6A12", "frac"]),
                              "pct_ALB": float(100 * d.loc["ALB", "frac"]),
                              "donor_pct_min": float(100 * dd.frac.min()), "donor_pct_max": float(100 * dd.frac.max()),
                              "n_donors_20": int(len(dd))}
hum = [v for v in N["sc"].values() if v["species"] == "human"]
mou = [v for v in N["sc"].values() if v["species"] == "mouse"]
N["sc_summary"] = {"human_min_pct": min(v["pct_SLC6A1"] for v in hum), "human_max_pct": max(v["pct_SLC6A1"] for v in hum),
                   "mouse_max_pct": max(v["pct_SLC6A1"] for v in mou),
                   "mouse_cells": sum(v["n_cells"] for v in mou),
                   "mouse_SLC6A13_min_pct": min(v["pct_SLC6A13"] for v in mou),
                   "mouse_SLC6A13_max_pct": max(v["pct_SLC6A13"] for v in mou),
                   "mouse_donor_max_pct": max(v["donor_pct_max"] for v in mou),
                   "human_cells": sum(v["n_cells"] for v in hum),
                   "human_SLC6A1_over_SLC6A13": sum(v["pct_SLC6A1"] > v["pct_SLC6A13"] for v in hum),
                   "n_human_sets": len(hum)}

# other GABA transporters relative to SLC6A1 in rodent liver (developmental series, TMS, BodyMap)
rr = []
for sp in ["rat", "mouse"]:
    t = N["dev_liver_transporters"][sp]
    rr += [t[g] / t["SLC6A1"] for g in ("SLC6A12", "SLC6A13")]
for key in ("TMS_mouse", "BodyMap_rat"):
    b = N["bulk"][key]
    rr += [b[f"liver_{g}"] / b["liver"] for g in ("SLC6A12", "SLC6A13")]
N["rodent_other_over_slc6a1_min"] = float(min(rr))
N["human_dev_slc6a1_over_others_min"] = float(min(N["dev_liver_transporters"]["human"]["SLC6A1"] /
                                                  N["dev_liver_transporters"]["human"][g] for g in ("SLC6A12", "SLC6A13")))

# which liver cell type has the highest SLC6A1 detection in each human dataset (cell types with >= 100 cells)
ctt = pd.read_csv(RES / "sc_celltypes.tsv", sep="\t")
ctt = ctt[(ctt.gene == "SLC6A1") & (ctt.species == "human") & (ctt.n_cells >= 100)]
N["sc_top_cell_type"] = {ds: d.sort_values("frac", ascending=False).cell_type.iloc[0] for ds, d in ctt.groupby("dataset")}

with open(AN / "numbers.json", "w") as fh:
    json.dump(N, fh, indent=1, sort_keys=True)
print(json.dumps(N, indent=1, sort_keys=True))
