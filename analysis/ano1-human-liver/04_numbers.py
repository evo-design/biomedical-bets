"""Collect every number the page shows into numbers.json (reads only results/)."""
import json

import pandas as pd

from common import AN, RES, SPECIES

N = {}
ad = pd.read_csv(RES / "dev_adult.tsv", sep="\t")
st = pd.read_csv(RES / "dev_stage_medians.tsv", sep="\t")
mx = pd.read_csv(RES / "dev_liver_max.tsv", sep="\t").set_index("species")
bv = pd.read_csv(RES / "bulk_values.tsv", sep="\t")
br = pd.read_csv(RES / "bulk_ratios.tsv", sep="\t")
bm = pd.read_csv(RES / "bodymap_organs.tsv", sep="\t").set_index("organ")
gtt = pd.read_csv(RES / "gtex_tissues.tsv", sep="\t")
tms = pd.read_csv(RES / "tms_tpm.tsv", sep="\t").set_index("gene")
hct = pd.read_csv(RES / "hpa_cell_types.tsv", sep="\t")
ihc = pd.read_csv(RES / "hpa_ihc.tsv", sep="\t").set_index("Cell type")
sc = pd.read_csv(RES / "sc_hepatocytes.tsv", sep="\t")
ct = pd.read_csv(RES / "sc_celltypes.tsv", sep="\t")
dn = pd.read_csv(RES / "sc_hepatocyte_donors.tsv", sep="\t")

# ---- developmental series ----
a1 = ad[ad.gene == "ANO1"].set_index("species")
N["dev_adult"] = {sp: {"liver_median": float(a1.loc[sp, "liver_median"]), "liver_min": float(a1.loc[sp, "liver_min"]),
                       "liver_max": float(a1.loc[sp, "liver_max"]), "liver_n": int(a1.loc[sp, "liver_n"]),
                       "heart_median": float(a1.loc[sp, "heart_median"]),
                       "liver_over_heart": float(a1.loc[sp, "liver_over_heart"])} for sp in SPECIES}
N["dev_fold_human_over_mouse"] = float(a1.loc["human", "liver_median"] / a1.loc["mouse", "liver_median"])
N["dev_fold_human_over_rat"] = float(a1.loc["human", "liver_median"] / a1.loc["rat", "liver_median"])
N["dev_liver_max"] = {sp: {"stage": mx.loc[sp, "max_stage"], "stage_median": float(mx.loc[sp, "max_stage_median"]),
                           "n_stages": int(mx.loc[sp, "n_stages"])} for sp in SPECIES}


def traj(sp):
    return st[(st.species == sp) & (st.gene == "ANO1") & (st.organ == "Liver")].set_index("stage")


h = traj("human")
fetal = h[h.index.str.endswith("wpc")]["median"]
adult = h.loc[["teenager", "youngAdult", "olderMidAge", "senior"], "median"]
N["human_trajectory"] = {"fetal_min": float(fetal.min()), "fetal_max": float(fetal.max()),
                         "newborn": float(h.loc["newborn", "median"]), "infant": float(h.loc["infant", "median"]),
                         "toddler": float(h.loc["toddler", "median"]), "school": float(h.loc["school", "median"]),
                         "adult_min": float(adult.min()), "adult_max": float(adult.max())}
m = traj("mouse")
mpost = m[m.index.str.startswith("P")]["median"]
N["mouse_trajectory"] = {"first_stage": m.index[0], "first": float(m["median"].iloc[0]),
                         "postnatal_min": float(mpost.min()), "postnatal_max": float(mpost.max()),
                         "P63": float(m.loc["P63", "median"]), "e17_5": float(m.loc["e17.5", "median"])}
r = traj("rat")
rpost = r[r.index.str.startswith("P")]["median"]
N["rat_trajectory"] = {"postnatal_min": float(rpost.min()), "postnatal_max": float(rpost.max())}


# ---- bulk ----
def b(ds, sp, organ, g="ANO1"):
    d = bv[(bv.dataset == ds) & (bv.species == sp) & (bv.organ == organ) & (bv.gene == g)]
    if len(d) != 1:
        raise SystemExit(f"bulk value missing: {ds} {sp} {organ} {g}")
    return float(d.value.iloc[0])


N["bulk"] = {}
for row in br.itertuples():
    N["bulk"][f"{row.dataset}_{row.species}"] = {"liver": float(row.liver), "heart": float(row.heart),
                                                  "lung": float(row.lung), "liver_over_heart": float(row.liver_over_heart),
                                                  "liver_over_lung": float(row.liver_over_lung),
                                                  "n_liver": int(row.n_liver)}
N["tms_liver_tpm"] = {g: float(tms.loc[g, "liver_tpm_median"]) for g in tms.index}
N["tms_n_liver"] = int(tms.n.iloc[0])
N["gtex_liver_clcn2"] = b("GTEx_portal", "human", "liver", "CLCN2")
N["gtex_over_tms_tpm"] = float(N["bulk"]["GTEx_portal_human"]["liver"] / N["tms_liver_tpm"]["Ano1"])
N["merkin_macaque_over_mouse"] = float(N["bulk"]["Merkin_macaque"]["liver"] / N["bulk"]["Merkin_mouse"]["liver"])
N["gtex_liver_rank"] = int(gtt[gtt.tissue == "Liver"]["rank"].iloc[0])
N["gtex_n_tissues"] = int(len(gtt))
N["gtex_top"] = {"tissue": gtt.tissue.iloc[0], "tpm": float(gtt.ano1_tpm.iloc[0])}
N["bodymap"] = {"liver_fpkm": float(bm.loc["liver", "ano1_fpkm_median"]),
                "liver_per_million": float(bm.loc["liver", "ano1_per_million_median"]),
                "liver_fpkm_total": float(bm.loc["liver", "fpkm_total_median"]),
                "liver_fpkm_total_millions": float(bm.loc["liver", "fpkm_total_median"] / 1e6),
                "liver_rank_low": int(bm.loc["liver", "rank_per_million_low_to_high"]), "n_organs": int(len(bm)),
                "n_liver": int(bm.loc["liver", "n"]), "lung_per_million": float(bm.loc["lung", "ano1_per_million_median"])}

# within-dataset ratios: human and macaque against mouse and rat
lh = [(f"dev_{sp}", sp, N["dev_adult"][sp]["liver_over_heart"]) for sp in SPECIES]
lh += [(f"{r.dataset}_{r.species}", r.species, r.liver_over_heart) for r in br.itertuples() if r.dataset != "HPA_consensus"]
lh = pd.DataFrame(lh, columns=["key", "species", "ratio"])
prim = lh[lh.species.isin(["human", "macaque"])].ratio
rod = lh[lh.species.isin(["mouse", "rat"])].ratio
N["liver_over_heart"] = {"primate_min": float(prim.min()), "primate_max": float(prim.max()), "n_primate": int(len(prim)),
                         "rodent_min": float(rod.min()), "rodent_max": float(rod.max()), "n_rodent": int(len(rod))}
ll = br[br.dataset != "HPA_consensus"]
N["liver_over_lung"] = {"human_gtex": float(ll[(ll.dataset == "GTEx_portal")].liver_over_lung.iloc[0]),
                        "rodent_max": float(ll[ll.species.isin(["mouse", "rat"])].liver_over_lung.max()),
                        "rodent_min": float(ll[ll.species.isin(["mouse", "rat"])].liver_over_lung.min())}

# HPA
hep = hct[(hct["Cell type"] == "hepatocytes")].set_index("Gene name")["nCPM"]
top = hct[hct["Gene name"] == "ANO1"].sort_values("nCPM", ascending=False)
N["hpa_hepatocyte_ncpm"] = {g: float(hep[g]) for g in hep.index}
N["hpa_ano1_top_cell_type"] = top["Cell type"].iloc[0]
N["hpa_ihc"] = {c: ihc.loc[c, "Level"] for c in ihc.index}

# ---- single cell ----
KEEP = [("53d208b0", "10x 3' v3", "cell"), ("ddb22b3d", "10x 3' v2", "cell"), ("ddb22b3d", "10x 3' v3", "nucleus"),
        ("e84f2780", "10x 3' v3", "nucleus"), ("4546e757", "Smart-seq2", "cell"), ("6202a243", "10x 3' v2", "cell")]
N["sc"] = {}
for ds, assay, sus in KEEP:
    d = sc[(sc.dataset == ds) & (sc.assay == assay) & (sc.suspension == sus)].set_index("gene")
    if len(d) == 0:
        raise SystemExit(f"single-cell group missing: {ds} {assay} {sus}")
    dd = dn[(dn.dataset == ds) & (dn.assay == assay) & (dn.suspension == sus) & (dn.gene == "ANO1")]
    N["sc"][f"{ds}_{sus}"] = {"label": d.label.iloc[0], "species": d.species.iloc[0], "n_cells": int(d.n_cells.iloc[0]),
                              "n_donors": int(d.n_donors.iloc[0]), "pct_ANO1": float(100 * d.loc["ANO1", "frac"]),
                              "pct_CLCN2": float(100 * d.loc["CLCN2", "frac"]),
                              "cp10k_ANO1": float(d.loc["ANO1", "mean_cp10k"]),
                              "donor_pct_min": float(100 * dd.frac.min()), "donor_pct_max": float(100 * dd.frac.max())}
hum = [v for v in N["sc"].values() if v["species"] == "human"]
mou = [v for v in N["sc"].values() if v["species"] == "mouse"]
stel = ct[(ct.species == "mouse") & (ct.gene == "ANO1") & ct.cell_type.str.contains("stellate")]
N["sc_summary"] = {"human_min_pct": min(v["pct_ANO1"] for v in hum), "human_max_pct": max(v["pct_ANO1"] for v in hum),
                   "human_clcn2_max_pct": max(v["pct_CLCN2"] for v in hum),
                   "mouse_max_pct": max(v["pct_ANO1"] for v in mou), "mouse_cells": sum(v["n_cells"] for v in mou),
                   "mouse_n_positive": int(round(sum(v["pct_ANO1"] * v["n_cells"] / 100 for v in mou))),
                   "mouse_clcn2_min_pct": min(v["pct_CLCN2"] for v in mou),
                   "mouse_clcn2_max_pct": max(v["pct_CLCN2"] for v in mou),
                   "mouse_stellate_pct": float(100 * stel.frac.iloc[0]), "mouse_stellate_n": int(stel.n_cells.iloc[0])}
hct_h = ct[(ct.species == "human") & (ct.gene == "ANO1") & (ct.n_cells >= 100)]
N["sc_top_cell_type"] = {ds: d.sort_values("frac", ascending=False).cell_type.iloc[0] for ds, d in hct_h.groupby("dataset")}

with open(AN / "numbers.json", "w") as fh:
    json.dump(N, fh, indent=1, sort_keys=True)
print(json.dumps(N, indent=1, sort_keys=True))
