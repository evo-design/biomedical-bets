"""Collect every number shown on the page into numbers.json (rounded as displayed)."""
import json

import numpy as np
import pandas as pd

from common import AN, HUMAN, ORTH_FILE, RES


def r(x, nd):
    return float(round(float(x), nd))


def sig(x, n=2):
    """Round to n significant figures."""
    x = float(x)
    if x == 0:
        return 0.0
    return float(round(x, -int(np.floor(np.log10(abs(x)))) + n - 1))


N = {}

# --- Cardoso-Moreira adult testis and development
cm = pd.read_csv(RES / "cm_adult_testis_summary.tsv", sep="\t").pivot(index="species", columns="gene",
                                                                     values="median_rpkm")
n_ad = pd.read_csv(RES / "cm_adult_testis_summary.tsv", sep="\t").groupby("species").n.first()
N["cm_adult"] = {sp: {"n": int(n_ad[sp]), "IL13RA2_rpkm": sig(cm.at[sp, "IL13RA2"], 3),
                      "DDX4_rpkm": sig(cm.at[sp, "DDX4"], 3),
                      "IL13RA2_per_DDX4": sig(cm.at[sp, "IL13RA2"] / cm.at[sp, "DDX4"], 2)} for sp in cm.index}
h = cm.at["human", "IL13RA2"]
N["cm_fold"] = {f"human_{sp}": sig(h / cm.at[sp, "IL13RA2"], 2) for sp in ("macaque", "rabbit", "mouse", "rat", "opossum")}
st = pd.read_csv(RES / "cm_testis_stages.tsv", sep="\t")
N["cm_stage"] = {}
for sp, d in st.groupby("species"):
    v = d.set_index("stage").IL13RA2_median_rpkm
    rec = {"max_rpkm": sig(v.max(), 2), "max_stage": v.idxmax(), "n_stages": int(len(d))}
    if (~d.prenatal).any() and d.prenatal.any():
        rec["prenatal_max_rpkm"] = sig(d[d.prenatal].IL13RA2_median_rpkm.max(), 2)
        rec["prenatal_min_rpkm"] = sig(d[d.prenatal].IL13RA2_median_rpkm.min(), 2)
    rec["adult_min_rpkm"] = sig(d[d.adult].IL13RA2_median_rpkm.min(), 2)
    rec["adult_max_rpkm"] = sig(d[d.adult].IL13RA2_median_rpkm.max(), 2)
    if sp in ("human", "macaque"):
        pre_adult = d[(~d.prenatal) & (~d.adult)]
        rec["postnatal_juvenile"] = {s: sig(x, 2) for s, x in zip(pre_adult.stage, pre_adult.IL13RA2_median_rpkm)}
    if sp == "rat":
        rec["by_stage"] = {s: sig(x, 2) for s, x in v.items()}
    N["cm_stage"][sp] = rec
# single-sample maxima behind the stage medians
cs = pd.read_csv(RES / "cm_testis_samples.tsv", sep="\t")
cs = cs[cs.gene == "IL13RA2"].merge(st[["species", "stage", "prenatal"]], on=["species", "stage"], how="left",
                                    validate="many_to_one")
if cs.prenatal.isna().any():
    raise SystemExit("samples without a stage row")
N["cm_sample_max"] = {"human_prenatal": sig(cs[(cs.species == "human") & cs.prenatal].rpkm.max(), 2),
                      "mouse_all": sig(cs[cs.species == "mouse"].rpkm.max(), 2)}
# rabbit adult samples by stage, with germ-cell DDX4 (the day-84 testis carries little germ-cell RNA)
ra = pd.read_csv(RES / "cm_testis_samples.tsv", sep="\t")
ra = ra[(ra.species == "rabbit") & ra.adult]
if ra.groupby(["stage", "gene"]).size().max() != 1:
    raise SystemExit("expected one rabbit sample per adult stage")
N["cm_rabbit_adult"] = {s: {g: sig(x, 3) for g, x in zip(d.gene, d.rpkm)} for s, d in ra.groupby("stage")}

# --- GTEx and rat BodyMap
gt = pd.read_csv(RES / "gtex_testis.tsv", sep="\t")
gc = pd.read_csv(RES / "gtex_testis_correlation.tsv", sep="\t").iloc[0]
med = pd.read_csv(RES / "gtex_tissue_medians.tsv", sep="\t").sort_values("IL13RA2", ascending=False)
rb = pd.read_csv(RES / "ratbodymap_testis.tsv", sep="\t")
rad = rb[rb.age_weeks >= 6]
N["gtex"] = {"testis_n": int(len(gt)), "testis_IL13RA2": sig(gt.IL13RA2.median(), 3),
             "testis_DDX4": sig(gt.DDX4.median(), 3), "spearman_IL13RA2_DDX4": r(gc.spearman, 2),
             "IL13RA2_per_DDX4": sig(gt.IL13RA2.median() / gt.DDX4.median(), 2),
             "n_tissues": int(len(med)),
             "top_tissues": {t: sig(x, 3) for t, x in zip(med.tissue.head(6), med.IL13RA2.head(6))}}
N["rat_bodymap"] = {"adult_n": int(len(rad)), "adult_IL13RA2": sig(rad.IL13RA2.median(), 3),
                    "adult_DDX4": sig(rad.DDX4.median(), 3),
                    "IL13RA2_per_DDX4": sig(rad.IL13RA2.median() / rad.DDX4.median(), 2),
                    "by_age": {int(a): sig(x, 2) for a, x in rb.groupby("age_weeks").IL13RA2.median().items()},
                    "n_by_age": {int(a): int(x) for a, x in rb.groupby("age_weeks").size().items()},
                    "n_total": int(len(rb)),
                    "fold_gtex_over_rat": sig(gt.IL13RA2.median() / rad.IL13RA2.median(), 2),
                    "fold_gtex_over_rat_2wk": sig(gt.IL13RA2.median() / rb[rb.age_weeks == 2].IL13RA2.median(), 2)}

# rat BodyMap adults without the 104-week rats, whose testes have lost most germ-cell RNA
ry, ro = rb[(rb.age_weeks >= 6) & (rb.age_weeks < 104)], rb[rb.age_weeks == 104]
N["rat_bodymap"]["adult_6_21wk"] = {"n": int(len(ry)), "IL13RA2": sig(ry.IL13RA2.median(), 3),
                                    "fold_gtex_over_rat": sig(gt.IL13RA2.median() / ry.IL13RA2.median(), 2),
                                    "DDX4_min": sig(ry.DDX4.min(), 2), "DDX4_max": sig(ry.DDX4.max(), 2)}
N["rat_bodymap"]["aged_104wk_DDX4_max"] = sig(ro.DDX4.max(), 2)
# 21-week rats only (the source study's adult stage; 6 weeks is its adolescent stage)
r21 = rb[rb.age_weeks == 21]
N["rat_bodymap"]["adult_21wk"] = {"n": int(len(r21)), "IL13RA2": sig(r21.IL13RA2.median(), 3),
                                  "fold_gtex_over_rat": sig(gt.IL13RA2.median() / r21.IL13RA2.median(), 2),
                                  "IL13RA2_per_DDX4": sig(r21.IL13RA2.median() / r21.DDX4.median(), 2)}

# --- Brawand (Expression Atlas) and Merkin
b = pd.read_csv(RES / "brawand_testis.tsv", sep="\t")
N["brawand"] = {}
for sp, d in b.groupby("species"):
    d = d.set_index("gene")
    N["brawand"][sp] = {"IL13RA2_median": float(d.at["IL13RA2", "fpkm_median"]),
                        "IL13RA2_min": float(d.at["IL13RA2", "fpkm_min"]),
                        "IL13RA2_max": float(d.at["IL13RA2", "fpkm_max"]),
                        "DDX4_median": float(d.at["DDX4", "fpkm_median"]),
                        "IL13RA2_per_DDX4": sig(d.at["IL13RA2", "fpkm_median"] / d.at["DDX4", "fpkm_median"], 2)}
mk = pd.read_csv(RES / "merkin_testis.tsv", sep="\t").pivot_table(index=["species", "individual"], columns="gene",
                                                                   values="fpkm")
N["merkin"] = {}
for sp, d in mk.groupby(level=0):
    N["merkin"][sp] = {"n": int(len(d)), "IL13RA2_median": sig(d.IL13RA2.median(), 3),
                       "IL13RA2_values": [sig(x, 2) for x in sorted(d.IL13RA2)],
                       "DDX4_median": sig(d.DDX4.median(), 3),
                       "IL13RA2_per_DDX4": sig(d.IL13RA2.median() / d.DDX4.median(), 2)}

# --- Germ-cell-normalized ratios: human over each other species within each dataset
gr = []
for ds, vals in [("Cardoso-Moreira", {s: N["cm_adult"][s]["IL13RA2_per_DDX4"] for s in N["cm_adult"]}),
                 ("Brawand", {s: N["brawand"][s]["IL13RA2_per_DDX4"] for s in N["brawand"]}),
                 ("Merkin", {("macaque" if s == "rhesus" else s): N["merkin"][s]["IL13RA2_per_DDX4"] for s in N["merkin"]}),
                 ("GTEx", {"human": N["gtex"]["IL13RA2_per_DDX4"]}),
                 ("Rat BodyMap", {"rat": N["rat_bodymap"]["IL13RA2_per_DDX4"]})]:
    for sp, v in vals.items():
        gr.append(dict(dataset=ds, species=sp, IL13RA2_per_DDX4=v))
G = pd.DataFrame(gr)
G.to_csv(RES / "germ_cell_ratios.tsv", sep="\t", index=False)
cmr = {s: cm.at[s, "IL13RA2"] / cm.at[s, "DDX4"] for s in cm.index}
N["germ_ratio_fold"] = {"cm_human_over_macaque": sig(cmr["human"] / cmr["macaque"], 2),
                        "cm_human_over_mouse": sig(cmr["human"] / cmr["mouse"], 2),
                        "cm_human_over_rat": sig(cmr["human"] / cmr["rat"], 2)}
bh, bm = N["brawand"]["human"], N["brawand"]["macaque"]
N["germ_ratio_fold"]["brawand_human_over_macaque"] = sig((bh["IL13RA2_median"] / bh["DDX4_median"])
                                                         / (bm["IL13RA2_median"] / bm["DDX4_median"]), 2)
N["germ_ratio_fold"]["gtex_over_merkin_rhesus"] = sig((gt.IL13RA2.median() / gt.DDX4.median())
                                                      / (mk.loc["rhesus"].IL13RA2.median() / mk.loc["rhesus"].DDX4.median()), 2)

# --- HPA single-cell types
hp = pd.read_csv(RES / "hpa_cell_types.tsv", sep="\t").set_index("Cell type")
cells = ["undifferentiated spermatogonia", "differentiating spermatogonia", "early primary spermatocytes",
         "late primary spermatocytes", "early spermatids", "late spermatids", "sertoli cells", "leydig cells",
         "peritubular myoid cells", "epididymal basal cells"]
N["hpa"] = {c: {"IL13RA2": sig(hp.at[c, "IL13RA2"], 3), "DDX4": sig(hp.at[c, "DDX4"], 3)} for c in cells if c in hp.index}
N["hpa_n_cell_types"] = int(len(hp))

# --- Protein identity of the one-to-one orthologs to human IL13Rα2 (Ensembl 75)
N["ortholog_identity_pct"] = {}
ot = pd.read_csv(RES / "il13ra2_orthologs.tsv", sep="\t", dtype=str)
for sp in ORTH_FILE:
    t = ot[ot.species == sp]
    row = t[(t.hs == HUMAN["IL13RA2"]) & (t["type"] == "ortholog_one2one")]
    if len(row) != 1:
        raise SystemExit(f"orthologs: expected one IL13RA2 row for {sp}, found {len(row)}")
    N["ortholog_identity_pct"][sp] = int(round(float(row.pid.iloc[0])))

json.dump(N, open(AN / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(N, indent=1, sort_keys=True))
