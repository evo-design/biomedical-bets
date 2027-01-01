#!/usr/bin/env python3
"""Collect every displayed statistic for fignl1-nbn-mouse into numbers.json."""
import json
import pandas as pd

from common import HERE, RES, THRESH

dm = pd.read_csv(RES / "depmap24q4_summary.tsv", sep="\t")
d26 = pd.read_csv(RES / "depmap26q1_calibrated.tsv", sep="\t").set_index("gene")
sg = pd.read_csv(RES / "sanger_summary.tsv", sep="\t").set_index("gene")
hm = pd.read_csv(RES / "humagne2d_summary.tsv", sep="\t").set_index("gene")
ng = pd.read_csv(RES / "nextgen_organoids_vs_2d.tsv", sep="\t").set_index("gene")
tko = pd.read_csv(RES / "tko_mouse_vs_human.tsv", sep="\t")
gw = pd.read_csv(RES / "tko_genomewide_medians.tsv", sep="\t")
ind = pd.read_csv(RES / "mouse_independent_lines.tsv", sep="\t").set_index("line")
law = pd.read_csv(RES / "mouse_lawson_last.tsv", sep="\t").set_index("line")
h_lines = pd.read_csv(RES / "human_tko_lines.tsv", sep="\t")
orth = pd.read_csv(RES / "orthology_summary.tsv", sep="\t").iloc[0]


def dm_row(g, grp="all"):
    return dm[(dm.gene == g) & (dm.group == grp)].iloc[0]


def tko_row(g, subset="all_24"):
    return tko[(tko.gene == g) & (tko.human_set == subset)].iloc[0]


def gw_row(g):
    return gw[gw.symbol == g].iloc[0]


N = {
    "threshold": THRESH,
    "n_mouse_lawson_lines": int(len(law)),
    "n_human_tko_lines": int(len(h_lines)),
    "n_human_tko_carcinoma_sarcoma": int((h_lines.group == "carcinoma_sarcoma").sum()),
    "n_human_tko_gbm_ns": int((h_lines.group == "GBM_NS").sum()),
    "n_human_tko_noncancer": int((h_lines.group == "noncancer").sum()),
    "n_depmap24q4_lines": int(dm_row("FIGNL1", "all")["n_lines"]),
    "n_depmap24q4_tp53_wt": int(dm_row("FIGNL1", "TP53_WT")["n_lines"]),
    "n_depmap26q1_lines": int(d26.loc["FIGNL1", "n_lines"]),
    "n_sanger_lines": int(sg.loc["FIGNL1", "n_lines"]),
    "n_humagne_screens": int(hm.loc["FIGNL1", "n_screens"]),
    "n_humagne_lines": int(hm.loc["FIGNL1", "n_lines"]),
    "n_nextgen_organoids": int(ng.loc["FIGNL1", "OrganoidsN"]),
    "n_nextgen_adherent": int(ng.loc["FIGNL1", "AdherentN"]),
    "n_mouse_independent_lines": int(len(ind)),
    "n_tko_genomewide_orthologs": int(len(gw)),
    "n_mgi_one_to_one_pairs": int(orth["n_one_to_one_pairs"]),
}
assert N["n_tko_genomewide_orthologs"] == int(orth["n_tko_genomewide_overlap"])

# Human TKO screen quality: share of nonessential control genes at or above 0.5, glioblastoma stem-cell screens
# against all other screens
hq = pd.read_csv(RES / "human_tko_qc.tsv", sep="\t")
for grp, sel in (("gbm_ns", hq.group == "GBM_NS"), ("other", hq.group != "GBM_NS")):
    N[f"tko_qc_{grp}_n_screens"] = int(sel.sum())
    N[f"tko_qc_{grp}_ref_n_frac_min_pct"] = round(100 * float(hq[sel].ref_n_frac_ge_0p5.min()), 1)
    N[f"tko_qc_{grp}_ref_n_frac_max_pct"] = round(100 * float(hq[sel].ref_n_frac_ge_0p5.max()), 1)

# Humagne unique constructs per gene (the same for every tracked gene)
n_cons = sorted(set(hm["n_constructs"].astype(int)))
assert len(n_cons) == 1, f"Humagne construct counts differ across tracked genes: {n_cons}"
N["humagne_n_constructs_per_gene"] = n_cons[0]

# Per-gene summaries across all platforms
for g in ["FIGNL1", "NBN", "RAD50", "MRE11", "FIRRM", "RNASEH2A", "RNASEH2B", "RNASEH2C", "RNASEH1", "XRCC5", "XRCC6",
          "AFG3L2"]:
    k = g.lower()
    tr = tko_row(g, "all_24")
    tr_cs = tko_row(g, "carcinoma_sarcoma_10")
    dr = dm_row(g, "all")
    dr_p53 = dm_row(g, "TP53_WT")

    N[f"tko_{k}_mouse_n_dep"] = int(tr["mouse_n_ge_0p5"])
    N[f"tko_{k}_mouse_median"] = round(float(tr["mouse_median"]), 4)
    N[f"tko_{k}_mouse_min"] = round(float(tr["mouse_min"]), 4)
    N[f"tko_{k}_mouse_max"] = round(float(tr["mouse_max"]), 4)
    N[f"tko_{k}_mouse_mean2_median"] = round(float(tr["mouse_mean2_median"]), 4)
    N[f"tko_{k}_mouse_mean2_n_dep"] = int(tr["mouse_mean2_n_ge_0p5"])
    N[f"tko_{k}_human_n_dep"] = int(tr["human_n_ge_0p5"])
    N[f"tko_{k}_human_n"] = int(tr["human_n"])
    N[f"tko_{k}_human_median"] = round(float(tr["human_median"]), 4)
    N[f"tko_{k}_fisher_p"] = float(f"{tr['fisher_p']:.4g}")
    N[f"tko_{k}_fisher_p_mean2"] = float(f"{tr['fisher_p_mean2']:.4g}")
    N[f"tko_{k}_cs_human_n_dep"] = int(tr_cs["human_n_ge_0p5"])
    N[f"tko_{k}_cs_human_median"] = round(float(tr_cs["human_median"]), 4)
    N[f"tko_{k}_cs_fisher_p"] = float(f"{tr_cs['fisher_p']:.4g}")
    if (gw.symbol == g).any():  # genome-wide table needs all 6 mouse lines and >= 80% of human lines
        gr = gw_row(g)
        N[f"tko_{k}_gap"] = round(float(gr["gap_mouse_minus_human"]), 4)
        N[f"tko_{k}_gw_rank"] = int(gr["rank_mouse_over_human"])

    N[f"dm24_{k}_n_dep"] = int(dr["n_dep_ge_0p5"])
    N[f"dm24_{k}_frac_dep"] = round(float(dr["frac_dep_ge_0p5"]), 4)
    N[f"dm24_{k}_median_neg_chronos"] = round(float(dr["median_neg_chronos"]), 4)
    N[f"dm24_{k}_tp53wt_frac_dep"] = round(float(dr_p53["frac_dep_ge_0p5"]), 4)
    N[f"dm24_{k}_tp53wt_n_dep"] = int(dr_p53["n_dep_ge_0p5"])

    N[f"dm26_{k}_n_dep"] = int(d26.loc[g, "n_ge_0p5"])
    N[f"dm26_{k}_frac_dep"] = round(float(d26.loc[g, "frac_ge_0p5"]), 4)
    N[f"dm26_{k}_median"] = round(float(d26.loc[g, "median_scaled"]), 4)

    N[f"sanger_{k}_n_dep"] = int(sg.loc[g, "n_ge_0p5"])
    N[f"sanger_{k}_frac_dep"] = round(float(sg.loc[g, "frac_ge_0p5"]), 4)
    N[f"sanger_{k}_median"] = round(float(sg.loc[g, "median_scaled"]), 4)

    N[f"humagne_{k}_n_dep"] = int(hm.loc[g, "n_ge_0p5"])
    N[f"humagne_{k}_frac_dep"] = round(float(hm.loc[g, "frac_ge_0p5"]), 4)
    N[f"humagne_{k}_median"] = round(float(hm.loc[g, "median_scaled"]), 4)

    if g in ng.index:
        N[f"nextgen_{k}_org_mean"] = round(float(ng.loc[g, "OrganoidsMean"]), 4)
        N[f"nextgen_{k}_2d_mean"] = round(float(ng.loc[g, "AdherentMean"]), 4)
        N[f"nextgen_{k}_fdr"] = float(f"{ng.loc[g, 'MannWhitneyFDR']:.3g}")

# Matched-lineage ranges in DepMap 24Q4 for FIGNL1 and NBN
for g in ["FIGNL1", "NBN"]:
    sub = dm[(dm.gene == g) & (dm.group.isin(["Bowel", "Breast", "Kidney", "Skin_melanoma"]))]
    N[f"dm24_{g.lower()}_matched_lineage_max_frac"] = round(float(sub["frac_dep_ge_0p5"].max()), 4)
    N[f"dm24_{g.lower()}_matched_lineage_min_frac"] = round(float(sub["frac_dep_ge_0p5"].min()), 4)

# Independent mouse lines for FIGNL1 and NBN
for g in ["FIGNL1", "NBN"]:
    k = g.lower()
    N[f"mouse_indep_{k}_n_dep"] = int((ind[g] >= THRESH).sum())
    for ln in ind.index:
        slug_ln = ln.lower().replace("/", "").replace(" ", "_").replace(".", "")
        N[f"mouse_indep_{k}_{slug_ln}"] = round(float(ind.loc[ln, g]), 4)

# Lawson mTKO lines at their earlier time point alone (the main comparison uses the final time point)
ms = pd.read_csv(RES / "mouse_scaled_scores.tsv", sep="\t")
early = ms[(ms.panel == "Lawson_mTKO") & (~ms.is_last.astype(bool))]
assert early.line.nunique() == len(early) == len(law), "expected one earlier screen per Lawson line"
for g in ["FIGNL1", "NBN"]:
    k = g.lower()
    N[f"tko_{k}_mouse_early_n_dep"] = int((early[g] >= THRESH).sum())
    N[f"tko_{k}_mouse_early_min"] = round(float(early[g].min()), 2)
    N[f"tko_{k}_mouse_early_max"] = round(float(early[g].max()), 2)
    N[f"tko_{k}_mouse_early_n_0p4_to_0p5"] = int(((early[g] >= 0.4) & (early[g] < THRESH)).sum())

out = HERE / "numbers.json"
out.write_text(json.dumps(N, indent=2, sort_keys=True) + "\n")
print(f"wrote {len(N)} values to {out}")
