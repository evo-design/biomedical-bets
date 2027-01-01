"""Step 7. Collect every number shown on the page into numbers.json (reads results/ only)."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import json

import numpy as np
import pandas as pd

from common import A, RES

N = {}


def put(k, v):
    if isinstance(v, (np.integer,)):
        v = int(v)
    elif isinstance(v, (np.floating, float)):
        v = float(v)
    N[k] = v


# ---------------- SC-islet grafts and co-culture
T = pd.read_csv(RES / "scislet_graft_test.tsv", sep="\t", index_col=0)["value"]
for k in ["n_infiltrated_grafts", "n_infiltrated_with_scbeta", "n_control_grafts", "n_control_zero", "n_cocult", "n_alone",
          "scbeta_cells_inf_min", "scbeta_cells_inf_max"]:
    put(f"graft_{k}", int(float(T[k])))
for k in ["infiltrated_min", "infiltrated_max", "infiltrated_median", "control_median", "control_max", "mw_p_one_sided",
          "loo_p_max", "mw_p_strict", "strict_inf_min", "strict_inf_max", "frac_pos_inf_min", "frac_pos_inf_max",
          "frac_pos_ctl_max", "ambient_inf_min", "ambient_inf_max", "obs_over_ambient_min", "obs_over_ambient_max",
          "immune_gbp1_inf_min", "immune_gbp1_inf_max", "ins_share_inf_min", "ins_share_inf_max", "cocult_min",
          "cocult_max", "alone_max", "cocult_frac_pos_min", "cocult_frac_pos_max", "gbp1_over_cd274_inf_min",
          "gbp1_over_cd274_inf_max", "gbp1_over_cd274_co_min", "gbp1_over_cd274_co_max", "cd274_inf_min",
          "cd274_inf_max", "cd274_co_min", "cd274_co_max"]:
    put(f"graft_{k}", float(T[k]))
S = pd.read_csv(RES / "scislet_by_sample.tsv", sep="\t")
alone = S[(S.gse == "GSE200084") & (S.sample_type == "SCb")].sort_values("title")
put("alone_24h_cpm", alone.GBP1_cpm.iloc[0])
put("alone_48h_cpm", alone.GBP1_cpm.iloc[1])
put("graft_control_median_pct_of_infiltrated_median", 100 * float(T["control_median"]) / float(T["infiltrated_median"]))
inf = S[(S.gse == "GSE200083") & (S.infiltration == "Yes") & (S.n_scbeta >= 5)]
put("graft_infiltrated_ambient_pct_max", float((100 * inf.GBP1_ambient_expected_cpm / inf.GBP1_cpm).max()))

W = pd.read_csv(RES / "scislet_genomewide.tsv", sep="\t", index_col=0)
put("graft_n_genes_tested", int(W.graft_tested.sum()))
put("cocult_n_genes_tested", int(W.cocult_tested.sum()))
for g_ in ["GBP1", "PSMB9", "BST2", "IFI27", "CXCL10"]:
    put(f"graft_rank_{g_}", int(W.loc[g_, "graft_rank"]))
    put(f"graft_log2_{g_}", W.loc[g_, "log2_graft"])
    put(f"cocult_rank_{g_}", int(W.loc[g_, "cocult_rank"]))
    put(f"cocult_log2_{g_}", W.loc[g_, "log2_cocult"])
put("graft_fold_medians_GBP1", (W.loc["GBP1", "graft_inf_median"] + 1) / (W.loc["GBP1", "graft_ctl_median"] + 1))
put("cocult_fold_medians_GBP1", (W.loc["GBP1", "cocult_median"] + 1) / (W.loc["GBP1", "alone_median"] + 1))
put("graft_inf_median_GBP1", W.loc["GBP1", "graft_inf_median"])

# ---------------- resting adult beta cells
D = pd.read_csv(RES / "adult_beta_by_donor.tsv", sep="\t")
E = D[D.evaluable]
non = E[E.group != "HPAP type 1 diabetes"]
put("adult_n_donors_non_t1d", len(non))
put("adult_n_hpap_non_t1d", int((non.dataset == "HPAP").sum()))
put("adult_n_t2d48", int((non.dataset == "T2D48").sum()))
put("adult_max_non_t1d", non.GBP1_cpm.max())
put("adult_n_gated_cells_non_t1d", int(non.n_gated_beta.sum()))
put("adult_frac_donors_below_1cpm", float((non.GBP1_cpm < 1).mean()))
meds = non.groupby("group").GBP1_cpm.median()
put("adult_group_median_min", meds.min())
put("adult_group_median_max", meds.max())
for g, v in meds.items():
    put("adult_median_" + g.replace(" ", "_").replace("+", "pos"), v)
for g, v in non.groupby("group").size().items():
    put("adult_n_" + g.replace(" ", "_").replace("+", "pos"), int(v))
h20 = D.set_index("donor").loc["HPAP020"]
put("hpap020_cpm", h20.GBP1_cpm)
put("hpap020_cells", int(h20.n_gated_beta))
put("hpap020_umis", int(h20.GBP1_umis))
put("hpap020_hla_e_cpm", h20["HLA-E_cpm"])
put("hpap020_over_max_non_t1d", h20.GBP1_cpm / non.GBP1_cpm.max())
put("hpap_nd_hla_e_median", E[E.group == "HPAP no diabetes"]["HLA-E_cpm"].median())
h21 = D.set_index("donor").loc["HPAP021"]
put("hpap021_labelled", int(h21.n_labelled_beta))
put("hpap021_gated", int(h21.n_gated_beta))
put("adult_n_t1d_evaluable", int((E.group == "HPAP type 1 diabetes").sum()))

# ---------------- adult beta cells, single stimuli (GSE237448)
F = pd.read_csv(RES / "maestas_folds.tsv", sep="\t")
R = pd.read_csv(RES / "maestas_beta_by_condition.tsv", sep="\t")
G = F[F.gene == "GBP1"]
put("maestas_n_patients", int(G.patient.nunique()))
for c in ["IFNG", "IL1BIFNG", "CM", "TNFA", "IL1B", "TG", "BFA"]:
    v = G[G.condition == c]
    put(f"maestas_{c}_fold_min", v.fold.min())
    put(f"maestas_{c}_fold_median", v.fold.median())
    put(f"maestas_{c}_fold_max", v.fold.max())
    put(f"maestas_{c}_n", len(v))
    if c != "IFNG":
        put(f"maestas_{c}_pct_of_ifng_min", v.pct_of_ifng.min())
        put(f"maestas_{c}_pct_of_ifng_max", v.pct_of_ifng.max())
        put(f"maestas_{c}_pct_of_ifng_median", v.pct_of_ifng.median())
    v_no_p3 = v[v.patient != "P3"]
    put(f"maestas_{c}_fold_min_without_P3", v_no_p3.fold.min())
    put(f"maestas_{c}_fold_max_without_P3", v_no_p3.fold.max())
ctrl = R[(R.condition == "CTRL") & R.evaluable]
put("maestas_ctrl_cpm_min", ctrl.GBP1_cpm.min())
put("maestas_ctrl_cpm_max", ctrl.GBP1_cpm.max())
ifng = R[(R.condition == "IFNG") & R.evaluable]
put("maestas_ifng_cpm_min", ifng.GBP1_cpm.min())
put("maestas_ifng_cpm_max", ifng.GBP1_cpm.max())
put("maestas_beta_cells_min", int(R[R.evaluable].n_beta.min()))
put("maestas_beta_cells_max", int(R[R.evaluable].n_beta.max()))
put("maestas_n_pseudobulks_evaluable", int(R.evaluable.sum()))
for g_ in ["HSPA5", "DDIT3", "STAT1", "CXCL10"]:
    for c in ["TG", "BFA", "IFNG", "TNFA"]:
        v = F[(F.gene == g_) & (F.condition == c)]
        put(f"maestas_{g_}_{c}_fold_min", v.fold.min())
        put(f"maestas_{g_}_{c}_fold_max", v.fold.max())
        put(f"maestas_{g_}_{c}_fold_median", v.fold.median())

# ---------------- bulk islets
B = pd.read_csv(RES / "bulk_islets.tsv", sep="\t")


def b(ds, contrast, g_, col):
    return B[(B.dataset == ds) & (B.contrast == contrast) & (B.gene == g_)][col].iloc[0]


c1 = "cytokines vs vehicle"
for g_ in ["GBP1", "CXCL10", "CXCL9", "IDO1"]:
    put(f"gse310965_{g_}_log2fc", b("GSE310965", c1, g_, "log2fc"))
    put(f"gse310965_{g_}_rank", int(b("GSE310965", c1, g_, "rank")))
put("gse310965_GBP1_q", b("GSE310965", c1, "GBP1", "q"))
put("gse310965_GBP1_n_up", int(b("GSE310965", c1, "GBP1", "n_up")))
put("gse310965_n", int(b("GSE310965", c1, "GBP1", "n")))
put("gse310965_n_genes", int(b("GSE310965", c1, "GBP1", "n_genes")))
put("gse310965_GBP1_fold", 2 ** b("GSE310965", c1, "GBP1", "log2fc"))
for lab, key in [("high-dose cytokines vs untreated", "hi"), ("all cytokine arms vs untreated", "all")]:
    put(f"gse205853_{key}_log2fc", b("GSE205853", lab, "GBP1", "log2fc"))
    put(f"gse205853_{key}_p", b("GSE205853", lab, "GBP1", "p"))
put("gse205853_n", int(b("GSE205853", "high-dose cytokines vs untreated", "GBP1", "n")))
put("gse205853_hi_fold", 2 ** b("GSE205853", "high-dose cytokines vs untreated", "GBP1", "log2fc"))
tg, cy = "thapsigargin vs DMSO", "IL-1beta + IFN-gamma vs untreated"
for g_ in ["GBP1", "CXCL10", "GBP5", "STAT1", "HSPA5", "DDIT3", "CD274"]:
    put(f"gse251911_tg_{g_}_fold", b("GSE251911", tg, g_, "fold"))
    put(f"gse251911_tg_{g_}_p", b("GSE251911", tg, g_, "p"))
put("gse251911_tg_GBP1_rank", int(b("GSE251911", tg, "GBP1", "rank")))
put("gse251911_tg_n_genes", int(b("GSE251911", tg, "GBP1", "n_genes")))
put("gse251911_tg_n", int(b("GSE251911", tg, "GBP1", "n")))
put("gse251911_tg_GBP1_n_up", int(b("GSE251911", tg, "GBP1", "n_up")))
put("gse251911_tg_log2fc", b("GSE251911", tg, "GBP1", "log2fc"))
put("gse251911_cyt_GBP1_fold", b("GSE251911", cy, "GBP1", "fold"))
put("gse251911_cyt_GBP1_rank", int(b("GSE251911", cy, "GBP1", "rank")))
put("gse251911_cyt_n_genes", int(b("GSE251911", cy, "GBP1", "n_genes")))
put("gse251911_cyt_n", int(b("GSE251911", cy, "GBP1", "n")))
dm, tgm = b("GSE251911", tg, "GBP1", "ctrl_mean_cpm"), b("GSE251911", tg, "GBP1", "trt_mean_cpm")
un, cym = b("GSE251911", cy, "GBP1", "ctrl_mean_cpm"), b("GSE251911", cy, "GBP1", "trt_mean_cpm")
put("gse251911_dmso_cpm", dm)
put("gse251911_tg_cpm", tgm)
put("gse251911_untreated_cpm", un)
put("gse251911_cyt_cpm", cym)
# Thapsigargin and its DMSO control as a share of the cytokine level, over the donors profiled in both experiments
# (the ER-stress and cytokine experiments are separate count matrices; means of per-sample CPM).
PD = pd.read_csv(RES / "bulk_gbp1_per_donor.tsv", sep="\t", dtype={"donor": str})
pd_tg = PD[PD.dataset == f"GSE251911 {tg}"].set_index("donor")
pd_cy = PD[PD.dataset == f"GSE251911 {cy}"].set_index("donor")
shared = sorted(set(pd_tg.index) & set(pd_cy.index))
if len(shared) != len(pd_tg):
    raise SystemExit(f"thapsigargin donors missing from the cytokine experiment: {sorted(set(pd_tg.index) - set(shared))}")
cy_shared = pd_cy.loc[shared, "trt"].mean()
put("gse251911_shared_donors_n", len(shared))
put("gse251911_tg_pct_of_cyt_shared", 100 * pd_tg.loc[shared, "trt"].mean() / cy_shared)
put("gse251911_dmso_pct_of_cyt_shared", 100 * pd_tg.loc[shared, "ctrl"].mean() / cy_shared)

# ---------------- viral stimuli
V = pd.read_csv(RES / "viral_beta.tsv", sep="\t")
V48 = V[(V.time == "48 h") & V.evaluable]
full = [p for p, g in V48.groupby("patient") if set(g.condition) == {"control", "poly(I:C)", "CVB3"}]
V48 = V48[V48.patient.isin(full)]
put("viral_n_patients", len(full))
for c, k in [("control", "ctrl"), ("poly(I:C)", "pic"), ("CVB3", "cvb3")]:
    v = V48[V48.condition == c]
    put(f"viral_{k}_cpm_min", v.GBP1_cpm.min())
    put(f"viral_{k}_cpm_max", v.GBP1_cpm.max())
P = V48.pivot(index="patient", columns="condition", values="GBP1_cpm")
ratio = P["poly(I:C)"] / P["control"]
put("viral_pic_ratio_min", ratio.min())
put("viral_pic_ratio_max", ratio.max())
put("viral_beta_cells_min", int(V48.n_beta.min()))
put("viral_beta_cells_max", int(V48.n_beta.max()))
St = V48.pivot(index="patient", columns="condition", values="STAT1_cpm")
sr = St["poly(I:C)"] / St["control"]
put("viral_pic_stat1_ratio_min", sr.min())
put("viral_pic_stat1_ratio_max", sr.max())

# ---------------- locus selection
L = pd.read_csv(RES / "locus_selection.tsv", sep="\t", index_col=0)
put("select_n_candidates", len(L))
put("select_n_quiet", int(L.quiet_at_rest.sum()))
put("select_n_passing", int(L.passes.sum()))
put("select_rank_GBP1", int(L.loc["GBP1", "rank_among_passing"]))
put("select_passing", ";".join(L.index[L.passes]))
for g_ in ["GBP1", "PSMB9", "BST2", "PLAAT4", "CXCL10"]:
    put(f"select_adult_max_group_median_{g_}", L.loc[g_, "adult_max_group_median"])
    put(f"select_adult_max_donor_{g_}", L.loc[g_, "adult_max_donor"])
    put(f"select_loeuf_{g_}", L.loc[g_, "LOEUF"])

out = A / "numbers.json"
out.write_text(json.dumps(N, indent=1, sort_keys=True) + "\n")
print(f"wrote {out} ({len(N)} values)")
