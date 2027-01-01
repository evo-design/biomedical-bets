"""Step 7. Collect every number shown on the page into numbers.json (values computed here from results/)."""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
import pandas as pd

from common import A, RES


def f(x):
    return None if x is None or (isinstance(x, float) and np.isnan(x)) else float(x)


def rng(s):
    s = pd.Series(s).dropna()
    return {"min": f(s.min()), "max": f(s.max()), "median": f(s.median()), "mean": f(s.mean()), "n": int(len(s))}


N = {}

# ------------------------------------------------------------------ grafts and co-culture (GSE200083, GSE200084)
G = pd.read_csv(RES / "graft_by_class.tsv", sep="\t")
T = pd.read_csv(RES / "graft_tests.tsv", sep="\t")
beta = G[G.cls == "beta"].set_index("gsm")
clean = G[G.cls == "beta_clean"].set_index("gsm")
ctrl = beta[beta.group == "graft_control"]
inf_all = beta[beta.group == "graft_infiltrated"]
inf = inf_all[inf_all.n_cells > 0]
mw = T[T.test == "graft_mwu"].iloc[0]
rule = T[T.test == "per_cell_rule_graft"]
rs = T[T.test == "per_cell_rule_summary"].iloc[0]
lo = T[T.test == "loose_qc_medians"].iloc[0]
cp = T[T.test == "il18bp_pos_gbp1_pos"].iloc[0]
imm_inf = G[(G.group == "graft_infiltrated") & (G.cls == "immune")]
endo_inf = G[(G.group == "graft_infiltrated") & (G.cls == "endocrine_other") & (G.n_cells > 0)]
co = beta[beta.group == "coculture"]
al = beta[beta.group == "alone"]
imm_co = G[(G.group == "coculture") & (G.cls == "immune")]
N["grafts"] = {
    "n_control": int(len(ctrl)), "n_infiltrated": int(len(inf_all)), "n_infiltrated_with_beta": int(len(inf)),
    "n_infiltrated_without_beta": int((inf_all.n_cells == 0).sum()),
    "beta_cells_infiltrated": rng(inf.n_cells), "beta_cells_control": rng(ctrl.n_cells),
    "il18bp_umis_beta_infiltrated": rng(inf.IL18BP_umi),
    "control_median_cpm": f(mw.median_ctrl), "infiltrated_median_cpm": f(mw.median_inf),
    "control_cpm": rng(ctrl.IL18BP_cpm), "infiltrated_cpm": rng(inf.IL18BP_cpm),
    "ratio_of_medians": f(mw.median_inf / mw.median_ctrl), "ratio_of_medians_pc1": f(mw.ratio_pc1),
    "mwu_p_one_sided": f(mw.value),
    "mwu_p_leave_one_out_max": f(T[T.test == "graft_mwu_leave_one_out"].value.max()),
    "clean_cpm_infiltrated": rng(clean.loc[inf.index, "IL18BP_cpm"]),
    "clean_control_median_cpm": f(rs.ctrl_clean_median),
    "clean_fold_pc1": rng(rule.fold_clean_pc1),
    "observed_over_ambient": rng(rule.obs_over_ambient),
    "ambient_expected_cpm": rng(G[(G.group == "graft_infiltrated") & (G.cls == "beta") & (G.n_cells > 0)]
                                .IL18BP_ambient_expected_cpm),
    "positive_fraction_infiltrated": rng(rule.pos_frac),
    "positive_fraction_control_pooled": f(rs.ctrl_pos_pooled),
    "per_cell_rule_pass": int(rs.n_pass), "per_cell_rule_evaluable": int(rs.n_eval),
    "per_graft_cpm": {r.title: f(r.IL18BP_cpm) for _, r in inf.iterrows()},
    "per_graft_clean_cpm": {beta.loc[g, "title"]: f(clean.loc[g, "IL18BP_cpm"]) for g in inf.index},
    "per_graft_positive_fraction": {r.title: f(r.IL18BP_pos) for _, r in inf.iterrows()},
    "other_endocrine_cpm_infiltrated": rng(endo_inf.IL18BP_cpm),
    "immune_cpm_infiltrated": rng(imm_inf.IL18BP_cpm),
    "immune_share_of_il18bp_umis": rng(imm_inf.IL18BP_share_of_sample),
    "gbp1_beta_infiltrated_median_cpm": f(inf.GBP1_cpm.median()),
    "gbp1_over_il18bp_median": f(inf.GBP1_cpm.median() / inf.IL18BP_cpm.median()),
    "il18bp_pos_cells_infiltrated": int(cp.n_il18bp_pos), "il18bp_pos_also_gbp1_pos": int(cp.n_both),
    "loose_qc_control_median_cpm": f(lo.median_ctrl), "loose_qc_infiltrated_median_cpm": f(lo.median_inf),
    "coculture_cpm": rng(co.IL18BP_cpm), "alone_cpm": rng(al.IL18BP_cpm),
    "coculture_over_alone_means": f(co.IL18BP_cpm.mean() / al.IL18BP_cpm.mean()),
    "coculture_positive_fraction": rng(co.IL18BP_pos), "alone_positive_fraction": rng(al.IL18BP_pos),
    "coculture_immune_cpm": rng(imm_co.IL18BP_cpm),
    "immune_IL18_cpm": rng(imm_inf.IL18_cpm), "immune_IL18R1_cpm": rng(imm_inf.IL18R1_cpm),
    "immune_IL18RAP_cpm": rng(imm_inf.IL18RAP_cpm), "immune_IFNG_cpm": rng(imm_inf.IFNG_cpm),
    "immune_CD8A_cpm": rng(imm_inf.CD8A_cpm), "immune_GZMB_cpm": rng(imm_inf.GZMB_cpm),
    "beta_IL18_umis_infiltrated": int(inf.IL18_umi.sum()),
}
N["kill"] = {
    "K4_control_over_infiltrated_pct": f(100 * mw.median_ctrl / mw.median_inf),
    "K4_alone_over_coculture_pct": f(100 * al.IL18BP_cpm.max() / co.IL18BP_cpm.median()),
}

# ------------------------------------------------------------------ adult islets with IL-1beta and IFN-gamma (GSE251730)
S = pd.read_csv(RES / "adult_cytokines_by_sample.tsv", sep="\t", dtype={"prep": str})
P = pd.read_csv(RES / "adult_cytokines_pairs.tsv", sep="\t", dtype={"prep": str})
TT = pd.read_csv(RES / "adult_cytokines_test.tsv", sep="\t").iloc[0]
b = S[S.cls == "beta"]
lv = lambda arm, col="IL18BP_cpm", d=b: d[d.arm == arm].sort_values("prep")[col].tolist()
u, i18 = np.array(lv("untreated")), np.array(lv("18hr_IL-1b+IFN-g"))
pb = P[P.cls == "beta"]
N["adult_cytokines"] = {
    "n_samples": int(S.gsm.nunique()), "n_preparations": int(S.prep.nunique()),
    "n_pairs": int(TT.n_pairs), "pairs_pass": int(TT.il18bp_pass_pairs), "posctrl_pass": int(TT.posctrl_pass_pairs),
    "median_treated_cpm": f(TT.median_treated_cpm), "l2fc": {"min": f(TT.l2fc_min), "max": f(TT.l2fc_max)},
    "untreated_cpm": [f(x) for x in u], "ifng_6h_cpm": [f(x) for x in lv("6hr_IFN-g")],
    "il1b_ifng_18h_cpm": [f(x) for x in i18], "fold_18h_plain": rng(i18 / u),
    "fold_18h_pc1": rng((i18 + 1) / (u + 1)),  # same (CPM + 1) scale as the IL-1beta-alone folds
    "immune_IL18_untreated_cpm": [f(x) for x in lv("untreated", "IL18_cpm", d=S[S.cls == "immune"])],
    "untreated_pos": rng(lv("untreated", "IL18BP_pos")), "il1b_ifng_18h_pos": rng(lv("18hr_IL-1b+IFN-g", "IL18BP_pos")),
    "il1b_alone_l2fc": rng(pb[pb.arm.isin(["6hr_IL-1b", "18hr_IL-1b"])].IL18BP_l2fc),
    "il1b_alone_fold_max": f(2 ** pb[pb.arm.isin(["6hr_IL-1b", "18hr_IL-1b"])].IL18BP_l2fc.max()),
    "il1b_alone_n_ge2fold": int((pb[pb.arm.isin(["6hr_IL-1b", "18hr_IL-1b"])].IL18BP_l2fc >= 1).sum()),
    "nmma_18h_cpm": [f(x) for x in lv("18hr_IL-1b+IFN-g+NMMA")],
    "alpha_18h_cpm": [f(x) for x in lv("18hr_IL-1b+IFN-g", d=S[S.cls == "alpha"])],
    "beta_cells_per_sample": rng(b.n_cells),
}

# ------------------------------------------------------------------ single stimuli (GSE237448)
F = pd.read_csv(RES / "single_stimuli_folds.tsv", sep="\t")
B = pd.read_csv(RES / "single_stimuli_beta.tsv", sep="\t")
ss = {}
for (g, c), x in F.groupby(["gene", "condition"]):
    ss.setdefault(g, {})[c] = rng(x.fold)
ss["IL18BP_ctrl_cpm"] = rng(B[(B.condition == "CTRL") & B.evaluable].IL18BP_cpm)
ss["IL18BP_ifng_cpm"] = rng(B[(B.condition == "IFNG") & B.evaluable].IL18BP_cpm)
ss["IL18BP_tnf_pct_of_ifng"] = rng(F[(F.gene == "IL18BP") & (F.condition == "TNFA")].pct_of_ifng)
ss["IL18BP_tg_pct_of_ifng"] = rng(F[(F.gene == "IL18BP") & (F.condition == "TG")].pct_of_ifng)
ss["n_donors"] = int(B.patient.nunique())
ss["beta_cells_min"] = int(B[B.evaluable].n_cells.min())
N["single_stimuli"] = ss
N["adult_ifng_donors_total"] = N["adult_cytokines"]["n_preparations"] + ss["n_donors"]

# ------------------------------------------------------------------ viral stimuli (GSE274264)
V = pd.read_csv(RES / "viral_pairs.tsv", sep="\t")
VT = pd.read_csv(RES / "viral_test.tsv", sep="\t").set_index("condition")
pic = V[V.condition == "PolyIC"]
N["viral"] = {
    "polyic_pairs": int(VT.loc["PolyIC", "n_pairs"]), "polyic_pass": int(VT.loc["PolyIC", "il18bp_pass_pairs"]),
    "polyic_posctrl_pass": int(VT.loc["PolyIC", "posctrl_pass_pairs"]),
    "polyic_median_treated_cpm": f(VT.loc["PolyIC", "median_treated_cpm"]),
    "polyic_gbp1_pass": int(VT.loc["PolyIC", "gbp1_pass_pairs"]),
    "polyic_48h_l2fc": rng(pic[pic.time == "48hr"].IL18BP_l2fc),
    "polyic_48h_fold": rng(2 ** pic[pic.time == "48hr"].IL18BP_l2fc),
    "polyic_24h_l2fc": rng(pic[pic.time == "24hr"].IL18BP_l2fc),
    "polyic_ctrl_cpm": rng(pic.IL18BP_ctrl),
    "cvb3_pairs": int(VT.loc["CVB3", "n_pairs"]), "cvb3_pass": int(VT.loc["CVB3", "il18bp_pass_pairs"]),
}

# ------------------------------------------------------------------ bulk islets
K = pd.read_csv(RES / "bulk_islets.tsv", sep="\t").set_index(["dataset", "gene"])
bulk = {}
for (ds, g), r in K.iterrows():
    bulk.setdefault(ds, {})[g] = {"log2fc": f(r.log2fc), "fold": f(2 ** r.log2fc), "n": int(r.n), "n_up": int(r.n_up),
                                  "rank": f(r["rank"]), "n_genes": int(r.n_genes), "p": f(r.p)}
# per-donor responders in the 20-donor study: IL18BP up by more than 1 unit, and GBP1 in the other donors
BD = pd.read_csv(RES / "bulk_per_donor.tsv", sep="\t")
bd = BD[BD.dataset == "GSE310965"].pivot(index="donor", columns="gene", values="diff")
resp = bd.IL18BP > 1
bulk["GSE310965"]["IL18BP"]["n_up_gt1"] = int(resp.sum())
bulk["GSE310965"]["IL18BP"]["nonresponder_diffs"] = [f(x) for x in sorted(bd.IL18BP[~resp])]
bulk["GSE310965"]["IL18BP"]["nonresponder_GBP1_max"] = f(bd.GBP1[~resp].max())
N["bulk"] = bulk

# ------------------------------------------------------------------ resting adult beta cells; type 1 diabetes donors
H = pd.read_csv(RES / "hpap_labelled_beta.tsv", sep="\t").set_index(["group", "donor"])
D = pd.read_csv(RES / "adult_rest_by_donor.tsv", sep="\t")
SM = pd.read_csv(RES / "adult_rest_summary.tsv", sep="\t").set_index(["gene", "group"])
E = D[D.evaluable & (D.group != "HPAP type 1 diabetes")]
t1 = "HPAP type 1 diabetes"
N["hpap_labelled"] = {
    "pooled_t1d_cpm": f(H.loc[(t1, "pooled"), "IL18BP_cpm"]),
    "pooled_control_cpm": f(H.loc[("HPAP no diabetes", "pooled"), "IL18BP_cpm"]),
    "pooled_aab_cpm": f(H.loc[("HPAP autoantibody+", "pooled"), "IL18BP_cpm"]),
    "t1d_cells": int(H.loc[(t1, "pooled"), "n_cells"]), "t1d_umis": int(H.loc[(t1, "pooled"), "IL18BP_umi"]),
    "HPAP020_cells": int(H.loc[(t1, "HPAP020"), "n_cells"]), "HPAP020_umis": int(H.loc[(t1, "HPAP020"), "IL18BP_umi"]),
    "HPAP020_share": f(H.loc[(t1, "HPAP020"), "IL18BP_share_of_group"]),
    "HPAP021_cells": int(H.loc[(t1, "HPAP021"), "n_cells"]),
    "HPAP021_INS_cpm": f(H.loc[(t1, "HPAP021"), "INS_cpm"]), "HPAP021_GCG_cpm": f(H.loc[(t1, "HPAP021"), "GCG_cpm"]),
    "n_t1d_donors": int(len(H.loc[t1]) - 1),
}
gm = lambda g: [SM.loc[(g, grp), "median_cpm"] for grp in sorted(E.group.unique())]
N["adult_rest"] = {
    "n_donors": int(len(E)), "n_cells": int(E.n_cells.sum()),
    "IL18BP_group_medians": rng(gm("IL18BP")), "GBP1_group_medians": rng(gm("GBP1")),
    "IL18BP_donor": rng(E.IL18BP_cpm), "GBP1_donor": rng(E.GBP1_cpm),
    "IL18BP_donors_above_1cpm": int((E.IL18BP_cpm > 1).sum()), "GBP1_donors_above_1cpm": int((E.GBP1_cpm > 1).sum()),
    "IL18BP_over_GBP1_median": f(E.IL18BP_cpm.median() / E.GBP1_cpm.median()),
    "IL18BP_pos_median": f(E.IL18BP_pos.median()),
    "HPAP020_gated_IL18BP_cpm": f(D[(D.donor == "HPAP020")].IL18BP_cpm.iloc[0]),
    "HPAP020_gated_cells": int(D[(D.donor == "HPAP020")].n_cells.iloc[0]),
}
ND = E[E.group.isin(["HPAP no diabetes", "T2D48 no diabetes"])]  # donors with no diabetes of either type
assert len(ND) == 27, len(ND)
N["adult_rest"]["nodiab_n_donors"] = int(len(ND))
N["adult_rest"]["nodiab_IL18BP_donors_above_1cpm"] = int((ND.IL18BP_cpm > 1).sum())

json.dump(N, open(A / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(N, indent=1, sort_keys=True)[:6000])
