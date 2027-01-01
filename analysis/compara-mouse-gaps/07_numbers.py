#!/usr/bin/env python3
"""Collect every number the page quotes into numbers.json (reads results/ only)."""
import json
import pandas as pd
from common import HERE, RES, RELEASES, NAMED

SS = pd.read_csv(RES / "strict_summary.tsv", sep="\t").set_index("key").value
IS = pd.read_csv(RES / "identity_summary.tsv", sep="\t").set_index("key").value.astype(float)
ID = pd.read_csv(RES / "identity.tsv", sep="\t")
RB = pd.read_csv(RES / "rbh.tsv", sep="\t")
CL = pd.read_csv(RES / "compara_local.tsv", sep="\t")
ME = pd.read_csv(RES / "mechanism.tsv", sep="\t")
RE = pd.read_csv(RES / "reach.tsv", sep="\t").iloc[0]
RD = pd.read_csv(RES / "reach_dropped.tsv", sep="\t")
GT = pd.read_csv(RES / "gene_table.tsv", sep="\t", dtype=str)
r1 = lambda x: round(float(x), 1)
r2 = lambda x: round(float(x), 2)

N = {}
N["hgnc_protein_coding"] = int(SS["hgnc_protein_coding"])
N["mgi_one_to_one"] = int(SS["mgi_one_to_one"])
N["strict_base"] = int(SS["strict_base"])
N["gap"] = int(SS["gap_116"])
N["gap_pct_of_base"] = r2(100 * N["gap"] / N["strict_base"])
N["gap_by_release"] = {str(r): int(SS[f"gap_release_{r}"]) for r in RELEASES}
N["gap_all_four"] = int(SS["gap_all_four_releases"])
N["gap_intermittent"] = N["gap"] - int(SS["gap_116_persistent"])
N["control_pool"] = int(SS["control_pool"])
N["newplat_restored"] = int(SS["newplat_restored"])
N["newplat_restored_mgi"] = int(SS["newplat_restored_mgi_partner"])
N["newplat_own_gap"] = int(SS["newplat_own_gap_in_base"])
gap = GT[GT.group == "gap"]
N["newplat_not_restored"] = N["gap"] - N["newplat_restored"]
# the new platform's gap in the strict base = base genes with no new-platform mouse homolog; the gap genes it does not
# restore are by definition part of it, so the rest are genes that legacy Compara 116 does pair
N["newplat_own_gap_shared"] = N["newplat_not_restored"]
N["newplat_own_gap_not_legacy"] = N["newplat_own_gap"] - N["newplat_not_restored"]
N["named_present_releases"] = {s: (gap.present_rel[gap.symbol == s].fillna("").iloc[0]) for s in NAMED}
N["named_newplat_mgi"] = {s: bool(gap.newplat_mgi_partner[gap.symbol == s].iloc[0] == "True") for s in NAMED}
# identity test
for k in ["gap_median", "control_median", "median_diff", "ci_low", "ci_high", "control_p5", "gap_q25", "gap_q75",
          "control_q25", "control_q75", "persistent_median", "intermittent_median"]:
    N[f"id_{k}"] = r1(IS[k]) if k not in ("median_diff",) else r2(IS[k])
N["id_median_diff_1dp"] = r1(IS["median_diff"])
N["id_n_control"] = int(IS["n_control"])
N["id_gap_below_p5"] = int(IS["gap_below_p5"])
N["id_gap_below_p5_pct"] = r1(100 * IS["gap_below_p5"] / IS["n_gap"])
N["id_poscontrol_below_p5"] = int(IS["poscontrol_below_p5"])
N["id_poscontrol"] = {f"{a}-{b}": r1(v) for a, b, v in ID[ID.group == "poscontrol"][["symbol", "mgi_symbol", "id_human"]].values}
N["id_named"] = {s: r1(IS[f"id_{s}"]) for s in NAMED}
N["id_hlen_median_gap"] = int(IS["gap_hlen_median"]); N["id_hlen_median_control"] = int(IS["control_hlen_median"])
# protein lengths of the pair: one protein more than 25% longer than the other (mouse/human ratio above 1.25 or below 0.8)
for grp, key in (("gap", "gap"), ("control", "control")):
    x = ID[ID.group == grp]
    lr = x.mlen / x.hlen
    off = (lr > 1.25) | (lr < 0.8)
    N[f"len_mismatch_{key}"] = int(off.sum()); N[f"len_mismatch_{key}_pct"] = r1(100 * off.mean())
pten = ID[(ID.group == "gap") & (ID.symbol == "PTEN")].iloc[0]
N["pten_len"] = {"human": int(pten.hlen), "mouse": int(pten.mlen)}
# reciprocal best hits and decomposition
g = RB[RB.group == "gap"].copy(); c = RB[RB.group == "control"]
N["rbh_gap"] = int(g.rbh.sum()); N["rbh_control"] = int(c.rbh.sum())
N["rbh_gap_pct"] = r1(100 * g.rbh.mean()); N["rbh_control_pct"] = r1(100 * c.rbh.mean())
p5 = IS["control_p5"]
normal = g.id_human >= p5
N["decomp_rbh_normal"] = int((normal & g.rbh).sum())
N["decomp_normal_not_rbh"] = int((normal & ~g.rbh).sum())
N["decomp_isoform"] = int((~normal & (g.id_best_isoform >= p5)).sum())
N["decomp_divergent"] = int((~normal & (g.id_best_isoform < p5)).sum())
N["decomp_divergent_rbh"] = int((~normal & (g.id_best_isoform < p5) & g.rbh).sum())
N["best_isoform_median_gap"] = r1(g.id_best_isoform.median()); N["best_isoform_median_control"] = r1(c.id_best_isoform.median())
# Compara dumps
gl = CL[CL.group == "gap"]; cl = CL[CL.group == "control"]
N["shared_third_gap"] = int((gl.n_shared_third_species > 0).sum()); N["shared_third_control"] = int((cl.n_shared_third_species > 0).sum())
N["partner_absent_from_compara"] = int((~gl.mouse_in_compara).sum())
N["partner_paired_other_human"] = int((gl.mouse_partner_paired_to_other_human.fillna("") != "").sum())
N["rat_orthologue_gap"] = int(gl.human_has_rat_orthologue.sum()); N["rat_orthologue_control"] = int(cl.human_has_rat_orthologue.sum())
vhl = gl[gl.symbol == "VHL"]
N["vhl_partner_paired_with"] = vhl.mouse_partner_paired_to_other_human.fillna("").iloc[0] if len(vhl) else ""
# mechanism sample
N["mech_n"] = int(len(ME))
# split-tree pairs (different REST gene-tree identifiers) that still share a third-species ortholog in the dumps
mx = ME.merge(gl[["ensg", "n_shared_third_species"]], on="ensg", how="left")
N["mech_split_shared_third"] = int(((mx["class"] == "split_trees") & (mx.n_shared_third_species > 0)).sum())
N["mech_classes"] = {k: int(v) for k, v in ME["class"].value_counts().items()}
N["mech_split_persistent"] = int(((ME["class"] == "split_trees") & (ME.stratum == "persistent")).sum())
N["mech_split_intermittent"] = int(((ME["class"] == "split_trees") & (ME.stratum == "intermittent")).sum())
N["mech_split_mouse_tree_no_human"] = int(((ME["class"] == "split_trees") & (ME.m_tree_has_human.astype(str) == "False")).sum())
N["mech_strata"] = {k: int(v) for k, v in ME.stratum.value_counts().items()}
dup = ME[ME["class"] == "same_tree_duplication_or_paralogue"]
N["mech_dup_examples"] = {s: t for s, t in zip(dup.symbol, dup.lca_taxon.fillna(""))}
# reach
for k in ["n_lethality_terms", "n_list", "n_mappable", "n_dropped", "n_dropped_one2one_filter", "n_dropped_disease_or_cancer"]:
    N[f"reach_{k}"] = int(RE[k])
N["reach_dropped_pct"] = r2(100 * RE.n_dropped / RE.n_mappable)
N["reach_one2one_pct"] = r2(100 * RE.n_dropped_one2one_filter / RE.n_mappable)
N["reach_named"] = sorted(RD.symbol[RD.gencc_dsm | RD.oncokb])
json.dump(N, open(HERE / "numbers.json", "w"), indent=1)
print(json.dumps(N, indent=1))
