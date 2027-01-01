"""Step 03: what the repeated block does to cell counts and composition (cell counts from the merged metadata only;
light, login node).

Arms: A, the release as deposited (6 disease and 5 control pouches; the disease pouch of participant cdp_1 is the
repeated ileum block); B, participant cdp_1 removed from both tissues (5 against 5). Composition is each cluster's
share of all cells in a sample, averaged over samples, as in Figure 3B of the paper. Tests are two-sided Mann-Whitney
U (scipy 'auto': exact without ties, normal approximation with continuity correction with ties), the paper's stated
test.

Inputs : results/cell_counts.tsv (cells per block and cluster in the merged metadata, from step 01); published_counts.tsv and published_values.tsv (transcribed from the paper's Results text and
         Figure 3B); results/rna_files.tsv from step 02 (size of the deposited cdp_1 pouch library).
Outputs: results/block_sizes.tsv, results/compartments_vs_published.tsv, results/fractions_A.tsv,
         results/composition_tests.tsv, results/composition_arms.tsv, results/leave_one_out.tsv,
         results/fig3b_vs_release.tsv, results/pouch_vs_ileum.tsv, results/composition_summary.json
"""
import json

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, wilcoxon

from common import (COMPARTMENTS, COPY_BLOCK, HERE, POUCH_FILE, PRESPECIFIED_POUCH, RES, SOURCE_BLOCK,
                    STARRED_POUCH, TOTALS)

# one row per cell, rebuilt from the cells per block and cluster that step 01 writes (every use below is a count)
cc = pd.read_csv(RES / "cell_counts.tsv", sep="\t")
m = pd.DataFrame({"orig_ident": np.repeat(cc.orig_ident.to_numpy(), cc.cells.to_numpy()),
                  "cluster": np.repeat(cc.cluster.to_numpy(), cc.cells.to_numpy())})
m["tissue"] = m.orig_ident.str.split("_").str[0]
m["condition"] = m.orig_ident.str.split("_").str[1]
m["participant"] = m.condition + "_" + m.orig_ident.str.split("_").str[2]
inv = {c: k for k, v in COMPARTMENTS.items() for c in v}
assert set(inv) == set(m.cluster), set(inv) ^ set(m.cluster)
m["compartment"] = m.cluster.map(inv)
clusters = sorted(m.cluster.unique())
out = {}

# block sizes and the copy's share of disease pouch cells
n = m.groupby("orig_ident").size().sort_index()
n.rename("cells").to_csv(RES / "block_sizes.tsv", sep="\t")
cdp_pouch = n[n.index.str.startswith("pouch_cdp_")]
out["cells_release"] = int(len(m))
out["cells_copy_block"] = int(n[COPY_BLOCK])
out["cdp_pouch_cells_release"] = int(cdp_pouch.sum())
out["copy_share_of_cdp_pouch_cells"] = float(n[COPY_BLOCK] / cdp_pouch.sum())
out["n_blocks"] = int(len(n))
out["n_clusters"] = len(clusters)

# totals against the paper
pubc = pd.read_csv(HERE / "published_counts.tsv", sep="\t")
pub_total = int(pubc.loc[pubc.item == "total cells", "value"].iloc[0])
rf = pd.read_csv(RES / "rna_files.tsv", sep="\t").set_index("rna_file")
real_pouch_barcodes = int(rf.loc[POUCH_FILE, "n_barcodes"])
real_pouch_qc = int(rf.loc[POUCH_FILE, "n_pass_qc"])
out.update({
    "cells_published": pub_total,
    "published_minus_release": pub_total - len(m),
    "real_pouch_barcodes": real_pouch_barcodes,
    "real_pouch_pass_qc": real_pouch_qc,
    "max_total_with_real_pouch": int(len(m) - n[COPY_BLOCK] + real_pouch_barcodes),
    "total_with_real_pouch_qc": int(len(m) - n[COPY_BLOCK] + real_pouch_qc),
})
rows = []
for _, r in pubc[pubc.item != "total cells"].iterrows():
    sel = (m.compartment == r["item"]) & (m.tissue == r.tissue)
    rel = int(sel.sum())
    blk = int((sel & (m.orig_ident == f"{r.tissue}_cdp_1")).sum())
    rows.append([r["item"], r.tissue, int(r.value), rel, rel - int(r.value), blk,
                 rel - blk if r.tissue == "pouch" else rel])
C = pd.DataFrame(rows, columns=["compartment", "tissue", "published", "release", "release_minus_published",
                                "in_cdp_1_block", "release_without_copy"])
C.to_csv(RES / "compartments_vs_published.tsv", sep="\t", index=False)
out["compartments_exact_match"] = int((C.release_minus_published == 0).sum())
out["compartments_within_1"] = int((C.release_minus_published.abs() <= 1).sum())
out["compartments_n"] = int(len(C))
out["compartments_max_abs_diff"] = int(C.release_minus_published.abs().max())
nz_diff = C.release_minus_published.abs()
out["compartments_min_nonzero_abs_diff"] = int(nz_diff[nz_diff > 0].min())
out["compartments_median_ratio_with_copy"] = float((C.release / C.published).median())
pc = C[C.tissue == "pouch"]
out["pouch_compartment_ratio_without_copy_min"] = float((pc.release_without_copy / pc.published).min())
out["pouch_compartment_ratio_without_copy_max"] = float((pc.release_without_copy / pc.published).max())
for _, r in C.iterrows():
    key = r.compartment.replace("/", "_").lower() + "_" + r.tissue
    out[f"count_{key}_published"] = int(r.published)
    out[f"count_{key}_release"] = int(r.release)
    out[f"count_{key}_without_copy"] = int(r.release_without_copy)


# per-sample fractions of all cells
def fractions(meta):
    ct = meta.groupby(["orig_ident", "cluster"]).size().unstack(fill_value=0).reindex(columns=clusters, fill_value=0)
    F = ct.div(ct.sum(axis=1), axis=0)
    for k, v in TOTALS.items():
        F[k] = F[v].sum(axis=1)
    return F


FA = fractions(m)
FA.to_csv(RES / "fractions_A.tsv", sep="\t", float_format="%.10g")
arms = {"A": FA, "B": FA.drop(index=["pouch_cdp_1", "ileum_cdp_1"])}
pops = clusters + list(TOTALS)
rows = []
for arm, F in arms.items():
    for tissue in ["pouch", "ileum"]:
        sub = F[F.index.str.startswith(tissue + "_")]
        cdp = sub[sub.index.str.contains("_cdp_")]
        ctl = sub[sub.index.str.contains("_ctrl_")]
        for p in pops:
            x, y = cdp[p].to_numpy(float), ctl[p].to_numpy(float)
            pv = mannwhitneyu(x, y, alternative="two-sided", method="auto").pvalue
            rows.append([arm, tissue, p, p in clusters, len(x), len(y), x.mean(), y.mean(), 100 * (x.mean() - y.mean()), pv])
T = pd.DataFrame(rows, columns=["arm", "tissue", "population", "is_cluster", "n_cdp", "n_ctrl", "mean_cdp", "mean_ctrl",
                                "diff_pp", "p_mwu"])
T.to_csv(RES / "composition_tests.tsv", sep="\t", index=False, float_format="%.10g")
W = T.pivot_table(index=["tissue", "population", "is_cluster"], columns="arm", values=["diff_pp", "p_mwu", "mean_cdp"]).reset_index()
W.columns = ["_".join(c for c in col if c) for col in W.columns]
W["sign_change"] = (np.sign(W.diff_pp_A) != np.sign(W.diff_pp_B)) & (W.diff_pp_A != 0) & (W.diff_pp_B != 0)
W["p_crosses_005"] = (W.p_mwu_A < 0.05) != (W.p_mwu_B < 0.05)
W = W.sort_values(["tissue", "population"])
W.to_csv(RES / "composition_arms.tsv", sep="\t", index=False, float_format="%.10g")
cl = W[W.is_cluster]
out["contrasts_n"] = int(len(cl))
out["contrasts_sign_change"] = int(cl.sign_change.sum())
out["contrasts_sign_change_list"] = sorted(f"{r.tissue}:{r.population}" for r in cl[cl.sign_change].itertuples())
out["sign_change_range_pp"] = [float(cl[cl.sign_change][["diff_pp_A", "diff_pp_B"]].min().min()),
                               float(cl[cl.sign_change][["diff_pp_A", "diff_pp_B"]].max().max())]
pw = W[W.tissue == "pouch"].set_index("population")
for p in PRESPECIFIED_POUCH:
    k = p.replace(" ", "_").replace("+", "pos").replace("-", "_").lower()
    out[f"pouch_diff_A_{k}"] = float(pw.loc[p, "diff_pp_A"])
    out[f"pouch_diff_B_{k}"] = float(pw.loc[p, "diff_pp_B"])
    out[f"pouch_p_A_{k}"] = float(pw.loc[p, "p_mwu_A"])
    out[f"pouch_p_B_{k}"] = float(pw.loc[p, "p_mwu_B"])
st = pw.loc[STARRED_POUCH]
out["starred_pouch_n"] = len(STARRED_POUCH)
out["starred_pouch_p_lt_005_A"] = int((st.p_mwu_A < 0.05).sum())
out["starred_pouch_p_lt_005_B"] = int((st.p_mwu_B < 0.05).sum())
pre = pw.loc[PRESPECIFIED_POUCH]
out["prespecified_pouch_n"] = len(PRESPECIFIED_POUCH)
out["prespecified_pouch_sign_reversals"] = int(((np.sign(pre.diff_pp_A) != np.sign(pre.diff_pp_B)) &
                                                (pre.diff_pp_A != 0)).sum())
grow = pre[pre.diff_pp_A > 0]
out["prespecified_pouch_positive_A"] = int(len(grow))
out["prespecified_pouch_positive_larger_B"] = int((grow.diff_pp_B > grow.diff_pp_A).sum())
out["pouch_p_crossings"] = sorted(f"{p}:{pw.loc[p, 'p_mwu_A']:.4f}->{pw.loc[p, 'p_mwu_B']:.4f}"
                                  for p in pw.index if pw.loc[p, "p_crosses_005"])
iw = W[W.tissue == "ileum"].set_index("population")
out["ileum_p_crossings"] = sorted(f"{p}:{iw.loc[p, 'p_mwu_A']:.4f}->{iw.loc[p, 'p_mwu_B']:.4f}"
                                  for p in iw.index if iw.loc[p, "p_crosses_005"])

# leave one disease participant out (as released): the pouch difference stays positive?
rows = []
sub = FA[FA.index.str.startswith("pouch_")]
cdp = sub[sub.index.str.contains("_cdp_")]
ctl = sub[sub.index.str.contains("_ctrl_")]
for p in ["Th17", "inflammatory monocytes"]:
    for i in cdp.index:
        rows.append([p, i, 100 * (cdp.drop(i)[p].mean() - ctl[p].mean())])
L = pd.DataFrame(rows, columns=["population", "left_out", "diff_pp"])
L.to_csv(RES / "leave_one_out.tsv", sep="\t", index=False, float_format="%.10g")
out["loo_min_th17"] = float(L[L.population == "Th17"].diff_pp.min())
out["loo_min_inflammatory_monocytes"] = float(L[L.population == "inflammatory monocytes"].diff_pp.min())

# published Figure 3B means against the release with and without the copy
pub = pd.read_csv(HERE / "published_values.tsv", sep="\t")
pub = pub[pub.geo_cluster.notna() & (pub.geo_cluster != "")]
pouchA = FA[FA.index.str.startswith("pouch_")]
ctlA = pouchA[pouchA.index.str.contains("_ctrl_")]
cdpA = pouchA[pouchA.index.str.contains("_cdp_")]
cdpB = cdpA.drop(index="pouch_cdp_1")
rows = []
for _, r in pub.iterrows():
    g = r.geo_cluster
    rows.append([r.population_paper, g, r.legibility, r.star, r.control_mean, ctlA[g].mean(), r.cdp_mean, cdpA[g].mean(),
                 cdpB[g].mean()])
P = pd.DataFrame(rows, columns=["population", "geo_cluster", "legibility", "star", "control_pub", "control_release",
                                "cdp_pub", "cdp_with_copy", "cdp_without_copy"])
# Printed means have 4 decimals. A published value "matches" a release value when they differ by at most TOL (one and
# a half units of the last printed digit, allowing for rounding and for small label differences between the authors'
# object and the deposit). A population discriminates between the two versions of the release when its control mean
# matches, its disease value is legible, and the with-copy and without-copy means differ by more than 2 * TOL, so
# that no printed value can match both.
TOL = 0.00015
r4 = lambda x: np.round(x.astype(float), 4)
P["control_match"] = (P.control_release - P.control_pub).abs() <= TOL
P["cdp_match_with_copy"] = (P.cdp_with_copy - P.cdp_pub).abs() <= TOL
P["cdp_match_without_copy"] = (P.cdp_without_copy - P.cdp_pub).abs() <= TOL
P["cdp_exact_with_copy"] = r4(P.cdp_with_copy) == P.cdp_pub
P["cdp_exact_without_copy"] = r4(P.cdp_without_copy) == P.cdp_pub
P["copy_changes_cdp_mean"] = (P.cdp_with_copy - P.cdp_without_copy).abs() > 2 * TOL
P["cdp_legible"] = ~P.legibility.str.contains("CDP value|both values")
P["discriminating"] = P.control_match & P.copy_changes_cdp_mean & P.cdp_legible
P["closer_to_with_copy"] = (P.cdp_with_copy - P.cdp_pub).abs() < (P.cdp_without_copy - P.cdp_pub).abs()
P["ratio_with_copy"] = P.cdp_with_copy / P.cdp_pub
P["ratio_without_copy"] = P.cdp_without_copy / P.cdp_pub
P.to_csv(RES / "fig3b_vs_release.tsv", sep="\t", index=False, float_format="%.10g")
D = P[P.discriminating]
out["fig3b_populations_transcribed"] = int(len(pub))
out["fig3b_control_match"] = int(P.control_match.sum())
out["fig3b_discriminating"] = int(len(D))
out["fig3b_discriminating_match_with_copy"] = int(D.cdp_match_with_copy.sum())
out["fig3b_discriminating_match_without_copy"] = int(D.cdp_match_without_copy.sum())
out["fig3b_discriminating_list"] = sorted(D.population)
out["fig3b_tolerance"] = TOL
out["fig3b_discriminating_exact_with_copy"] = int(D.cdp_exact_with_copy.sum())
out["fig3b_discriminating_exact_without_copy"] = int(D.cdp_exact_without_copy.sum())
out["fig3b_discriminating_closer_to_with_copy"] = int(D.closer_to_with_copy.sum())
out["fig3b_discriminating_max_dist_with_copy"] = float((D.cdp_with_copy - D.cdp_pub).abs().max())
out["fig3b_discriminating_min_dist_without_copy"] = float((D.cdp_without_copy - D.cdp_pub).abs().min())
out["fig3b_cdp_match_with_copy_all"] = int(P.cdp_match_with_copy.sum())
out["fig3b_cdp_match_without_copy_all"] = int(P.cdp_match_without_copy.sum())
im = P.set_index("geo_cluster").loc["inflammatory monocytes"]
out["fig3b_inflmono_pub"] = float(im.cdp_pub)
out["fig3b_inflmono_with_copy"] = float(im.cdp_with_copy)
out["fig3b_inflmono_without_copy"] = float(im.cdp_without_copy)

# pouch against ileum within each participant: composition distance and paired tests (disease group)
rows = []
for part in sorted(m.participant.unique()):
    p, i = FA.loc[f"pouch_{part}", clusters], FA.loc[f"ileum_{part}", clusters]
    rows.append([part, 0.5 * float(np.abs(p - i).sum()), float((p - i).abs().max())])
PI = pd.DataFrame(rows, columns=["participant", "total_variation_distance", "max_abs_cluster_diff"])
PI.to_csv(RES / "pouch_vs_ileum.tsv", sep="\t", index=False, float_format="%.10g")
out["tvd_cdp_1"] = float(PI.set_index("participant").loc["cdp_1", "total_variation_distance"])
oth = PI[PI.participant != "cdp_1"]
out["tvd_others_min"] = float(oth.total_variation_distance.min())
out["tvd_others_max"] = float(oth.total_variation_distance.max())
out["tvd_others_median"] = float(oth.total_variation_distance.median())
# paired signed-rank tests, disease group, pouch minus ileum, as released and without cdp_1
for p in ["Th17", "proliferating", "KLRG1+ CD8 T cells"]:
    k = p.replace(" ", "_").replace("+", "pos").lower()
    for arm, parts in [("A", [f"cdp_{j}" for j in range(1, 7)]), ("B", [f"cdp_{j}" for j in range(2, 7)])]:
        d = np.array([FA.loc[f"pouch_{q}", p] - FA.loc[f"ileum_{q}", p] for q in parts])
        out[f"paired_{k}_{arm}_p"] = float(wilcoxon(d, zero_method="wilcox").pvalue) if np.any(d != 0) else float("nan")
        out[f"paired_{k}_{arm}_n_nonzero"] = int((d != 0).sum())

json.dump(out, open(RES / "composition_summary.json", "w"), indent=1, sort_keys=True)
print(json.dumps(out, indent=1))
print(C.to_string(index=False))
print(P[["population", "control_pub", "control_release", "cdp_pub", "cdp_with_copy", "cdp_without_copy", "control_match",
         "cdp_match_with_copy", "cdp_match_without_copy", "discriminating"]].round(4).to_string(index=False))
print(W[(W.tissue == "pouch") & W.population.isin(PRESPECIFIED_POUCH)].round(4).to_string(index=False))
