"""Collect the values shown on the page into numbers.json (rounded as displayed). Reads results/ only."""
import json

import numpy as np
import pandas as pd

from common import HERE, RES

T = lambda f: pd.read_csv(RES / f, sep="\t")
N = {}
summ = T("release_summary.tsv").set_index("release")
pr = T("pair_r.tsv")
for rel in summ.index:
    s = summ.loc[rel]
    N[f"{rel}_n_features"] = int(s.n_features)
    N[f"{rel}_n_columns"] = int(s.n_columns)
    N[f"{rel}_n_cross_ge_0999"] = int(s.n_cross_ge_0999)
    N[f"{rel}_n_cross_gt_0995"] = int(s.n_cross_gt_0995)
    N[f"{rel}_n_other_cross"] = int(s.n_other_cross)
    N[f"{rel}_other_cross_max"] = round(float(s.other_cross_max), 4)
    N[f"{rel}_other_cross_p999"] = round(float(s.other_cross_p999), 4)
    N[f"{rel}_same_donor_max"] = round(float(s.same_donor_max), 4)
    p = pr[pr.release == rel].r
    N[f"{rel}_pair_r_min"] = round(float(p.min()), 7 if rel.startswith("v10") else 3)
    N[f"{rel}_pair_r_max"] = round(float(p.max()), 7 if rel.startswith("v10") else 3)
N["v10_exons_pair_r_min_5"] = round(float(pr[pr.release == "v10_exons"].r.min()), 5)
N["v10_exons_pair_r_max_5"] = round(float(pr[pr.release == "v10_exons"].r.max()), 5)
lc = T("label_counts.tsv").set_index("age").n
N["n_25pcw"], N["n_26pcw"], N["n_35pcw"], N["n_37pcw"], N["n_24pcw"] = (int(lc[a]) for a in ["25 pcw", "26 pcw", "35 pcw", "37 pcw", "24 pcw"])
N["n_late_columns"] = N["n_25pcw"] + N["n_26pcw"]
N["age_min_pcw"] = int(lc.index[0].split()[0])
N["age_max_yrs"] = int(lc.index[-1].split()[0])
N["n_columns_ge25pcw"] = int(lc[["25 pcw", "26 pcw", "35 pcw", "37 pcw"]].sum())
lb = T("late_best_partner.tsv")
lb = lb[(lb.release == "v10_genes") & (lb.r >= 0.999)]       # the copied 25-26 pcw columns and their best partners
N["n_copied_to_childhood"] = int(lb.best_age.str.endswith("yrs").sum())
N["n_copied_to_early_fetal"] = int(lb.best_age.str.endswith("pcw").sum())

pi = T("pair_identity.tsv")
g = pi[pi.release == "v10_genes"]
N["identity_exact_max_pct"] = round(float(g.frac_exactly_equal.max() * 100), 3)
N["identity_within1_min_pct"] = round(float(g.frac_within_1pct.min() * 100), 1)
N["identity_within1_max_pct"] = round(float(g.frac_within_1pct.max() * 100), 1)
N["identity_maxlog2_min"] = round(float(g.max_abs_log2_diff.min()), 3)
N["identity_maxlog2_max"] = round(float(g.max_abs_log2_diff.max()), 2)

xr = T("xrelease.tsv")
f, o = xr[xr.flagged], xr[~xr.flagged]
N["xrel_n_columns"] = len(xr)
N["xrel_n_genes"] = int(xr.n_genes.iloc[0])
N["xrel_n_other"] = int(len(o))
N["xrel_flagged_min"] = round(float(f.r_own_v3c.min()), 3)
N["xrel_flagged_max"] = round(float(f.r_own_v3c.max()), 3)
N["xrel_flagged_ranks_max"] = int(f.rank_low.max())
N["xrel_other_median"] = round(float(o.r_own_v3c.median()), 3)
N["xrel_other_min"] = round(float(o.r_own_v3c.min()), 3)
N["xrel_flagged_best_min"] = round(float(f.r_best_v3c.min()), 2)
N["xrel_flagged_best_max"] = round(float(f.r_best_v3c.max()), 2)
N["xrel_flagged_best_is_partner_donor"] = int(sum(b.split("|")[0] in ("H376.VIII.54", "H376.IIB.52") for b in f.best_v3c))

mk = T("markers.tsv")
v10 = mk[mk.release == "v10_genes"]
lateg = v10[v10.late]
N["mbp_late_mean_rpkm"] = round(float(lateg[lateg.gene == "MBP"].rpkm.mean()), 1)
N["plp1_late_mean_rpkm"] = round(float(lateg[lateg.gene == "PLP1"].rpkm.mean()), 1)
N["mbp_24_37_mean_rpkm"] = round(float(v10[(v10.gene == "MBP") & v10.age.isin(["24 pcw", "37 pcw"])].rpkm.mean()), 1)
N["mbp_3yrs_mean_rpkm"] = round(float(v10[(v10.gene == "MBP") & (v10.age == "3 yrs")].rpkm.mean()), 1)
N["mbp_fold_late_vs_24_37"] = round(N["mbp_late_mean_rpkm"] / N["mbp_24_37_mean_rpkm"])
child = lateg[(lateg.gene == "DCX") & (lateg.donor.isin(["H376.V.51", "H376.V.52"])) & (lateg.structure != "STC")]
N["dcx_childcopies_log2_min"] = round(float(child.log2.min()), 2)
N["dcx_childcopies_log2_max"] = round(float(child.log2.max()), 2)
d24 = v10[(v10.gene == "DCX") & (v10.age == "24 pcw")]
N["dcx_24pcw_log2_median"] = round(float(d24.log2.median()), 2)
N["dcx_3yrs_log2_median"] = round(float(v10[(v10.gene == "DCX") & (v10.age == "3 yrs")].log2.median()), 2)
v3 = mk[(mk.release == "v3c_genes")]
N["dcx_v3c_late_log2_min"] = round(float(v3[(v3.gene == "DCX") & v3.late].log2.min()), 2)
N["dcx_v3c_late_log2_max"] = round(float(v3[(v3.gene == "DCX") & v3.late].log2.max()), 2)
N["v3c_late_n_columns"] = int(v3[(v3.gene == "DCX") & v3.late].shape[0])
N["mbp_v3c_late_mean_rpkm"] = round(float(v3[(v3.gene == "MBP") & v3.late].rpkm.mean()), 1)
ar = mk[mk.release == "array_genes"]
N["dcx_array_late_min"] = round(float(ar[(ar.gene == "DCX") & ar.late].log2.min()), 2)
N["dcx_array_late_max"] = round(float(ar[(ar.gene == "DCX") & ar.late].log2.max()), 2)
N["dcx_array_late_n"] = int(ar[(ar.gene == "DCX") & ar.late].shape[0])
N["dcx_array_3yrs_median"] = round(float(ar[(ar.gene == "DCX") & (ar.age == "3 yrs")].log2.median()), 2)

rm_ = T("release_members.tsv")
N["v10_member_date"] = rm_[rm_.release == "v10_genes"].date.iloc[0]
N["v3c_member_date"] = rm_[rm_.release == "v3c_genes"].date.iloc[0]

# coverage files
bw = T("bigwig_pairs.tsv")
fl = bw[bw.flagged]
four = fl[~fl.pair.str.contains("CBC")]
N["bw_n_files"] = int(len(set(bw.a) | set(bw.b)))
N["bw_flagged_r_min"] = round(float(four.r_log2.min()), 5)
N["bw_flagged_r_max"] = round(float(four.r_log2.max()), 5)
N["bw_flagged_bins_equal_min_pct"] = round(float(four.frac_bins_equal.min() * 100), 1)
N["bw_flagged_bins_equal_max_pct"] = round(float(four.frac_bins_equal.max() * 100), 1)
N["bw_fifth_bins_equal_pct"] = round(float(fl[fl.pair.str.contains("CBC")].frac_bins_equal.iloc[0] * 100), 1)
N["bw_fifth_r"] = round(float(fl[fl.pair.str.contains("CBC")].r_log2.iloc[0]), 5)
N["bw_n_other_pairs"] = int((~bw.flagged).sum())
N["bw_other_max"] = round(float(bw[~bw.flagged].r_log2.max()), 3)
N["bw_files_identical"] = int(bw.files_identical.sum())
sm = T("specimen_map.tsv")
N["specimen_26pcw_regions"] = int(len(sm.loc[sm.donor == "H376.V.52", "regions_coverage"].iloc[0].split(",")))

# alignments
mf = T("mrf_files.tsv")
mj = T("mrf_jaccard.tsv")
spec = lambda s: s.split("/")[1].replace("_RNASeq.mrf", "").replace("HSB_", "HSB")
mj["sa"], mj["sb"] = mj.a.map(spec), mj.b.map(spec)
mj["da"], mj["db"] = mj.a.str.split("/").str[0], mj.b.str.split("/").str[0]
FLAGM = [("HSB169_A1C_L", "HSB172_ITC_L"), ("HSB168_V1C_L", "HSB172_V1C_L"), ("HSB168_DFC_L", "HSB172_AMY_L")]
isflag = [((a, b) in FLAGM or (b, a) in FLAGM) for a, b in zip(mj.sa, mj.sb)]
mj["flagged"] = isflag
v10m = mj[(mj.da == "mrf_v10") & (mj.db == "mrf_v10")]
fj = v10m[v10m.flagged]
N["mrf_flagged_n"] = int(len(fj))
N["mrf_flagged_j_min"] = round(float(fj.jaccard_chr22.min()), 5)
N["mrf_flagged_j_max"] = round(float(fj.jaccard_chr22.max()), 5)
ctrl = v10m[~v10m.flagged & (v10m.sa.str[:6] != v10m.sb.str[:6])]
N["mrf_diffdonor_j_min"] = round(float(ctrl.jaccard_chr22.min()), 2)
N["mrf_diffdonor_j_max"] = round(float(ctrl.jaccard_chr22.max()), 2)
N["mrf_n_files"] = int(len(mf))
md5 = mf.groupby("md5").dir.nunique()
N["mrf_identical_across_dirs"] = int((md5 == 2).sum())
zi = T("zip_identity.tsv")
N["zip_v3c_files"] = int(len(zi))
N["zip_v3c_identical"] = int(zi.identical_in_v10_dir.sum())
zd = T("zip_dates.tsv").set_index("dir")
N["zip_v3c_date_min"], N["zip_v3c_date_max"] = zd.loc["v3c", "min"], zd.loc["v3c", "max"]
N["zip_v10_date_min"], N["zip_v10_date_max"] = zd.loc["v10", "min"], zd.loc["v10", "max"]
N["zip_n_archives"] = int(zd.n_archives.sum())
N["zip_v10_files"] = int(zd.loc["v10", "count"])
day = lambda x: int(str(x).split("-")[2])
N["v3c_member_day"], N["v10_member_day"] = day(N["v3c_member_date"]), day(N["v10_member_date"])
N["zip_v3c_day_min"], N["zip_v3c_day_max"], N["zip_v10_day"] = day(N["zip_v3c_date_min"]), day(N["zip_v3c_date_max"]), day(N["zip_v10_date_min"])

# downstream impact
ds = T("impact_deg_sizes.tsv")
q = lambda v, ls, l: ds[(ds.version == v) & (ds.labelset == ls) & (ds.label == l)].iloc[0]
N["fuma_genes_age"] = int(q("KEPT", "age", "26 pcw").n_genes)
N["fuma_genes_stage"] = int(q("KEPT", "stage", "late_prenatal").n_genes)
N["fuma_n_age_labels"] = int(ds[(ds.version == "KEPT") & (ds.labelset == "age")].shape[0])
N["fuma_26pcw_n"] = int(q("KEPT", "age", "26 pcw").n_samples)
N["fuma_26pcw_copies"] = int(q("KEPT", "age", "26 pcw").n_late_fetal_copies)
N["fuma_26pcw_up_kept"], N["fuma_26pcw_down_kept"] = int(q("KEPT", "age", "26 pcw").up), int(q("KEPT", "age", "26 pcw").down)
N["fuma_26pcw_up_repl"], N["fuma_26pcw_down_repl"] = int(q("REPLACED", "age", "26 pcw").up), int(q("REPLACED", "age", "26 pcw").down)
dc = T("impact_replaced_deg_check.tsv").set_index(["version", "test", "genes"])
r = dc.loc[("REPLACED", "pooled", "all")]
N["fuma_repl_n_genes"], N["fuma_repl_n_genes_filled"] = int(r.n_genes), int(r.n_genes - r.n_genes_with_v3c)
N["fuma_26pcw_up_repl_with_v3c"], N["fuma_26pcw_down_repl_with_v3c"] = int(r.up_with_v3c), int(r.down_with_v3c)
assert (r.up, r.down) == (N["fuma_26pcw_up_repl"], N["fuma_26pcw_down_repl"])
for v, k in [("KEPT", "kept"), ("REPLACED", "repl")]:
    w = dc.loc[(v, "welch", "all")]
    N[f"fuma_26pcw_up_{k}_welch"], N[f"fuma_26pcw_down_{k}_welch"] = int(w.up), int(w.down)
r = dc.loc[("REPLACED", "pooled", "with_v3c")]
N["fuma_26pcw_up_repl_v3c_only"], N["fuma_26pcw_down_repl_v3c_only"] = int(r.up), int(r.down)
N["fuma_37pcw_up_kept"] = int(q("KEPT", "age", "37 pcw").up)
N["fuma_24pcw_up_kept"] = int(q("KEPT", "age", "24 pcw").up)
jc = T("impact_deg_jaccard.tsv")
j26 = jc[(jc.labelset == "age") & (jc.label == "26 pcw")]
N["fuma_26pcw_jaccard_max"] = round(float(j26.jaccard_kept_replaced.max()), 2)
jl = jc[(jc.labelset == "stage") & (jc.label == "late_prenatal")].set_index("cat")
N["fuma_lateprenatal_jaccard_up"] = round(float(jl.loc["up", "jaccard_kept_replaced"]), 2)
N["fuma_lateprenatal_jaccard_down"] = round(float(jl.loc["down", "jaccard_kept_replaced"]), 2)
N["fuma_lateprenatal_n_kept"] = int(q("KEPT", "stage", "late_prenatal").n_samples)
N["fuma_lateprenatal_copies"] = int(q("KEPT", "stage", "late_prenatal").n_late_fetal_copies)
en = T("impact_enrichment.tsv").set_index("set")
for s in en.index:
    N[f"enrich_{s}_n_genes"] = int(en.loc[s, "n_genes"])
    N[f"enrich_{s}_sig_kept"] = int(en.loc[s, "n_sig_kept"])
    N[f"enrich_{s}_changed_repl"] = int(en.loc[s, "n_changed_vs_replaced"])
    N[f"enrich_{s}_changed_removed"] = int(en.loc[s, "n_changed_vs_removed"])
rnd = T("impact_random.tsv")
N["random_n"] = len(rnd)
N["random_any_change_repl_pct"] = round(float((rnd.n_changed_vs_replaced > 0).mean() * 100), 1)
N["random_any_change_removed_pct"] = round(float((rnd.n_changed_vs_removed > 0).mean() * 100), 1)
ht = T("impact_heat.tsv").set_index("set")
for s in ht.index:
    N[f"heat_{s}_n"] = int(ht.loc[s, "n"])
    N[f"heat_{s}_gt1"] = int(ht.loc[s, "n_26pcw_change_gt1"])
N["heat_ASD102_gt1_pct"] = round(100 * N["heat_ASD102_gt1"] / N["heat_ASD102_n"])
hmk = T("impact_heat_markers.tsv")
hv = lambda g, v, l: round(float(hmk[(hmk.gene == g) & (hmk.version == v) & (hmk.label == l)].heat.iloc[0]), 2)
for gname in ["MBP", "PLP1", "DCX", "APOC1"]:
    for v in ["KEPT", "REPLACED"]:
        N[f"heat_{gname}_26pcw_{v.lower()}"] = hv(gname, v, "26 pcw")
    N[f"heat_{gname}_24pcw"] = hv(gname, "KEPT", "24 pcw")
    N[f"heat_{gname}_37pcw"] = hv(gname, "KEPT", "37 pcw")
pk = T("impact_peak.tsv")
pq = lambda s, c: pk[(pk.set == s) & (pk["compare"] == c)].iloc[0]
for s in ["ASD102", "SCZ32", "SFARI1"]:
    N[f"peak_{s}_n"] = int(pq(s, "REPLACED").n_genes)
    N[f"peak_{s}_changed_repl"] = int(pq(s, "REPLACED").n_peak_change)
N["peak_all_n"] = int(pq("ALL", "REPLACED").n_genes)
N["peak_all_changed_repl"] = int(pq("ALL", "REPLACED").n_peak_change)
N["peak_all_changed_removed"] = int(pq("ALL", "REMOVED").n_peak_change)
N["peak_all_changed_repl_pct"] = round(100 * N["peak_all_changed_repl"] / N["peak_all_n"], 1)
ab = T("impact_abadata_provenance.tsv")
N["aba_kept_max_rel_diff"] = float(f"{ab[ab.version == 'KEPT'].max_rel_diff.max():.0e}")
abr = ab[(ab.version == "REMOVED") & ab.affected]
N["aba_removed_median_rel_min_pct"] = round(float(abr.median_rel_diff.min() * 100), 1)
N["aba_removed_median_rel_max_pct"] = round(float(abr.median_rel_diff.max() * 100), 1)
ac = T("impact_abadata_changes.tsv")
acq = lambda r, c: ac[(ac.region == r) & (ac["compare"] == c)].iloc[0]
for r in ["A1C", "V1C", "DFC", "STC"]:
    N[f"aba_{r}_mbp_kept"] = round(float(acq(r, "REMOVED").MBP_kept), 1)
    N[f"aba_{r}_mbp_removed"] = round(float(acq(r, "REMOVED").MBP_other), 2)
    N[f"aba_{r}_mbp_replaced"] = round(float(acq(r, "REPLACED").MBP_other), 2)
    N[f"aba_{r}_gt1p5_removed"] = int(acq(r, "REMOVED").n_gt_1p5fold)
    N[f"aba_{r}_gt1p5_replaced"] = int(acq(r, "REPLACED").n_gt_1p5fold)
N["aba_A1C_mbp_fold_replaced"] = round(float(acq("A1C", "REPLACED").MBP_kept / acq("A1C", "REPLACED").MBP_other))
N["aba_A1C_mbp_fold_removed"] = round(float(acq("A1C", "REMOVED").MBP_kept / acq("A1C", "REMOVED").MBP_other))
N["aba_3regions_gt1p5_min"] = int(min(acq(r, c).n_gt_1p5fold for r in ["A1C", "V1C", "DFC"] for c in ["REMOVED", "REPLACED"]))
N["aba_3regions_gt1p5_max"] = int(max(acq(r, c).n_gt_1p5fold for r in ["A1C", "V1C", "DFC"] for c in ["REMOVED", "REPLACED"]))
for k, v in N.items():
    if isinstance(v, (np.integer, np.floating)):
        N[k] = v.item()
json.dump(N, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(N, indent=1, sort_keys=True))
