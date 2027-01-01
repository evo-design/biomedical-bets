#!/usr/bin/env python3
"""L1-MET (J1) in tumours, adult tissues and placenta at matched detection power.

Rule. Positive at >= 2 J1 reads. share = J1 / (J1 + host), host = MET exon 2 -> 3 (H23). Tumour share
s_T = median share among positive TCGA primary tumours with host >= 20. A sample is well covered when
P(>= 2 reads | Poisson mean host * s_T / (1 - s_T)) >= 0.9, i.e. host >= R90. Expected GTEx positives under 'normal
tissue splices J1 like tumour' = sum of P(>= 2 reads); O/E = observed / expected.
Outputs (results/): tcga_by_type.tsv, gtex_by_tissue.tsv, gtex_positives.tsv, sensitivity.tsv, placenta_groups.tsv,
placenta_tissue_by_study.tsv, placenta_strata.tsv, placenta_leave_one_study_out.tsv, sra_study_scan.tsv,
numbers_power.json; DATA/<slug>/per_sample_l1met.tsv.gz (for the figure)."""
import json
import re
import numpy as np
import pandas as pd
from scipy import stats
from common import (BIG, RES, MIN_READS, POWER, HOST_MIN_FOR_ST, p_detect, min_host_for_power, wilson,
                    upper95_zero)

ms = pd.read_csv(BIG / "met_samples.tsv.gz", sep="\t")
mt = pd.read_csv(BIG / "meta_tcga.tsv.gz", sep="\t")
mg = pd.read_csv(BIG / "meta_gtex.tsv.gz", sep="\t")
mg = mg[mg.tissue != "Cells - Leukemia cell line (CML)"]           # K562, a cancer cell line
pr = pd.read_csv(RES / "placenta_runs.tsv", sep="\t")
sra = pd.read_csv(BIG / "meta_sra.tsv.gz", sep="\t", dtype=str,
                  usecols=["rail_id", "study", "study_title", "sample_title", "sample_attributes"])
sra["rail_id"] = sra.rail_id.astype(int)


def frame(comp, meta, target="J1", host="H23"):
    d = ms[ms.comp == comp][["rail_id", "J1", "J1b", "L1any", "J2", "H23", "H12"]]
    d = meta.merge(d, on="rail_id", how="left")
    for c in ["J1", "J1b", "L1any", "J2", "H23", "H12"]:
        d[c] = d[c].fillna(0).astype(int)
    d["j"] = d[target]
    d["host"] = d[host]
    d["share"] = np.where(d.j + d.host > 0, d.j / (d.j + d.host).clip(lower=1), np.nan)
    d["pos"] = d.j >= MIN_READS
    return d


def tumour_share(tum, k=MIN_READS):
    p = tum[(tum.j >= k) & (tum.host >= HOST_MIN_FOR_ST)]
    return float(p.share.median()), len(p)


N = {}
t = frame("tcgav2", mt)
tum = t[t.tissue_class == "tumour"].copy()
nor = t[t.tissue_class == "normal"].copy()
g = frame("gtexv2", mg)
s_T, n_sT = tumour_share(tum)
R90 = min_host_for_power(s_T)
N.update({"s_T": round(s_T, 5), "n_tumours_for_sT": n_sT, "R90_host_reads": R90,
          "tcga_tumours_n": len(tum), "tcga_tumours_pos": int(tum.pos.sum()),
          "tcga_tumours_prev_pct": round(100 * tum.pos.mean(), 1)})
for lab, d in [("tumour", tum), ("tcga_normal", nor), ("gtex", g)]:
    w = d[d.host >= R90]
    N[f"{lab}_n_wp"] = len(w)
    N[f"{lab}_pos_wp"] = int(w.pos.sum())
    N[f"{lab}_prev_wp_pct"] = round(100 * w.pos.mean(), 1) if len(w) else None
N["gtex_n"] = len(g)
N["gtex_pos_any"] = int(g.pos.sum())
N["gtex_samples_with_any_read"] = int((g.j > 0).sum())
e = float(p_detect(g.host, s_T).sum())
N["gtex_expected_pos"] = round(e, 1)
N["gtex_obs_over_exp"] = round(g.pos.sum() / e, 4)
N["gtex_wp_upper95_pct"] = round(100 * wilson(int(g[g.host >= R90].pos.sum()), int((g.host >= R90).sum()))[1], 2)
N["tumour_median_share_pos_wp"] = round(float(tum[(tum.host >= R90) & tum.pos].share.median()), 4)

# TCGA by tumour type
rows = []
for proj, x in tum.groupby("project"):
    w = x[x.host >= R90]
    lo, hi = wilson(int(w.pos.sum()), len(w))
    rows.append({"project": proj, "n": len(x), "pos": int(x.pos.sum()), "prev": x.pos.mean(), "n_wp": len(w),
                 "pos_wp": int(w.pos.sum()), "prev_wp": w.pos.mean() if len(w) else np.nan, "lo": lo, "hi": hi,
                 "median_share_pos": float(x[x.pos].share.median()) if x.pos.any() else np.nan})
tt = pd.DataFrame(rows).sort_values("project")
tt.to_csv(RES / "tcga_by_type.tsv", sep="\t", index=False, float_format="%.6g")
top = tt[tt.n_wp >= 20].sort_values(["prev_wp", "n_wp"], ascending=[False, False])
N["tcga_types_wp20"] = int(len(top))
N["tcga_top_types_wp"] = {r.project: {"n_wp": int(r.n_wp), "prev_wp_pct": round(100 * r.prev_wp, 1)}
                          for r in top.head(8).itertuples()}
N["tcga_types_prev_wp_ge_20pct"] = int((top.prev_wp >= 0.2).sum())

# GTEx by tissue
rows = []
for tis, x in g.groupby("tissue"):
    w = x[x.host >= R90]
    rows.append({"tissue": tis, "n": len(x), "pos": int(x.pos.sum()), "any_read": int((x.j > 0).sum()),
                 "n_wp": len(w), "pos_wp": int(w.pos.sum()),
                 "upper95_wp": (upper95_zero(len(w)) if w.pos.sum() == 0 else wilson(int(w.pos.sum()), len(w))[1])
                 if len(w) else np.nan,
                 "expected_pos": float(p_detect(x.host, s_T).sum())})
gt = pd.DataFrame(rows).sort_values("tissue")
gt.to_csv(RES / "gtex_by_tissue.tsv", sep="\t", index=False, float_format="%.6g")
N["gtex_tissues"] = int(len(gt))
N["gtex_tissues_wp20"] = int((gt.n_wp >= 20).sum())
N["gtex_tissues_wp20_zero_pos"] = int(((gt.n_wp >= 20) & (gt.pos_wp == 0)).sum())
N["gtex_max_tissue_upper95_wp20_pct"] = round(100 * float(gt[gt.n_wp >= 20].upper95_wp.max()), 1)
N["gtex_min_tissue_upper95_wp20_pct"] = round(100 * float(gt[gt.n_wp >= 20].upper95_wp.min()), 1)
g[g.pos][["rail_id", "tissue", "SUBJID", "j", "host", "share"]].sort_values("tissue").to_csv(
    RES / "gtex_positives.tsv", sep="\t", index=False, float_format="%.6g")

# Sensitivity: minimum reads, power, a four-fold lower normal share, host junction; leave-one-tumour-type-out
sens = []
for host in ["H23", "H12"]:
    t2 = frame("tcgav2", mt, host=host)
    tu2 = t2[t2.tissue_class == "tumour"]
    g2 = frame("gtexv2", mg, host=host)
    for k in (2, 3, 5):
        sk, _ = tumour_share(tu2, k)
        for pw in (0.8, 0.9, 0.95):
            for f in (1.0, 0.25):
                r = min_host_for_power(sk * f, pw, k)   # well-covered depth at the share being tested
                ex = float(p_detect(g2.host, sk * f, k).sum())
                o = int((g2.j >= k).sum())
                gw, tw = g2[g2.host >= r], tu2[tu2.host >= r]
                sens.append({"host": host, "min_reads": k, "power": pw, "share_factor": f, "s_T": sk, "R": r,
                             "gtex_obs": o, "gtex_exp": ex, "gtex_obs_over_exp": o / ex if ex > 0 else np.nan,
                             "tumour_n_wp": len(tw), "tumour_prev_wp": (tw.j >= k).mean() if len(tw) else np.nan,
                             "gtex_n_wp": len(gw), "gtex_prev_wp": (gw.j >= k).mean() if len(gw) else np.nan})
sens = pd.DataFrame(sens)
sens.to_csv(RES / "sensitivity.tsv", sep="\t", index=False, float_format="%.6g")
N["sens_oe_max"] = round(float(sens.gtex_obs_over_exp.max()), 4)
N["sens_n_settings"] = int(len(sens))
# the expected count does not depend on power (power only sets the well-covered depth R), so the observed /
# expected ratio takes one value per read threshold, share, and depth reference
N["sens_n_oe_settings"] = int(len(sens.drop_duplicates(["host", "min_reads", "share_factor"])))
# expected GTEx positives if adult samples were positive only as often as well-covered tumours
N["gtex_expected_pos_at_tumour_prev"] = round(e * N["tumour_pos_wp"] / N["tumour_n_wp"], 1)
loo = []
for proj in sorted(tum.project.unique()):
    sx, _ = tumour_share(tum[tum.project != proj])
    loo.append(int(g.pos.sum()) / float(p_detect(g.host, sx).sum()))
N["loo_oe_min"], N["loo_oe_max"] = round(min(loo), 4), round(max(loo), 4)

# Placenta and related SRA runs
s = frame("srav3h", pr)
s["wp"] = s.host >= R90
s["hi_intron"] = s.intron_sum_pct
rows = []
for grp, x in s.groupby("group"):
    w = x[x.wp]
    lo, hi = wilson(int(w.pos.sum()), len(w))
    rows.append({"group": grp, "studies": x.study.nunique(), "runs": len(x), "n_wp": len(w), "pos_wp": int(w.pos.sum()),
                 "prev_wp": w.pos.mean() if len(w) else np.nan, "lo": lo, "hi": hi,
                 "studies_with_pos": int(w[w.pos].study.nunique()), "pos_any": int(x.pos.sum()),
                 "median_share_wp_pos": float(w[w.pos].share.median()) if w.pos.any() else np.nan})
pg = pd.DataFrame(rows).sort_values("group")
pg.to_csv(RES / "placenta_groups.tsv", sep="\t", index=False, float_format="%.6g")
ti = s[s.group == "tissue"]
tw = ti[ti.wp]
lo, hi = wilson(int(tw.pos.sum()), len(tw))
N.update({"plac_tissue_runs": len(ti), "plac_tissue_studies": int(ti.study.nunique()),
          "plac_tissue_n_wp": len(tw), "plac_tissue_pos_wp": int(tw.pos.sum()),
          "plac_tissue_prev_wp_pct": round(100 * tw.pos.mean(), 1), "plac_tissue_prev_wp_lo_pct": round(100 * lo, 1),
          "plac_tissue_prev_wp_hi_pct": round(100 * hi, 1), "plac_tissue_studies_wp": int(tw.study.nunique()),
          "plac_tissue_studies_with_pos": int(tw[tw.pos].study.nunique()),
          "plac_tissue_median_share_pos_wp": round(float(tw[tw.pos].share.median()), 4),
          "plac_tissue_share_over_tumour": round(float(tw[tw.pos].share.median()) / N["tumour_median_share_pos_wp"], 2),
          "plac_tissue_pos_any": int(ti.pos.sum()), "plac_tissue_studies_pos_any": int(ti[ti.pos].study.nunique())})
# per study (tissue)
rows = []
for st, x in ti.groupby("study"):
    w = x[x.wp]
    rows.append({"study": st, "runs": len(x), "n_wp": len(w), "pos_wp": int(w.pos.sum()),
                 "prev_wp": w.pos.mean() if len(w) else np.nan, "pos_any": int(x.pos.sum()),
                 "median_share_wp": float(w.share.median()) if len(w) else np.nan,
                 "compartments": ";".join(sorted(x.compartment.unique())),
                 "trimesters": ";".join(sorted(x.trimester.unique())),
                 "library_selection": ";".join(sorted(x.library_selection.fillna("NA").unique())),
                 "note": x.note.iloc[0]})
ps = pd.DataFrame(rows).sort_values("study")
ps.to_csv(RES / "placenta_tissue_by_study.tsv", sep="\t", index=False, float_format="%.6g")
# leave one study out (tissue, well covered)
loso = []
for st in sorted(tw.study.unique()):
    x = tw[tw.study != st]
    lo2, hi2 = wilson(int(x.pos.sum()), len(x))
    loso.append({"left_out": st, "n_wp": len(x), "pos_wp": int(x.pos.sum()), "prev_wp": x.pos.mean(), "lo": lo2,
                 "hi": hi2})
loso = pd.DataFrame(loso)
loso.to_csv(RES / "placenta_leave_one_study_out.tsv", sep="\t", index=False, float_format="%.6g")
N["plac_loso_prev_min_pct"] = round(100 * loso.prev_wp.min(), 1)
N["plac_loso_lo_min_pct"] = round(100 * loso.lo.min(), 1)
big = ps.sort_values("n_wp", ascending=False).iloc[0]
N["plac_largest_study"] = {"study": big.study, "n_wp": int(big.n_wp), "pos_wp": int(big.pos_wp)}

# strata within tissue (well covered)
rows = []


def strat(label, key, x):
    lo3, hi3 = wilson(int(x.pos.sum()), len(x))
    rows.append({"stratum": label, "level": key, "n_wp": len(x), "pos_wp": int(x.pos.sum()),
                 "prev_wp": x.pos.mean() if len(x) else np.nan, "lo": lo3, "hi": hi3,
                 "studies": int(x.study.nunique()),
                 "median_share_pos": float(x[x.pos].share.median()) if x.pos.any() else np.nan})


for col in ["trimester", "compartment", "complication"]:
    for k, x in tw.groupby(col):
        strat(col, k, x)
sel = tw.library_selection.fillna("NA")
lib = np.where(sel.str.contains("PolyA|Oligo", case=False), "poly(A)",
               np.where(sel.str.contains("RANDOM|Inverse", case=False), "random/rRNA-depleted", "cDNA/unspecified"))
for k in sorted(set(lib)):
    strat("library", k, tw[lib == k])
q = tw.intron_sum_pct
tert = pd.qcut(q, 3, labels=["low", "mid", "high"])
for k in ["low", "mid", "high"]:
    strat("intronic read fraction tertile", k, tw[tert == k])
pd.DataFrame(rows).to_csv(RES / "placenta_strata.tsv", sep="\t", index=False, float_format="%.6g")
rho, pv = stats.spearmanr(tw.intron_sum_pct, tw.pos.astype(int), nan_policy="omit")
N["plac_intron_frac_vs_pos_spearman"] = round(float(rho), 3)
N["plac_intron_frac_vs_pos_p"] = float(f"{pv:.3g}")
# villi-only, first trimester and term
for lab, m in [("first", (tw.trimester == "first")), ("term", (tw.trimester == "term")),
               ("villi", tw.compartment == "villi"), ("decidua", tw.compartment == "decidua"),
               ("membranes", tw.compartment == "membranes"), ("no_complication", tw.complication == "none"),
               ("complication_or_unknown", tw.complication != "none"),
               ("term_no_complication", (tw.trimester == "term") & (tw.complication == "none")),
               ("term_complication_or_unknown", (tw.trimester == "term") & (tw.complication != "none"))]:
    x = tw[m]
    lo4, hi4 = wilson(int(x.pos.sum()), len(x))
    N[f"plac_{lab}_n_wp"], N[f"plac_{lab}_pos_wp"] = len(x), int(x.pos.sum())
    N[f"plac_{lab}_prev_wp_pct"] = round(100 * x.pos.mean(), 1) if len(x) else None
    N[f"plac_{lab}_lo_pct"], N[f"plac_{lab}_hi_pct"] = round(100 * lo4, 1), round(100 * hi4, 1)
# sensitivity in placenta: J1b, L1any and host H12
for lab, tgt, host in [("J1b", "J1b", "H23"), ("L1any", "L1any", "H23"), ("J1_hostH12", "J1", "H12")]:
    t3 = frame("tcgav2", mt, target=tgt, host=host)
    tu3 = t3[t3.tissue_class == "tumour"]
    s3_, _ = tumour_share(tu3)
    r3 = min_host_for_power(s3_)
    p3 = frame("srav3h", pr, target=tgt, host=host)
    w3 = p3[(p3.group == "tissue") & (p3.host >= r3)]
    g3 = frame("gtexv2", mg, target=tgt, host=host)
    N[f"sens_{lab}"] = {"s_T": round(s3_, 5), "R90": r3, "plac_n_wp": len(w3), "plac_pos_wp": int(w3.pos.sum()),
                        "plac_prev_wp_pct": round(100 * w3.pos.mean(), 1) if len(w3) else None,
                        "gtex_pos": int(g3.pos.sum()),
                        "gtex_oe": round(int(g3.pos.sum()) / float(p_detect(g3.host, s3_).sum()), 4)}

# Unbiased SRA scan: every srav3h study with >= 10 well-covered runs
allsra = ms[ms.comp == "srav3h"][["rail_id", "J1", "H23"]].merge(sra, on="rail_id", how="left")
allsra = allsra[allsra.H23 >= R90]
allsra["pos"] = allsra.J1 >= MIN_READS
CANCER = re.compile(r"cancer|tumou?r|carcinoma|leuk|lymphoma|melanoma|glioma|sarcoma|neoplas|metasta|myeloma|"
                    r"blastoma|cell line|HeLa|HEK|K562|MCF|xenograft|HepG2|A549|HCT116|organoid|iPSC|ESC\b|"
                    r"embryonic stem|pluripotent|immortali|transformed", re.I)
scan = []
for st, x in allsra.groupby("study"):
    if len(x) < 10:
        continue
    txt = " ".join(x.study_title.fillna("").head(1)) + " " + " ".join(x.sample_attributes.fillna("").head(20))
    scan.append({"study": st, "n_wp": len(x), "pos_wp": int(x.pos.sum()), "prev_wp": x.pos.mean(),
                 "cancer_or_line_or_stem": bool(CANCER.search(txt)),
                 "placenta_labelled": bool(st in set(pr.study)),
                 "study_title": str(x.study_title.iloc[0])[:120]})
scan = pd.DataFrame(scan).sort_values(["prev_wp", "n_wp"], ascending=[False, False])
scan.to_csv(RES / "sra_study_scan.tsv", sep="\t", index=False, float_format="%.6g")
N["sra_studies_scanned"] = int(len(scan))
N["sra_studies_prev_ge_50"] = int((scan.prev_wp >= 0.5).sum())

json.dump(N, open(RES / "numbers_power.json", "w"), indent=1)
# per-sample table for the figure
keep = ["rail_id", "j", "host", "share", "pos"]
a = tum[keep + ["project"]].assign(set="TCGA tumour", wp=tum.host >= R90)
b = g[keep + ["tissue"]].assign(set="GTEx", wp=g.host >= R90)
c = s[keep + ["group", "study", "trimester", "compartment"]].assign(set="SRA placenta-related", wp=s.wp)
pd.concat([a, b, c]).to_csv(BIG / "per_sample_l1met.tsv.gz", sep="\t", index=False)
print(json.dumps(N, indent=1))
