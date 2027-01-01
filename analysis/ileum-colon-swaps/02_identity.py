"""Expression identity of every GSE193677 biopsy against its segment label.

1. Two-marker rule (HOXA13, FABP6; log2 CPM from the raw counts), cut at the midpoint of the healthy-ileum and
   healthy-rectum medians; reciprocal patients = a colon-labelled biopsy with ileal identity and an ileum-labelled
   biopsy of the same patient with colonic identity. Variants: distal colon only (main), any colon segment, HOXA13
   alone.
2. Composite ileal index rule, mean(FABP6, SLC10A2, APOA4) - mean(HOXA13, HOXB13), cut at the healthy midpoint, on
   log2 CPM and on the depositors' adjusted values.
3. A transcriptome-wide check: an ileal and a colonic gene program (150 genes each) learned from non-IBD control
   biopsies, sharing no gene with the rules or the metaplasia scores; calibrated by 5-fold cross-validation over
   control patients. Reciprocal patients by this check are split into exchanges of two labels and rotations of three.
4. Sex check: XIST and Y-chromosome genes against the recorded sex.
5. Chance expectation for the reciprocal co-occurrence (hypergeometric), a grid of cut-offs, per-patient patterns,
   and the effect of removing the flagged samples on whole-cohort contrasts.
"""
import json

import numpy as np
import pandas as pd
from scipy import stats

from common import (ADJM, COLON, DISTAL, LCPM, PANETH, PYLORIC, RES, RULE_B_COLONIC, RULE_B_ILEAL, RULE_GENES,
                    SAMPLES, SCORE, SI12, X_GENE, Y_GENES, write_tsv)

out = {}
t = pd.read_csv(SAMPLES, sep="\t")
lc = pd.read_parquet(LCPM)[t["biopsy"]]
adj = pd.read_parquet(ADJM)[t["biopsy"]]
t = t.set_index("biopsy")
out["n_biopsies"] = int(len(t))
out["n_patients"] = int(t["patient"].nunique())
out["n_ileum_labelled"] = int((t.region == "Ileum").sum())
out["n_colon_labelled"] = int(t.region.isin(COLON).sum())
out["title_region_disagreements"] = int((t.region != t.title_region).sum())
out["title_type_disagreements"] = int((t.typere != t.title_type).sum())
out["n_genes_log2cpm"] = int(lc.shape[0])
out["n_genes_adjusted"] = int(adj.shape[0])

for g in ["HOXA13", "FABP6", "SATB2", "HOXB13", "SLC10A2", "APOA4"]:
    t[g] = lc.loc[g].values
ctrl = t.diseasebi == "Control"
hc_il = ctrl & (t.region == "Ileum")
hc_re = ctrl & (t.region == "Rectum")
ref = {}
for name, m in [("ileum", hc_il), ("rectum", hc_re)]:
    ref[name] = {"n": int(m.sum())}
    for g in ["HOXA13", "FABP6", "SATB2"]:
        ref[name][g + "_median"] = float(t.loc[m, g].median())
        ref[name][g + "_p05"] = float(t.loc[m, g].quantile(0.05))
        ref[name][g + "_p95"] = float(t.loc[m, g].quantile(0.95))
out["healthy_refs"] = ref

# ---------------- rule A: two markers ----------------
hox_cut = (ref["ileum"]["HOXA13_median"] + ref["rectum"]["HOXA13_median"]) / 2
fab_cut = (ref["ileum"]["FABP6_median"] + ref["rectum"]["FABP6_median"]) / 2
out["ruleA_cuts"] = {"HOXA13": hox_cut, "FABP6": fab_cut}


def rule_a(hcut, fcut, hox_only=False):
    if hox_only:
        ileal = t.HOXA13 < hcut
        colonic = t.HOXA13 > hcut
    else:
        ileal = (t.HOXA13 < hcut) & (t.FABP6 > fcut)
        colonic = (t.HOXA13 > hcut) & (t.FABP6 < fcut)
    return ileal, colonic


def reciprocal(ileal, colonic, colon_regions, extra=None):
    c = t.region.isin(colon_regions) & ileal
    if extra is not None:
        c &= extra
    i = (t.region == "Ileum") & colonic
    return sorted(set(t.loc[c, "patient"]) & set(t.loc[i, "patient"]))


ileal_A, colonic_A = rule_a(hox_cut, fab_cut)
t["ileal_A"], t["colonic_A"] = ileal_A, colonic_A
recA = reciprocal(ileal_A, colonic_A, DISTAL)
recA_any = reciprocal(ileal_A, colonic_A, COLON)
ih, ch = rule_a(hox_cut, fab_cut, hox_only=True)
recA_hox = reciprocal(ih, ch, COLON)
out["ruleA_reciprocal_distal"] = recA
out["ruleA_reciprocal_any_colon"] = recA_any
out["ruleA_reciprocal_hoxa13_only"] = recA_hox
out["ruleA_colon_labelled_ileal_n"] = int((t.region.isin(COLON) & ileal_A).sum())
out["ruleA_colon_labelled_ileal_patients"] = int(t.loc[t.region.isin(COLON) & ileal_A, "patient"].nunique())
out["ruleA_distal_labelled_ileal_n"] = int((t.region.isin(DISTAL) & ileal_A).sum())
out["ruleA_ileum_labelled_colonic_n"] = int(((t.region == "Ileum") & colonic_A).sum())
out["ruleA_ileum_labelled_colonic_patients"] = int(t.loc[(t.region == "Ileum") & colonic_A, "patient"].nunique())

# grid of cut-offs (sensitivity)
grid = []
for hc in np.round(np.arange(2.0, 4.51, 0.25), 2):
    for fc in np.round(np.arange(5.0, 8.51, 0.5), 2):
        il, co = rule_a(hc, fc)
        grid.append({"HOXA13_cut": hc, "FABP6_cut": fc, "reciprocal_distal": len(reciprocal(il, co, DISTAL)),
                     "reciprocal_any_colon": len(reciprocal(il, co, COLON)),
                     "core_in": len(set(reciprocal(il, co, COLON)) & set(recA))})
grid = pd.DataFrame(grid)
write_tsv(grid, "cutoff_grid.tsv")
out["grid_reciprocal_any_colon_min"] = int(grid.reciprocal_any_colon.min())
out["grid_reciprocal_any_colon_max"] = int(grid.reciprocal_any_colon.max())
out["grid_core_retained_min"] = int(grid.core_in.min())
out["grid_n"] = int(len(grid))

# ---------------- rule B: composite index ----------------
for label, E in [("log2cpm", lc), ("adjusted", adj)]:
    idx = E.loc[RULE_B_ILEAL].mean(0) - E.loc[RULE_B_COLONIC].mean(0)
    thr = (idx[hc_il.values].median() + idx[hc_re.values].median()) / 2
    il = pd.Series(idx.values > thr, index=t.index)
    t["index_B_" + label] = idx.values
    t["ileal_B_" + label] = il
    c_all = t.region.isin(COLON) & il
    i_col = (t.region == "Ileum") & ~il
    rec_all = sorted(set(t.loc[c_all, "patient"]) & set(t.loc[i_col, "patient"]))
    rec_inf = sorted(set(t.loc[c_all & (t.typere == "I"), "patient"]) & set(t.loc[i_col, "patient"]))
    out["ruleB_" + label] = {
        "healthy_ileum_median": float(idx[hc_il.values].median()),
        "healthy_rectum_median": float(idx[hc_re.values].median()),
        "threshold": float(thr),
        "reciprocal_all": rec_all, "reciprocal_inflamed_colon": rec_inf,
        "colon_labelled_ileal_n": int(c_all.sum()),
        "colon_labelled_ileal_patients": int(t.loc[c_all, "patient"].nunique()),
        "ileum_labelled_colonic_n": int(i_col.sum()),
        "ileum_labelled_colonic_ibd_n": int((i_col & (t.diseasebi == "IBD")).sum()),
        "unpaired_colon_ileal_patients": int(len(set(t.loc[c_all, "patient"]) - set(t.loc[i_col, "patient"]))),
    }

# ---------------- chance expectation for reciprocal co-occurrence ----------------
def hyper(ileal, colonic, colon_regions):
    pts_il = set(t.loc[t.region == "Ileum", "patient"])
    pts_co = set(t.loc[t.region.isin(colon_regions), "patient"])
    pop = pts_il & pts_co
    a = set(t.loc[t.region.isin(colon_regions) & ileal, "patient"]) & pop
    b = set(t.loc[(t.region == "Ileum") & colonic, "patient"]) & pop
    k = len(a & b)
    exp = len(a) * len(b) / len(pop)
    p = stats.hypergeom.sf(k - 1, len(pop), len(a), len(b))
    return {"population_patients": len(pop), "patients_colon_ileal": len(a), "patients_ileum_colonic": len(b),
            "observed": k, "expected": exp, "p": float(p)}


out["chance_ruleA_distal"] = hyper(ileal_A, colonic_A, DISTAL)
out["chance_ruleA_any_colon"] = hyper(ileal_A, colonic_A, COLON)
out["chance_ruleB_log2cpm"] = hyper(t["ileal_B_log2cpm"], ~t["ileal_B_log2cpm"], COLON)
out["chance_ruleB_adjusted"] = hyper(t["ileal_B_adjusted"], ~t["ileal_B_adjusted"], COLON)

# ---------------- transcriptome-wide check: ileal and colonic gene programs ----------------
# Two programs learned from non-inflamed biopsies of non-IBD controls: the NPROG genes most higher in ileum than in
# colon and the NPROG most higher in colon than in ileum (difference of medians). The identity-rule genes, the
# metaplasia, Paneth, pyloric and small-intestinal scores, and mitochondrial and ribosomal genes are excluded, so the
# check shares no gene with the rules or the scores. Each program is the mean log2 CPM of its genes, rescaled so that
# the healthy-colon median is 0 and the healthy-ileum median 1 (ileal program), or the reverse (colonic program).
NPROG = 150
exclude = set(RULE_GENES) | set(SCORE) | set(SI12) | set(PANETH) | set(PYLORIC)
train = ctrl & (t.typere == "NonI")
il_tr = train & (t.region == "Ileum")
co_tr = train & t.region.isin(COLON)
expressed = lc.index[(lc.loc[:, il_tr.values].median(1) >= 1.0) | (lc.loc[:, co_tr.values].median(1) >= 1.0)]
genes_all = [g for g in expressed if g not in exclude and not g.startswith(("MT-", "RPL", "RPS"))]


def programs(il_mask, co_mask):
    d = lc.loc[genes_all, il_mask.values].median(1) - lc.loc[genes_all, co_mask.values].median(1)
    d = d.sort_values(kind="stable")
    return list(d.index[::-1][:NPROG]), list(d.index[:NPROG])


def score(genes, hi_mask, lo_mask):
    m = lc.loc[genes].mean(0)
    hi, lo = m[hi_mask.values].median(), m[lo_mask.values].median()
    return (m - lo) / (hi - lo)


def call(ip, cp):
    return np.where((ip > 0.5) & (cp < 0.5), "ileal", np.where((ip < 0.5) & (cp > 0.5), "colonic", "intermediate"))


# 5-fold cross-validation over control patients: programs learned without the held-out patients
pts = sorted(t.loc[train, "patient"].unique())
rng = np.random.default_rng(0)
fold = {pts[i]: k % 5 for k, i in enumerate(rng.permutation(len(pts)))}
t["cv_fold"] = t.patient.map(fold)
cv = []
for k in range(5):
    keep = t.cv_fold != k
    gi, gc = programs(il_tr & keep, co_tr & keep)
    ip = score(gi, il_tr & keep, co_tr & keep)
    cp = score(gc, co_tr & keep, il_tr & keep)
    te = train & (t.cv_fold == k)
    c = call(ip[te.values].values, cp[te.values].values)
    cv.append(pd.DataFrame({"biopsy": t.index[te.values], "label": np.where(t.region[te] == "Ileum", "ileal", "colonic"),
                            "call": c}))
cv = pd.concat(cv)
out["programs"] = {
    "n_genes": NPROG, "n_candidate_genes": len(genes_all), "n_train_biopsies": int(train.sum()),
    "n_train_patients": len(pts), "cv_n": int(len(cv)), "cv_agree": int((cv.label == cv.call).sum()),
    "cv_intermediate": int((cv.call == "intermediate").sum()),
    "cv_opposite": cv.loc[(cv.call != "intermediate") & (cv.label != cv.call), "biopsy"].tolist(),
}
gi, gc = programs(il_tr, co_tr)
t["ileal_prog"] = score(gi, il_tr, co_tr).values
t["colonic_prog"] = score(gc, co_tr, il_tr).values
t["identity"] = call(t.ileal_prog.values, t.colonic_prog.values)
write_tsv(pd.DataFrame({"program": ["ileal"] * NPROG + ["colonic"] * NPROG, "gene": gi + gc}), "program_genes.tsv")
for name, m in [("healthy_ileum", ctrl & (t.region == "Ileum")), ("healthy_colon", ctrl & t.region.isin(COLON))]:
    out["programs"][name] = {"n": int(m.sum()),
                             "ileal_p05": float(t.loc[m, "ileal_prog"].quantile(0.05)),
                             "ileal_p95": float(t.loc[m, "ileal_prog"].quantile(0.95)),
                             "colonic_p05": float(t.loc[m, "colonic_prog"].quantile(0.05)),
                             "colonic_p95": float(t.loc[m, "colonic_prog"].quantile(0.95))}
# colonic samples split by HOXA13, the distal positional marker (healthy caecum median low, rectum high)
t["colon_part"] = np.where(t.identity != "colonic", "", np.where(t.HOXA13 > hox_cut, "HOXA13-high", "HOXA13-low"))
lab_colon = t.region.isin(COLON)
out["programs_colon_labelled_ileal"] = int((lab_colon & (t.identity == "ileal")).sum())
out["programs_ileum_labelled_colonic"] = int(((t.region == "Ileum") & (t.identity == "colonic")).sum())
il_col = t[(t.region == "Ileum") & (t.identity == "colonic")]
out["programs_ileum_labelled_colonic_hoxa13_high"] = int((il_col.colon_part == "HOXA13-high").sum())
out["programs_ileum_labelled_colonic_hoxa13_low"] = int((il_col.colon_part == "HOXA13-low").sum())
out["programs_ileum_labelled_intermediate"] = int(((t.region == "Ileum") & (t.identity == "intermediate")).sum())
recP = reciprocal(t.identity == "ileal", t.identity == "colonic", COLON)
out["programs_reciprocal"] = recP
out["chance_programs"] = hyper(t.identity == "ileal", t.identity == "colonic", COLON)
for g in ["HOXA13", "FABP6", "SATB2"]:
    for seg in ["Cecum", "Rectum"]:
        m = ctrl & (t.region == seg)
        out["healthy_refs"][seg.lower() + "_" + g + "_median"] = float(t.loc[m, g].median())

# ---------------- sex check ----------------
ymean = lc.loc[Y_GENES].mean(0)
xist = lc.loc[X_GENE]
t["y_mean"], t["xist"] = ymean.values, xist.values
t["sex_call"] = np.where((ymean.values > 3) & (xist.values < 5), "Male",
                         np.where((ymean.values < 3) & (xist.values > 5), "Female", "unclear"))
t["sex_match"] = t.sex_call == t.sex
out["sex_unclear_n"] = int((t.sex_call == "unclear").sum())
out["sex_mismatch_n"] = int(((t.sex_call != "unclear") & ~t.sex_match).sum())

# ---------------- exchanges and rotations among reciprocal patients ----------------
# For each patient that is reciprocal by the gene programs: if the patient has a caecum-labelled biopsy, the
# ileum-labelled biopsy looks like HOXA13-low colon (caecum-like) and the caecum-labelled biopsy looks like
# HOXA13-high colon (rectum-like), the three labels appear rotated; otherwise two labels appear exchanged.
rows = []
for p in recP:
    sub = t[t.patient == p]
    il = sub[sub.region == "Ileum"]
    ce = sub[sub.region == "Cecum"]
    rot = bool(len(ce) and (il.colon_part == "HOXA13-low").any() and (ce.colon_part == "HOXA13-high").any())
    rows.append({"patient": p, "kind": "rotation of three labels" if rot else "exchange of two labels",
                 "labels": ";".join(sub.region), "identities": ";".join(
                     np.where(sub.identity == "colonic", "colonic/" + sub.colon_part, sub.identity)),
                 "biopsy_numbers": ";".join(sub.index.str.replace(r"^.*_Biopsy_", "", regex=True))})
kinds = pd.DataFrame(rows)
write_tsv(kinds, "reciprocal_kinds.tsv")
rp = kinds
out["programs_exchange_n"] = int((kinds.kind == "exchange of two labels").sum())
out["programs_rotation_n"] = int((kinds.kind == "rotation of three labels").sum())
out["programs_rotation_patients"] = sorted(kinds.loc[kinds.kind == "rotation of three labels", "patient"],
                                           key=lambda s: int(s.split("_")[-1]))
pr = kinds

# ---------------- per-patient evidence for every patient flagged by any rule ----------------
core = set(recA)
allrec = (core | set(recA_any) | set(out["ruleB_log2cpm"]["reciprocal_all"]) |
          set(out["ruleB_adjusted"]["reciprocal_all"]) | set(recP))
t["core_patient"] = t.patient.isin(core)
t["any_reciprocal_patient"] = t.patient.isin(allrec)
rows = []
for p in sorted(allrec, key=lambda s: int(s.split("_")[-1])):
    sub = t[t.patient == p]
    rows.append({
        "patient": p, "disease": sub.ibd_disease.iloc[0], "recorded_sex": sub.sex.iloc[0],
        "ruleA_distal": p in recA, "ruleA_any_colon": p in recA_any,
        "ruleB_log2cpm": p in out["ruleB_log2cpm"]["reciprocal_all"],
        "ruleB_adjusted": p in out["ruleB_adjusted"]["reciprocal_all"],
        "programs_reciprocal": p in set(recP),
        "kind": kinds.set_index("patient").loc[p, "kind"] if p in set(recP) else "",
        "sex_calls_all_match": bool((sub.sex_call == sub.sex).all()),
        "biopsies": ";".join(f"{r.gsm}|{r.region}|{r.typere}|HOXA13={r.HOXA13:.2f}|FABP6={r.FABP6:.2f}|{r.identity}"
                             + (f"/{r.colon_part}" if r.colon_part else "") for r in sub.itertuples()),
    })
pp = pd.DataFrame(rows)
pp["n_rules"] = pp[["ruleA_distal", "ruleA_any_colon", "ruleB_log2cpm", "ruleB_adjusted", "programs_reciprocal"]].sum(axis=1)
write_tsv(pp, "reciprocal_patients.tsv")
out["union_flagged_patients"] = int(len(pp))
out["all_five_rules_patients"] = int((pp.n_rules == 5).sum())
out["union_sex_consistent"] = int(pp.sex_calls_all_match.sum())

# core samples (two-marker rule, distal colon): transcriptome calls and marker ranges
cs = t[t.core_patient]
cc = cs[cs.region.isin(DISTAL) & cs.ileal_A]
ci = cs[(cs.region == "Ileum") & cs.colonic_A]
out["core_colon_samples_n"] = int(len(cc))
out["core_ileum_samples_n"] = int(len(ci))
out["core_colon_programs_ileal"] = int((cc.identity == "ileal").sum())
out["core_ileum_programs_colonic"] = int((ci.identity == "colonic").sum())
out["core_ileum_programs_colonic_hoxa13_high"] = int((ci.colon_part == "HOXA13-high").sum())
out["core_colon_colonic_prog_range"] = [float(cc.colonic_prog.min()), float(cc.colonic_prog.max())]
out["core_colon_ileal_prog_range"] = [float(cc.ileal_prog.min()), float(cc.ileal_prog.max())]
out["core_ileum_colonic_prog_range"] = [float(ci.colonic_prog.min()), float(ci.colonic_prog.max())]
out["core_ileum_ileal_prog_range"] = [float(ci.ileal_prog.min()), float(ci.ileal_prog.max())]
out["core_colon_HOXA13_range"] = [float(cc.HOXA13.min()), float(cc.HOXA13.max())]
out["core_colon_FABP6_range"] = [float(cc.FABP6.min()), float(cc.FABP6.max())]
out["core_ileum_HOXA13_range"] = [float(ci.HOXA13.min()), float(ci.HOXA13.max())]
out["core_ileum_FABP6_range"] = [float(ci.FABP6.min()), float(ci.FABP6.max())]
out["core_colon_SATB2_range"] = [float(cc.SATB2.min()), float(cc.SATB2.max())]
out["core_colon_regions"] = cc.region.value_counts().to_dict()
out["core_disease"] = cs.drop_duplicates("patient").ibd_disease.value_counts().to_dict()
out["core_colon_typere"] = cc.typere.value_counts().to_dict()
out["core_ileum_typere"] = ci.typere.value_counts().to_dict()
out["core_samples_n"] = int(len(cs))
out["core_samples_sex_match"] = int(cs.sex_match.sum())
oc = cs[cs.region.isin(COLON) & ~cs.index.isin(cc.index)]
out["core_patients_with_other_colonic_biopsy"] = int(oc.loc[oc.identity == "colonic", "patient"].nunique())
write_tsv(pd.concat([cc, ci]).reset_index()[["biopsy", "gsm", "patient", "region", "typere", "ibd_disease", "HOXA13",
                                             "FABP6", "SATB2", "ileal_prog", "colonic_prog", "identity",
                                             "colon_part", "sex", "sex_call"]]
          .sort_values(["patient", "region"]), "core_pairs.tsv")

# ileal-looking 'rectum' biopsies in patients whose every biopsy is ileal by the programs and low in HOXA13
# (pattern expected of an ileal pouch)
pat = []
for p, sub in t.groupby("patient"):
    pat.append({"patient": p, "regions": ",".join(sorted(set(sub.region))), "disease": sub.ibd_disease.iloc[0],
                "all_ileal": bool(((sub.identity == "ileal") & (sub.HOXA13 < hox_cut)).all()),
                "rectum_ileal": bool(((sub.region == "Rectum") & (sub.identity == "ileal")).any())})
pat = pd.DataFrame(pat)
pl = pat[pat.all_ileal & pat.rectum_ileal]
out["pouch_like_patients"] = int(len(pl))
out["pouch_like_disease"] = pl.disease.value_counts().to_dict()
out["pouch_like_regions"] = pl.regions.value_counts().to_dict()
write_tsv(pl, "pouch_like_patients.tsv")

# ---------------- what removing the flagged samples changes in whole-cohort contrasts ----------------
flag = t.core_patient & ((t.region.isin(DISTAL) & t.ileal_A) | ((t.region == "Ileum") & t.colonic_A))
out["core_flagged_samples"] = int(flag.sum())
ibd = t.diseasebi == "IBD"


def contrast(a, b):
    return lc.loc[:, a.values].mean(1) - lc.loc[:, b.values].mean(1)


expr_genes = lc.index[lc.median(1) >= 1]
infl_all = contrast(ibd & lab_colon & (t.typere == "I"), ibd & lab_colon & (t.typere == "NonI")).loc[expr_genes]
infl_cln = contrast(ibd & lab_colon & (t.typere == "I") & ~flag, ibd & lab_colon & (t.typere == "NonI") & ~flag).loc[expr_genes]
seg_all = contrast(ibd & (t.region == "Ileum"), ibd & lab_colon).loc[expr_genes]
seg_cln = contrast(ibd & (t.region == "Ileum") & ~flag, ibd & lab_colon & ~flag).loc[expr_genes]
out["unaffected"] = {
    "n_genes": int(len(expr_genes)),
    "inflamed_vs_noninflamed_colon_r": float(np.corrcoef(infl_all, infl_cln)[0, 1]),
    "inflamed_vs_noninflamed_colon_max_abs_change": float((infl_all - infl_cln).abs().max()),
    "ileum_vs_colon_r": float(np.corrcoef(seg_all, seg_cln)[0, 1]),
    "ileum_vs_colon_max_abs_change": float((seg_all - seg_cln).abs().max()),
    "ileum_vs_colon_max_gene": str((seg_all - seg_cln).abs().idxmax()),
}

# sample-level table for figures
fig_cols = ["gsm", "patient", "region", "typere", "diseasebi", "ibd_disease", "HOXA13", "FABP6", "SATB2",
            "index_B_log2cpm", "index_B_adjusted", "ileal_A", "colonic_A", "ileal_B_log2cpm", "ileal_B_adjusted",
            "ileal_prog", "colonic_prog", "identity", "colon_part", "sex",
            "sex_call", "core_patient",
            "any_reciprocal_patient"]
write_tsv(t[fig_cols].reset_index(), "identity_all.tsv")
json.dump(out, open(RES / "identity.json", "w"), indent=1, sort_keys=True, default=float)
print(json.dumps({k: v for k, v in out.items() if not isinstance(v, list) or len(v) < 20}, indent=1, default=float))
