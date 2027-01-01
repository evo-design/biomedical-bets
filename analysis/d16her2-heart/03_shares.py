#!/usr/bin/env python3
"""d16HER2 share per sample and per group, from Snaptron junction counts (recount3 alignments).

Share (default) = skip / (skip + mean(inc1, inc2)), where skip joins ERBB2 exon 15 to exon 17 and inc1, inc2 are the exon
15-16 and 16-17 junctions of MANE ERBB2. A sample is informative when skip + mean inclusion >= 20 reads.
Alternative references (sensitivity): inc1 only, inc2 only, and the flanking constitutive junctions (exon 14-15 and
17-18), for which share = skip / mean(flank1, flank2).

Groups: GTEx v8 tissues (SMTSD); TCGA projects x {tumour, adjacent normal}, with the aliquots of one sample
(15-character barcode) summed; TCGA-BRCA primary tumours by clinical HER2 category; heart from living patients or
organ donors (living atrial appendage, non-failing donor atria, non-failing left ventricle, failing or diseased left ventricle) and
cultured cell types (srav3h studies and sample classes in common.py). In srav3h the runs of one sample are summed, and
the samples of one person within a group (two atria, left ventricle and septum, or left ventricle before and after LVAD
support) are summed, so each person counts once.
Also: ischaemic time quartiles, RNA integrity and Hardy scale (death type) in GTEx heart and aorta; informative-read
thresholds; leave-one-study-out; the HER2-positive-to-heart share ratio for each heart source; TCGA adjacent normal
against GTEx for the same organ; within-ERBB2 exon-skip base rate; competing junctions.
Outputs: results/sample_shares.tsv.gz, group_shares.tsv, share_sensitivity.tsv, share_ratios.tsv, gtex_death_type.tsv,
erbb2_exon_baserate.tsv, results/n03.json
"""
import json
from scipy import stats
from common import *

rng = np.random.default_rng(SEED)
ex, J = erbb2_junctions()
print("junctions", J, flush=True)

# ------------------------------------------------------------------ metadata
g = pd.read_csv(SNAP / "gtexv2_samples.tsv", sep="\t", dtype=str, low_memory=False,
                usecols=["rail_id", "SAMPID", "SMTSD", "SMTSISCH", "SMRIN", "DTHHRDY", "junction_coverage"])
g["rail_id"] = g.rail_id.astype(int)
t = pd.read_csv(SNAP / "tcgav2_samples.tsv", sep="\t", dtype=str, low_memory=False,
                usecols=["rail_id", "tcga_barcode", "gdc_cases.project.project_id", "gdc_cases.samples.sample_type",
                         "gdc_cases.case_id", "xml_her2_immunohistochemistry_level_result",
                         "xml_lab_proc_her2_neu_immunohistochemistry_receptor_status",
                         "xml_lab_procedure_her2_neu_in_situ_hybrid_outcome_type", "junction_coverage"])
t = t.rename(columns={"gdc_cases.project.project_id": "project", "gdc_cases.samples.sample_type": "stype",
                      "gdc_cases.case_id": "case", "xml_her2_immunohistochemistry_level_result": "ihc",
                      "xml_lab_proc_her2_neu_immunohistochemistry_receptor_status": "ihc_status",
                      "xml_lab_procedure_her2_neu_in_situ_hybrid_outcome_type": "ish"})
t["rail_id"] = t.rail_id.astype(int)
sra = sra_rails()

jg = read_snaptron(SNAP / "erbb2_gtexv2.tsv.gz")
jt = read_snaptron(SNAP / "erbb2_tcgav2.tsv.gz")
js = read_snaptron_many([p for st in sorted(SRA_STUDIES) for p in sorted(SNAP.glob(f"erbb2_srav3h_{st}_*.tsv.gz"))])
for name, jx in [("gtexv2", jg), ("tcgav2", jt), ("srav3h", js)]:
    for k, v in J.items():
        if v not in jx:
            raise SystemExit(f"{k} {v} missing from {name}")


def add_counts(d, jx):
    for k, v in J.items():
        d[k] = counts(jx, v, d.rail_id.tolist())
    return derive(d)


def derive(d):
    d["inc"] = (d.inc1 + d.inc2) / 2
    d["flank"] = (d.flank1 + d.flank2) / 2
    d["inf"] = d.skip + d.inc
    with np.errstate(invalid="ignore", divide="ignore"):
        d["share"] = np.where(d.inf > 0, d.skip / d.inf, np.nan)
        d["share_inc1"] = np.where(d.skip + d.inc1 > 0, d.skip / (d.skip + d.inc1), np.nan)
        d["share_inc2"] = np.where(d.skip + d.inc2 > 0, d.skip / (d.skip + d.inc2), np.nan)
        d["share_flank"] = np.where(d.flank > 0, d.skip / d.flank, np.nan)
    return d


dg_runs = add_counts(g.copy(), jg)
# a few GTEx samples were sequenced in more than one run: the runs of one sample (SAMPID) are summed, so each sample
# counts once (pooled sums below use every run, which gives the same totals)
N_GTEX_RUNS = int(len(dg_runs))
dg_runs["jc"] = pd.to_numeric(dg_runs.junction_coverage, errors="raise")
dg = (dg_runs.sort_values("rail_id").groupby("SAMPID", as_index=False)
        .agg(rail_id=("rail_id", "min"), n_runs=("rail_id", "size"), junction_coverage=("jc", "sum"),
             **{c: (c, "first") for c in ["SMTSD", "SMTSISCH", "SMRIN", "DTHHRDY"]}, **{k: (k, "sum") for k in J}))
dg = derive(dg)
dg["junction_coverage"] = dg.junction_coverage.astype(str)   # written as read (integer text), not as a rounded float
dg["source"], dg["group"] = "GTEx", dg.SMTSD
# TCGA: counts per aliquot (kept for the within-ERBB2 base rate), then summed over the aliquots of one sample
ta = t.copy()
for k, v in J.items():
    ta[k] = counts(jt, v, ta.rail_id.tolist())
st = ta.stype.replace({"Primary solid Tumor": "Primary Tumor"})
ta["tissue"] = np.where(st == "Primary Tumor", "tumour", np.where(st == "Solid Tissue Normal", "adjacent normal", None))
ta["group"] = np.where(ta.tissue.notna(), ta.project + " " + ta.tissue.astype(str), None)
ta["sample15"] = ta.tcga_barcode.astype(str).str[:15]
ta["jc"] = pd.to_numeric(ta.junction_coverage, errors="coerce")
first = ["tcga_barcode", "project", "stype", "case", "ihc", "ihc_status", "ish", "tissue", "group"]
dt = (ta.sort_values("rail_id").groupby("sample15", as_index=False, dropna=False)
        .agg(rail_id=("rail_id", "min"), n_aliquots=("rail_id", "size"), junction_coverage=("jc", "sum"),
             **{c: (c, "first") for c in first}, **{k: (k, "sum") for k in J}))
dt = derive(dt)
dt["source"] = "TCGA"
N_TCGA_ALIQUOTS = int(len(ta))
# srav3h: runs are summed into biological samples (sample_acc); rail_id keeps the first run of each sample
dr = pd.DataFrame({"rail_id": list(sra)})
for k, c in enumerate(["study", "group", "sample_acc", "source_name"]):
    dr[c] = [sra[r][k] for r in dr.rail_id]
for k, v in J.items():
    dr[k] = counts(js, v, dr.rail_id.tolist())
ds = (dr.groupby(["study", "group", "sample_acc", "source_name"], as_index=False)
        .agg(rail_id=("rail_id", "min"), n_runs=("rail_id", "size"), **{k: (k, "sum") for k in J}))
N_SRA_RUNS = int(len(dr))
N_SRA_SAMPLES = int(len(ds))
# Each person counts once within a group: samples of one person in the same group are summed. Three heart studies
# sampled people more than once: SRP188219 (left and right atrial appendage of each patient, titles SR_LA_7 and
# SR_RA_7), SRP136481 (left and right atrium, and left ventricle and septum, of each donor heart, attribute "heart id"),
# and SRP021193 (left ventricle of each patient before and after LVAD support, titles ICM1 and ICM+LVAD1).
meta = pd.read_csv(SNAP / "srav3h_selected_samples.tsv", sep="\t", dtype=str, low_memory=False,
                   usecols=["sample_acc", "sample_title", "sample_attributes"]).drop_duplicates("sample_acc")
TITLE, ATTRS = dict(zip(meta.sample_acc, meta.sample_title)), dict(zip(meta.sample_acc, meta.sample_attributes))


def person_of(study, acc):
    if study == "SRP188219":
        m = re.fullmatch(r"(SR|AF)_[LR]A_(\w+)", str(TITLE[acc]))
    elif study == "SRP136481":
        m = re.search(r"heart id;;(\d+)", str(ATTRS[acc]))
    elif study == "SRP021193":
        m = re.fullmatch(r"(NF|ICM|NICM)(?:\+LVAD)?(\d+)_RNASeq", str(TITLE[acc]))
    else:
        return acc
    if m is None:
        raise SystemExit(f"cannot find the person of {study} sample {acc}: {TITLE[acc]!r}")
    return f"{study}:" + "_".join(m.groups())


ds["person"] = [person_of(s, a) for s, a in zip(ds.study, ds.sample_acc)]
ds = (ds.groupby(["study", "group", "person"], as_index=False)
        .agg(rail_id=("rail_id", "min"), n_runs=("n_runs", "sum"), n_merged=("sample_acc", "size"),
             sample_acc=("sample_acc", ";".join), source_name=("source_name", lambda x: "; ".join(sorted(set(x)))),
             **{k: (k, "sum") for k in J}))
MERGED = ds[ds.n_merged > 1].groupby(["study", "group"]).agg(people=("person", "size"), samples=("n_merged", "sum"))
print("people sampled more than once in a group:\n", MERGED.to_string(), flush=True)
ds = add_counts(ds.drop(columns=list(J)), {v: dict(zip(ds.rail_id, ds[k])) for k, v in J.items()})
ds["source"] = "SRA"

# clinical HER2 category of TCGA-BRCA primary tumours (ASCO/CAP-style). Positive: IHC 3+ or ISH positive. Records with
# no IHC score and no ISH result, or with contradictory fields, are left unassigned.
brca_t = (dt.project == "TCGA-BRCA") & (dt.tissue == "tumour")
ihc, ihs, ish = dt.ihc.fillna(""), dt.ihc_status.fillna(""), dt.ish.fillna("")
pos = (ihc == "3+") | (ish == "Positive")
zero = (ihc == "0") & (ish != "Positive")
low = (((ihc == "1+") & (ihs != "Positive")) | ((ihc == "2+") & (ish == "Negative"))) & (ish != "Positive")
negna = (ihc == "") & (ihs == "Negative") & (ish != "Positive")
cat = np.select([brca_t & pos, brca_t & low, brca_t & zero, brca_t & negna],
                ["HER2-positive", "HER2-low", "HER2-zero", "HER2-negative, IHC level missing"], default="")
dt["her2"] = np.where(cat == "", None, cat)

# ------------------------------------------------------------------ group summaries
def summarise(d, label, source, col="share", min_inf=MIN_INF, min_n=MIN_N):
    i = d[(d.inf >= min_inf) & d[col].notna()]
    if len(i) < min_n:
        return None
    lo, hi = boot_median_ci(i[col], rng)
    sk, inc = d.skip.to_numpy(), d.inc.to_numpy()
    b = rng.integers(0, len(d), size=(NBOOT, len(d)))
    pooled_boot = sk[b].sum(1) / (sk[b].sum(1) + inc[b].sum(1))
    deep = i[i.inf >= 100][col]
    return {"source": source, "group": label, "n_samples": int(len(d)), "n_informative": int(len(i)),
            "median_share": float(i[col].median()), "ci_lo": lo, "ci_hi": hi,
            "pooled_share": float(sk.sum() / (sk.sum() + inc.sum())),
            "pooled_ci_lo": float(np.percentile(pooled_boot, 2.5)), "pooled_ci_hi": float(np.percentile(pooled_boot, 97.5)),
            "n_deep": int(len(deep)), "median_deep": float(deep.median()) if len(deep) >= 10 else np.nan,
            "skip_reads": int(d.skip.sum()), "frac_with_skip": float((i.skip > 0).mean())}


rows = []
for k, d in sorted(dg.groupby("group")):
    rows.append(summarise(d, k, "GTEx"))
for k, d in sorted(dt[dt.group.notna()].groupby("group")):
    rows.append(summarise(d, k, "TCGA"))
for k, d in sorted(dt[dt.her2.notna()].groupby("her2")):
    rows.append(summarise(d, "TCGA-BRCA tumour, " + k, "TCGA-BRCA by HER2"))
rows.append(summarise(dt[dt.her2.isin(["HER2-low", "HER2-zero", "HER2-negative, IHC level missing"])],
                      "TCGA-BRCA tumour, HER2-negative (all)", "TCGA-BRCA by HER2"))
for k, d in sorted(ds.groupby("group")):
    rows.append(summarise(d, k, "SRA", min_n=10))
for (k, stu), d in sorted(ds.groupby(["group", "study"])):
    rows.append(summarise(d, f"{k} {stu}", "SRA study", min_n=5))
grp = pd.DataFrame([r for r in rows if r is not None]).sort_values(["source", "group"])
grp.to_csv(RES / "group_shares.tsv", sep="\t", index=False, float_format="%.6g")
G = grp.set_index("group")

cols = ["source", "group", "rail_id", "skip", "inc1", "inc2", "flank1", "flank2", "inf", "share", "share_flank"]
allS = pd.concat([dg[cols + ["SAMPID", "SMTSISCH", "SMRIN", "DTHHRDY", "junction_coverage"]],
                  dt[cols + ["tcga_barcode", "project", "tissue", "her2", "case", "junction_coverage", "n_aliquots"]],
                  ds[cols + ["study", "sample_acc", "source_name", "n_runs"]]])
allS.sort_values(["source", "group", "rail_id"]).to_csv(RES / "sample_shares.tsv.gz", sep="\t", index=False, compression=GZ,
                                                         float_format="%.6g")

# ------------------------------------------------------------------ sensitivity: references and thresholds
KEY = {"Heart AA": ("GTEx", "Heart - Atrial Appendage"), "Heart LV": ("GTEx", "Heart - Left Ventricle"),
       "Aorta": ("GTEx", "Artery - Aorta"), "GTEx breast": ("GTEx", "Breast - Mammary Tissue"),
       "HER2-positive breast": ("TCGA-BRCA by HER2", "HER2-positive"),
       "HER2-low breast": ("TCGA-BRCA by HER2", "HER2-low"), "HER2-zero breast": ("TCGA-BRCA by HER2", "HER2-zero"),
       "Living AA": ("SRA", "Living atrial appendage"), "Non-failing LV": ("SRA", "Non-failing left ventricle"),
       "Diseased LV": ("SRA", "Diseased left ventricle")}


def subset(name):
    src, lab = KEY[name]
    if src == "GTEx":
        return dg[dg.group == lab]
    if src == "SRA":
        return ds[ds.group == lab]
    return dt[dt.her2 == lab]


sens = []
for col in ["share", "share_inc1", "share_inc2", "share_flank"]:
    for thr in [10, 20, 50]:
        for name in KEY:
            r = summarise(subset(name), name, "sens", col=col, min_inf=thr, min_n=10)
            if r:
                sens.append({"reference": col, "min_informative": thr, **r})
sens = pd.DataFrame(sens)
sens.to_csv(RES / "share_sensitivity.tsv", sep="\t", index=False, float_format="%.6g")
ordering = {}
for (col, thr), d in sens.groupby(["reference", "min_informative"]):
    m = d.set_index("group")
    ordering[f"{col}_{thr}"] = {
        "heart_aa": float(m.loc["Heart AA", "median_share"]), "heart_lv": float(m.loc["Heart LV", "median_share"]),
        "her2pos": float(m.loc["HER2-positive breast", "median_share"]),
        "heart_aa_ci_lo": float(m.loc["Heart AA", "ci_lo"]),
        "aa_above_her2pos": bool(m.loc["Heart AA", "median_share"] > m.loc["HER2-positive breast", "median_share"]),
        "lv_above_her2pos": bool(m.loc["Heart LV", "median_share"] > m.loc["HER2-positive breast", "median_share"])}

# ------------------------------------------------------------------ numbers
N = {}
gtex = grp[grp.source == "GTEx"]
tum = grp[(grp.source == "TCGA") & grp.group.str.endswith("tumour")]
adj = grp[(grp.source == "TCGA") & grp.group.str.endswith("adjacent normal")]
N["n_gtex_tissues"] = int(len(gtex))
N["gtex_median_of_tissue_medians"] = float(gtex.median_share.median())
N["gtex_range"] = [float(gtex.median_share.min()), float(gtex.median_share.max())]
N["n_tumour_types"] = int(len(tum))
N["tumour_median_of_type_medians"] = float(tum.median_share.median())
N["tumour_range"] = [float(tum.median_share.min()), float(tum.median_share.max())]
N["highest_tumour_type"] = str(tum.sort_values("median_share").group.iloc[-1])
N["n_gtex_above_highest_tumour"] = int((gtex.median_share > tum.median_share.max()).sum())
N["n_adjacent_projects"] = int(len(adj))
N["adjacent_median_of_medians"] = float(adj.median_share.median())
big = gtex[gtex.n_informative >= 100].sort_values("median_share", ascending=False)
N["gtex_rank_heart_aa_among_tissues_100"] = int(list(big.group).index("Heart - Atrial Appendage") + 1)
N["gtex_n_tissues_100"] = int(len(big))
N["gtex_top5_100"] = big.head(5)[["group", "n_informative", "median_share"]].to_dict("records")


def pick(lab):
    r = G.loc[lab]
    return {k: (int(r[k]) if k in ("n_samples", "n_informative", "skip_reads", "n_deep") else float(r[k]))
            for k in ["n_samples", "n_informative", "median_share", "ci_lo", "ci_hi", "pooled_share", "pooled_ci_lo",
                      "pooled_ci_hi", "n_deep", "median_deep", "skip_reads", "frac_with_skip"]}


for key, lab in [("heart_aa", "Heart - Atrial Appendage"), ("heart_lv", "Heart - Left Ventricle"),
                 ("aorta", "Artery - Aorta"), ("coronary", "Artery - Coronary"), ("tibial", "Artery - Tibial"),
                 ("gtex_breast", "Breast - Mammary Tissue"), ("fibroblasts_gtex", "Cells - Cultured fibroblasts"),
                 ("brca_tumour", "TCGA-BRCA tumour"), ("brca_adjacent", "TCGA-BRCA adjacent normal"),
                 ("her2pos", "TCGA-BRCA tumour, HER2-positive"), ("her2low", "TCGA-BRCA tumour, HER2-low"),
                 ("her2zero", "TCGA-BRCA tumour, HER2-zero"), ("her2neg_all", "TCGA-BRCA tumour, HER2-negative (all)"),
                 ("living_aa", "Living atrial appendage"), ("donor_atria", "Donor atria, non-failing"),
                 ("nonfailing_lv", "Non-failing left ventricle"), ("diseased_lv", "Diseased left ventricle"),
                 ("ipsc_cm", "iPSC cardiomyocytes"), ("cardiac_fib", "Cardiac fibroblasts"),
                 ("endothelial", "Endothelial cells"), ("smooth_muscle", "Vascular smooth muscle cells"),
                 ("stad_tumour", "TCGA-STAD tumour"), ("gbm_tumour", "TCGA-GBM tumour")]:
    if lab in G.index:
        N[key] = pick(lab)

inf = lambda d: d[d.inf >= MIN_INF].share
aa, lv = inf(dg[dg.group == "Heart - Atrial Appendage"]), inf(dg[dg.group == "Heart - Left Ventricle"])
ao = inf(dg[dg.group == "Artery - Aorta"])
hp = inf(dt[dt.her2 == "HER2-positive"])
hn = inf(dt[dt.her2.isin(["HER2-low", "HER2-zero", "HER2-negative, IHC level missing"])])
N["mw_aa_vs_her2pos_p"] = float(stats.mannwhitneyu(aa, hp).pvalue)
N["mw_lv_vs_her2pos_p"] = float(stats.mannwhitneyu(lv, hp).pvalue)
N["mw_aorta_vs_her2pos_p"] = float(stats.mannwhitneyu(ao, hp).pvalue)
N["mw_her2pos_vs_her2neg_p"] = float(stats.mannwhitneyu(hp, hn).pvalue)
laa, nflv = inf(ds[ds.group == "Living atrial appendage"]), inf(ds[ds.group == "Non-failing left ventricle"])
flv, dat = inf(ds[ds.group == "Diseased left ventricle"]), inf(ds[ds.group == "Donor atria, non-failing"])
N["mw_gtex_lv_vs_diseased_lv_p"] = float(stats.mannwhitneyu(lv, flv).pvalue)
N["mw_gtex_aa_vs_living_aa_p"] = float(stats.mannwhitneyu(aa, laa).pvalue)
N["mw_living_aa_vs_her2pos_p"] = float(stats.mannwhitneyu(laa, hp).pvalue)
N["mw_nonfailing_lv_vs_her2pos_p"] = float(stats.mannwhitneyu(nflv, hp).pvalue)
N["mw_nonfailing_vs_diseased_lv_p"] = float(stats.mannwhitneyu(nflv, flv).pvalue)
N["mw_diseased_lv_vs_her2pos_p"] = float(stats.mannwhitneyu(flv, hp).pvalue)
N["sra_heart_studies"] = {k: sorted(d.study.unique()) for k, d in ds[ds.inf >= MIN_INF].groupby("group")}
N["sra_heart_n_studies"] = {k: len(v) for k, v in N["sra_heart_studies"].items()}
N["ratio_aa_over_her2pos_median"] = float(aa.median() / hp.median())
N["ordering_by_reference"] = ordering
N["n_gtex_samples"], N["n_tcga_samples"], N["n_sra_samples"], N["n_sra_runs"] = int(len(dg)), int(len(dt)), N_SRA_SAMPLES, N_SRA_RUNS
N["n_sra_units"] = int(len(ds))   # samples after summing the samples of one person within a group
N["sra_people_sampled_twice"] = {f"{s} | {g}": {"people": int(r.people), "samples": int(r.samples)}
                                 for (s, g), r in MERGED.iterrows()}
N["n_tcga_aliquots"] = N_TCGA_ALIQUOTS
N["n_gtex_runs"] = N_GTEX_RUNS
N["n_her2"] = {k: int(v) for k, v in dt.her2.value_counts().sort_index().items()}

# per-study surgical and cell-type medians, and leave-one-study-out
N["sra_by_study"] = grp[grp.source == "SRA study"][["group", "n_samples", "n_informative", "median_share",
                                                     "pooled_share"]].to_dict("records")
loo = {}
for gname, d in ds.groupby("group"):
    studies = sorted(d.study.unique())
    if len(studies) < 2:
        continue
    vals = []
    for s in studies:
        x = d[(d.study != s) & (d.inf >= MIN_INF)].share
        if len(x) >= 10:
            vals.append(float(x.median()))
    if vals:
        loo[gname] = [min(vals), max(vals)]
N["sra_leave_one_study_out_range"] = loo

# post-mortem: ischaemic time, RIN, Hardy scale (GTEx heart and aorta)
N["gtex_quality"] = {}
for lab in ["Heart - Atrial Appendage", "Heart - Left Ventricle", "Artery - Aorta"]:
    d = dg[(dg.group == lab) & (dg.inf >= MIN_INF)].copy()
    d["isch"] = pd.to_numeric(d.SMTSISCH, errors="coerce")
    d["rin"] = pd.to_numeric(d.SMRIN, errors="coerce")
    d["hardy"] = pd.to_numeric(d.DTHHRDY, errors="coerce")
    r1 = stats.spearmanr(d.share, d.isch, nan_policy="omit")
    r2 = stats.spearmanr(d.share, d.rin, nan_policy="omit")
    lowq = d[d.isch <= d.isch.quantile(0.25)].share
    hiq = d[d.rin >= d.rin.quantile(0.75)].share
    h0 = d[d.hardy == 0].share
    h12 = d[d.hardy.isin([1, 2])].share
    N["gtex_quality"][lab] = {
        "rho_ischaemic_time": float(r1.statistic), "p_ischaemic_time": float(r1.pvalue),
        "rho_rin": float(r2.statistic), "p_rin": float(r2.pvalue),
        "median_lowest_isch_quartile": float(lowq.median()), "ci_lowest_isch_quartile": list(boot_median_ci(lowq, rng)),
        "n_lowest_isch_quartile": int(len(lowq)),
        "median_highest_rin_quartile": float(hiq.median()), "n_highest_rin_quartile": int(len(hiq)),
        "median_hardy0": float(h0.median()), "ci_hardy0": list(boot_median_ci(h0, rng)), "n_hardy0": int(len(h0)),
        "median_hardy12": float(h12.median()) if len(h12) else None, "n_hardy12": int(len(h12))}

# death type (Hardy scale) and ischaemic-time quartiles, GTEx heart and aorta
HARDY = [("Ventilator (Hardy 0)", [0]), ("Fast death (Hardy 1-2)", [1, 2]), ("Slow death (Hardy 3-4)", [3, 4])]
dtype_rows = []
for lab in ["Heart - Atrial Appendage", "Heart - Left Ventricle", "Artery - Aorta"]:
    d = dg[(dg.group == lab) & (dg.inf >= MIN_INF)].copy()
    d["hardy"] = pd.to_numeric(d.DTHHRDY, errors="coerce")
    d["isch"] = pd.to_numeric(d.SMTSISCH, errors="coerce")
    for cat, codes in HARDY:
        x = d[d.hardy.isin(codes)].share
        lo, hi = boot_median_ci(x, rng)
        dtype_rows.append({"tissue": lab, "kind": "death type", "category": cat, "n": int(len(x)),
                           "median_share": float(x.median()), "ci_lo": lo, "ci_hi": hi})
    q = pd.qcut(d.isch, 4, labels=False)
    for k in range(4):
        x = d[q == k]
        lo, hi = boot_median_ci(x.share, rng)
        dtype_rows.append({"tissue": lab, "kind": "ischaemic time", "category": f"Q{k + 1}", "n": int(len(x)),
                           "median_share": float(x.share.median()), "ci_lo": lo, "ci_hi": hi,
                           "isch_min": float(x.isch.min()), "isch_max": float(x.isch.max())})
DTY = pd.DataFrame(dtype_rows)
DTY.to_csv(RES / "gtex_death_type.tsv", sep="\t", index=False, float_format="%.6g")
N["gtex_death_type"] = {f"{r.tissue} | {r.category}": {"n": int(r.n), "median_share": float(r.median_share),
                                                        "ci": [float(r.ci_lo), float(r.ci_hi)]}
                        for r in DTY.itertuples()}

# HER2-positive share over heart share for each heart source. If share and ERBB2 level vary independently, this equals
# the ratio of the d16HER2 margin to the total-HER2 margin; independent bootstrap of the two medians.
def ratio_ci(num, den):
    num, den = np.asarray(num, float), np.asarray(den, float)
    bn = np.median(num[rng.integers(0, len(num), size=(NBOOT, len(num)))], axis=1)
    bd = np.median(den[rng.integers(0, len(den), size=(NBOOT, len(den)))], axis=1)
    r = bn / bd
    return float(np.median(num) / np.median(den)), float(np.percentile(r, 2.5)), float(np.percentile(r, 97.5))


aa_d = dg[(dg.group == "Heart - Atrial Appendage") & (dg.inf >= MIN_INF)]
HEARTS = [("GTEx atrial appendage", aa), ("GTEx atrial appendage, ventilator donors",
                                          aa_d[pd.to_numeric(aa_d.DTHHRDY, errors="coerce") == 0].share),
          ("GTEx left ventricle", lv), ("Diseased left ventricle", flv), ("Non-failing left ventricle", nflv),
          ("Living atrial appendage", laa), ("Donor atria, non-failing", dat)]
rat = []
for lab, x in HEARTS:
    r, lo, hi = ratio_ci(hp, x)
    rat.append({"heart": lab, "n_heart": int(len(x)), "heart_median": float(np.median(x)), "ratio": r, "ci_lo": lo,
                "ci_hi": hi})
RAT = pd.DataFrame(rat)
RAT.to_csv(RES / "share_ratios.tsv", sep="\t", index=False, float_format="%.6g")
N["share_ratios"] = {r["heart"]: {k: r[k] for k in ("n_heart", "ratio", "ci_lo", "ci_hi")} for r in rat}

# TCGA adjacent normal against GTEx, same organ (read length 2 x 48 nt against 2 x 76 nt)
T2G = {"BLCA": "Bladder", "BRCA": "Breast - Mammary Tissue", "COAD": "Colon - Transverse", "ESCA": "Esophagus - Mucosa",
       "HNSC": "Minor Salivary Gland", "KICH": "Kidney - Cortex", "KIRC": "Kidney - Cortex", "KIRP": "Kidney - Cortex",
       "LIHC": "Liver", "LUAD": "Lung", "LUSC": "Lung", "PRAD": "Prostate", "READ": "Colon - Transverse",
       "STAD": "Stomach", "THCA": "Thyroid", "UCEC": "Uterus"}
pairs = []
for p, gt in sorted(T2G.items()):
    a, b = f"TCGA-{p} adjacent normal", gt
    if a in G.index and b in G.index:
        pairs.append({"tcga": a, "gtex": b, "tcga_median": float(G.loc[a, "median_share"]),
                      "gtex_median": float(G.loc[b, "median_share"]),
                      "ratio": float(G.loc[a, "median_share"] / G.loc[b, "median_share"])})
N["adjacent_vs_gtex"] = pairs
N["adjacent_vs_gtex_median_ratio"] = float(np.median([x["ratio"] for x in pairs]))
N["adjacent_vs_gtex_n_pairs"] = len(pairs)

# competing junctions that share the exon-15 donor or exon-17 acceptor (GTEx heart atrial appendage, pooled)
rails_aa = dg_runs[dg_runs.SMTSD == "Heart - Atrial Appendage"].rail_id.tolist()
donor, acceptor = J["skip"][0], J["skip"][1]
comp = []
for (s, e), sm in jg.items():
    if (s == donor or e == acceptor) and (s, e) not in (J["skip"], J["inc1"], J["inc2"]):
        comp.append(((s, e), int(sum(sm.get(r, 0) for r in rails_aa))))
comp.sort(key=lambda x: -x[1])
N["competing_junctions_aa_top"] = [{"junction": f"{a}-{b}", "reads": n} for (a, b), n in comp[:3]]
N["competing_junctions_aa_total"] = int(sum(n for _, n in comp))
N["skip_reads_aa_pooled"] = int(dg[dg.group == "Heart - Atrial Appendage"].skip.sum())


# ------------------------------------------------------------------ within-ERBB2 exon-skip base rate (pooled per group)
def exon_rates(jx, groups):
    out = []
    for k in range(2, 27):
        sk = (int(ex.loc[k - 1, "end"]) + 1, int(ex.loc[k + 1, "start"]) - 1)
        ia = (int(ex.loc[k - 1, "end"]) + 1, int(ex.loc[k, "start"]) - 1)
        ib = (int(ex.loc[k, "end"]) + 1, int(ex.loc[k + 1, "start"]) - 1)
        for gname, rails in groups.items():
            s = counts(jx, sk, rails).sum()
            inc = (counts(jx, ia, rails).sum() + counts(jx, ib, rails).sum()) / 2
            out.append({"group": gname, "exon": k, "exon_len": int(ex.loc[k, "end"] - ex.loc[k, "start"] + 1),
                        "skip": int(s), "inc": float(inc), "pooled_skip_share": s / (s + inc) if s + inc else np.nan})
    return out


gg = {k: v.rail_id.tolist() for k, v in dg_runs.groupby("SMTSD")}
tg = {k: v.rail_id.tolist() for k, v in ta[ta.group.notna()].groupby("group")}
sg = {k: v.rail_id.tolist() for k, v in dr.groupby("group")}
br = pd.DataFrame(exon_rates(jg, gg) + exon_rates(jt, tg) + exon_rates(js, sg))
br.to_csv(RES / "erbb2_exon_baserate.tsv", sep="\t", index=False, float_format="%.6g")
ok = br[(br.exon == 16) & (br.inc >= 200)].group
top = br[br.group.isin(ok)].sort_values(["group", "pooled_skip_share"], ascending=[True, False]).groupby("group").head(1)
N["baserate_groups"] = int(len(ok))
N["baserate_exon16_top"] = int((top.exon == 16).sum())
N["baserate_exon16_not_top"] = sorted(top[top.exon != 16].group)
aa_br = br[br.group == "Heart - Atrial Appendage"].sort_values("pooled_skip_share", ascending=False)
N["baserate_aa_exon16"] = float(aa_br[aa_br.exon == 16].pooled_skip_share.iloc[0])
N["baserate_aa_next"] = {"exon": int(aa_br[aa_br.exon != 16].exon.iloc[0]),
                         "share": float(aa_br[aa_br.exon != 16].pooled_skip_share.iloc[0])}

json.dump(N, open(RES / "n03.json", "w"), indent=1, sort_keys=True, default=float)
print(json.dumps({k: N[k] for k in ["heart_aa", "heart_lv", "aorta", "her2pos", "her2low", "her2zero", "living_aa",
                                    "donor_atria", "nonfailing_lv", "diseased_lv", "share_ratios"] if k in N}, indent=1))
