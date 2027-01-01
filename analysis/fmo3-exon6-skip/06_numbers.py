#!/usr/bin/env python3
"""Collect every number shown on the page into numbers.json (rounded as displayed, with derived values computed here)."""
from common import *

tis = pd.read_csv(RES / "gtex_tissues.tsv", sep="\t").set_index("tissue")
pairs = pd.read_csv(RES / "gtex_pairs.tsv", sep="\t")
age = pd.read_csv(RES / "gtex_age.tsv", sep="\t").set_index("tissue")
tcga = pd.read_csv(RES / "tcga_summary.tsv", sep="\t")
sra = json.load(open(RES / "sra_summary.json"))
frame = json.load(open(RES / "frame.json"))
gs = pd.read_csv(RES / "gtex_samples.tsv.gz", sep="\t")

pct = lambda x, d=1: round(100 * float(x), d)
N = {}
N["gtex_samples"] = int(len(gs))
N["gtex_donors"] = int(gs.SUBJID.nunique())
N["gtex_tissues_min30"] = int((tis.n_inf >= 30).sum())
# paired organs
for _, r in pairs.iterrows():
    k = {"Lung": "lung_liver", "Artery - Tibial": "tibial_aorta", "Adipose - Visceral (Omentum)": "visceral_subq"}[r["first"]]
    k += f"_min{int(r.min_reads)}"
    N[k] = dict(pairs=int(r.pairs), higher=int(r.higher), lower=int(r.lower), tied=int(r.tied),
                med_first_pct=pct(r.med_first, 2), med_second_pct=pct(r.med_second, 2),
                med_first_pct1=pct(r.med_first), med_second_pct1=pct(r.med_second),
                med_diff_pts=pct(r.med_diff), diff_lo_pts=pct(r.diff_lo), diff_hi_pts=pct(r.diff_hi),
                sign_p=float(f"{r.sign_p:.2g}"))
# tissue medians and pooled shares
show = {"Nerve - Tibial": "nerve", "Artery - Tibial": "tibial_artery", "Prostate": "prostate",
        "Artery - Coronary": "coronary", "Lung": "lung", "Adipose - Visceral (Omentum)": "visceral",
        "Esophagus - Muscularis": "esoph_musc", "Breast - Mammary Tissue": "breast", "Artery - Aorta": "aorta",
        "Adipose - Subcutaneous": "subq", "Adrenal Gland": "adrenal", "Kidney - Cortex": "kidney", "Pancreas": "pancreas",
        "Liver": "liver", "Heart - Atrial Appendage": "atrium", "Thyroid": "thyroid", "Muscle - Skeletal": "muscle"}
for t, k in show.items():
    r = tis.loc[t]
    N[f"tissue_{k}"] = dict(n_inf=int(r.n_inf), median_pct=pct(r["median"]), median_pct0=pct(r["median"], 0),
                            pooled_pct=pct(r.pooled), skip_sum=int(r.skip_sum), local_sum=int(r.skip_sum + r.inc5_sum))
# fold by which total RNA would overstate full-length (exon-6-containing) message, if junction reads stand for messages
# (the median is recomputed from the integer read counts, since gtex_tissues.tsv stores it to six digits)
for t, k in [("Lung", "lung"), ("Artery - Tibial", "tibial_artery"), ("Nerve - Tibial", "nerve")]:
    g = gs[(gs.SMTSD == t) & (gs.local >= MIN_LOCAL)]
    m = float(np.median(g.skip / g.local))
    if abs(m - float(tis.loc[t, "median"])) > 1e-5:
        raise SystemExit(f"{t}: median {m} disagrees with gtex_tissues.tsv")
    N[f"overstate_{k}"] = round(1 / (1 - m), 1)
# tissues with at least 30 informative samples above 20% or below 10%
t30 = tis[tis.n_inf >= 30]
N["tissues_min30_above20"] = int((t30["median"] >= 0.20).sum())
N["tissues_min30_below10"] = int((t30["median"] < 0.10).sum())
# age
for t, k in [("Lung", "lung"), ("Artery - Tibial", "tibial_artery"), ("Liver", "liver")]:
    r = age.loc[t]
    N[f"age_{k}"] = dict(n=int(r.n), slope_pts_per_decade=round(100 * float(r.slope_per_decade), 1),
                         slope_p=float(f"{r.slope_p:.2g}"), rho=round(float(r.rho), 2), rho_p=float(f"{r.rho_p:.2g}"))
N["age_tissues_tested"] = int(len(age))
N["age_tissues_p05"] = int((age.rho_p < 0.05).sum())
# TCGA
for _, r in tcga.iterrows():
    N[f"tcga_{r.kind}_{r.organ}"] = dict(n=int(r.n_inf), median_pct=pct(r["median"]), pooled_pct=pct(r.pooled, 2),
                                         skip_sum=int(r.skip_sum), local_sum=int(r.local_sum),
                                         mw_p=float(f"{r.mw_p_lung_vs_liver:.2g}"))
# SRA held-out
N["sra"] = dict(lung_n=sra["lung_n"], lung_studies=sra["lung_studies"], lung_median_pct=pct(sra["lung_median"]),
                lung_q25_pct=pct(sra["lung_q25"]), lung_q75_pct=pct(sra["lung_q75"]),
                liver_n=sra["liver_n"], liver_studies=sra["liver_studies"], liver_median_pct=pct(sra["liver_median"], 2),
                mw_p=float(f"{sra['mw_p']:.2g}"), study3_lung=sra["study3_lung"], study3_liver=sra["study3_liver"],
                study3_p=float(f"{sra['study3_p']:.2g}"),
                lung_study_min_pct=pct(sra["lung_study_median_min_n3"]),
                liver_study_max_pct=pct(sra["liver_study_median_max_n3"]))
N["frame"] = {k: v for k, v in frame.items() if k != "gencode_transcripts_with_skip_junction"}
N["frame"]["gencode_v44_transcripts_with_skip"] = len(frame["gencode_transcripts_with_skip_junction"])
N["frame"]["lost_aa"] = frame["wt_aa"] - frame["identical_prefix_aa"]
N["frame"]["shifted_aa"] = frame["skip_aa"] - frame["identical_prefix_aa"]
N["sra"]["studies_total"] = sra["lung_studies"] + sra["liver_studies"]
# sensitivity: lung without the COPD series, which the text rules admit (the normal-tissue rule also matches "copd")
from scipy.stats import mannwhitneyu  # noqa: E402
ss = pd.read_csv(RES / "sra_samples.tsv", sep="\t")
st = pd.read_csv(RES / "sra_studies.tsv", sep="\t")
copd = st[(st.organ == "lung") & st.title.str.contains("COPD")].study.tolist()
assert len(copd) == 1, copd
Lx, Vx = ss[(ss.organ == "lung") & ~ss.study.isin(copd)], ss[ss.organ == "liver"]
N["sra"].update(copd_study=copd[0], copd_n=int((ss.study == copd[0]).sum()), lung_no_copd_n=int(len(Lx)),
                lung_no_copd_studies=int(Lx.study.nunique()), lung_no_copd_median_pct=pct(Lx.frac.median()),
                lung_no_copd_mw_p=float(f"{mannwhitneyu(Lx.frac, Vx.frac, alternative='greater').pvalue:.2g}"))
N["params"] = dict(min_local=MIN_LOCAL, min_age=MIN_AGE, nboot=NBOOT)
dump(N, HERE / "numbers.json")
print(json.dumps(N, indent=1))
