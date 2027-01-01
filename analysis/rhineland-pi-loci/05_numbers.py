"""Step 5: collect every number shown on the page into numbers.json (from results/ only)."""
import json

import numpy as np
import pandas as pd
from scipy.stats import norm

from common import HERE, RES

S = json.load(open(RES / "summary.json"))
num = {"summary": S}

sh = pd.read_csv(RES / "pi_share_by_study.tsv", sep="\t").set_index("study")
num["pi_share"] = {k: {c: (float(v) if isinstance(v, float) else int(v)) for c, v in r.items()}
                   for k, r in sh.to_dict("index").items()}
num["pi_share_pct"] = {k: {"rare": round(100 * r["share_rare"], 1), "common": round(100 * r["share_common"], 1)}
                       for k, r in num["pi_share"].items()}
num["ronly_cs"] = pd.read_csv(RES / "ronly_cs_counts.tsv", sep="\t").iloc[0].astype(int).to_dict()

sig = pd.read_csv(RES / "signatures.tsv", sep="\t").set_index("key")
num["signatures"] = {k: dict(ronly=int(r.ronly), n_ronly=int(r.n_ronly), ctrl=int(r.ctrl), n_ctrl=int(r.n_ctrl),
                             p_greater=float(r.p_greater), ratio=(None if pd.isna(r.ratio) else float(r.ratio)))
                     for k, r in sig.iterrows()}

why = pd.read_csv(RES / "why_pi.tsv", sep="\t").set_index("species")
num["why_pi"] = {k: {c: (float(v) if isinstance(v, float) else int(v)) for c, v in r.items()} for k, r in why.to_dict("index").items()}

npi = pd.read_csv(RES / "subset_shift_nonpi.tsv", sep="\t")
num["subset_nonpi"] = [dict(species=r.species, n=int(r.n), ronly_median_abs=float(r.ronly_median_abs),
                            ctrl_median_abs=float(r.ctrl_median_abs), ratio=float(r.ratio), mwu_p=float(r.mwu_p),
                            ronly_median_absz=float(r.ronly_median_absz)) for r in npi.itertuples()]
num["subset_nonpi_ratio_range"] = [float(npi.ratio.min()), float(npi.ratio.max())]

lg = pd.read_csv(RES / "l2g_by_lead.tsv", sep="\t")
num["l2g_top"] = {r.top_gene: float(r.max_score) for r in lg.itertuples()}
num["l2g_leads_ge05"] = int((lg.max_score >= 0.5).sum())

pi = pd.read_csv(RES / "rare_pi_leads.tsv", sep="\t")
num["rare_pi_leads"] = int(len(pi))
num["ronly"] = int((pi["sub"] != "both").sum())
num["both_cohort"] = int((pi["sub"] == "both").sum())
num["rare_leads"] = int(len(pd.read_csv(RES / "rare_leads.tsv", sep="\t")))
num["pictrl"] = int(len(pd.read_csv(RES / "pictrl.tsv", sep="\t")))
num["ctrl"] = int(len(pd.read_csv(RES / "ctrl.tsv", sep="\t")))
# the one lead whose gnomAD genome call fails filters, so its exome frequency is used (TYRO3 rs141641556)
gfl = pi[pi.genome_filtered & pi.gnomadg_nfe.notna()]
assert gfl.leadVariantId.tolist() == ["15_41565109_G_A"], gfl.leadVariantId.tolist()
t = gfl.iloc[0]
num["genome_filtered_lead"] = {"variant": t.leadVariantId, "rsid": t.rsid, "genome_nfe_pct": round(100 * t.gnomadg_nfe, 3),
                               "exome_nfe_pct": round(100 * t.gnomade_nfe, 1),
                               "exome_over_genome": int(round(t.gnomade_nfe / t.gnomadg_nfe, -1)),
                               "fold_gnomad": round(float(t.fold_gnomad), 2), "sub": t["sub"]}
ron = pi[pi["sub"] != "both"]
num["ronly_maf_median"] = float(ron.maf.median())
num["ctrl_maf_median"] = float(pd.read_csv(RES / "ctrl.tsv", sep="\t").maf.median())
num["coding_pct"] = {"ronly": round(100 * sig.loc["coding", "ronly"] / sig.loc["coding", "n_ronly"], 1),
                     "ctrl": round(100 * sig.loc["coding", "ctrl"] / sig.loc["coding", "n_ctrl"], 1)}
# expected implied-n ratio for a variant present only in the Rhineland Study (n 6,096 of 6,096 + 1,188 EPIC-Potsdam
# participants, as reported in the paper) and the two-sided z for p = 1e-3
num["implied_rhineland_only"] = 6096 / (6096 + 1188)
num["replication_threshold_z"] = float(norm.isf(1e-3 / 2))
# reported sample sizes (GWAS Catalog initial sample) of the studies whose summary statistics were read
num["study_n"] = {r.accession: int(r.n) for r in pd.read_csv(RES / "study_n.tsv", sep="\t").itertuples()}
# species with a credible set led by one of the 23, by measured n (the bins of Fig. 2B)
sp = pd.read_csv(RES / "species_n_hits.tsv", sep="\t")
sp["bin"] = pd.cut(sp.n, [0, 4500, 6000, 7000, 9000], right=False, labels=False)
num["nbin_hits"] = [dict(hit=int(d.hit.sum()), n=int(len(d)), pct=round(100 * d.hit.mean(), 1))
                    for _, d in sp.groupby("bin")]
num["species_model1"] = int(len(sp))
# rounded display values
num["display"] = {
    "fold_excess": [round(S["fold_EXCESS_min"], 1), int(round(S["fold_EXCESS_max"], -2))],
    "fold_deficit": [round(S["fold_DEFICIT_min"], 2), round(S["fold_DEFICIT_max"], 2)],
    "fold_both": [round(S["fold_both_min"], 2), round(S["fold_both_max"], 2)],
    "rep_expected": [round(S["rep_CLSA_expected"], 1), round(S["rep_GCKD_expected"], 1)],
    "rep_expected_total": round(S["rep_CLSA_expected"] + S["rep_GCKD_expected"], 1),
    "rep_pairs_total": int(S["rep_CLSA_pairs"] + S["rep_GCKD_pairs"]),
    "shift_fold": [round(S["shift_180_183_median_fold"], 2), round(S["shift_180_224_median_fold"], 2)],
    "pi_class_median_n": int(round(S["pi_class_median_n"])),
    "pictrl_max_fold": round(float(np.exp(S["shift_pictrl_max_abslog"])), 2),
    "clsa_excess_af_pct": [round(100 * S["clsa_excess_af_min"], 2), round(100 * S["clsa_excess_af_max"], 2)],
    "clsa_excess_land_af_pct": [round(100 * S["clsa_excess_land_af_min"], 2), round(100 * S["clsa_excess_land_af_max"], 2)],
}
json.dump(num, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(num["display"]))
