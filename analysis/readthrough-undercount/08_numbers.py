"""Collect every number shown on the page into numbers.json (values rounded as displayed, plus raw values)."""
import json
from pathlib import Path

import numpy as np
import pandas as pd

A = Path(__file__).resolve().parent
R = A / "results"
N = {}


def pct(x, d=1):
    return round(100 * float(x), d)


# ---------------------------------------------------------------- ADORA2A in D2 nuclei
n1 = pd.read_csv(R / "n1_detection.tsv", sep="\t")
for ds, grp in [("GSE161045", "D2only"), ("GSE293075", "D2only"), ("GSE225158", "D2-Matrix"), ("GSE225158", "D2-Striosome")]:
    for gene in ["ADORA2A", "PENK", "GPR6"]:
        r = n1[(n1.dataset == ds) & (n1.group == grp) & (n1.gene == gene)]
        if len(r):
            r = r.iloc[0]
            k = f"{ds}_{grp}_{gene}".replace("-", "_")
            N[k + "_n"] = int(r.n_nuclei)
            N[k + "_det"] = int(r.n_detected)
            N[k + "_pct"] = pct(r.frac, 2)
            N[k + "_pct1"] = pct(r.frac, 1)
            N[k + "_cpm"] = round(float(r.cpm), 2)

# ---------------------------------------------------------------- genome-wide classes
c = pd.read_csv(R / "n2_classes.tsv", sep="\t").set_index("cls")
for k in ["same", "opposite", "other"]:
    N[f"n2_{k}_n"] = int(c.loc[k, "n"])
    N[f"n2_{k}_low_both"] = int(c.loc[k, "low_both"])
    N[f"n2_{k}_low_GSE161045"] = int(c.loc[k, "low_xu"])
    N[f"n2_{k}_low_GSE293075"] = int(c.loc[k, "low_th"])
    N[f"n2_{k}_low_both_pct"] = pct(c.loc[k, "low_both"] / c.loc[k, "n"])
g = pd.read_csv(R / "n2_genes.tsv", sep="\t")
# depletion against the covered fraction (same strand), all classes
labels = ["0", "0-25", "25-50", "50-75", "75-99", ">=99"]
x = g.same.to_numpy()
g["cov_bin"] = np.select([x == 0, x < 0.25, x < 0.5, x < 0.75, x < 0.99], labels[:5], labels[5])
g["cov_bin"] = pd.Categorical(g.cov_bin, categories=labels, ordered=True)
cov = g[g.opp < 0.99].groupby("cov_bin", observed=False).agg(n=("low_both", "size"), low=("low_both", "sum"))
cov["frac"] = cov.low / cov.n
cov.to_csv(R / "n2_coverage_bins.tsv", sep="\t", float_format="%.6g")
N["coverage_bins"] = {str(i): {"n": int(r.n), "low": int(r.low), "pct": pct(r.frac)} for i, r in cov.iterrows()}
named = pd.read_csv(R / "n2_named_genes.tsv", sep="\t", index_col=0)
for gname in ["MTAP", "SSTR2"]:
    if gname in named.index:
        N[f"{gname}_umis_GSE161045"] = int(named.loc[gname, "xu"])
        N[f"{gname}_umis_GSE293075"] = int(named.loc[gname, "th"])
        N[f"{gname}_umis_GSE225158"] = int(named.loc[gname, "ou"])
N["covering_same_strand_named"] = int(g[g.cls == "same"].same_name.nunique())

# ---------------------------------------------------------------- survey of matrices
s = pd.read_csv(R / "survey.tsv", sep="\t").set_index("dataset")
N["survey"] = {}
for ds, r in s.iterrows():
    e = {"same_low": int(r.same_low), "same_present": int(r.same_present), "same_pct": pct(r.same_frac_low),
         "opposite_low": int(r.opposite_low), "opposite_present": int(r.opposite_present),
         "opposite_pct": pct(r.opposite_frac_low), "other_low": int(r.other_low), "other_present": int(r.other_present),
         "signature": bool(r.signature), "expected_affected": bool(r.expected_affected), "concordant": bool(r.concordant),
         "d2_only_n": int(r.d2_only_n), "n_nuclei": int(r.n_nuclei)}
    if bool(r.adora2a_in_matrix):
        e["d2_ADORA2A_det"] = int(r.d2_ADORA2A_det)
        e["d2_ADORA2A_pct"] = pct(r.d2_ADORA2A_frac)
        e["d2_ADORA2A_pct2"] = pct(r.d2_ADORA2A_frac, 2)
    if not np.isnan(r.d2_PENK_frac):
        e["d2_PENK_pct"] = pct(r.d2_PENK_frac)
    if "author_D2_n" in s.columns and not pd.isna(r.get("author_D2_n")):
        e["author_D2_n"] = int(r.author_D2_n)
        e["author_D2_ADORA2A_det"] = int(r.author_D2_ADORA2A_det)
    N["survey"][ds] = e
aff = s[s.signature]
N["n_matrices_with_signature"] = int(len(aff))
N["n_concordant"] = int(s.concordant.sum())
N["n_surveyed"] = int(len(s))
clean = s[~s.expected_affected]
N["clean_same_low_max"] = int(clean.same_low.max())
N["clean_same_low_min"] = int(clean.same_low.min())
N["clean_ADORA2A_pct_min"] = pct(clean.d2_ADORA2A_frac.min(), 0)
N["clean_ADORA2A_pct_max"] = pct(clean.d2_ADORA2A_frac.max(), 0)
N["min_same_low_affected"] = int(aff.same_low.min())

# ---------------------------------------------------------------- raw reads
m = pd.read_csv(R / "raw_sample_match.tsv", sep="\t").set_index("tag")
N["raw"] = {}
for tag in ["CTRL1", "PD1", "PUT1", "CAU1"]:
    t = pd.read_csv(R / f"raw_{tag}_summary.tsv", sep="\t")
    sp = t[t.count_kind == "span"].set_index("set")
    ex = t[t.count_kind == "exon"].set_index("set")
    e = {"same_ev": int(sp.loc["same_low", "n_evaluable"]), "same_rec": int(sp.loc["same_low", "n_R_ge10"]),
         "same_pct": pct(sp.loc["same_low", "frac_R_ge10"]), "same_median_R": round(float(sp.loc["same_low", "median_R"])),
         "opp_ev": int(sp.loc["opposite", "n_evaluable"]), "opp_rec": int(sp.loc["opposite", "n_R_ge10"]),
         "opp_pct": pct(sp.loc["opposite", "frac_R_ge10"]), "opp_median_R": round(float(sp.loc["opposite", "median_R"]), 2),
         "other_random_pct": pct(sp.loc["other_random", "frac_R_ge10"]),
         "other_low_ev": int(sp.loc["other_low_all", "n_evaluable"]), "other_low_rec": int(sp.loc["other_low_all", "n_R_ge10"]),
         "same_exon_pct": pct(ex.loc["same_low", "frac_R_ge10"]), "opp_exon_pct": pct(ex.loc["opposite", "frac_R_ge10"]),
         "sample": str(m.loc[tag, "sample"]), "region": str(m.loc[tag, "region"]), "n_barcodes": int(m.loc[tag, "n_barcodes"])}
    if not pd.isna(m.loc[tag, "overlap_best"]):
        e["overlap_best"] = round(float(m.loc[tag, "overlap_best"]), 3)
        e["overlap_runner_up"] = round(float(m.loc[tag, "overlap_runner_up"]), 3)
    N["raw"][tag] = e
nm = pd.read_csv(R / "raw_named.tsv", sep="\t")
for _, r in nm.iterrows():
    if r.gene in ("ADORA2A", "GPR6", "GAPDH", "ACTB", "MALAT1", "MTAP", "SSTR2", "SPECC1L-ADORA2A"):
        N["raw"][r.tag][f"{r.gene}_raw"] = int(r.raw_span)
        N["raw"][r.tag][f"{r.gene}_matrix"] = int(r.matrix_umis) if not pd.isna(r.matrix_umis) else None
        N["raw"][r.tag][f"{r.gene}_R"] = round(float(r.R_span), 1) if not pd.isna(r.R_span) else None
rr = N["raw"]
N["raw_same_pct_min"] = min(v["same_pct"] for v in rr.values())
N["raw_same_pct_max"] = max(v["same_pct"] for v in rr.values())
N["raw_same_pct_min_int"] = round(min(v["same_pct"] for v in rr.values()))
N["raw_opp_pct_max"] = max(v["opp_pct"] for v in rr.values())
N["raw_other_low_pct_min"] = pct(min(v["other_low_rec"] / v["other_low_ev"] for v in rr.values()))

# ---------------------------------------------------------------- re-count with and without readthrough
rc = pd.read_csv(R / "recount_summary.tsv", sep="\t")
N["recount"] = {}
for _, r in rc.iterrows():
    k = f"{r.tag}_{r['mode']}"
    e = {"rho_A": round(float(r.rho_A_vs_dep), 3), "rho_B": round(float(r.rho_B_vs_dep), 3),
         "same_ev": int(r.same_low_evaluable), "same_rec": int(r.same_low_B_over_A_ge10),
         "same_pct": pct(r.same_low_B_over_A_ge10 / r.same_low_evaluable),
         "same_median_ratio": round(float(r.same_low_median_B_over_A)),
         "same_median_A_over_dep": round(float(r.same_low_median_A_over_dep), 1),
         "opp_median_ratio": round(float(r.opposite_median_B_over_A), 2), "n_genes_dep10": int(r.n_genes_dep10)}
    for gname in ["ADORA2A", "MTAP", "SSTR2", "CRHR1", "GPR6", "GAPDH"]:
        if f"{gname}_A" in r and not pd.isna(r[f"{gname}_A"]):
            e[f"{gname}_dep"] = int(r[f"{gname}_dep"])
            e[f"{gname}_A"] = int(r[f"{gname}_A"])
            e[f"{gname}_B"] = int(r[f"{gname}_B"])
    N["recount"][k] = e

# ---------------------------------------------------------------- reference feature lists
f = pd.read_csv(R / "reference_featurelists.tsv", sep="\t")
N["featurelists"] = {r.feature_list: {"covering_present": int(r.covering_present), "covering_total": int(r.covering_total),
                                       "SPECC1L_ADORA2A": bool(r.SPECC1L_ADORA2A), "n_features": int(r.n_features)}
                     for _, r in f.iterrows()}
N["covering_total"] = int(f.covering_total.iloc[0])

# ---------------------------------------------------------------- GSE225158 D2-only spiny nuclei (same rule as the survey)
r = pd.read_csv(R / "survey_reference_d2.tsv", sep="\t").iloc[0]
N["reference_d2"] = {"n": int(r.d2_only_n), "ADORA2A_det": int(r.d2_ADORA2A_det), "ADORA2A_pct": pct(r.d2_ADORA2A_frac),
                     "PENK_pct": pct(r.d2_PENK_frac)}
aff = ["GSE161045", "GSE293075", "GSE152058", "Tran2021_NAc"]
N["affected_PENK_pct_min"] = min(N["survey"][d]["d2_PENK_pct"] for d in aff)
N["affected_PENK_pct_max"] = max(N["survey"][d]["d2_PENK_pct"] for d in aff)

with open(A / "numbers.json", "w") as fh:
    json.dump(N, fh, indent=1, sort_keys=True)
print("wrote numbers.json")
