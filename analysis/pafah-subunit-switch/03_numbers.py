"""Collect every number shown on the page into numbers.json (values computed from results/).

    python3 analysis/pafah-subunit-switch/03_numbers.py
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd

A = Path(__file__).resolve().parent
R = A / "results"


def clean(x):
    if isinstance(x, dict):
        return {str(k): clean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [clean(v) for v in x]
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, (np.floating, float)):
        x = float(x)
        return int(x) if x.is_integer() and abs(x) < 1e15 else float(f"{x:.6g}")
    return x


rc = pd.read_csv(R / "rna_contrasts.tsv", sep="\t")
fs = rc[rc.cls == "fib_sen"]
key = lambda r: f"{r.dataset} {r.contrast}"
held = fs[fs.dataset.isin(["GSE56293", "GSE61130", "GSE19018"])]
out = {"rna": {
    "fib_contrasts": len(fs), "fib_ratio_negative": int((fs.B3_B2 < 0).sum()),
    "fib_ratio_min_fall": float(fs.B3_B2.max()), "fib_ratio_max_fall": float(fs.B3_B2.min()),
    "fib_ratio_median": float(fs.B3_B2.median()),
    "fib_B3_negative": int((fs.PAFAH1B3 < 0).sum()), "fib_B2_positive": int((fs.PAFAH1B2 > 0).sum()),
    "fib_B2_min": float(fs.PAFAH1B2.min()), "fib_B2_max": float(fs.PAFAH1B2.max()),
    "datasets": int(fs.dataset.nunique()),
    "gse130727_fib_min_fall": float(fs[fs.dataset == "GSE130727"].B3_B2.max()),
    "gse130727_fib_max_fall": float(fs[fs.dataset == "GSE130727"].B3_B2.min()),
    "gse63577_min_fall": float(fs[fs.dataset == "GSE63577"].B3_B2.max()),
    "gse63577_max_fall": float(fs[fs.dataset == "GSE63577"].B3_B2.min()),
    "heldout": {r.dataset: r.B3_B2 for r in held.itertuples()},
    "contrasts": {key(r): {"B3_B2": r.B3_B2, "PAFAH1B3": r.PAFAH1B3, "PAFAH1B2": r.PAFAH1B2, "n_ctrl": r.n_ctrl,
                           "n_case": r.n_case} for r in rc.itertuples()},
    "endothelial": {r.contrast: r.B3_B2 for r in rc[rc.cls == "endo_sen"].itertuples()},
    "gse130727_fib_contrasts": int((fs.dataset == "GSE130727").sum()),
    "endothelial_contrasts": int((rc.cls == "endo_sen").sum()),
}}
g = lambda ds, c: rc[(rc.dataset == ds) & (rc.contrast == c)].iloc[0]
lf_q, lf_sq, lf_sp = (g("GSE268487", c).B3_B2 for c in ("LF1 quiescent vs proliferating", "LF1 replicative vs quiescent",
                                                         "LF1 replicative vs proliferating"))
out["lf1"] = {"q_vs_p": lf_q, "s_vs_q": lf_sq, "s_vs_p": lf_sp, "quiescence_share_pct": 100 * lf_q / lf_sp}
imr = {k: g("GSE227766", f"IMR-90 {k}").B3_B2 for k in
       ["RNA irradiated vs quiescent", "RNA etoposide vs quiescent", "RNA quiescent vs cycling",
        "Ribo irradiated vs quiescent", "Ribo etoposide vs quiescent", "Ribo quiescent vs cycling"]}
out["imr90_ribo"] = {k.replace(" ", "_"): v for k, v in imr.items()}
out["imr90_ribo"]["B3_rna_ir"] = g("GSE227766", "IMR-90 RNA irradiated vs quiescent").PAFAH1B3
out["imr90_ribo"]["B3_rna_e"] = g("GSE227766", "IMR-90 RNA etoposide vs quiescent").PAFAH1B3
out["imr90_ribo"]["B2_rna_ir"] = g("GSE227766", "IMR-90 RNA irradiated vs quiescent").PAFAH1B2
out["imr90_ribo"]["B2_rna_e"] = g("GSE227766", "IMR-90 RNA etoposide vs quiescent").PAFAH1B2
o = g("GSE19018", "IMR-90 old non-senescent (3% oxygen)")
out["old_nonsenescent"] = {"B3_B2": o.B3_B2}
# GSE19018: each probe's own contrast (the gene value above is the mean of the gene's probes), and the ratio change
# with PAFAH1B3 against each PAFAH1B2 probe on its own
gp = pd.read_csv(R / "gse19018_probes.tsv", sep="\t")
out["gse19018_probes"] = {}
for c, nm in (("IMR-90 replicative", "senescent"), ("IMR-90 old non-senescent (3% oxygen)", "old_nonsenescent")):
    s_ = gp[gp.contrast == c]
    b3 = s_[s_.gene == "PAFAH1B3"]
    if len(b3) != 1:
        raise SystemExit(f"GSE19018: expected one PAFAH1B3 probe, found {len(b3)}")
    b2 = s_[s_.gene == "PAFAH1B2"]
    ratio = {r.probe: float(b3.change.iloc[0] - r.change) for r in b2.itertuples()}
    out["gse19018_probes"][nm] = {
        "PAFAH1B3": {r.probe: r.change for r in b3.itertuples()},
        "PAFAH1B2": {r.probe: r.change for r in b2.itertuples()},
        "B3_B2_by_B2_probe": ratio, "B3_B2_min": min(ratio.values()), "B3_B2_max": max(ratio.values())}
out["gse19018_probes"]["n_B3"] = int((gp[gp.contrast == "IMR-90 replicative"].gene == "PAFAH1B3").sum())
out["gse19018_probes"]["n_B2"] = int((gp[gp.contrast == "IMR-90 replicative"].gene == "PAFAH1B2").sum())

sz = pd.read_csv(R / "size_slopes.tsv", sep="\t")
s = lambda c, k="mean": sz[(sz.cells == c) & (sz.slope == k)].iloc[0]
out["size"] = {
    "hlf_mean": s("HLF_G1").B3_B2, "hlf_rep1": s("HLF_G1", "rep1").B3_B2, "hlf_rep2": s("HLF_G1", "rep2").B3_B2,
    "hlf_multiplier": s("HLF_G1").multiplier_per_doubling,
    "hlf_loss_pct_per_doubling": 100 * (1 - s("HLF_G1").multiplier_per_doubling),
    "hlf_B3": s("HLF_G1").B3, "hlf_B2": s("HLF_G1").B2,
    "rpe_mean": s("RPE_G1").B3_B2, "rpe_fixed_ploidy": s("RPE_fixed_ploidy_G1size").B3_B2,
    "rpe_ploidy": s("RPE_ploidy").B3_B2,
}

da = pd.read_csv(R / "donor_age.tsv", sep="\t").set_index("model")
d = lambda m: {"slope": da.loc[m, "slope"], "lo": da.loc[m, "lo"], "hi": da.loc[m, "hi"], "p": da.loc[m, "p"]}
out["donor"] = {
    "n": int(da.loc["B3_B2 unadjusted", "n"]),
    "unadjusted": d("B3_B2 unadjusted"), "B3": d("PAFAH1B3 unadjusted"), "B2": d("PAFAH1B2 unadjusted"),
    "adj_hlf": d("B3_B2 + HLF_G1 size score"), "adj_rpe": d("B3_B2 + RPE_G1 size score"),
    "adj_fixed_ploidy": d("B3_B2 + RPE_fixed_ploidy_G1size size score"), "adj_ploidy": d("B3_B2 + RPE_ploidy size score"),
    "score_age_hlf": d("HLF_G1 size score on age (SD per decade)"),
    "score_age_rpe": d("RPE_G1 size score on age (SD per decade)"),
    "shuffles": 1000, "shuffles_attenuating": int(da.loc["HLF shuffles attenuating as much (count of 1000)", "slope"]),
    "attenuation_pct_hlf": 100 * (1 - da.loc["B3_B2 + HLF_G1 size score", "slope"] / da.loc["B3_B2 unadjusted", "slope"]),
}
dr = pd.read_csv(R / "donor_rna.tsv", sep="\t").set_index("quantity")
out["donor"]["rna_slope"] = {"slope": dr.loc["rna_age_slope", "value"], "lo": dr.loc["rna_age_slope", "lo"],
                             "hi": dr.loc["rna_age_slope", "hi"]}
out["donor"]["rna_protein_spearman"] = dr.loc["rna_protein_spearman", "value"]

ip = pd.read_csv(R / "imr90_protein.tsv", sep="\t").set_index("quantity").value
obs = ip["equal_cell_B3_B2"]
out["protein"] = {
    "equal_cell_B3": ip["equal_cell_B3"], "equal_cell_B2": ip["equal_cell_B2"], "equal_cell_B3_B2": obs,
    "equal_cell_proteins": int(ip["equal_cell_proteins"]),
    "equal_cell_samples_stage4": int(pd.read_csv(R / "imr90_protein.tsv", sep="\t").set_index("quantity").n["equal_cell_B3_B2"]),
    "hlf_predicted": ip["HLF_G1_size_predicted_B3_B2"], "hlf_residual": obs - ip["HLF_G1_size_predicted_B3_B2"],
    "hlf_coef": ip["HLF_G1_background_coefficient"],
    "hlf_n_proteins": int(pd.read_csv(R / "imr90_protein.tsv", sep="\t").set_index("quantity").n["HLF_G1_size_predicted_B3_B2"]), "rpe_predicted": ip["RPE_G1_size_predicted_B3_B2"],
    "hlf_reliability": ip["HLF_G1_reliability"],
    "hlf_disattenuated": ip["HLF_G1_disattenuated_predicted_B3_B2"],
    "rpe_disattenuated": ip["RPE_G1_disattenuated_predicted_B3_B2"],
    "hlf_disattenuated_pct": 100 * ip["HLF_G1_disattenuated_predicted_B3_B2"] / obs,
    "rpe_disattenuated_pct": 100 * ip["RPE_G1_disattenuated_predicted_B3_B2"] / obs,
    "hlf_doublings_needed": ip["HLF_G1_volume_doublings_needed"],
    "hlf_volume_fold_needed": 2 ** ip["HLF_G1_volume_doublings_needed"],
    "relative_B3_B2": ip["relative_B3_B2"], "transcript_B3_B2": ip["transcript_B3_B2"],
    "transcript_B3": ip["transcript_B3"], "transcript_B2": ip["transcript_B2"],
    # volume increase implied by the proteome-wide shift in the equal-cell data (noise-corrected coefficient)
    "hlf_implied_volume_fold": 2 ** ip["HLF_G1_disattenuated_coefficient"],
    "rpe_implied_volume_fold": 2 ** ip["RPE_G1_disattenuated_coefficient"],
    # the same size regression in the separate total-protein proteome (3 against 3)
    "tables_shared_proteins": int(ip["tables_shared_proteins"]),
    "tables_sd_equal_cell": ip["tables_sd_equal_cell"], "tables_sd_relative": ip["tables_sd_relative"],
    "relative_hlf_predicted_pct": 100 * ip["relative_HLF_G1_size_predicted_B3_B2"] / ip["relative_B3_B2"],
    "relative_rpe_predicted_pct": 100 * ip["relative_RPE_G1_size_predicted_B3_B2"] / ip["relative_B3_B2"],
    "relative_hlf_disattenuated_pct": 100 * ip["relative_HLF_G1_disattenuated_predicted_B3_B2"] / ip["relative_B3_B2"],
    "relative_rpe_disattenuated_pct": 100 * ip["relative_RPE_G1_disattenuated_predicted_B3_B2"] / ip["relative_B3_B2"],
}
json.dump(clean(out), open(A / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(clean(out), indent=1, sort_keys=True)[:4000])
