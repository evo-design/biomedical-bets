"""Collect the numbers shown on the page into numbers.json."""
import json
from pathlib import Path

import pandas as pd

A = Path(__file__).resolve().parent
R = A / "results"


def pct(a, b):
    return round(100 * a / b, 4)


s = pd.read_csv(R / "summary.tsv", sep="\t", index_col=0)["value"]
s = {k: (int(v) if float(v).is_integer() else round(float(v), 6)) for k, v in s.items()}
out = {"summary": s}
out["pct"] = dict(
    hybrids_rxfp1=pct(s["hybrids_rxfp1"], s["hybrids"]),
    rxfp1_purity=pct(s["hybrids_rxfp1"], s["rxfp1_pos"]),
    rxfp1_purity_msn=pct(s["hybrids_rxfp1"], s["rxfp1_pos_msn"]),
    dual_msn_hybrid=pct(s["dual_msn_hybrid"], s["dual_msn"]),
    dual_msn_not_hybrid=pct(s["dual_msn"] - s["dual_msn_hybrid"], s["dual_msn"]),
    dual_all_hybrid=pct(s["dual_all_hybrid"], s["dual_all"]),
    hybrids_pass_gate=pct(s["hybrids_pass_gate"], s["hybrids"]),
    hybrids_miss_gate=pct(s["hybrids"] - s["hybrids_pass_gate"], s["hybrids"]),
    hybrids_drd1=pct(s["hybrids_drd1"], s["hybrids"]),
    hybrids_drd2=pct(s["hybrids_drd2"], s["hybrids"]),
    hybrids_casz1=pct(s["hybrids_casz1"], s["hybrids"]),
    gse293075_dual_rxfp1=pct(s["gse293075_dual_rxfp1"], s["gse293075_dual"]),
    gse293075_dual_rxfp1_caudate=pct(s["gse293075_dual_rxfp1_Caudate"], s["gse293075_dual_Caudate"]),
    gse293075_dual_rxfp1_putamen=pct(s["gse293075_dual_rxfp1_Putamen"], s["gse293075_dual_Putamen"]),
    gse161045_dual_rxfp1=pct(s["gse161045_dual_rxfp1"], s["gse161045_dual"]),
    case_frac_max=round(100 * s["case_frac_max"], 4), case_frac_min=round(100 * s["case_frac_min"], 4),
    gse293075_sample_frac_min=round(100 * s["gse293075_sample_frac_min"], 4),
    gse293075_sample_frac_max=round(100 * s["gse293075_sample_frac_max"], 4),
)
# per-sample medians of the RXFP1 share of dual nuclei by region (the bars of Fig. 1E)
gs = pd.read_csv(R / "gse293075_samples.tsv", sep="\t")
out["pct"]["gse293075_sample_median_caudate"] = round(100 * float(gs[gs.region == "Caudate"].frac.median()), 4)
out["pct"]["gse293075_sample_median_putamen"] = round(100 * float(gs[gs.region == "Putamen"].frac.median()), 4)
# denominators behind the range extremes: dual nuclei of the lowest GSE225158 donor and of the highest GSE293075 sample
cs = pd.read_csv(R / "gse225158_cases.tsv", sep="\t")
out["case_frac_min_dual_n"] = int(cs.loc[cs.frac.idxmin(), "n"])
out["gse293075_sample_frac_max_dual_n"] = int(gs.loc[gs.frac.idxmax(), "dual"])
g = pd.read_csv(R / "gate_groups.tsv", sep="\t")
out["groups"] = {}
for _, r in g.iterrows():
    out["groups"].setdefault(r.dataset, {})[r.group] = dict(n=int(r.n), rxfp1_pos=int(r.rxfp1_pos), rxfp1_pct=round(100 * r.rxfp1_frac, 4),
                                                           casz1_pct=round(100 * r.casz1_frac, 4), median_depth=float(r.median_depth))
for ds, t in out["groups"].items():
    t["fold_dual_over_d1"] = round(t["dual"]["rxfp1_pct"] / t["D1-only"]["rxfp1_pct"], 4)
    t["fold_dual_over_d2"] = round(t["dual"]["rxfp1_pct"] / t["D2-only"]["rxfp1_pct"], 4)
folds = [out["groups"][d][k] for d in ["GSE225158", "GSE293075", "GSE161045"] for k in ["fold_dual_over_d1", "fold_dual_over_d2"]]
out["fold_min"], out["fold_max"] = min(folds), max(folds)
rx = [out["groups"][d]["dual"]["rxfp1_pct"] for d in ["GSE225158", "GSE293075", "GSE161045"]]
out["dual_rxfp1_pct_min"], out["dual_rxfp1_pct_max"] = min(rx), max(rx)
q = pd.read_csv(R / "gse225158_quartiles.tsv", sep="\t")
out["quartiles"] = {int(r.umi_quartile): dict(n=int(r.n), hybrid=int(r.hybrid), pct=round(100 * r.frac, 4), median_umi=float(r.median_umi),
                                              dual_pct=round(100 * r.dual_frac, 4)) for _, r in q.iterrows()}
lab = pd.read_csv(R / "gse225158_dual_labels.tsv", sep="\t")
out["dual_labels"] = {r.celltype2: dict(n=int(r.n), pct=round(100 * r.frac, 4)) for _, r in lab.iterrows()}
d2 = lab[lab.celltype2.isin(["D2-Matrix", "D2-Striosome"])]
out["dual_labels_D2_n"], out["dual_labels_D2_pct"] = int(d2.n.sum()), round(100 * d2.frac.sum(), 4)
d1 = lab[lab.celltype2.isin(["D1-Matrix", "D1-Striosome"])]
out["dual_labels_D1_n"], out["dual_labels_D1_pct"] = int(d1.n.sum()), round(100 * d1.frac.sum(), 4)
(A / "numbers.json").write_text(json.dumps(out, indent=1) + "\n")
print("wrote numbers.json")
