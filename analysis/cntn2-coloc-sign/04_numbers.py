"""Step 4: collect every number shown on the page into numbers.json (raw values plus a few derived ones)."""
import json
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pandas as pd  # noqa: E402
from common import CVD, HERE, LEAD1, LEAD6, LEAD8, RES  # noqa: E402

c8 = pd.read_csv(RES / "coloc_cntn2_h4.tsv", sep="\t")
cp = pd.read_csv(RES / "cvd_pairs.tsv", sep="\t").set_index("cntn2Lead")
w = pd.read_csv(RES / "wald.tsv", sep="\t").set_index("variantId")
ws = pd.read_csv(RES / "wald_summary.tsv", sep="\t").set_index("cohort")
S = pd.read_csv(RES / "sign_summary.tsv", sep="\t").iloc[0]
pr = pd.read_csv(RES / "sign_proteins.tsv", sep="\t")
sets = pd.read_csv(RES / "cntn2_sets.tsv", sep="\t")
st_n = pd.read_csv(RES / "cntn2_coloc_finngen.tsv", sep="\t")

N = {}
mem = pd.read_csv(RES / "cntn2_members.tsv.gz", sep="\t")
if mem["sampleSize"].nunique() != 1:
    raise RuntimeError("several sample sizes in the CNTN2 credible sets")
N["olink"] = {"n": int(mem["sampleSize"].iloc[0]), "n_sets": len(sets),
              "n_cis": int((sets["chromosome"].astype(str) == "1").sum())}
# FinnGen case and control counts for the endpoint, as carried by the colocalization rows (Open Targets study table)
cvd_n = st_n.loc[st_n["otherStudyId"] == CVD, ["nCases", "nControls"]].drop_duplicates()
if len(cvd_n) != 1:
    raise RuntimeError("expected one case/control count for FINNGEN_R12_I9_CVD_HARD in results/cntn2_coloc_finngen.tsv")
N["finngen_cvd"] = {"cases": int(cvd_n["nCases"].iloc[0]), "controls": int(cvd_n["nControls"].iloc[0])}
N["coloc_h4_rows"] = {"n": len(c8), "n_endpoints": int(c8["otherStudyId"].nunique()),
                      "n_neg": int((c8["betaRatioSignAverage"] < 0).sum()),
                      "n_pos": int((c8["betaRatioSignAverage"] > 0).sum())}
L = {}
for name, v in (("lead6", LEAD6), ("lead8", LEAD8), ("lead1", LEAD1)):
    x = w.loc[v]
    d = {"variant": v, "rank_cis": int(x["rank_cis"]), "b_marg": x["b_marg"], "se_marg": x["se_marg"],
         "b_cond": x["b_cond"], "eaf_olink": x["eaf_olink"], "pip": x["pip"], "log_bf": x["logBayesFactor"],
         "flag": bool(x["flag_opposite"]),
         "fg": {k: x[f"fg_{k}"] for k in ("beta", "se", "p", "af", "wald", "wald_se", "wald_p", "wald_lo", "wald_hi",
                                         "sign_cond")},
         "pk": {k: x[f"pk_{k}"] for k in ("beta", "se", "p", "af", "wald", "wald_se", "wald_p", "wald_lo", "wald_hi")}}
    if v in cp.index:
        y = cp.loc[v]
        d["coloc"] = {k: y[k] for k in ("h4", "ot_sign", "n_shared", "sign_doc", "sign_marg", "pqtl_rep_min",
                                        "pqtl_rep_max", "pqtl_cond_min", "pqtl_cond_max", "n_flagged")}
        z = st_n[(st_n["otherStudyId"] == CVD) & (st_n["cntn2Lead"] == v)]
        if len(z) != 1:
            raise RuntimeError(f"expected one {CVD} colocalization row for {v}")
        d["coloc"]["clpp"] = float(z["clpp"].iloc[0])     # eCAVIAR colocalization posterior of the same row
    L[name] = d
N["leads"] = L
cvd_sets = st_n.loc[st_n["otherStudyId"] == CVD, "otherLocusId"]
N["cvd_coloc"] = {"n_rows": len(cvd_sets), "n_finngen_sets": int(cvd_sets.nunique())}
N["wald_summary"] = {("fg" if k.startswith("FinnGen") else "pk"): {
    kk: x[kk] for kk in ("n_leads", "n_tested", "n_pos_p05", "n_neg_p05", "ivw", "ivw_se", "ivw_p", "q", "q_df")}
    for k, x in ws.iterrows()}
N["signs"] = {k: S[k] for k in S.index}
N["signs"]["pct_reversed"] = 100 * S["frac_reversed"]
N["signs"]["pct_agree"] = 100 * (1 - S["frac_reversed"])
N["signs"]["pct_ukb_leads_opposite"] = 100 * S["frac_ukb_leads_opposite"]
N["sign_proteins"] = {r["label"]: int(r["n_pairs"]) for _, r in pr.iterrows()}


def clean(x):
    if isinstance(x, dict):
        return {str(k): clean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [clean(v) for v in x]
    if hasattr(x, "item"):
        x = x.item()
    if isinstance(x, float) and not math.isfinite(x):
        return None
    return x


out = HERE / "numbers.json"
out.write_text(json.dumps(clean(N), indent=1, sort_keys=True, allow_nan=False) + "\n")
print(f"wrote {out}")
