"""Step 8: collect every number shown on the page into numbers.json (reads results/ only)."""
import json
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from common import HERE, LEAD, RES, TOP  # noqa: E402


def r(x, d=4):
    return None if x is None or (isinstance(x, float) and np.isnan(x)) else round(float(x), d)


def sig(x, k=2):
    """P value rounded to k significant digits."""
    return float(f"{float(x):.{k - 1}e}")


def or_lower(est, se):
    """T2D odds ratio per SD lower VAP-1 (the direction of an inhibitor) from a Wald ratio per SD higher VAP-1."""
    return dict(OR=r(math.exp(-est), 3), lo=r(math.exp(-est - 1.96 * se), 3), hi=r(math.exp(-est + 1.96 * se), 3))


num = {}
two = pd.read_csv(RES / "t2d_two_variants.tsv", sep="\t")
num["t2d"] = {}
for _, x in two.iterrows():
    k = ("finngen_" if x["cohort"].startswith("FinnGen") else "panukbb_") + x["variant"]
    num["t2d"][k] = dict(beta=r(x["beta"]), se=r(x["se"]), z=r(x["z"], 2), p=sig(x["p"]), OR=r(math.exp(x["beta"]), 3),
                         OR_lo=r(math.exp(x["beta"] - 1.96 * x["se"]), 3), OR_hi=r(math.exp(x["beta"] + 1.96 * x["se"]), 3),
                         af=r(x["af"], 3))
fgrow = two[two["cohort"] == "FinnGen R12"].iloc[0]
num["t2d"]["finngen_cases"] = int(fgrow["n_cases"])
num["t2d"]["finngen_controls"] = int(fgrow["n_controls"])
num["t2d"]["region_top_is_rs665268"] = bool(fgrow["region_top_500kb"].startswith(TOP["rsid"]))

ld = pd.read_csv(RES / "ld.tsv", sep="\t").set_index("panel")
num["ld"] = {p: dict(r2=r(x["r2"], 3), r=r(x["r"], 3), exp_abs_z_lead=r(x["exp_abs_z_lead"], 2),
                     exp_abs_z_top=r(x["exp_abs_z_top"], 2), n=None if np.isnan(x["n"]) else int(x["n"]))
             for p, x in ld.iterrows()}
num["ld"]["r2_range_1000G_pairwise"] = [r(ld.filter(like="pairwise", axis=0)["r2"].min(), 2),
                                        r(ld.filter(like="pairwise", axis=0)["r2"].max(), 2)]
num["ld"]["obs_abs_z_lead"] = r(ld["obs_abs_z_lead"].iloc[0], 2)
num["ld"]["obs_abs_z_top"] = r(ld["obs_abs_z_top"].iloc[0], 2)

cz = pd.read_csv(RES / "conditional.tsv", sep="\t")
num["conditional"] = {f"{x['cohort']} | {x['ld_panel']}": dict(
    z_lead_given_top=r(x["z_lead_given_top"], 2), p_lead_given_top=sig(x["p_lead_given_top"]),
    z_top_given_lead=r(x["z_top_given_lead"], 2), p_top_given_lead=sig(x["p_top_given_lead"]))
    for _, x in cz.iterrows()}

cs = pd.read_csv(RES / "credible_sets.tsv", sep="\t")
pq = cs[cs["set"].str.startswith("UKB-PPP")].set_index("variantId")
ft = cs[cs["set"].str.startswith("FinnGen")].set_index("variantId")
num["credible_sets"] = dict(
    pqtl_n_variants=int(len(pq)), pqtl_pip_lead=r(pq.loc[LEAD["vid"], "posteriorProbability"], 2),
    pqtl_pip_rs12945575=r(pq.loc["17_42561053_C_T", "posteriorProbability"], 2),
    pqtl_beta_lead_marginal=r(pq.loc[LEAD["vid"], "reportedBeta"], 3),
    pqtl_beta_lead_conditional=r(pq.loc[LEAD["vid"], "conditionalBeta"], 3),
    t2d_pip_rs665268=r(ft.loc[TOP["vid"], "posteriorProbability"], 3),
    t2d_pip_rs650558=r(ft.loc[LEAD["vid"], "posteriorProbability"], 3))

oc = pd.read_csv(RES / "ot_coloc_t2d.tsv", sep="\t")
f = oc[oc["otherStudyId"] == "FINNGEN_R12_T2D"].iloc[0]
num["ot_coloc"] = dict(finngen_h4=r(f["h4"], 3), finngen_clpp=r(f["clpp"], 3),
                       finngen_sign=int(f["betaRatioSignAverage"]), n_glycaemic=int(len(oc)),
                       h4_min=r(oc["h4"].min(), 2), h4_max=r(oc["h4"].max(), 2),
                       n_other_glycaemic=int((oc["otherStudyId"] != "FINNGEN_R12_T2D").sum()),
                       n_led_by_rs650558=int((oc["otherLeadVariantId"] == LEAD["vid"]).sum()),
                       n_by_class={k: int(v) for k, v in oc["trait_class"].value_counts().items()})

ab = pd.read_csv(RES / "abf_coloc.tsv", sep="\t").set_index("p12")
num["abf_coloc"] = dict(n_variants=int(ab.loc[1e-5, "n_variants"]), H3=r(ab.loc[1e-5, "H3"], 3),
                        H4=r(ab.loc[1e-5, "H4"], 3), H3_p12_5e6=r(ab.loc[5e-6, "H3"], 3))

lc = pd.read_csv(RES / "locus.tsv", sep="\t").set_index("feature")
num["locus"] = dict(
    mlx_start=int(lc.loc["MLX", "start"]), mlx_end=int(lc.loc["MLX", "end"]), aoc3_start=int(lc.loc["AOC3", "start"]),
    aoc3_end=int(lc.loc["AOC3", "end"]), lead_to_aoc3_kb=r(-lc.loc["rs650558", "dist_to_AOC3_start"] / 1000, 0),
    lead_to_top_bp=int(lc.loc["rs665268", "start"] - lc.loc["rs650558", "start"]),
    rs33986943_to_aoc3_bp=int(lc.loc["rs33986943", "dist_to_AOC3_start"]))

sg = pd.read_csv(RES / "aoc3_signals.tsv", sep="\t").set_index("rsid")
num["signals"] = dict(n_cis=int(len(sg)), n_other=int((sg["role"] == "other cis signal").sum()),
                      n_other_conditioned=int(sg["wald_cond"].notna().sum()),
                      n_in_aoc3=int(sg["in_AOC3"].sum()),
                      lead_log10p=r(-sg.loc[LEAD["rsid"], "pq_log10p"], 0),
                      n_in_figure_window=int(sg["pos"].between(42_400_000, 42_900_000).sum()))
for rs in ("rs33986943", "rs2229595", "rs68058972", "rs140382218"):
    x = sg.loc[rs]
    num["signals"][rs] = dict(pq_log10p=r(-x["pq_log10p"], 0), pq_beta=r(x["pq_beta"], 3),
                              pq_beta_finemapped=r(x["pq_beta_finemapped"], 3), z_marg=r(x["z_marg"], 2),
                              z_cond=r(x["z_cond"], 2), sisu_r2=r(x["sisu_r2"], 3), r=r(x["r"], 2),
                              wald_marg=r(x["wald_marg"], 3), wald_cond=r(x["wald_cond"], 3), wald_se=r(x["wald_se"], 3),
                              wald_cond_se=r(x["wald_cond_se"], 3), dist_to_aoc3_kb=r(x["dist_to_AOC3"] / 1000, 0),
                              or_marg=or_lower(x["wald_marg"], x["wald_se"]),
                              or_cond=or_lower(x["wald_cond"], x["wald_cond_se"]))
num["signals"]["max_other_log10p"] = r(-sg.loc[sg.index != LEAD["rsid"], "pq_log10p"].min(), 0)

ldm = pd.read_csv(RES / "ld_signals.tsv", sep="\t").set_index("rsid")
lo = ldm.drop(index=TOP["rsid"], columns=TOP["rsid"]).to_numpy()
num["signals"]["max_abs_r_between_signals_1000G_EUR"] = r(np.abs(lo[np.triu_indices(len(lo), 1)]).max(), 2)

iv = pd.read_csv(RES / "ivw.tsv", sep="\t").set_index("analysis")
num["ivw"] = {}
for k, lab in (("marginal", "marginal, other cis signals"),
               ("conditional", "conditional on rs665268, signals covered by the SISu panel"),
               ("marginal_unlinked", "marginal, other cis signals, treated as unlinked"),
               ("conditional_unlinked", "conditional on rs665268, treated as unlinked"),
               ("lead", "lead rs650558 (Wald)")):
    x = iv.loc[lab]
    num["ivw"][k] = dict(n=int(x["n"]), est=r(x["est"]), se=r(x["se"]), p=sig(x["p"]),
                         q=r(x["q"], 1), **or_lower(x["est"], x["se"]))
    if "loo_est_min" in x and not np.isnan(x["loo_est_min"]):
        num["ivw"][k]["loo_OR_range"] = [r(math.exp(-x["loo_est_max"]), 3), r(math.exp(-x["loo_est_min"]), 3)]

(HERE / "numbers.json").write_text(json.dumps(num, indent=1, sort_keys=True) + "\n")
print(json.dumps(num, indent=1, sort_keys=True))
