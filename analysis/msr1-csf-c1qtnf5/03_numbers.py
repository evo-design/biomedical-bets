"""Collect every number shown on the page into numbers.json (from results/ only)."""
import json
from pathlib import Path

import pandas as pd

A = Path(__file__).resolve().parent
RES = A / "results"

t1 = pd.read_csv(RES / "r293x_plasma_csf.tsv", sep="\t").set_index("protein")
t2 = pd.read_csv(RES / "r293x_somascan_csf.tsv", sep="\t")
t3 = pd.read_csv(RES / "series.tsv", sep="\t").set_index("rsid")
fen = pd.read_csv(RES / "fenland_rows.tsv", sep="\t", dtype=str)
lp = pd.read_csv(RES / "locus_proteins.tsv", sep="\t")

N = {}


def r(x, d):
    return round(float(x), d)


# R293X, plasma and CSF Olink
for p in t1.index:
    q = t1.loc[p]
    N[f"r293x_{p}"] = {"plasma_beta": r(q.plasma_beta, 4), "plasma_se": r(q.plasma_se, 4), "plasma_z": r(q.plasma_z, 2),
                      "csf_beta": r(q.csf_beta, 4), "csf_se": r(q.csf_se, 4), "csf_z": r(q.csf_z, 2),
                      "csf_p": float(f"{q.csf_p:.3g}"), "ratio": r(q.ratio, 3), "csf_n": int(q.csf_n)}
N["n_plasma"] = int(t1.plasma_n.max())
st = pd.read_csv(RES / "studies.tsv", sep="\t")
N["n_studies"] = {k: int(v) for k, v in st.groupby("dataset").size().items()}
# The Loya et al. publication also holds 126 studies of other UK Biobank traits; its protein studies are named
# "<protein> protein levels".
N["n_olink_plasma_proteins"] = int(((st.dataset == "olink_plasma") &
                                    st.trait.str.contains(r"protein levels$", na=False)).sum())
N["n_csf_c1qtnf5"] = int(t1.loc["C1QTNF5", "csf_n"])
N["n_csf_min"], N["n_csf_max"] = int(t1.csf_n.min()), int(t1.csf_n.max())
N["n_locus_proteins"] = int(len(lp))
gw = t1[t1.plasma_gw]
N["n_plasma_gw"] = int(len(gw))
N["n_plasma_gw_raised"] = int((gw.plasma_beta > 0).sum())
oth = gw.drop(index=["C1QTNF5", "MSR1"])
N["n_other_raised"] = int(len(oth))
N["n_other_csf_rise_p05"] = int(((oth.csf_beta > 0) & (oth.csf_p < 0.05)).sum())
N["other_csf_rise_p05"] = sorted(oth[(oth.csf_beta > 0) & (oth.csf_p < 0.05)].index)
N["other_ratio_min"], N["other_ratio_max"] = r(oth.ratio.min(), 3), r(oth.ratio.max(), 3)
N["other_ratio_median"] = r(oth.ratio.median(), 3)
N["other_plasma_beta_min"], N["other_plasma_beta_max"] = r(oth.plasma_beta.min(), 3), r(oth.plasma_beta.max(), 3)
N["serping1_plasma_p"] = float(f"{t1.loc['SERPING1', 'plasma_p']:.3g}")

# R293X, CSF SomaScan
c = t2[t2.protein == "C1QTNF5"].iloc[0]
N["soma_csf_C1QTNF5"] = {"beta": r(c.beta, 4), "se": r(c.se, 4), "z": r(c.z, 2), "p": float(f"{c.p:.3g}"), "n": int(c.n)}
N["soma_csf_MSR1"] = [{"reagent": x.reagent, "beta": r(x.beta, 4), "z": r(x.z, 2), "p": float(f"{x.p:.3g}"),
                       "n": int(x.n)} for x in t2[t2.protein == "MSR1"].itertuples()]
N["soma_csf_MSR1_n_p05_lower"] = int(((t2.protein == "MSR1") & (t2.beta < 0) & (t2.p < 0.05)).sum())
N["soma_csf_ratio_C1QTNF5_vs_olink_plasma"] = r(c.beta / t1.loc["C1QTNF5", "plasma_beta"], 3)

# Fenland SomaScan plasma (curated catalog rows at R293X)
fd = {}
names = {"Complement C1q tumor necrosis factor-related protein 5 levels": "C1QTNF5",
         "Galectin-3-binding protein levels": "LGALS3BP",
         "Macrophage scavenger receptor types I and II levels": "MSR1"}
for _, x in fen.iterrows():
    ci_text = x["95% CI (TEXT)"]
    sign = -1 if "decrease" in ci_text else 1
    lo, hi = (float(v) for v in ci_text.split("]")[0].strip("[").split("-"))
    fd[names[x["DISEASE/TRAIT"]]] = {"beta": sign * float(x["OR or BETA"]), "ci_lo": sign * lo, "ci_hi": sign * hi,
                                     "p": float(x["P-VALUE"])}
N["fenland"] = fd
N["soma_ratio_C1QTNF5_csf_vs_fenland_plasma"] = r(N["soma_csf_C1QTNF5"]["beta"] / fd["C1QTNF5"]["beta"], 3)

# Allelic series
N["r293x_eaf"] = r(t3.loc["rs41341748", "lowering_allele_freq"], 5)
q = t3.loc["rs41341748", "lowering_allele_freq"]
N["r293x_carrier_freq"] = r(2 * q * (1 - q) + q * q, 4)   # Hardy-Weinberg share of people with at least one copy
ca = t3.loc["rs73665255"]
N["common_rs73665255"] = {"freq": r(ca.lowering_allele_freq, 4),
                          **{k: r(ca[k], 3) for k in ["plasma_MSR1_beta", "plasma_C1QTNF5_beta", "plasma_LGALS3BP_beta",
                                                       "csf_MSR1_beta", "csf_C1QTNF5_beta", "csf_LGALS3BP_beta"]},
                          **{k: r(ca[k], 2) for k in ["plasma_MSR1_z", "plasma_C1QTNF5_z", "plasma_LGALS3BP_z",
                                                       "csf_MSR1_z", "csf_C1QTNF5_z", "csf_LGALS3BP_z"]},
                          "csf_C1QTNF5_p": float(f"{ca.csf_C1QTNF5_p:.3g}"), "csf_LGALS3BP_p": float(f"{ca.csf_LGALS3BP_p:.3g}"),
                          "ratio_C1QTNF5": r(ca.csf_C1QTNF5_beta / ca.plasma_C1QTNF5_beta, 3),
                          "ratio_LGALS3BP": r(ca.csf_LGALS3BP_beta / ca.plasma_LGALS3BP_beta, 3)}
# If every R293X allele sat on an rs73665255-A haplotype (the most it could be tagged), the regression of R293X dosage
# on rs73665255-A dosage is f(R293X) / f(A), so tagging alone would give that fraction of the R293X effect.
frac = t3.loc["rs41341748", "lowering_allele_freq"] / ca.lowering_allele_freq
N["tagging_fraction_max"] = r(frac, 3)
N["tagging_max_plasma_C1QTNF5"] = r(frac * t1.loc["C1QTNF5", "plasma_beta"], 3)
N["tagging_max_csf_C1QTNF5"] = r(frac * t1.loc["C1QTNF5", "csf_beta"], 3)
N["tagging_max_plasma_LGALS3BP"] = r(frac * t1.loc["LGALS3BP", "plasma_beta"], 3)
o = t3.loc["rs138749399"]
N["rare_rs138749399"] = {"freq": r(o.lowering_allele_freq, 4), "plasma_MSR1_beta": r(o.plasma_MSR1_beta, 3),
                         "plasma_C1QTNF5_beta": r(o.plasma_C1QTNF5_beta, 3), "plasma_LGALS3BP_beta": r(o.plasma_LGALS3BP_beta, 3)}
# a rare variant 5 kb from R293X whose plasma C1QTNF5 effect is not seen in CSF (effects of the allele that lowers MSR1)
w = t3.loc["rs149600801"]
N["rare_rs149600801"] = {"lowering_allele_freq": r(w.lowering_allele_freq, 4), "plasma_MSR1_beta": r(w.plasma_MSR1_beta, 3),
                         "plasma_C1QTNF5_beta": r(w.plasma_C1QTNF5_beta, 3), "csf_C1QTNF5_beta": r(w.csf_C1QTNF5_beta, 3),
                         "csf_C1QTNF5_se": r(abs(w.csf_C1QTNF5_beta / w.csf_C1QTNF5_z), 3)}
from scipy import stats  # noqa: E402
for p in ("C1QTNF5", "LGALS3BP"):
    s = stats.spearmanr(t3.plasma_MSR1_beta, t3[f"plasma_{p}_beta"])
    N[f"series_spearman_{p}"] = {"rho": r(s.statistic, 3), "p": float(f"{s.pvalue:.3g}"), "n": int(len(t3))}
N["series_n_csf"] = int(t3.csf_C1QTNF5_beta.notna().sum())

json.dump(N, open(A / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(N, indent=1, sort_keys=True)[:4000])
