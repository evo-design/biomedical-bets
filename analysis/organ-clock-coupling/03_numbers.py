"""Collect every number shown on the page into numbers.json (rounded as displayed)."""
import json

import numpy as np
import pandas as pd
from scipy import stats

from common import HERE, RES

S = json.load(open(RES / "summary.json"))
P = pd.read_csv(RES / "pairs.tsv", sep="\t")
T = pd.read_csv(RES / "tissues.tsv", sep="\t")
r3 = lambda x: round(float(x), 3)  # noqa: E731
pct = lambda x: round(100 * float(x), 1)  # noqa: E731

N = dict(n_samples_freeze=S["n_samples_freeze"], n_tissues=S["n_tissues"], n_donors=S["n_donors"], n_organs=S["n_organs"], n_pairs=S["n_pairs"],
         donors_per_tissue_min=int(T.n_donors.min()), donors_per_tissue_max=int(T.n_donors.max()),
         donors_per_pair_min=int(P.n.min()), donors_per_pair_median=int(P.n.median()), donors_per_pair_max=int(P.n.max()))
for k in ["T", "TC", "Rand250", "Par250"]:
    s = S[k]
    N[k] = dict(mean_r=r3(s["mean_r"]), median_r=r3(s["median_r"]), pct_pos=pct(s["frac_pos"]),
                mean_floor=r3(s["mean_floor"]), mean_excess=r3(s["mean_excess"]),
                median_clock_r=round(s["median_clock_r"], 2),
                pct_above_floor=pct((P[f"r_{k}"] > P[f"floor_{k}"]).mean()))
N["T"]["clock_r_min"] = round(T.clock_r_T.min(), 2)
N["T"]["clock_r_max"] = round(T.clock_r_T.max(), 2)
N["T"]["mean_over_floor"] = round(S["T_over_floor"], 1)
N["T"]["wilcoxon_p_vs_floor"] = float(f"{S['T_one_sample_wilcoxon_p']:.0e}")
N["TC_retained_pct"] = round(100 * S["TC_retained_fraction_of_T"])
N["corr_T_TC_pairs"] = round(S["corr_T_TC_pairs"], 2)
N["Par250_vs_Rand250_paired_t_p"] = float(f"{S['Par250_vs_Rand250']['paired_t_p']:.0e}")
N["Par250_vs_Rand250_wilcoxon_p"] = float(f"{S['Par250_vs_Rand250']['wilcoxon_p']:.0e}")
# The same comparison on each clock's excess over its own binning floor (r minus floor), since the more accurate
# organ-enriched clocks also have the higher floors.
xs_par, xs_rand = P.r_Par250 - P.floor_Par250, P.r_Rand250 - P.floor_Rand250
N["Par250_vs_Rand250_excess"] = dict(mean_excess_Par250=r3(xs_par.mean()), mean_excess_Rand250=r3(xs_rand.mean()),
                                     paired_t_p=float(f"{stats.ttest_rel(xs_par, xs_rand).pvalue:.0e}"),
                                     wilcoxon_p=float(f"{stats.wilcoxon(xs_par, xs_rand).pvalue:.0e}"))
N["Rand250_over_T_pct"] = round(100 * S["Rand250"]["mean_r"] / S["T"]["mean_r"])
for lab in ["fast", "slow", "vent", "diffbatch"]:
    N[lab] = dict(n_pairs=S[f"T_{lab}"]["n_pairs"], T_mean_r=r3(S[f"T_{lab}"]["mean_r"]),
                  TC_mean_r=r3(S[f"TC_{lab}"]["mean_r"]), T_all_same_pairs=r3(S[f"T_all_same_pairs_as_{lab}"]))
N["diffbatch"]["pct_shared_donors"] = round(100 * P.n_diffbatch.sum() / P.n.sum())
# Every pair counts equally, so organs sampled in several tissue types (brain has the most) weigh more in the mean.
# Brain-involved pairs, and the mean over organ pairs (pair correlations averaged within each pair of organs first).
org = dict(zip(T.tissue, T.organ))
o1, o2 = P.tissue1.map(org), P.tissue2.map(org)
brain = (o1 == "Brain") | (o2 == "Brain")
N["brain"] = dict(n_tissues=int((T.organ == "Brain").sum()), n_pairs=int(brain.sum()),
                  T_mean_r=r3(P.r_T[brain].mean()), T_mean_r_other_pairs=r3(P.r_T[~brain].mean()),
                  n_pairs_vent=int((brain & P.r_T_vent.notna()).sum()))
organ_pair = pd.Series([tuple(sorted(x)) for x in zip(o1, o2)], index=P.index)
N["organ_pair_mean"] = dict(n_organ_pairs=int(organ_pair.nunique()),
                            T_mean_r=r3(P.r_T.groupby(organ_pair).mean().mean()),
                            TC_mean_r=r3(P.r_TC.groupby(organ_pair).mean().mean()))
top = P.sort_values("r_T", ascending=False).iloc[0]
N["top_pair_T"] = dict(tissue1=top.tissue1, tissue2=top.tissue2, n=int(top.n), r_T=round(top.r_T, 2),
                       r_TC=round(top.r_TC, 2))
json.dump(N, open(HERE / "numbers.json", "w"), indent=1)
print(json.dumps(N, indent=1))
