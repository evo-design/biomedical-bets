"""Collect every number shown on the page into numbers.json (rounded as displayed)."""
import json

import pandas as pd

from common import FIG1D_YLIM, HERE, RES

kv = pd.concat([pd.read_csv(RES / "peak_tests.tsv", sep="\t"), pd.read_csv(RES / "signal_tests.tsv", sep="\t")])
kv = dict(zip(kv.key, kv.value.astype(str)))
fr = pd.read_csv(RES / "peak_fractions.tsv", sep="\t")
sex = pd.read_csv(RES / "sex_chromosomes.tsv", sep="\t")
mot = pd.read_csv(RES / "motif_in_alu.tsv", sep="\t").set_index("set")
dep = pd.read_csv(RES / "depth_8cell.tsv", sep="\t").set_index("group")
dec = pd.read_csv(RES / "score_deciles.tsv", sep="\t")


def f(stage, set_, feat):
    r = fr[(fr.stage == stage) & (fr.set == set_) & (fr.feature == feat)]
    if len(r) != 1:
        raise KeyError((stage, set_, feat))
    r = r.iloc[0]
    return dict(pct_2pn=round(100 * r.frac_2pn, 1), pct_3pn=round(100 * r.frac_3pn, 1), n_2pn=int(r.n_2pn),
                n_3pn=int(r.n_3pn), odds_ratio=round(r.odds_ratio, 2), p=float(f"{r.p:.1e}"))


N = {}
for st in ["8cell", "2cell"]:
    N[st] = dict(
        peaks_2pn=int(kv[f"{st}.2pn.n_peaks_all"]), peaks_3pn=int(kv[f"{st}.3pn.n_peaks_all"]),
        distal_2pn=int(kv[f"{st}.2pn.n_distal"]), distal_3pn=int(kv[f"{st}.3pn.n_distal"]),
        only_distal_2pn=int(kv[f"{st}.distal_only.n_2pn"]), only_distal_3pn=int(kv[f"{st}.distal_only.n_3pn"]),
        matched_pairs=int(kv[f"{st}.matched.n_pairs"]),
        alu_unmatched=f(st, "unmatched", "alu"), alu_window_unmatched=f(st, "unmatched", "alu_w300"),
        alu_matched=f(st, "matched", "alu"), alu_window_matched=f(st, "matched", "alu_w300"),
        alu_all_distal=f(st, "all_distal", "alu"),
        tprx_matched=f(st, "matched", "tprx"), tprx_matched_both_nonalu=f(st, "matched_both_nonalu", "tprx"),
        yy1_matched=f(st, "matched", "yy1"),
        both_nonalu_pairs=int(kv[f"{st}.matched.both_nonalu_pairs"]),
        cmh_or_2pn_absent=round(float(kv[f"{st}.strata.2pn_absent_in_3pn.cmh_or"]), 2),
        cmh_p_2pn_absent=float(kv[f"{st}.strata.2pn_absent_in_3pn.cmh_p"]),
        cmh_or_3pn_absent=round(float(kv[f"{st}.strata.3pn_absent_in_2pn.cmh_or"]), 2),
        signal_pairs=int(kv[f"{st}.signal.n_pairs"]),
        signal_distal_union=int(kv[f"{st}.signal.n_distal_union"]),
        signal_median_r_alu=round(float(kv[f"{st}.signal.median_r_alu"]), 2),
        signal_median_r_nonalu=round(float(kv[f"{st}.signal.median_r_nonalu"]), 2),
        signal_diff=round(float(kv[f"{st}.signal.diff"]), 3),
        signal_p=float(f"{float(kv[f'{st}.signal.mw_p']):.1e}"),
        signal_p_wilcoxon=float(f"{float(kv[f'{st}.signal.wilcoxon_p']):.1e}"),
        signal_median_width_alu=int(kv[f"{st}.signal.median_width_alu_nonalu"].split(" vs ")[0]),
        signal_median_width_nonalu=int(kv[f"{st}.signal.median_width_alu_nonalu"].split(" vs ")[1]),
        signal_wide_pairs=int(kv[f"{st}.signal_wide.n_pairs"]),
        signal_wide_median_r_alu=round(float(kv[f"{st}.signal_wide.median_r_alu"]), 2),
        signal_wide_median_r_nonalu=round(float(kv[f"{st}.signal_wide.median_r_nonalu"]), 2),
        signal_wide_diff=round(float(kv[f"{st}.signal_wide.diff"]), 3),
        signal_wide_p_wilcoxon=float(f"{float(kv[f'{st}.signal_wide.wilcoxon_p']):.1e}"),
        alu_matched_mcnemar_p=float(f"{float(kv[f'{st}.matched.alu.mcnemar'].split('p=')[1]):.1e}"),
        tprx_matched_mcnemar_p=float(f"{float(kv[f'{st}.matched.tprx.mcnemar'].split('p=')[1]):.1e}"),
        tprx_both_nonalu_mcnemar_p=float(f"{float(kv[f'{st}.matched_both_nonalu.tprx.mcnemar'].split('p=')[1]):.2g}"),
        breslow_day_p_2pn_absent=float(f"{float(kv[f'{st}.strata.2pn_absent_in_3pn.breslow_day_p']):.1e}"),
        n_union_regions=int(kv[f"{st}.union.n_regions"]),
        promoter_r_chrX=round(float(kv[f"{st}.promoter_r.median_chrX"]), 2),
        promoter_r_autosomes=round(float(kv[f"{st}.promoter_r.median_autosomes"]), 2),
    )
    for t in ["2pn", "3pn"]:
        r = sex[(sex.stage == st) & (sex.type == t)].iloc[0]
        N[st][f"chrX_pct_{t}"] = round(100 * r.n_chrX / r.n_all, 2)
        N[st][f"chrY_peaks_{t}"] = int(r.n_chrY)
d8 = dec[(dec.stage == "8cell") & (dec.direction == "2pn_absent_in_3pn")]
N["8cell"]["deciles_alu_more_often_absent"] = int((d8.alu_absent / d8.alu_n > d8.nonalu_absent / d8.nonalu_n).sum())
top = d8[d8.decile == d8.decile.max()].iloc[0]
N["8cell"]["top_decile_pct_missing_alu"] = round(100 * top.alu_absent / top.alu_n, 1)
N["8cell"]["top_decile_pct_missing_nonalu"] = round(100 * top.nonalu_absent / top.nonalu_n, 1)
N["8cell"]["only_signal"] = dict(
    median_2pn=round(float(kv["8cell.2pnonly.median_s2"]), 2), median_3pn=round(float(kv["8cell.2pnonly.median_s3"]), 2),
    background_2pn=round(float(kv["8cell.background.median_s2"]), 3),
    background_3pn=round(float(kv["8cell.background.median_s3"]), 3),
    pct_above_background_p90=round(100 * float(kv["8cell.2pnonly.frac_s3_above_bg_p90"]), 1),
    fold_over_background_3pn=round(float(kv["8cell.2pnonly.median_s3"]) / float(kv["8cell.background.median_s3"]), 0),
    retained_fraction=round(float(kv["8cell.2pnonly.median_s3"]) / float(kv["8cell.2pnonly.median_s2"]), 2),
    n_background_windows=int(kv["8cell.background.n_windows"]),
)
N["motif"] = dict(pct_alu_with_taatcc=round(100 * mot.loc["alu_elements", "frac_taatcc"], 1),
                  pct_random_with_taatcc=round(100 * mot.loc["random_300bp", "frac_taatcc"], 1),
                  n_sampled=int(mot.loc["alu_elements", "n"]))
N["depth"] = dict(read_pairs_m_2pn=round(dep.loc["8cell_2pn", "read_pairs"] / 1e6, 1),
                  read_pairs_m_3pn=round(dep.loc["8cell_3pn", "read_pairs"] / 1e6, 1),
                  ratio=round(dep.loc["8cell_3pn", "read_pairs"] / dep.loc["8cell_2pn", "read_pairs"], 1),
                  read_lengths=sorted({int(x) for g in dep.read_lengths for x in str(g).split(";")}))
# Fig. 1D draws the signal ratios within FIG1D_YLIM; count the values (both groups, both stages) beyond it
sig = pd.concat([pd.read_csv(RES / f"signal_r_{st}.tsv.gz", sep="\t") for st in ["8cell", "2cell"]])
sig = sig[sig.group.isin(["alu", "nonalu"])]
N["fig1d"] = dict(ylim=list(FIG1D_YLIM), n_values=int(len(sig)),
                  n_beyond=int(((sig.r < FIG1D_YLIM[0]) | (sig.r > FIG1D_YLIM[1])).sum()))
N["annotation"] = dict(n_tss=int(kv["annot.n_unique_tss"]), n_alu=int(kv["annot.n_alu"]))
json.dump(N, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(N, indent=1, sort_keys=True))
