#!/usr/bin/env python3
"""Collect every number the page quotes into numbers.json (reads results/ only)."""
import json
import pandas as pd
from common import HERE, RES, THRESH, NONCANCER_HUMAN

P = pd.read_csv(RES / "per_screen.tsv", sep="\t")
S = pd.read_csv(RES / "dataset_summary.tsv", sep="\t").set_index(["panel", "gene"])
DM = pd.read_csv(RES / "depmap_afg3l2.tsv", sep="\t")
SG = pd.read_csv(RES / "sanger_afg3l2.tsv", sep="\t")
BG = pd.read_csv(RES / "background.tsv", sep="\t").set_index("comparison")
GM = pd.read_csv(RES / "gene_medians.tsv", sep="\t")
TS = pd.read_csv(RES / "tblastn_summary.tsv", sep="\t").set_index(["query", "locus"])
TH = pd.read_csv(RES / "tblastn_hsps.tsv", sep="\t")
FC = pd.read_csv(RES / "frame_changes.tsv", sep="\t")
BP = pd.read_csv(RES / "blastp_identity.tsv", sep="\t").set_index(["query", "subject"])

r2 = lambda x: round(float(x), 2)
r1 = lambda x: round(float(x), 1)

def line_values(panel, gene="AFG3L2"):
    sub = P[(P.panel == panel) & (P.gene == gene)]
    return sub.groupby("line", sort=False).scaled.mean()

N = {}
# DepMap 24Q4
N["depmap_lines"] = int(DM.dependency_probability.notna().sum())
N["depmap_dependent"] = int((DM.dependency_probability >= 0.5).sum())
N["depmap_not_dependent"] = N["depmap_lines"] - N["depmap_dependent"]
N["threshold"] = THRESH
N["depmap_dependent_pct"] = r1(100 * N["depmap_dependent"] / N["depmap_lines"])
N["depmap_median_neg_chronos"] = r2(DM.neg_chronos.median())
N["depmap_median_hart"] = r2(DM.scaled_hart.median())
N["depmap_hart_ge_pct"] = r1(100 * (DM.scaled_hart >= THRESH).mean())
# Sanger Project Score
N["sanger_lines"] = int(SG.scaled_hart.notna().sum())
N["sanger_median_hart"] = r2(SG.scaled_hart.median())
N["sanger_hart_ge_pct"] = r1(100 * (SG.scaled_hart >= THRESH).mean())
N["sanger_median_achilles"] = r2(SG.scaled_achilles.median())
N["sanger_achilles_ge_pct"] = r1(100 * (SG.scaled_achilles >= THRESH).mean())
# human TKO screens
tko = line_values("human_TKO")
N["tko_lines"] = int(tko.notna().sum())
N["tko_ge"] = int((tko >= THRESH).sum())
N["tko_median"] = r2(tko.median())
N["tko_below"] = {k: r2(v) for k, v in tko[tko < THRESH].items()}
N["tko_noncancer"] = {k: r2(v) for k, v in tko.items() if k in NONCANCER_HUMAN}
# Vero
vero = P[P.panel == "Vero_TKOv3"].iloc[0]
N["vero_scaled"] = r2(vero.scaled)
N["vero_bayes_factor"] = r1(vero.raw)
# mouse Lawson mTKO
law = line_values("Lawson_mTKO")
N["mtko_lines"] = int(law.notna().sum())
N["mtko_median"] = r2(law.median())
N["mtko_ge"] = int((law >= THRESH).sum())
N["mtko_line_values"] = {k: r2(v) for k, v in law.sort_values(ascending=False).items()}
l1 = line_values("Lawson_mTKO", "Afg3l1")
N["mtko_afg3l1_min"], N["mtko_afg3l1_max"] = r2(l1.min()), r2(l1.max())
# other mouse screens (in vitro, other libraries)
other = {}
for panel in ["Uijttewaal2024", "Wang2017", "Tzelepis2016", "Breslow2018", "Ruan2023", "Loo2020"]:
    for k, v in line_values(panel).items():
        other[k] = r2(v)
N["other_mouse"] = other
# lines with more than one screen: the per-screen values behind the line mean
om = P[P.panel.isin(["Uijttewaal2024", "Wang2017", "Tzelepis2016", "Breslow2018", "Ruan2023", "Loo2020"])
       & (P.gene == "AFG3L2")]
N["other_mouse_n_screens"] = int(len(om))
N["other_mouse_multi_screen"] = {k: [r2(v) for v in g.scaled] for k, g in om.groupby("line", sort=False) if len(g) > 1}
N["other_mouse_max"] = max(other.values())
afg3l1_all = P[(P.gene == "Afg3l1")].groupby(["panel", "line"]).scaled.mean().dropna()
N["afg3l1_all_min"], N["afg3l1_all_max"] = r2(afg3l1_all.min()), r2(afg3l1_all.max())
N["afg3l1_all_n"] = int(len(afg3l1_all))
N["martin"] = {k: r2(v) for k, v in line_values("Martin2021").items()}
# background: how unusual is the human-over-mouse gap?
for key, comp in [("tko", "human TKO vs mouse mTKO"), ("depmap", "DepMap vs mouse mTKO"),
                  ("sanger", "Sanger vs mouse mTKO")]:
    b = BG.loc[comp]
    N[f"bg_{key}_universe"] = int(b.n_universe)
    N[f"bg_{key}_rank"] = int(b["rank"])
    N[f"bg_{key}_larger"] = int(b.n_larger)
    N[f"bg_{key}_gap"] = r2(b.gap)
    N[f"bg_{key}_ge_pct"] = r1(100 * b.n_ge / b.n_universe)
N["bg_tko_larger_genes"] = BG.loc["human TKO vs mouse mTKO", "larger_genes"].split(";")
N["ce_median_human_tko"] = r2(GM.human_median.median())
N["ce_median_mouse_mtko"] = r2(GM.mouse_median.median())
N["ce_mouse_below_thresh"] = int((GM.mouse_median < THRESH).sum())
# genome check
a = TS.loc[("mm_Afg3l1", "AFG3L1P")]; c = TS.loc[("hs_AFG3L2", "AFG3L2")]
N["afg3l1p_coverage_pct"] = r1(100 * a.coverage)
N["afg3l1p_hsps"] = int(a.n_hsps)
N["afg3l1p_stops"] = int(a.stops_total)
best = TH[(TH["query"] == "mm_Afg3l1") & (TH.locus == "AFG3L1P")].sort_values("bitscore", ascending=False).iloc[0]
N["afg3l1p_best_hsp"] = f"{best.qstart}-{best.qend}"
N["afg3l1p_best_hsp_start"], N["afg3l1p_best_hsp_end"] = int(best.qstart), int(best.qend)
N["afg3l1p_best_hsp_pident"] = r1(best.pident)
N["afg3l1p_stop_residue"] = int(best.stop_qpos)
f = FC[(FC["query"] == "mm_Afg3l1") & (FC.locus == "AFG3L1P")]
N["afg3l1p_frame_changes"] = int(len(f))
N["afg3l1p_frame_change_residues"] = f"{int(f.iloc[0].q_to)}-{int(f.iloc[0].q_from)}"
N["afg3l1p_frame_change_from"], N["afg3l1p_frame_change_to"] = int(f.iloc[0].q_to), int(f.iloc[0].q_from)
N["afg3l1p_frame_change_pos"] = f.iloc[0].genome_pos
N["afg3l1p_frame_change_overlap_nt"] = int(-f.iloc[0].genome_gap_nt)
N["control_afg3l2_coverage_pct"] = r1(100 * c.coverage)
ctl = TH[(TH["query"] == "hs_AFG3L2") & (TH.locus == "AFG3L2")]
N["control_stops_in_hsps_ge90"] = int(ctl[ctl.pident >= 90].stops.sum())
N["control_hsps_ge90"] = int((ctl.pident >= 90).sum())
N["control_stop_hsp_pident_range"] = [r1(ctl[ctl.stops > 0].pident.min()), r1(ctl[ctl.stops > 0].pident.max())]
N["control_afg3l2_frame_changes"] = int(c.frame_changes)
for (q, s), key in [(("mm_Afg3l1", "mm_Afg3l2"), "id_mm_afg3l1_mm_afg3l2"), (("hs_AFG3L2", "mm_Afg3l1"), "id_hs_afg3l2_mm_afg3l1"),
                    (("hs_AFG3L2", "mm_Afg3l2"), "id_hs_afg3l2_mm_afg3l2")]:
    N[key] = r1(BP.loc[(q, s), "pident"]); N[key + "_len"] = int(BP.loc[(q, s), "length"])

json.dump(N, open(HERE / "numbers.json", "w"), indent=1)
print(json.dumps(N, indent=1))
