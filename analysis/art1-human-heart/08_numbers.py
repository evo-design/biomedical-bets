"""Collect the values quoted on the page into analysis/art1-human-heart/numbers.json. Reads only results/ tables."""
import json

import pandas as pd
from scipy import stats

from common import AN, RES

N = {}
cm = pd.read_csv(RES / "cm2019_adult_heart.tsv", sep="\t").set_index(["species", "gene"])
N["cm2019"] = {"adult_art1_rpkm": {sp: float(cm.loc[(sp, "ART1"), "adult_median"]) for sp in
                                   ["Mouse", "Rat", "Rabbit", "Rhesus macaque", "Human"]},
               "adult_art3_rpkm": {sp: float(cm.loc[(sp, "ART3"), "adult_median"]) for sp in
                                   ["Mouse", "Rat", "Rabbit", "Rhesus macaque", "Human"]},
               "n_adult": {sp: int(cm.loc[(sp, "ART1"), "n_adult"]) for sp in
                           ["Mouse", "Rat", "Rabbit", "Rhesus macaque", "Human"]},
               "human_heart_all_stages_n": int(cm.loc[("Human", "ART1"), "n_heart_all_stages"]),
               "human_heart_all_stages_max": float(cm.loc[("Human", "ART1"), "max_all_stages"]),
               "human_heart_all_stages_n_gt0": int(cm.loc[("Human", "ART1"), "n_all_stages_gt0"])}
dev = pd.read_csv(RES / "cm2019_heart_by_stage.tsv", sep="\t")
N["cm2019"]["n_stages"] = {sp: int((dev.species == sp).sum()) for sp in dev.species.unique()}
N["cm2019"]["mouse_min_stage_median"] = float(dev[dev.species == "Mouse"].art1_median.min())
rk = pd.read_csv(RES / "cm2019_mouse_over_human_heart.tsv.gz", sep="\t")
a1 = rk[rk["Gene stable ID"] == "ENSG00000129744"].iloc[0]
N["rank"] = {"n_orthologs": int(len(rk)), "art1_rank": int(a1["rank"]), "art1_log2": float(a1.log2_mouse_over_human),
             "art1_fold": float(2 ** a1.log2_mouse_over_human), "top_genes": list(rk.head(5)["Gene name"]),
             "trim72_rank": int(rk.loc[rk["Gene name"] == "TRIM72", "rank"].iloc[0])}

gt = pd.read_csv(RES / "gtex_summary.tsv", sep="\t").set_index("tissue")
N["gtex"] = {t: {"n": int(gt.loc[t, "n"]), "art1_median": float(gt.loc[t, "ART1_median"]),
                 "art1_max": float(gt.loc[t, "ART1_max"]), "n_ge1": int(gt.loc[t, "n_ART1_ge1"]),
                 "n_ge5": int(gt.loc[t, "n_ART1_ge5"]), "art3_median": float(gt.loc[t, "ART3_median"]),
                 "rho_fast": float(gt.loc[t, "rho_ART1_fast"]), "p_fast": float(gt.loc[t, "p_ART1_fast"])}
             for t in gt.index}
hearts = ["Left ventricle", "Atrial appendage"]
N["gtex"]["heart_n"] = int(sum(N["gtex"][t]["n"] for t in hearts))
N["gtex"]["heart_n_ge5"] = int(sum(N["gtex"][t]["n_ge5"] for t in hearts))
N["gtex"]["heart_n_ge1"] = int(sum(N["gtex"][t]["n_ge1"] for t in hearts))
N["gtex"]["heart_max"] = float(max(N["gtex"][t]["art1_max"] for t in hearts))
N["gtex"]["muscle_over_lv"] = N["gtex"]["Skeletal muscle"]["art1_median"] / N["gtex"]["Left ventricle"]["art1_median"]

mg = pd.read_csv(RES / "magnet_failing_hearts.tsv", sep="\t")
ms = pd.read_csv(RES / "magnet_samples.tsv", sep="\t").iloc[0]
a = mg[mg.gene == "ART1"].set_index("etiology")
N["magnet"] = {"n": int(a.n.sum()), "n_series": int(ms.n_series), "n_ge5": int(a.n_ge5.sum()), "n_ge1": int(a.n_ge1.sum()),
               "max": float(a["max"].max()),
               "art1_median": {e: float(v) for e, v in a["median"].items()}, "n_by_group": {e: int(v) for e, v in a.n.items()},
               "art3_median": {e: float(v) for e, v in mg[mg.gene == "ART3"].set_index("etiology")["median"].items()},
               "nppa_median": {e: float(v) for e, v in mg[mg.gene == "NPPA"].set_index("etiology")["median"].items()}}

st = pd.read_csv(RES / "proteomics_studies.tsv", sep="\t")
ex = pd.read_csv(RES / "proteomics_expected_level.tsv", sep="\t").iloc[0]
inc = st[st.included]   # studies in which the depth control ART3 is detected


def grp(sp, tissue, d=inc):
    return d[(d.species == sp) & (d.tissue == tissue)]


mh, hh, ph, rh = grp("Mouse", "Heart"), grp("Human", "Heart"), grp("Pig", "Heart"), grp("Rat", "Heart")
mm, hm = grp("Mouse", "Skeletal muscle"), grp("Human", "Skeletal muscle")
missed = mh[~mh.art1_detected]
depth = int(missed.max_proteins.max())   # largest mouse heart proteome that missed ART1
mdeep, hdeep = mh[mh.max_proteins > depth], hh[hh.max_proteins > depth]
fisher = lambda a, b: float(stats.fisher_exact([[int(a.art1_detected.sum()), int((~a.art1_detected).sum())],
                                                [int(b.art1_detected.sum()), int((~b.art1_detected).sum())]])[1])
heart_all = st[st.tissue == "Heart"]
# one row per laboratory (study labels start with the lab's lead author): a lab detects ART1 if any of its studies does
by_lab = lambda d: d.assign(lab=d.study.str.split(" ").str[0]).groupby("lab").art1_detected.any().to_frame()
N["protein"] = {"fisher_p_mouse_vs_human_labs": fisher(by_lab(mh), by_lab(hh)),
                "human_heart_labs": int(len(by_lab(hh))),"mouse_heart_studies": int(len(mh)), "mouse_heart_art1": int(mh.art1_detected.sum()),
                # study labels start with the lab's lead author
                "mouse_heart_labs": len({s.split(" ")[0] for s in mh.study}),
                "mouse_heart_art1_labs": len({s.split(" ")[0] for s in mh[mh.art1_detected].study}),
                "mouse_heart_missed": int(len(missed)),
                "mouse_heart_missed_proteins": sorted(int(v) for v in missed.max_proteins),
                "depth_matched_min_proteins": depth,
                "mouse_heart_deeper": int(len(mdeep)), "mouse_heart_deeper_art1": int(mdeep.art1_detected.sum()),
                "human_heart_deeper": int(len(hdeep)), "human_heart_deeper_art1": int(hdeep.art1_detected.sum()),
                "mouse_and_human_heart_studies": int(len(mh) + len(hh)),
                "fisher_p_mouse_vs_human": fisher(mh, hh), "fisher_p_mouse_vs_human_deeper": fisher(mdeep, hdeep),
                "heart_studies_without_art3": {s: int(((heart_all.species == s) & ~heart_all.included).sum())
                                               for s in ["Mouse", "Human", "Pig", "Rat"]},
                "human_heart_studies": int(len(hh)), "human_heart_art1": int(hh.art1_detected.sum()),
                "human_heart_art3": int(hh.art3_detected.sum()),
                "human_heart_art3_and_no_art1": int((hh.art3_detected & ~hh.art1_detected).sum()),
                "pig_heart_studies": int(len(ph)), "pig_heart_art1": int(ph.art1_detected.sum()),
                "pig_heart_art3": int(ph.art3_detected.sum()),
                "rat_heart_studies": int(len(rh)), "rat_heart_art1": int(rh.art1_detected.sum()),
                "mouse_muscle_studies": int(len(mm)), "mouse_muscle_art1": int(mm.art1_detected.sum()),
                "human_muscle_studies": int(len(hm)), "human_muscle_art1": int(hm.art1_detected.sum()),
                "mouse_heart_ppm": {r.study: float(r.art1_ppm) for r in mh.itertuples() if pd.notna(r.art1_ppm)},
                "mouse_rankpct_range": [float(mh.art1_rankpct_best.min()), float(mh.art1_rankpct_best.max())],
                "max_human_heart_proteins": int(hh.max_proteins.max()),
                "human_muscle_ppm": float(ex.human_muscle_art1_ppm),
                "human_muscle_integrated_ppm": float(ex.human_muscle_integrated_art1_ppm),
                "mouse_heart_integrated_ppm": float(ex.mouse_heart_integrated_art1_ppm),
                "human_heart_integrated_n": int(ex.n_human_heart_proteins),
                "human_heart_art3_ppm": float(ex.human_heart_art3_ppm),
                "mouse_ratio": [float(ex.mouse_ratio_min), float(ex.mouse_ratio_max)],
                "expected_ppm": [float(ex.expected_ppm_low), float(ex.expected_ppm_high)],
                "n_above_expected": [int(ex.n_above_expected_high), int(ex.n_above_expected_low)]}

sp = pd.read_csv(RES / "bgee_species.tsv", sep="\t")
ok = sp[sp.art1_heart_tpm.notna()]
N["bgee"] = {"n_species": int(len(ok)), "excluded": sorted(sp[sp.art1_heart_tpm.isna()].label),
             "art1_heart_tpm": {r.label: float(r.art1_heart_tpm) for r in ok.itertuples()},
             "heart_over_muscle": {r.label: float(r.heart_over_muscle) for r in ok.itertuples() if pd.notna(r.heart_over_muscle)},
             "n_exp": {r.label: int(r.n_exp) for r in ok.itertuples()},
             "n_libs": {r.label: int(r.n_heart_libs) for r in ok.itertuples()},
             "class": {r.label: r["class"] for _, r in ok.iterrows()},
             "n_high": int((ok["class"] == "high").sum()), "n_intermediate": int((ok["class"] == "intermediate").sum()),
             "n_low": int((ok["class"] == "low").sum())}
pig = sp[sp.species == "Sus_scrofa"].iloc[0]
N["bgee"]["pig_max_experiment"] = max(float(x.split(":")[1]) for x in pig.art1_heart_by_exp.split(";"))
N["bgee"]["pig_muscle_tpm"] = float(pig.art1_muscle_tpm)
hs = pd.read_csv(RES / "bgee_human_heart_stages.tsv", sep="\t").set_index("group")
N["bgee"]["human_stages"] = {g: {"n": int(hs.loc[g, "n"]), "median": float(hs.loc[g, "art1_median"]),
                                 "max": float(hs.loc[g, "art1_max"]), "n_exp": int(hs.loc[g, "n_exp"])} for g in hs.index}
N["bgee"]["human_heart_libs"] = int(hs.n.sum())
N["bgee"]["human_heart_max"] = float(hs.art1_max.max())

pi = pd.read_csv(RES / "probe_identity.tsv", sep="\t").set_index("paralog")
N["probe"] = {g: {"best_identity": float(pi.loc[g, "best_identity"]), "best_length": int(pi.loc[g, "best_length"]),
                  "max_identity_100bp": float(pi.loc[g, "max_identity_100bp_window"])} for g in pi.index}
tp = pd.read_csv(RES / "tryptic_uniqueness.tsv", sep="\t").set_index("species")
N["tryptic"] = {s: {"n_peptides": int(tp.loc[s, "n_art1_peptides"]), "n_shared": int(tp.loc[s, "n_shared_with_paralogs"])}
                for s in tp.index}

with open(AN / "numbers.json", "w") as f:
    json.dump(N, f, indent=1, sort_keys=True)
    f.write("\n")
print(json.dumps(N, indent=1, sort_keys=True))
