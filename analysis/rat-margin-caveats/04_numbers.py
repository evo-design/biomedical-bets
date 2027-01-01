#!/usr/bin/env python3
"""Collect every number shown on the page into numbers.json (reads results/ only)."""
import json

import pandas as pd

from common import AN, EPAR_OSILO_HUMAN_ALT_NM, EPAR_OSILO_HUMAN_NM, EPAR_OSILO_RAT_NM, RES

N = {}
g = pd.read_csv(RES / "fold_gaps.tsv", sep="\t").set_index("label")
key = {"osilodrostat CYP11B1 rat": "osi_b1_rat", "osilodrostat CYP11B2 rat": "osi_b2_rat",
       "osilodrostat CYP11B2 mouse": "osi_b2_mouse", "vibegron ADRB3 rat": "vib_rat",
       "vibegron ADRB3 rat (40% serum)": "vib_rat_serum", "vibegron ADRB3 dog": "vib_dog",
       "vibegron ADRB3 rhesus": "vib_rhesus", "vibegron ADRB3 rhesus (40% serum)": "vib_rhesus_serum",
       "dexfadrostat CYP11B1 rat": "dexfad_b1_rat",
       "dexfadrostat CYP11B2 rat": "dexfad_b2_rat", "fadrozole CYP11B2 mouse": "fadroz_b2_mouse",
       "elagolix GNRHR rat": "elagolix_rat"}
for lab, k in key.items():
    r = g.loc[lab]
    N[f"{k}_human_nM"] = float(r.human_nM)
    N[f"{k}_animal_nM"] = float(r.animal_nM)
    N[f"{k}_fold"] = round(float(r.fold)) if r.fold >= 10 else round(float(r.fold), 1)
N["vib_serum_human_nM"] = float(g.loc["vibegron ADRB3 rat (40% serum)", "human_nM"])
N["gap_min_main"] = min(N["vib_rat_fold"], N["osi_b1_rat_fold"])
N["gap_max_main"] = max(N["vib_rat_fold"], N["osi_b1_rat_fold"])

m = pd.read_csv(RES / "margins.tsv", sep="\t")
v_all, o = m[m.drug == "vibegron"], m[m.drug == "osilodrostat"]
v = v_all[v_all.ema_corrected.notna()]            # the six doses without adverse findings, as in EMA's Table 3
va = v_all[v_all.effect == "adverse"]             # doses with adverse findings
assert len(v) + len(va) == len(v_all)
N["vib_label_mult_all_max"] = int(v_all.auc_multiple.max())
N["vib_n_adverse"] = int(len(va))
for s, k in [("Pre- and postnatal development, offspring", "ppnd_f1_adverse"), ("Female fertility, rats", "fert_f_adverse")]:
    r = va[va.study == s].iloc[0]
    N[f"vib_{k}_mult"] = int(r.auc_multiple)
    N[f"vib_{k}_adj"] = round(float(r.adjusted), 1) if r.adjusted < 10 else round(float(r.adjusted))
N["vib_label_mult_min"] = int(v.auc_multiple.min())
N["vib_label_mult_max"] = int(v.auc_multiple.max())
N["vib_adj_min"] = round(float(v.adjusted.min()), 2)
N["vib_adj_max"] = round(float(v.adjusted.max()), 1)
N["vib_n_studies"] = int(len(v))
N["vib_n_match_ema"] = int(v.matches_ema.sum())
N["vib_n_adj_below_2"] = int((v.adjusted < 2).sum())
for s, k in [("Carcinogenicity, male rats", "carc_m"), ("Carcinogenicity, female rats", "carc_f"),
             ("Fertility, rats", "fert"), ("Embryo-fetal development, rats", "efd"),
             ("Pre- and postnatal development, offspring", "ppnd_f1"), ("Pre- and postnatal development, dams", "ppnd_f0")]:
    r = v[v.study == s].iloc[0]
    N[f"vib_{k}_mult"] = int(r.auc_multiple)
    N[f"vib_{k}_adj"] = round(float(r.adjusted), 2)
N["osi_label_mult_min"] = int(o.auc_multiple.min())
N["osi_label_mult_max"] = int(o.auc_multiple.max())
N["osi_adj_min"] = round(float(o.adjusted.min()), 2)
N["osi_adj_max"] = round(float(o.adjusted.max()), 1)
N["osi_adj_epar_min"] = round(float(o.adjusted_epar_gap.min()), 2)
N["osi_adj_epar_max"] = round(float(o.adjusted_epar_gap.max()), 1)
N["osi_epar_gap"] = round(EPAR_OSILO_RAT_NM / EPAR_OSILO_HUMAN_NM)  # EMA report: rat CYP11B1 IC50 410 nM, human 2.5 nM
N["osi_epar_human_alt_nM"] = EPAR_OSILO_HUMAN_ALT_NM                  # the report's second human value
N["osi_epar_gap_alt"] = round(EPAR_OSILO_RAT_NM / EPAR_OSILO_HUMAN_ALT_NM)
N["osi_adj_epar_alt_max"] = round(float(o.adjusted_epar_gap_alt.max()), 2)
N["osi_n_studies"] = int(len(o))
for s, eff, k in [("Embryo-fetal development, rats", "no effect", "efd_noael"),
                  ("Embryo-fetal development, rats", "adverse", "efd_loael"),
                  ("Pre- and postnatal development, rats", "adverse", "ppnd_loael"),
                  ("Male fertility, rats", "no effect", "fert_m"),
                  ("Carcinogenicity, male rats", "liver tumors", "carc_m"),
                  ("Carcinogenicity, female rats", "liver tumors", "carc_f")]:
    r = o[(o.study == s) & (o.effect == eff)].iloc[0]
    N[f"osi_{k}_mult"] = int(r.auc_multiple)
    N[f"osi_{k}_adj"] = round(float(r.adjusted), 2)

ema = pd.read_csv(RES / "ema_table3.tsv", sep="\t").set_index("study")
N["ema_rabbit_corrected"] = round(float(ema.loc["Embryo-fetal development, rabbits", "ema_corrected"]))
N["ema_monkey_corrected"] = round(float(ema.loc["Chronic toxicity, monkeys", "ema_corrected"]))
N["ema_rabbit_ratio"] = int(ema.loc["Embryo-fetal development, rabbits", "ema_ratio"])
rat = ema[ema.index.str.contains("rats|dams|offspring")]
N["ema_rat_corrected_min"] = float(rat.ema_corrected.min())
N["ema_rat_corrected_max"] = float(rat.ema_corrected.max())

docs = pd.read_csv(RES / "documents.tsv", sep="\t").set_index("document")
for d, k in [("us_vibegron_label", "vib_us"), ("us_osilodrostat_label", "osi_us"), ("us_elagolix_label", "ela_us")]:
    N[f"{k}_label_version"] = int(docs.loc[d, "spl_version"])
cm = pd.read_csv(RES / "caveat_matrix.tsv", sep="\t").set_index("document")
N["n_documents"] = int(len(cm))
for d in ["us_vibegron_label", "us_osilodrostat_label", "eu_osilodrostat_smpc"]:
    assert cm.loc[d, ["n_potency", "n_consequence", "n_broad"]].sum() == 0, d
N["n_silent_main"] = 3
N["broad_window_words"] = 25

(AN / "numbers.json").write_text(json.dumps(N, indent=1, sort_keys=True) + "\n")
print(json.dumps(N, indent=1, sort_keys=True))
