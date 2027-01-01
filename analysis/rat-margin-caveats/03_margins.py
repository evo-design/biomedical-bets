#!/usr/bin/env python3
"""Potency-adjusted rat margins: each US-label AUC multiple divided by the rat-versus-human potency gap.

Reads results/label_multiples.tsv, results/fold_gaps.tsv, and results/ema_table3.tsv; writes results/margins.tsv.
Vibegron uses the rat beta-3 receptor gap (ChEMBL, same publication and assay); osilodrostat uses the rat CYP11B1
gap (ChEMBL), and, as second and third estimates, the values quoted in the EMA assessment report (rat CYP11B1 IC50
410 nM against 2.5 nM, or the report's second human value, 3.2 nM). Vibegron multiples at doses without adverse findings
are compared with EMA's corrected margins (Table 3) for the same study and multiple; the two adverse-effect multiples
have no EMA value. Only effects that act through the named target are concerned: tumors
and some reproductive findings of osilodrostat in rats are attributed to other mechanisms (see the README).
"""
import pandas as pd

from common import EPAR_OSILO_HUMAN_ALT_NM, EPAR_OSILO_HUMAN_NM, EPAR_OSILO_RAT_NM, RES

mult = pd.read_csv(RES / "label_multiples.tsv", sep="\t")
gaps = pd.read_csv(RES / "fold_gaps.tsv", sep="\t").set_index("label")
ema = pd.read_csv(RES / "ema_table3.tsv", sep="\t").set_index("study")
fold = {"vibegron": float(gaps.loc["vibegron ADRB3 rat", "fold"]),
        "osilodrostat": float(gaps.loc["osilodrostat CYP11B1 rat", "fold"])}
rows = []
for r in mult.itertuples():
    f = fold[r.drug]
    d = dict(drug=r.drug, study=r.study, section=r.section, effect=r.effect, auc_multiple=r.auc_multiple,
             potency_gap=f, adjusted=round(r.auc_multiple / f, 4))
    if r.drug == "osilodrostat":
        d["adjusted_epar_gap"] = round(r.auc_multiple / (EPAR_OSILO_RAT_NM / EPAR_OSILO_HUMAN_NM), 4)
        d["adjusted_epar_gap_alt"] = round(r.auc_multiple / (EPAR_OSILO_RAT_NM / EPAR_OSILO_HUMAN_ALT_NM), 4)
    if r.drug == "vibegron" and r.study in ema.index and ema.loc[r.study, "ema_ratio"] == r.auc_multiple:
        d["ema_corrected"] = float(ema.loc[r.study, "ema_corrected"])
        # EMA reports corrected margins to two significant figures (one decimal above 1)
        ours = d["adjusted"]
        d["matches_ema"] = bool(round(ours, 2 if ours < 1 else 1) == d["ema_corrected"])
    rows.append(d)
out = pd.DataFrame(rows)
out.to_csv(RES / "margins.tsv", sep="\t", index=False)
print(out.to_string(index=False))
v = out[(out.drug == "vibegron") & out.ema_corrected.notna()]
if len(v) != 6 or not v.matches_ema.astype(bool).all():
    raise ValueError("potency-adjusted vibegron margins differ from EMA Table 3")
