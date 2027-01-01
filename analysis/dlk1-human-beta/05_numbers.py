#!/usr/bin/env python3
"""Collect every displayed and derived number for dlk1-human-beta into numbers.json.

Reads only results/*.tsv. Writes numbers.json with deterministic sorting.
"""
import json
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
RES = HERE / "results"


def rd(name):
    return pd.read_csv(RES / name, sep="\t")


def r(x, k=4):
    return float(round(float(x), k))


def pct(x, k=1):
    return float(round(100.0 * float(x), k))


ADULT_STAGES = {
    "8 weeks", "2 month-old stage", "3 month-old stage",
    "4 month-old stage", "6 month-old stage", "20 month-old stage and over",
}

N = {}

# ---------------------------------------------------------------- Baron 2016 (GSE84133)
bg = rd("baron_genes.tsv")
hb_all = bg[(bg["species"] == "human") & (bg["gene"] == "DLK1") & (bg["donor"] == "all")].set_index("cell_type")
mb_all = bg[(bg["species"] == "mouse") & (bg["gene"] == "Dlk1") & (bg["donor"] == "all")].set_index("cell_type")
hb_don = bg[(bg["species"] == "human") & (bg["gene"] == "DLK1") & (bg["donor"] != "all") & (bg["cell_type"] == "beta")]
mb_don = bg[(bg["species"] == "mouse") & (bg["gene"] == "Dlk1") & (bg["donor"] != "all") & (bg["cell_type"] == "beta")]

N["baron"] = {
    "human_n_cells": int(hb_all["n"].sum()),
    "mouse_n_cells": int(mb_all["n"].sum()),
    "human_n_donors": int(len(hb_don)),
    "mouse_n_donors": int(len(mb_don)),
    "human_beta_donor_min_pct": pct(hb_don["F"].min(), 1),
    "human_beta_donor_max_pct": pct(hb_don["F"].max(), 1),
    "mouse_beta_donor_min_pct": pct(mb_don["F"].min(), 1),
    "mouse_beta_donor_max_pct": pct(mb_don["F"].max(), 1),
    "human_dlk1_by_type": {
        ct: {
            "n": int(hb_all.at[ct, "n"]),
            "n_pos": int(hb_all.at[ct, "n_pos"]),
            "F": r(hb_all.at[ct, "F"], 4),
            "pct": pct(hb_all.at[ct, "F"], 1),
            "cp10k": r(hb_all.at[ct, "E"], 2),
            "S": r(hb_all.at[ct, "S"], 3),
        }
        for ct in ["beta", "alpha", "delta", "gamma"]
    },
    "mouse_dlk1_by_type": {
        ct: {
            "n": int(mb_all.at[ct, "n"]),
            "n_pos": int(mb_all.at[ct, "n_pos"]),
            "F": r(mb_all.at[ct, "F"], 4),
            "pct": pct(mb_all.at[ct, "F"], 1),
            "cp10k": r(mb_all.at[ct, "E"], 2),
            "S": r(mb_all.at[ct, "S"], 3),
        }
        for ct in ["beta", "alpha", "delta", "gamma"]
    },
}

# Baron donor human1 (GEO GSM2230757) was 17 years old; human beta-cell detection without that donor
hb_adult = hb_don[hb_don["donor"] != "human1"]
if len(hb_adult) != 3:
    raise RuntimeError("expected three Baron human donors besides human1")
N["baron"]["human_beta_without_human1"] = {
    "n": int(hb_adult["n"].sum()), "n_pos": int(hb_adult["n_pos"].sum()),
    "pct": pct(hb_adult["n_pos"].sum() / hb_adult["n"].sum(), 1),
}

# ---------------------------------------------------------------- Tritschler 2022 (human islets)
tr = rd("tritschler_genes.tsv")
tr_dl = tr[tr["gene"] == "DLK1"]
tr_by_ct = {}
for ct, label in [
    ("type B pancreatic cell", "beta"),
    ("pancreatic A cell", "alpha"),
    ("pancreatic D cell", "delta"),
    ("pancreatic PP cell", "pp"),
]:
    sub = tr_dl[tr_dl["cell_type"] == ct]
    n_tot = int(sub["n"].sum())
    n_pos = int(sub["n_pos"].sum())
    f_pool = n_pos / n_tot
    e_pool = float((sub["n"] * sub["E"]).sum() / n_tot)
    tr_by_ct[label] = {
        "n": n_tot, "n_pos": n_pos, "F": r(f_pool, 4), "pct": pct(f_pool, 1), "cp10k": r(e_pool, 2),
    }

tr_bdon = tr_dl[tr_dl["cell_type"] == "type B pancreatic cell"]
N["tritschler"] = {
    "n_cells_total": int(tr_dl["n"].sum()),
    "n_donors": int(tr_bdon["donor_id"].nunique()),
    "beta_donor_min_pct": pct(tr_bdon["F"].min(), 1),
    "beta_donor_max_pct": pct(tr_bdon["F"].max(), 1),
    "by_type": tr_by_ct,
}

# ---------------------------------------------------------------- T2D48 2026 (human beta cells, 48 donors)
t2 = rd("t2d48_genes.tsv")
t2_dl = t2[t2["gene"] == "DLK1"].copy()
t2_n = int(t2_dl["n"].sum())
t2_pos = int(t2_dl["n_pos"].sum())
t2_f = t2_pos / t2_n
t2_e = float((t2_dl["n"] * t2_dl["E"]).sum() / t2_n)

t2_by_dz = {}
for dz, key in [
    ("normal", "normal"),
    ("prediabetes syndrome", "prediabetes"),
    ("type 2 diabetes mellitus", "t2d"),
]:
    sub = t2_dl[t2_dl["disease"] == dz]
    dn = int(sub["n"].sum())
    dp = int(sub["n_pos"].sum())
    t2_by_dz[key] = {
        "n_donors": int(len(sub)),
        "n": dn,
        "n_pos": dp,
        "F": r(dp / dn, 4),
        "pct": pct(dp / dn, 1),
        "median_donor_pct": pct(sub["F"].median(), 1),
    }

N["t2d48"] = {
    "n_donors": int(len(t2_dl)),
    "n_cells": t2_n,
    "n_pos": t2_pos,
    "F": r(t2_f, 4),
    "pct": pct(t2_f, 1),
    "cp10k": r(t2_e, 2),
    "donors_ge_20pct": int((t2_dl["F"] >= 0.20).sum()),
    "donors_ge_50pct": int((t2_dl["F"] >= 0.50).sum()),
    "donor_min_pct": pct(t2_dl["F"].min(), 1),
    "donor_max_pct": pct(t2_dl["F"].max(), 1),
    "donor_median_pct": pct(t2_dl["F"].median(), 1),
    "by_disease": t2_by_dz,
}

N["human_combined"] = {
    "n_datasets": 3,
    "n_donors": int(N["baron"]["human_n_donors"] + N["tritschler"]["n_donors"] + N["t2d48"]["n_donors"]),
    "n_beta_cells": int(
        N["baron"]["human_dlk1_by_type"]["beta"]["n"]
        + N["tritschler"]["by_type"]["beta"]["n"]
        + N["t2d48"]["n_cells"]
    ),
    "donor_min_pct_all": min(
        N["baron"]["human_beta_donor_min_pct"],
        N["tritschler"]["beta_donor_min_pct"],
        N["t2d48"]["donor_min_pct"],
    ),
    "donor_max_pct_all": max(
        N["baron"]["human_beta_donor_max_pct"],
        N["tritschler"]["beta_donor_max_pct"],
        N["t2d48"]["donor_max_pct"],
    ),
}

# ---------------------------------------------------------------- Hrovatin 2023 (mouse islet atlas)
hr = rd("hrovatin_genes.tsv")
hr["diabetes_model"] = hr["diabetes_model"].fillna("NA").astype(str)
hr_dl = hr[hr["gene"] == "Dlk1"]
hr_beta = hr_dl[hr_dl["cell_type"] == "type B pancreatic cell"]

# Adult healthy: normal-disease cells at adult stages, excluding the prediabetic NOD mice (diabetes_model set).
ADULT_HEALTHY = lambda d: (d["disease"] == "normal") & d["development_stage"].isin(ADULT_STAGES) & (d["diabetes_model"] == "NA")
hr_ah = hr_beta[ADULT_HEALTHY(hr_beta)]
ah_n = int(hr_ah["n"].sum())
ah_pos = int(hr_ah["n_pos"].sum())
ah_f = ah_pos / ah_n
ah_e = float((hr_ah["n"] * hr_ah["E"]).sum() / ah_n)

hr_ah_all_ct = hr_dl[ADULT_HEALTHY(hr_dl)]
hr_by_ct = {}
for ct, label in [
    ("type B pancreatic cell", "beta"),
    ("pancreatic A cell", "alpha"),
    ("pancreatic D cell", "delta"),
    ("pancreatic PP cell", "pp"),
]:
    sub = hr_ah_all_ct[hr_ah_all_ct["cell_type"] == ct]
    cn = int(sub["n"].sum())
    cp = int(sub["n_pos"].sum())
    ce = float((sub["n"] * sub["E"]).sum() / cn)
    hr_by_ct[label] = {"n": cn, "n_pos": cp, "F": r(cp / cn, 4), "pct": pct(cp / cn, 1), "cp10k": r(ce, 3)}


def agg_mask(df, mask):
    sub = df[mask]
    n_tot = int(sub["n"].sum())
    n_pos = int(sub["n_pos"].sum())
    e_pool = float((sub["n"] * sub["E"]).sum() / n_tot) if n_tot else 0.0
    return {"n": n_tot, "n_pos": n_pos, "F": r(n_pos / n_tot, 4), "pct": pct(n_pos / n_tot, 1), "pct2": pct(n_pos / n_tot, 2), "cp10k": r(e_pool, 3)}


hr_states = {
    "embryonic": agg_mask(hr_beta, hr_beta["dataset"] == "embryonic"),
    "p16": agg_mask(hr_beta, hr_beta["dataset"] == "P16"),
    "nod_5w_prediabetic": agg_mask(hr_beta, hr_beta["dataset"] == "5wNOD"),
    "adult_healthy": agg_mask(hr_beta, ADULT_HEALTHY(hr_beta)),
    "aged_20m": agg_mask(hr_beta, hr_beta["dataset"] == "aged"),
    "mstz_healthy": agg_mask(hr_beta, (hr_beta["dataset"] == "mSTZ") & (hr_beta["disease"] == "normal")),
    # Diabetic strata keep only untreated mice (the deposit also holds insulin-, GLP-1-, estrogen-, surgery-, and
    # pair-feeding-treated arms, labeled in diabetes_model).
    "mstz_t2d": agg_mask(hr_beta, (hr_beta["dataset"] == "mSTZ") & (hr_beta["diabetes_model"] == "T2D_mSTZ")),
    "dbdb_t2d": agg_mask(hr_beta, (hr_beta["dataset"] == "db/db") & (hr_beta["diabetes_model"] == "T2D_db/db")),
    "nod_8_16w_t1d": agg_mask(hr_beta, (hr_beta["dataset"] == "8-16wNOD") & (hr_beta["disease"] == "type 1 diabetes mellitus")),
    "chem_stress": agg_mask(hr_beta, (hr_beta["dataset"] == "chem") & (hr_beta["disease"] == "endocrine pancreas disorder")),
}

N["hrovatin"] = {
    "n_cells_total": int(hr_dl["n"].sum()),
    "n_beta_all_states": int(hr_beta["n"].sum()),
    "adult_healthy_beta_n": ah_n,
    "adult_healthy_beta_pos": ah_pos,
    "adult_healthy_beta_F": r(ah_f, 5),
    "adult_healthy_beta_pct": pct(ah_f, 1),
    "adult_healthy_beta_pct2": pct(ah_f, 2),
    "adult_healthy_beta_cp10k": r(ah_e, 3),
    "adult_healthy_by_type": hr_by_ct,
    "beta_by_state": hr_states,
}

# ---------------------------------------------------------------- Qiu 2017 (GSE87375 sorted mouse beta maturation)
qi = rd("qiu2017_genes.tsv")
qb = qi[(qi["gene"] == "Dlk1") & (qi["type"] == "b")].set_index("stage")
qa = qi[(qi["gene"] == "Dlk1") & (qi["type"] == "a")].set_index("stage")
stages = ["E17.5", "P0", "P3", "P9", "P15", "P18", "P60"]

N["qiu2017"] = {
    "beta_by_stage": {
        st: {
            "n": int(qb.at[st, "n"]),
            "n_pos": int(qb.at[st, "n_pos"]),
            "F": r(qb.at[st, "F"], 4),
            "pct": pct(qb.at[st, "F"], 1),
            "mean_cpm": r(qb.at[st, "E_cpm"], 1),
            "median_cpm": r(qb.at[st, "median_cpm"], 1),
        }
        for st in stages
    },
    "p60_alpha_n": int(qa.at["P60", "n"]),
    "p60_alpha_pct": pct(qa.at["P60", "F"], 1),
    "beta_e17_over_p60_cpm": r(qb.at["E17.5", "E_cpm"] / qb.at["P60", "E_cpm"], 0),
}

# ---------------------------------------------------------------- HPA v26
hpa_sc = rd("hpa_sc_dlk1.tsv")
islet_row = hpa_sc[hpa_sc["Cell type"] == "pancreatic islet cells"].iloc[0]
adrenal_med = hpa_sc[hpa_sc["Cell type"] == "adrenal medulla cells"].iloc[0]
adrenal_ctx = hpa_sc[hpa_sc["Cell type"] == "adrenal cortex cells"].iloc[0]
leydig = hpa_sc[hpa_sc["Cell type"] == "leydig cells"].iloc[0]
somato = hpa_sc[hpa_sc["Cell type"] == "somatotrophs"].iloc[0]
thyro = hpa_sc[hpa_sc["Cell type"] == "thyrotrophs"].iloc[0]
pitui = hpa_sc[hpa_sc["Cell type"] == "pituicytes/fscs"].iloc[0]
ovary = hpa_sc[hpa_sc["Cell type"] == "ovarian stromal cells"].iloc[0]
hpa_ihc = rd("hpa_ihc_dlk1.tsv")
ihc_endo = hpa_ihc[(hpa_ihc["Tissue"] == "Pancreas") & (hpa_ihc["Cell type"] == "pancreatic endocrine cells")].iloc[0]

N["hpa"] = {
    "n_cell_types": int(len(hpa_sc)),
    "islet_rank": int(islet_row["rank"]),
    "islet_ncpm": r(islet_row["nCPM"], 1),
    "adrenal_medulla_ncpm": r(adrenal_med["nCPM"], 1),
    "adrenal_cortex_ncpm": r(adrenal_ctx["nCPM"], 1),
    "leydig_ncpm": r(leydig["nCPM"], 1),
    "somatotrophs_ncpm": r(somato["nCPM"], 1),
    "thyrotrophs_ncpm": r(thyro["nCPM"], 1),
    "pituicytes_ncpm": r(pitui["nCPM"], 1),
    "ovarian_stromal_rank": int(ovary["rank"]),
    "ovarian_stromal_ncpm": r(ovary["nCPM"], 1),
    "pancreas_endocrine_ihc_level": str(ihc_endo["Level"]),
    "pancreas_endocrine_ihc_reliability": str(ihc_endo["Reliability"]),
}

# ---------------------------------------------------------------- ClinicalTrials.gov records (04b_registry.py)
reg = rd("registry_records.tsv").set_index("nct")
rt = rd("registry_terms.tsv")
GLYC = ["glucose", "insulin", "glycemic", "hba1c"]
CORE = ["glucose", "insulin", "hba1c", "diabetes", "islet"]
N["registry"] = {
    "adct701_enrollment": int(reg.at["NCT06041516", "enrollment"]),
    "torl4500_enrollment": int(reg.at["NCT06005740", "enrollment"]),
    "cba1205_enrollment": int(reg.at["NCT06636435", "enrollment"]),
    "adct701_glycemic_term_hits": int(rt[(rt["nct"] == "NCT06041516") & rt["term"].isin(GLYC)]["n_hits"].sum()),
    "torl_cba_core_term_hits": int(rt[rt["nct"].isin(["NCT06005740", "NCT06636435"]) & rt["term"].isin(CORE)]["n_hits"].sum()),
}

json.dump(N, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(N, indent=1, sort_keys=True))
