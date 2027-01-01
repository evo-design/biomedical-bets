#!/usr/bin/env python3
"""rs2229540 (AKR1A1 p.Asn52Ser) across the plasma metabolome, and the primary metabolite tests.

Inputs (DATA/akr1a1-polyols/dl/): sumstats_studies.tsv and sumstats_pos/<GCST>.tsv written by 00_fetch_sumstats.py
(GWAS Catalog harmonised summary statistics at chr1:45,566,639).

Every effect is aligned to the G allele (Ser52). z = beta / se; p is the value in the file.
- CLSA: all 1,091 non-ratio metabolites, ranked by |z|; Bonferroni threshold 0.05 / 1,091.
- Named panel of polyols, sugars, and sugar acids.
- Gulonate test (fixed before computing): support if the Ser allele lowers gulonate with p < 1e-3; contrary if it raises
  it with p < 1e-3; otherwise inconclusive. The detectable effect is the |beta| with 80% power at p < 1e-3.
- Glycaemia check: glucose and fructose.
- GCKD plasma and urine replication.
Writes results/clsa_rs2229540_metabolome.tsv, results/gckd_rs2229540.tsv, results/numbers_metabolome.json.
"""
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
RES.mkdir(exist_ok=True)
DL = DATA / "akr1a1-polyols" / "dl"
POS = 45566639
PANEL = {   # display name: CLSA trait
    "ribitol": "Ribitol levels", "erythritol": "Erythritol levels", "mannitol/sorbitol": "Mannitol/sorbitol levels",
    "arabitol/xylitol": "Arabitol/xylitol levels", "glycerol": "Glycerol levels",
    "1,5-anhydroglucitol": "1,5-anhydroglucitol (1,5-ag) levels",
    "glucose": "Glucose levels", "fructose": "Fructose levels", "mannose": "Mannose levels", "xylose": "Xylose levels",
    "glucuronate": "Glucuronate levels", "gulonate": "Gulonate levels", "threonate": "Threonate levels",
    "erythronate": "Erythronate levels", "arabonate/xylonate": "Arabonate/xylonate levels",
    "gluconate": "Gluconate levels", "galactonate": "Galactonate levels", "mannonate": "Mannonate levels",
}
POLYOLS = ["ribitol", "erythritol", "mannitol/sorbitol", "arabitol/xylitol", "glycerol", "1,5-anhydroglucitol"]
SUGARS = ["glucose", "fructose", "mannose", "xylose"]
ACIDS = ["glucuronate", "gulonate", "threonate", "erythronate", "arabonate/xylonate", "gluconate", "galactonate",
         "mannonate"]


def n_from(sample):
    return int(re.match(r"([\d,]+)", sample).group(1).replace(",", ""))


def read_pos(acc):
    d = pd.read_csv(DL / "sumstats_pos" / f"{acc}.tsv", sep="\t", dtype=str)
    d = d.drop_duplicates()
    d = d[pd.to_numeric(d.base_pair_location) == POS]
    ga = d[(d.effect_allele == "G") & (d.other_allele == "A")]
    ag = d[(d.effect_allele == "A") & (d.other_allele == "G")]
    if len(ga) + len(ag) != 1:
        return None
    r = (ga if len(ga) else ag).iloc[0]
    sign = 1.0 if len(ga) else -1.0
    beta, se = sign * float(r.beta), float(r.standard_error)
    eaf = float(r.effect_allele_frequency) if r.effect_allele_frequency not in ("NA", "") else np.nan
    return dict(beta=beta, se=se, z=beta / se, p=float(r.p_value), eaf_G=eaf if sign > 0 else 1 - eaf)


def main():
    st = pd.read_csv(DL / "sumstats_studies.tsv", sep="\t", dtype=str)
    rows = []
    for _, s in st.iterrows():
        r = read_pos(s.acc)
        if r is None:
            print(f"WARNING: no single G/A row at rs2229540 in {s.acc} ({s.trait})")
            continue
        rows.append(dict(acc=s.acc, cohort=s.cohort, trait=s.trait, n=n_from(s["sample"]), **r))
    d = pd.DataFrame(rows)
    clsa = d[d.cohort == "CLSA"].copy()
    clsa["metabolite"] = clsa.trait.str.replace(r" levels$", "", regex=True)
    clsa = clsa.sort_values(["p", "acc"]).reset_index(drop=True)
    clsa["rank"] = np.arange(1, len(clsa) + 1)
    clsa["panel"] = ""
    for name, trait in PANEL.items():
        if (clsa.trait == trait).sum() != 1:
            raise RuntimeError(f"panel trait {trait} not found once")
        clsa.loc[clsa.trait == trait, "panel"] = name
    clsa[["rank", "metabolite", "acc", "n", "beta", "se", "z", "p", "eaf_G", "panel"]].to_csv(
        RES / "clsa_rs2229540_metabolome.tsv", sep="\t", index=False, float_format="%.6g")

    n_tested = len(clsa)
    bonf = 0.05 / n_tested
    sig = clsa[clsa.p < bonf]
    out = {"clsa_n_metabolites_requested": int((st.cohort == "CLSA").sum()), "clsa_n_tested": int(n_tested),
           "bonferroni_p": bonf, "n_bonferroni": int(len(sig)),
           "bonferroni_hits": sig[["metabolite", "z", "p", "rank"]].round({"z": 2}).to_dict("records"),
           "next_after_bonferroni": {"metabolite": clsa.metabolite.iloc[len(sig)], "p": float(clsa.p.iloc[len(sig)]),
                                     "z": round(float(clsa.z.iloc[len(sig)]), 2)},
           "n_p_lt_1e-3": int((clsa.p < 1e-3).sum()), "n_p_lt_0.05": int((clsa.p < 0.05).sum()),
           "frac_p_lt_0.05": round(float((clsa.p < 0.05).mean()), 4)}
    pan = {}
    for name in PANEL:
        r = clsa[clsa.panel == name].iloc[0]
        pan[name] = {"beta": round(float(r.beta), 4), "se": round(float(r.se), 4), "z": round(float(r.z), 2),
                     "p": float(r.p), "p_2sig": float(f"{r.p:.2g}"), "rank": int(r["rank"]), "n": int(r.n)}
    out["panel"] = pan
    out["ribitol_over_erythritol_z"] = round(pan["ribitol"]["z"] / pan["erythritol"]["z"], 2)
    out["ribitol_over_erythritol_beta"] = round(pan["ribitol"]["beta"] / pan["erythritol"]["beta"], 2)
    out["erythritol_n"] = pan["erythritol"]["n"]
    out["ribitol_n"] = pan["ribitol"]["n"]
    out["clsa_n_min"], out["clsa_n_max"] = int(clsa.n.min()), int(clsa.n.max())
    out["eaf_G_clsa_erythritol"] = round(float(clsa.loc[clsa.panel == "erythritol", "eaf_G"].iloc[0]), 3)

    # gulonate test (fixed rule)
    g = pan["gulonate"]
    if g["beta"] < 0 and g["p"] < 1e-3:
        verdict = "support"
    elif g["beta"] > 0 and g["p"] < 1e-3:
        verdict = "contrary"
    else:
        verdict = "inconclusive"
    det = (norm.isf(1e-3 / 2) + norm.ppf(0.8)) * g["se"]
    out["gulonate_test"] = {"verdict": verdict, "beta": g["beta"], "se": g["se"], "p": g["p"],
                            "detectable_beta_80pct": round(float(det), 3),
                            "detectable_frac_of_erythritol": round(float(det / abs(pan["erythritol"]["beta"])), 2)}
    # glycaemia
    out["glycaemia"] = {k: pan[k] for k in ("glucose", "fructose", "mannose", "1,5-anhydroglucitol")}
    out["glycaemia_min_p"] = min(pan[k]["p"] for k in ("glucose", "fructose"))
    out["glycaemia_pass"] = bool(out["glycaemia_min_p"] > 1e-5)

    # GCKD
    gk = d[d.cohort == "GCKD"].copy()
    gk["fluid"] = np.where(gk.trait.str.startswith("Plasma"), "plasma", "urine")
    gk["metabolite"] = gk.trait.str.replace(r"^(Plasma|Urine) ", "", regex=True).str.replace(
        r" levels in chronic kidney disease$", "", regex=True).str.replace("*", "", regex=False)
    gk = gk.sort_values(["fluid", "metabolite"]).reset_index(drop=True)
    gk[["fluid", "metabolite", "acc", "n", "beta", "se", "z", "p", "eaf_G"]].to_csv(
        RES / "gckd_rs2229540.tsv", sep="\t", index=False, float_format="%.6g")
    out["gckd"] = {f"{r.fluid}_{r.metabolite.split(' ')[0]}": {"beta": round(float(r.beta), 3), "z": round(float(r.z), 2),
                                                               "p": float(r.p), "p_2sig": float(f"{r.p:.2g}"),
                                                               "n": int(r.n)}
                   for r in gk.itertuples()}
    json.dump(out, open(RES / "numbers_metabolome.json", "w"), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
