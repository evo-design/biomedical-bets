#!/usr/bin/env python3
"""Rebuild the exploratory screen of HEp-2 staining variables against laboratory measurements in which the
cytoplasmic staining and globulin association was first seen.

Every staining variable of the newer HEp-2 test with at least 10 positive participants in each period is contrasted
with each of 22 laboratory measurements and outcomes, separately in 1999-2004 and 2011-2012, with the survey-weighted
adjusted regression used for every model on the page (svy.svyreg: age as a cubic, sex, race and ethnicity, survey
cycle). Binary outcomes are fitted as linear probability models. For each contrast the intersection P is the larger of
the two period P values (set to 1 when the two estimates have opposite signs), and the Bonferroni P multiplies it by
the number of contrasts.

Reads the CDC files fetched by fetch_data.sh and results/models.tsv (written by 01_models.py, to check that the
screen's cytoplasm x globulin rows equal the main models). Writes results/screen.tsv (one row per contrast and
period) and results/screen.json.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
sys.path.insert(0, str(HERE))
from paths import DATA  # noqa: E402
from svy import svyreg  # noqa: E402

DL = DATA / "cytoplasmic-ana-globulin"
OUT = HERE / "results"
MIN_POS = 10  # a staining variable enters the screen if it has at least this many positives in each period

# pattern indicators of the newer test (1 = pattern reported)
PATTERNS = {"nucleolar": "SSNUCPOS", "nuclear homogeneous": "SSNUHOMP", "dense fine speckled": "SSNDFSPS",
            "fine speckled": "SSNFSPOS", "coarse speckled": "SSNUCSPP", "centromere": "SSNUCENP",
            "nuclear dots": "SSNUDOTP", "nuclear envelope": "SSNUENVP", "cytoplasmic homogeneous": "SSCYHOMP",
            "cytoplasmic speckled": "SSCYSPS", "mitochondrial": "SSCYMIP", "Golgi": "SSCYGOP", "GW bodies": "SSCYGWP",
            "cytoplasmic filaments": "SSCYFLPS", "rods and rings": "SSCYRRPS", "centrosome": "SSMTCNPS",
            "spindle fibers": "SSMISFPS", "mitotic chromosomes": "SSMICHP"}
CONTINUOUS = ["globulin", "albumin", "total protein", "white cells", "lymphocytes", "neutrophils", "platelets",
              "hemoglobin", "log urine albumin/creatinine", "log GGT", "log ALT", "log AST", "log ALP"]
BINARY = ["globulin >= 4 g/dL", "white cells < 4", "lymphocytes < 1", "platelets < 150",
          "urine albumin/creatinine >= 30 mg/g", "GGT high (> 60 U/L men, > 40 U/L women)", "ALP > 120 U/L",
          "albumin < 3.5 g/dL", "death within 60 months of the exam"]
CYCLES = {1999: ["DEMO", "LAB18", "LAB25", "LAB16"], 2001: ["DEMO_B", "L40_B", "L25_B", "L16_B"],
          2003: ["DEMO_C", "L40_C", "L25_C", "L16_C"], 2011: ["DEMO_G", "BIOPRO_G", "CBC_G", "ALB_CR_G"]}


def rd(name):
    a = pd.read_sas(DL / f"{name}.xpt", format="xport")
    a["SEQN"] = a["SEQN"].astype(int)
    a = a.set_index("SEQN")
    assert a.index.is_unique, name
    num = a.select_dtypes("number").columns
    a[num] = a[num].mask(a[num].abs() < 1e-20, 0.0)  # SAS transport stores 0 as ~5.4e-79
    return a


def mortality(year):
    z = pd.read_fwf(DL / f"NHANES_{year}_{year + 1}_MORT_2019_PUBLIC.dat", colspecs=[(0, 5), (14, 15), (15, 16), (45, 48)],
                    names=["SEQN", "eligible", "death", "follow"], na_values=["."])
    z["SEQN"] = z.SEQN.astype(int)
    return z.set_index("SEQN")


parts = []
for year, files in CYCLES.items():
    q = rd(files[0])[["RIDAGEYR", "RIAGENDR", "RIDRETH1", "SDMVSTRA", "SDMVPSU", "SDDSRVYR"]]
    chem = rd(files[1])
    if "LBXSAPSI" not in chem:
        chem["LBXSAPSI"] = chem["LBDSAPSI"]
    q = q.join(chem[["LBXSGB", "LBXSAL", "LBXSTP", "LBXSGTSI", "LBXSATSI", "LBXSASSI", "LBXSAPSI"]], how="left")
    q = q.join(rd(files[2])[["LBXWBCSI", "LBDLYMNO", "LBDNENO", "LBXPLTSI", "LBXHGB"]], how="left")
    q = q.join(rd(files[3])[["URXUMA", "URXUCR"]], how="left")
    z = mortality(year)
    assert set(z.index) == set(q.index), year
    parts.append(q.join(z))
person = pd.concat(parts)
dfs = pd.concat([rd("SSDFS_A"), rd("SSDFS_G")])[["SSDFSR"]]


def build(ana, wcol):
    """Same analytic sample as 01_models.py: a positive subsample weight and a newer-test reading."""
    b = ana.join(person, how="left").join(dfs, how="left")
    b = b[b[wcol].notna() & (b[wcol] > 0) & b["SSMSI"].notna()].copy()
    b["wt"] = b[wcol]
    v = pd.DataFrame(index=b.index)
    v["any staining"] = (b.SSMSI > 0).astype(float)
    v["staining intensity 2+ or more"] = (b.SSMSI >= 2).astype(float)
    v["end-point titer reported"] = (b.SSTSUM != b"").astype(float)
    v["nuclear staining"] = (b.SSNUC > 0).astype(float)
    v["cytoplasmic staining"] = (b.SSCYT > 0).astype(float)
    v["cytoplasmic staining without nuclear"] = ((b.SSCYT > 0) & (b.SSNUC == 0)).astype(float)
    v["anti-DFS70 confirmed"] = (b.SSDFSR == 1).astype(float)
    for k, c in PATTERNS.items():
        v[k] = b[c].astype(float)
    uacr = b.URXUMA * 100 / b.URXUCR
    y = pd.DataFrame(index=b.index)
    y["globulin"], y["albumin"], y["total protein"] = b.LBXSGB, b.LBXSAL, b.LBXSTP
    y["white cells"], y["lymphocytes"], y["neutrophils"] = b.LBXWBCSI, b.LBDLYMNO, b.LBDNENO
    y["platelets"], y["hemoglobin"] = b.LBXPLTSI, b.LBXHGB
    y["log urine albumin/creatinine"] = np.log1p(uacr)
    y["log GGT"], y["log ALT"] = np.log1p(b.LBXSGTSI), np.log1p(b.LBXSATSI)
    y["log AST"], y["log ALP"] = np.log1p(b.LBXSASSI), np.log1p(b.LBXSAPSI)
    y["globulin >= 4 g/dL"] = (b.LBXSGB >= 4).astype(float).where(b.LBXSGB.notna())
    y["white cells < 4"] = (b.LBXWBCSI < 4).astype(float).where(b.LBXWBCSI.notna())
    y["lymphocytes < 1"] = (b.LBDLYMNO < 1).astype(float).where(b.LBDLYMNO.notna())
    y["platelets < 150"] = (b.LBXPLTSI < 150).astype(float).where(b.LBXPLTSI.notna())
    y["urine albumin/creatinine >= 30 mg/g"] = (uacr >= 30).astype(float).where(uacr.notna())
    ggt_limit = np.where(b.RIAGENDR == 1, 60, 40)
    y["GGT high (> 60 U/L men, > 40 U/L women)"] = (b.LBXSGTSI > ggt_limit).astype(float).where(b.LBXSGTSI.notna())
    y["ALP > 120 U/L"] = (b.LBXSAPSI > 120).astype(float).where(b.LBXSAPSI.notna())
    y["albumin < 3.5 g/dL"] = (b.LBXSAL < 3.5).astype(float).where(b.LBXSAL.notna())
    y["death within 60 months of the exam"] = (((b.death == 1) & (b.follow <= 60)).astype(float)
                                              .where((b.eligible == 1) & b.follow.notna()))
    assert list(y.columns) == CONTINUOUS + BINARY
    return pd.concat([b[["RIDAGEYR", "RIAGENDR", "RIDRETH1", "SDMVSTRA", "SDMVPSU", "SDDSRVYR", "wt"]], v, y],
                     axis=1), list(v.columns)


waves = {"1999-2004": build(rd("SSANA2_A"), "WTANA6YR"), "2011-2012": build(rd("SSANA2_G"), "WTANA2YR")}
candidates = waves["1999-2004"][1]
n_pos = pd.DataFrame({w: b[candidates].sum() for w, (b, _) in waves.items()})
series = [k for k in candidates if n_pos.loc[k].min() >= MIN_POS]
outcomes = CONTINUOUS + BINARY

rows = []
for wave, (b, _) in waves.items():
    allm = pd.Series(True, index=b.index)
    for s in series:
        for y in outcomes:
            rows.append(dict(wave=wave, staining=s, outcome=y, **svyreg(b, allm, s, y)))
S = pd.DataFrame(rows)
g = S.groupby(["staining", "outcome"])
S["p_both"] = g.p.transform("max")
S.loc[g.beta.transform(lambda x: x.min() * x.max()) < 0, "p_both"] = 1.0
n_screen = len(series) * len(outcomes)
S["p_bonferroni"] = np.minimum(1.0, S.p_both * n_screen)
S = S.sort_values(["p_both", "staining", "outcome", "wave"]).reset_index(drop=True)
S.to_csv(OUT / "screen.tsv", sep="\t", index=False, float_format="%.10g")

# the screen's cytoplasmic-staining x globulin rows must equal the page's main models
main = pd.read_csv(OUT / "models.tsv", sep="\t")
main = main[(main.model == "newer cytoplasmic call vs not") & (main.outcome == "globulin")].set_index("wave")
hit = S[(S.staining == "cytoplasmic staining") & (S.outcome == "globulin")].set_index("wave")
for w in waves:
    assert np.isclose(hit.loc[w, "beta"], main.loc[w, "beta"], rtol=1e-9), w
    assert np.isclose(hit.loc[w, "p"], main.loc[w, "p"], rtol=1e-9), w
pairs = S.drop_duplicates(["staining", "outcome"]).reset_index(drop=True)
rank = int(pairs.index[(pairs.staining == "cytoplasmic staining") & (pairs.outcome == "globulin")][0]) + 1
out = dict(n_series=len(series), n_outcomes=len(outcomes), n_screen=n_screen, min_positives=MIN_POS,
           series=series, outcomes=outcomes, n_positive={k: n_pos.loc[k].astype(int).to_dict() for k in candidates},
           cyt_globulin_p_both=float(hit.p_both.iloc[0]), cyt_globulin_p_bonferroni=float(hit.p_bonferroni.iloc[0]),
           cyt_globulin_rank=rank, n_pairs_bonferroni_below_005=int((pairs.p_bonferroni < 0.05).sum()))
json.dump(out, open(OUT / "screen.json", "w"), indent=1)
pd.set_option("display.width", 220)
print(pairs[["staining", "outcome", "p_both", "p_bonferroni"]].head(10).to_string())
print(json.dumps({k: v for k, v in out.items() if k not in ("n_positive",)}, indent=1))
