#!/usr/bin/env python3
"""Is the ARV-825 association specific to 3p, or a general effect of aneuploidy?

Uses the per-line PRISM table from 07_prism.py (DATA/degraders-on-3p/intermediate/prism_arv825_lines.tsv) and the
median relative copy number of every arm from 01_extract.py (DATA/degraders-on-3p/extract/depmap_arm_cn.tsv).
Lineage fixed effects and the pan-BET inhibitor score throughout, as in 07b_prism_robust.py.
  1. aneuploidy score: number of the other 37 autosomal arms (all but 3p and 3q) with relative copy number below 0.8
     or above 1.15; ARV-825 ~ 3p loss + aneuploidy score + BETi score + lineage
  2. arm scan: for each of the 39 autosomal arms used by Taylor et al. 2018, loss (< 0.8) versus neutral (0.9-1.15),
     ARV-825 ~ arm loss + BETi score + lineage, ranked by t statistic (positive = loss lines more viable); repeated with
     the aneuploidy score (counted over the arms of the other chromosomes), with continuous log2 arm copy number, and
     for OTX015 (warhead control)
  3. 3p and 17p loss in one model (17p is the other arm at the top of the scan), also with the aneuploidy score
     counted without chromosomes 3 and 17
Outputs: results/prism_arm_scan.tsv, results/numbers_prism_arms.json
"""
import json, os, sys
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO, DATA, PUBLIC, ATLAS  # noqa: E402,F401

HERE = os.path.dirname(os.path.abspath(__file__))
RES = f"{HERE}/results"
INT = DATA / "degraders-on-3p" / "intermediate"
X = DATA / "degraders-on-3p" / "extract"
ARMS = ["1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q", "5p", "5q", "6p", "6q", "7p", "7q", "8p", "8q", "9p", "9q", "10p",
        "10q", "11p", "11q", "12p", "12q", "13q", "14q", "15q", "16p", "16q", "17p", "17q", "18p", "18q", "19p", "19q",
        "20p", "20q", "21q", "22q"]
LOSS, NEUT = 0.8, (0.9, 1.15)

a = pd.read_csv(f"{INT}/prism_arv825_lines.tsv", sep="\t", index_col=0).rename(columns={"ARV-825": "ARV", "OTX015": "OTX"})
arm = pd.read_csv(f"{X}/depmap_arm_cn.tsv", sep="\t", index_col=0)[ARMS]
d = a.join(arm.add_prefix("cn_"), how="left")


def aneu_score(skip_chroms):
    """Number of autosomal arms, other than those of the chromosomes in skip_chroms, with relative CN < 0.8 or > 1.15."""
    other = arm[[x for x in ARMS if x[:-1] not in skip_chroms]]
    s = ((other < LOSS) | (other > NEUT[1])).sum(axis=1).reindex(d.index).astype(float)
    s[arm.reindex(d.index).isna().all(axis=1)] = np.nan
    return s


d["aneu"] = aneu_score({"3"})
d["aneu_no3_17"] = aneu_score({"3", "17"})


def loss_of(c):
    return np.where(c < LOSS, 1.0, np.where((c >= NEUT[0]) & (c <= NEUT[1]), 0.0, np.nan))


d["loss3p"] = loss_of(d["cn_3p"])
d["loss17p"] = loss_of(d["cn_17p"])


def fit(df, y, terms, term):
    cols = [y, "lineage"] + terms
    x = df[cols].dropna().reset_index(drop=True)
    x.index = x.index.astype(object)
    x["lineage"] = x.lineage.astype(object)
    f = smf.ols(f"{y} ~ " + " + ".join(terms) + " + C(lineage)", data=x).fit()
    ci = f.conf_int().loc[term]
    return {"beta": round(float(f.params[term]), 3), "ci": [round(float(ci[0]), 3), round(float(ci[1]), 3)],
            "t": round(float(f.tvalues[term]), 2), "p": float(f"{f.pvalues[term]:.2e}"), "n": int(len(x))}


out = {"aneuploidy_score_definition": "number of the other 37 autosomal arms with relative CN < 0.8 or > 1.15"}
out["loss3p_BETi_aneu"] = fit(d, "ARV", ["loss3p", "BETi_score", "aneu"], "loss3p")
out["loss3p_BETi_aneu_fold_more_viable"] = round(float(2 ** out["loss3p_BETi_aneu"]["beta"]), 2)
out["aneu_BETi"] = fit(d, "ARV", ["aneu", "BETi_score"], "aneu")
out["loss3p_loss17p_BETi_3p"] = fit(d, "ARV", ["loss3p", "loss17p", "BETi_score"], "loss3p")
out["loss3p_loss17p_BETi_17p"] = fit(d, "ARV", ["loss3p", "loss17p", "BETi_score"], "loss17p")
out["loss3p_loss17p_BETi_aneu_3p"] = fit(d, "ARV", ["loss3p", "loss17p", "BETi_score", "aneu_no3_17"], "loss3p")

rows = []
for x in ARMS:
    d["L"] = loss_of(d[f"cn_{x}"])
    d["l2"] = np.log2(d[f"cn_{x}"].clip(lower=0.05))
    r1 = fit(d, "ARV", ["L", "BETi_score"], "L")
    # aneuploidy score without the scanned arm's chromosome, so that the arm is not inside its own covariate
    d["aneu_x"] = aneu_score({x[:-1]})
    r2 = fit(d, "ARV", ["L", "BETi_score", "aneu_x"], "L")
    r3 = fit(d, "ARV", ["l2", "BETi_score"], "l2")
    r4 = fit(d, "OTX", ["L"], "L")
    rows.append({"arm": x, "n": r1["n"], "beta_loss": r1["beta"], "t_loss": r1["t"], "p_loss": r1["p"],
                 "t_loss_aneu": r2["t"], "t_log2cn": r3["t"], "t_otx015_loss": r4["t"]})
scan = pd.DataFrame(rows).sort_values(["t_loss", "arm"], ascending=[False, True]).reset_index(drop=True)
scan.to_csv(f"{RES}/prism_arm_scan.tsv", sep="\t", index=False)
out["n_arms"] = len(ARMS)


def rank_of(col, ascending):
    s = scan.sort_values([col, "arm"], ascending=[ascending, True]).reset_index(drop=True)
    return int(s.index[s.arm == "3p"][0] + 1), [[r.arm, float(getattr(r, col))] for r in s.head(3).itertuples()]


for col, asc in [("t_loss", False), ("t_loss_aneu", False), ("t_log2cn", True), ("t_otx015_loss", False)]:
    rk, top = rank_of(col, asc)
    out[f"rank_3p_{col}"] = rk
    out[f"top3_{col}"] = top
json.dump(out, open(f"{RES}/numbers_prism_arms.json", "w"), indent=1)
print(json.dumps(out, indent=1))
print(scan.head(8).to_string(index=False))
