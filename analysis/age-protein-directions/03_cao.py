#!/usr/bin/env python3
"""Step 3: the same aligned / opposed tally in the public tables of Cao et al. 2025 (Genome Medicine).

Cao et al. tested plasma proteins for causal effects on five aging phenotypes by Mendelian randomization (their
Additional file 1, ST4) and reported each protein's observational association with chronological age in the UK
Biobank (ST9). This is a third source of genetic direction (aging phenotypes instead of diseases) and of age direction
(UK Biobank Olink instead of Lehallier SomaScan); the genetic instruments are the same UKB-PPP cis pQTLs.

A causal pair marks higher protein as harmful when it raises KDM biological-age acceleration, PhenoAge acceleration,
or the frailty index, or when it lowers leukocyte telomere length or healthspan. A protein is aligned when its
age direction (ST9, Bonferroni P < 0.05) matches the harmful direction, opposed when it is the reverse, and mixed when
its causal pairs disagree. Proteins without a significant age association are not classified.

Writes results/cao_proteins.tsv and results/cao_tally.json.
"""
import json
import sys
from pathlib import Path

import pandas as pd
from scipy.stats import binomtest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
X = DATA / "age-protein-directions" / "dl" / "cao2025" / "13073_2025_1558_MOESM1_ESM.xlsx"
xl = pd.ExcelFile(X)


def load(sheet):
    d = xl.parse(sheet, header=None)
    d.columns = d.iloc[1].tolist()
    return d.iloc[2:].copy()


st4, st9 = load("ST4"), load("ST9")
for c in ["β", "P value", "Bonferroni P value", "FDR P value"]:
    st4[c] = pd.to_numeric(st4[c], errors="coerce")
st9["β"] = pd.to_numeric(st9["β"], errors="coerce")
st9["Bonferroni P value"] = pd.to_numeric(st9["Bonferroni P value"], errors="coerce")
HARM_POS = {"KDM-BA acceleration", "PhenoAge acceleration", "Frailty index"}
HARM_NEG = {"Leukocyte telomere length", "Healthspan"}
unknown = set(st4["Aging phenotypes"].dropna().unique()) - HARM_POS - HARM_NEG
if unknown:
    raise SystemExit(f"unmapped aging phenotypes: {unknown}")
age = st9[(st9["Aging phenotypes"] == "Chronological age") & (st9["Bonferroni P value"] < 0.05)].set_index("Proteins")["β"]
OUT = {"st4_pairs": int(st4["Aging phenotypes"].notna().sum()), "st9_age_rows": int(len(age))}
rows = []
for label, col in [("bonferroni", "Bonferroni P value"), ("fdr", "FDR P value")]:
    sig = st4[st4[col] < 0.05].copy()
    sig["harm_dir"] = [(1 if b > 0 else -1) if ph in HARM_POS else (1 if b < 0 else -1)
                       for ph, b in zip(sig["Aging phenotypes"], sig["β"])]
    res = {}
    for prot, g in sig.groupby("Proteins"):
        if prot not in age.index:
            res[prot] = "no_age_association"
            continue
        adir = 1 if age[prot] > 0 else -1
        calls = {"aligned" if hd == adir else "opposed" for hd in g.harm_dir}
        res[prot] = calls.pop() if len(calls) == 1 else "mixed"
    s = pd.Series(res).sort_index()
    a, o, m = int((s == "aligned").sum()), int((s == "opposed").sum()), int((s == "mixed").sum())
    bt = binomtest(a, a + o, 0.5)
    ci = bt.proportion_ci(method="exact")
    OUT[label] = {"causal_pairs": int(len(sig)), "proteins": int(sig.Proteins.nunique()), "aligned": a, "opposed": o, "mixed": m,
                  "no_age_association": int((s == "no_age_association").sum()), "fraction_aligned": a / (a + o),
                  "ci_low": ci.low, "ci_high": ci.high, "p": bt.pvalue}
    print(label, OUT[label])
    rows += [{"set": label, "protein": k, "class": v} for k, v in s.items()]
pd.DataFrame(rows).to_csv(RES / "cao_proteins.tsv", sep="\t", index=False)
json.dump(OUT, open(RES / "cao_tally.json", "w"), indent=1, sort_keys=True)
