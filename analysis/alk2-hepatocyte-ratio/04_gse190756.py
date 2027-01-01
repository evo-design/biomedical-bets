"""Liver RNA of 24 rodent, mole, and shrew species (94 libraries) from one study (GEO GSE190756; salmon gene values
as deposited). After the exclusions below, 22 species and 84 libraries remain.

Per liver sample: log2((ACVR1 + 0.5) / (BMPR1A + 0.5)) and ALK2 share = ACVR1 / (ACVR1 + BMPR1A); per species the
median over samples. Species come from the GEO sample sheet; gene symbols are matched case-insensitively. Control:
log2 PRKAB1 / PRKAB2. Species where a gene is not annotated are listed and left out, and libraries with no ACVR1 and
no BMPR1A signal at all (two gray squirrel libraries) are left out of the species medians.
Writes results/gse190756_samples.tsv and results/gse190756_species.tsv.
"""
import math
import os

import numpy as np
import pandas as pd

from common import D, RES

GD = D / "gse190756"
org, title, cur = {}, {}, None
for line in open(GD / "gsm_brief.txt"):
    if line.startswith("^SAMPLE"):
        cur = line.split("=")[1].strip()
    elif line.startswith("!Sample_organism_ch1"):
        org[cur] = line.split("=")[1].strip()
    elif line.startswith("!Sample_title"):
        title[cur] = line.split("=")[1].strip()
files = sorted(f for f in os.listdir(GD) if f.startswith("GSM") and "Liver" in f and f.endswith(".txt.gz"))
if not files:
    raise SystemExit("no liver files")
rows = []
for f in files:
    gsm = f.split("_")[0]
    d = pd.read_csv(GD / f, sep="\t", header=None, names=["g", "v"], compression="gzip")
    d["G"] = d["g"].astype(str).str.upper()
    r = dict(gsm=gsm, title=title.get(gsm), species=org[gsm])
    for g in ("ACVR1", "BMPR1A", "PRKAB1", "PRKAB2"):
        sub = d[d["G"] == g]
        r[g] = float(sub["v"].sum()) if len(sub) else float("nan")
    rows.append(r)
R = pd.DataFrame(rows).sort_values(["species", "gsm"])


def lr(a, b):
    return math.log2((a + 0.5) / (b + 0.5)) if not (math.isnan(a) or math.isnan(b)) else float("nan")


R["log2_alk2_alk3"] = [lr(a, b) for a, b in zip(R["ACVR1"], R["BMPR1A"])]
R["alk2_share"] = R["ACVR1"] / (R["ACVR1"] + R["BMPR1A"])
R["log2_prkab1_prkab2"] = [lr(a, b) for a, b in zip(R["PRKAB1"], R["PRKAB2"])]
R.to_csv(RES / "gse190756_samples.tsv", sep="\t", index=False, float_format="%.6g")
missing = sorted(R[R["log2_alk2_alk3"].isna()]["species"].unique())
print("species without ACVR1 or BMPR1A annotation:", missing)
empty = R[(R["ACVR1"] + R["BMPR1A"]) == 0]
for _, r in empty.iterrows():
    print(f"WARNING: {r.gsm} ({r.species}) has no ACVR1 or BMPR1A signal; left out of the species medians")
S = (R.dropna(subset=["log2_alk2_alk3"]).loc[lambda x: (x["ACVR1"] + x["BMPR1A"]) > 0].groupby("species")
     .agg(n=("gsm", "size"), median_log2=("log2_alk2_alk3", "median"), median_share=("alk2_share", "median"),
          n_pos=("log2_alk2_alk3", lambda x: int((x > 0).sum())),
          median_log2_prkab=("log2_prkab1_prkab2", "median")).reset_index())
S = S.sort_values("median_log2")
S.to_csv(RES / "gse190756_species.tsv", sep="\t", index=False, float_format="%.6g")
print(S.round(2).to_string(index=False))
