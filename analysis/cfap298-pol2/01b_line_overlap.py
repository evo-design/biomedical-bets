#!/usr/bin/env python3
"""Step 01b: how many Project Score cell lines are also screened in DepMap 26Q1.

Project Score names its 325 lines by cell line name; DepMap 26Q1 uses DepMap model IDs (ACH-...). Names are matched to
model IDs through the DepMap 24Q4 model table (CellLineName and StrippedCellLineName, compared in upper case with
everything but letters and digits removed). A Project Score line counts as shared if any model ID with its name is a
row of the DepMap 26Q1 gene-effect matrix. Lines whose names do not match (renamed or derived lines) count as not
shared, so the shared count is a lower bound.

Writes results/line_overlap.tsv (one row per Project Score line) and results/line_overlap.json (counts).
"""
import json
import re
import zipfile

import pandas as pd

from common import DL, RES

RES.mkdir(exist_ok=True)


def norm(s):
    return re.sub(r"[^A-Z0-9]", "", str(s).upper())


with zipfile.ZipFile(DL / "projectscore" / "essentiality_matrices.zip") as z:
    with z.open("EssentialityMatrices/01_corrected_logFCs.tsv") as f:
        ps_lines = f.readline().decode().rstrip("\n").split("\t")[1:]
dm_ids = set(pd.read_csv(DL / "depmap_26q1" / "CRISPRGeneEffect_26Q1.csv", usecols=[0]).iloc[:, 0])
model = pd.read_csv(DL / "depmap_24q4" / "Model.csv", usecols=["ModelID", "CellLineName", "StrippedCellLineName"])
name2ids = {}
for col in ("CellLineName", "StrippedCellLineName"):
    for name, mid in zip(model[col], model.ModelID):
        if pd.notna(name):
            name2ids.setdefault(norm(name), set()).add(mid)

rows = []
for line in ps_lines:
    ids = sorted(name2ids.get(norm(line), set()))
    hit = sorted(set(ids) & dm_ids)
    rows.append(dict(projectscore_line=line, depmap_model_ids=";".join(ids), in_depmap26q1=bool(hit),
                     depmap26q1_ids=";".join(hit)))
T = pd.DataFrame(rows).sort_values("projectscore_line")
T.to_csv(RES / "line_overlap.tsv", sep="\t", index=False)
out = {"projectscore_lines": int(len(T)),
       "projectscore_lines_named_in_depmap": int((T.depmap_model_ids != "").sum()),
       "projectscore_lines_in_depmap26q1": int(T.in_depmap26q1.sum()),
       "depmap26q1_lines": int(len(dm_ids))}
if out["projectscore_lines"] == 0 or out["depmap26q1_lines"] == 0:
    raise RuntimeError(f"empty input: {out}")
json.dump(out, open(RES / "line_overlap.json", "w"), indent=1, sort_keys=True)
print("Project Score lines shared with DepMap 26Q1:", out)
