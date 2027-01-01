"""HMGCR and sterol genes under the TMSB10 label in the published differential-expression tables of four CRISPRi
Perturb-seq datasets: H1 embryonic stem cells (Virtual Cell Challenge 2025) and the K562, RPE1 and HepG2
essential-gene screens. Values are the tables' own log2 fold changes against non-targeting cells.

Outputs (results/):
  pie_hmgcr_all.tsv      HMGCR log2 fold change for every target in each dataset, with its rank (1 = most negative)
  pie_focus.tsv          panel genes under TMSB10, HMGCR and same-site labels, with the percentile of each value
                         among all targets of that dataset (fraction of targets at or below it)
  pie_sterol_median.tsv  median log2 fold change over 15 sterol-synthesis genes, per target
  reagent_labels.tsv     guide-pair identifiers of the TMSB10, HMGCR and AAR2 perturbations (K562, RPE1, HepG2, Jurkat)
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

A = Path(__file__).resolve().parent
RES = A / "results"
RES.mkdir(exist_ok=True)
PIE = DATA / "tmsb10-guide-hmgcr" / "dl" / "pie"
FILES = {"H1": ["competition_train", "competition_val"], "K562 essential": ["K562"], "RPE1": ["RPE1"],
         "HepG2": ["hepg2"]}
STEROL = ["HMGCS1", "INSIG1", "SQLE", "FDPS", "LSS", "MVD", "DHCR7", "FDFT1", "IDI1", "MSMO1", "CYP51A1", "STARD4",
          "SC5D", "NSDHL", "MVK"]
PANEL = ["HMGCR", "TMSB10", "TMSB4X", "LDLR", "CSDE1", "TLK1", "TRABD2A"] + STEROL
FOCUS = ["TMSB10", "HMGCR", "AAR2", "TLK1", "TMSB4X", "SREBF2"]

hm, foc, ster = [], [], []
for ds, fl in FILES.items():
    t = pd.concat([pq.read_table(PIE / f"{f}.parquet", filters=[("feature", "in", PANEL)]).to_pandas() for f in fl],
                  ignore_index=True)
    t = t[t.target != "non-targeting"].drop_duplicates(["target", "feature"]).reset_index(drop=True)
    n = t.target.nunique()
    print(ds, "targets", n, "rows", len(t), flush=True)
    h = t[t.feature == "HMGCR"][["target", "log2_fold_change", "p_adj", "target_ncells"]].copy()
    h["rank_most_negative"] = h.log2_fold_change.rank(method="min").astype(int)
    h["n_targets"] = len(h)
    h.insert(0, "dataset", ds)
    hm.append(h)
    s = t[t.feature.isin(STEROL)].groupby("target").log2_fold_change.median().rename("sterol_median").reset_index()
    s.insert(0, "dataset", ds)
    ster.append(s)
    for g in PANEL:
        col = t[t.feature == g].set_index("target").log2_fold_change
        if col.empty:
            continue
        for tg in FOCUS:
            if tg not in col.index:
                continue
            v = float(col[tg])
            foc.append(dict(dataset=ds, target=tg, feature=g, log2fc=v, percentile=float((col <= v).mean()),
                            rank_most_negative=int((col < v).sum() + 1), n_targets=int(len(col))))

hm = pd.concat(hm).sort_values(["dataset", "rank_most_negative", "target"])
hm.to_csv(RES / "pie_hmgcr_all.tsv", sep="\t", index=False, float_format="%.6g")
pd.DataFrame(foc).sort_values(["dataset", "target", "feature"]).to_csv(RES / "pie_focus.tsv", sep="\t", index=False,
                                                                      float_format="%.6g")
pd.concat(ster).sort_values(["dataset", "target"]).to_csv(RES / "pie_sterol_median.tsv", sep="\t", index=False,
                                                         float_format="%.6g")
pd.set_option("display.width", 200)
print(hm[hm.target.isin(FOCUS)].to_string())

# reagent identity in the single-cell files behind the essential-gene tables (obs labels read by 01_remote_extract.py)
lab = pd.read_csv(DATA / "tmsb10-guide-hmgcr" / "remote" / "obs_labels.tsv", sep="\t")
lab = lab[lab.column == "sgID_AB"].sort_values(["dataset", "value"])
lab.to_csv(RES / "reagent_labels.tsv", sep="\t", index=False)
print(lab.to_string())
