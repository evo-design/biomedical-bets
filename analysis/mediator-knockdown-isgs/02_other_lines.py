"""The same ISG score in the other long-format screens: X-Atlas/Orion HEK293T and the essential-gene CRISPRi screens
in K562, RPE1, HepG2 and Jurkat cells (PIE release). Only ISG rows are needed for the score and its robust z, so
each table is read with a filter on the measured gene. The question here is calibration: does any positive control
(a knockdown known to switch on interferon signalling) reach a robust z of 3?

Outputs: results/other_lines_scores.tsv.gz, results/other_lines_summary.json
"""
import gzip
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.dataset as ds

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import DL, ISG, MEDRE, POS, R, hgnc_map, rz  # noqa: E402

mapsym = hgnc_map()
POSm = {mapsym(x) for x in POS} | set(POS)
FILES = {"HEK293T": DL / "orion" / "hek293t.parquet", "K562 essential": DL / "essential" / "K562.parquet",
         "RPE1": DL / "essential" / "RPE1.parquet", "HepG2": DL / "essential" / "hepg2.parquet",
         "Jurkat": DL / "essential" / "jurkat.parquet"}
S, parts = {}, []
for name, path in FILES.items():
    t = ds.dataset(path).to_table(columns=["target", "feature", "log2_fold_change"],
                                  filter=ds.field("feature").isin(ISG)).to_pandas()
    if len(t) == 0:
        raise SystemExit(f"no ISG rows in {path}")
    t = t[(t.feature != t.target) & (t.feature.map(mapsym) != t.target.map(mapsym))].copy()
    t["lfc"] = t.log2_fold_change.clip(-5, 5)
    g = t.groupby("target").lfc.agg(["mean", "count"]).rename(columns={"mean": "isg", "count": "n_isg"})
    g["isg_rz"] = rz(g.isg)
    g["rank"] = g.isg_rz.rank(ascending=False, method="min").astype(int)
    g["sym"] = [mapsym(x) for x in g.index]
    g["is_med"] = [bool(MEDRE.match(x)) for x in g.sym]
    g["is_pos"] = g.sym.isin(POSm) | g.index.isin(POS)
    g["line"] = name
    pos = g[g.is_pos].sort_values("isg_rz", ascending=False)
    med = g[g.is_med].sort_values("isg_rz", ascending=False)
    S[name] = dict(n_targets=int(len(g)), n_isg_measured=int(t.feature.nunique()),
                   isg_measured=sorted(t.feature.unique()),
                   positive_controls={x: float(v) for x, v in pos.isg_rz.items()},
                   best_control=pos.index[0] if len(pos) else None,
                   best_control_rz=float(pos.isg_rz.iloc[0]) if len(pos) else None,
                   calibrated=bool((pos.isg_rz >= 3).any()),
                   mediator={x: float(v) for x, v in med.isg_rz.items()},
                   mediator_median_rz=float(med.isg_rz.median()) if len(med) else None)
    print(name, {k: v for k, v in S[name].items() if k not in ("mediator", "positive_controls")}, flush=True)
    print("   controls", S[name]["positive_controls"], flush=True)
    print("   Mediator", {x: round(v, 2) for x, v in S[name]["mediator"].items()}, flush=True)
    parts.append(g.reset_index())
out = pd.concat(parts, ignore_index=True)
with gzip.GzipFile(R / "other_lines_scores.tsv.gz", "wb", mtime=0) as fh:
    fh.write(out.to_csv(sep="\t", index=False, float_format="%.6g").encode())
(R / "other_lines_summary.json").write_text(json.dumps(S, indent=1))
print("done", flush=True)
