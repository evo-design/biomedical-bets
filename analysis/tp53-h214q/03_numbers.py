#!/usr/bin/env python3
"""Step 03: collect the values shown on the page into numbers.json (from results/)."""
import json
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
out = json.loads((RES / "numbers_01.json").read_text())
out.update(json.loads((RES / "numbers_02.json").read_text()))
out["clade_Actinopterygii_H_pct"] = 100 * out["clade_Actinopterygii_H"] / out["clade_Actinopterygii_n"]
out["eutheria_all_H_pct"] = 100 * out["eutheria_all_H"] / out["eutheria_all_n"]
out["hotspots_214_R_pct"] = 100 * out["hotspots_214_R"] / out["hotspots_214_total"]
out["n_eutheria_non_H"] = out["eutheria_all_n"] - out["eutheria_all_H"]
o = pd.read_csv(RES / "orthologs_res214.tsv", sep="\t")
mu = o[(o.clade == "Mustelidae") & o.qc]
out["mustelid_dbd_identity_min_pct"] = 100 * float(mu.dbd_identity.min())
out["mustelid_dbd_identity_max_pct"] = 100 * float(mu.dbd_identity.max())
out["mustelid_dbd_diff_max_pct"] = 100 - out["mustelid_dbd_identity_min_pct"]
out["n_mustelid_without_raw_check"] = out["clade_Mustelidae_Q"] - out["n_raw_mustelid_CAG"]
out["scale_wild_type"] = 0
out["scale_null"] = 1
out["parameters"] = {"dbd_first": 94, "dbd_last": 292, "min_dbd_coverage": 0.9, "min_dbd_identity": 0.5,
                     "window_first": 209, "window_last": 219, "gap_open": -10, "gap_extend": -0.5}
(HERE / "numbers.json").write_text(json.dumps(out, indent=1, sort_keys=True, default=float) + "\n")
print(json.dumps({k: v for k, v in out.items() if not isinstance(v, (dict, list))}, indent=0, default=float))
