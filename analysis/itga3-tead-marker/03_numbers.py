#!/usr/bin/env python3
"""Step 03: collect every number quoted on the page into numbers.json, with derived values computed here.

Reads results/numbers_02.json (step 02) and results tables; writes analysis/itga3-tead-marker/numbers.json.
"""
import json
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
n2 = json.loads((RES / "numbers_02.json").read_text())

d = {}
# lines inhibited (GI50 below the 30 uM ceiling)
d["iag_n_inhibited"] = n2["iag_n"] - n2["iag_n_ceiling"]
for fh in (0, 1):
    for k in (1, 2, 3, 4):
        d[f"iag_strata_four{fh}_q{k}_inhibited"] = n2[f"iag_strata_four{fh}_q{k}_n"] - n2[f"iag_strata_four{fh}_q{k}_ceiling"]
d["iag_n_four_low"] = n2["iag_n"] - n2["iag_n_four_high"]
d["iag_n_unmatched"] = n2["iag_n_source"] - n2["iag_n_matched_models"]
d["iag_n_dup_patient"] = n2["iag_n_matched_models"] - n2["iag_n"]
# share of the 30 blood-cancer lines in the bottom ITGA3 quartile
d["iag_q1_all_solid"] = n2["iag_q1_all_n"] - n2["iag_q1_all_blood"]
# held-out dependency
d["tail_holdout_low_free"] = n2["tail_holdout_low_n"] - n2["tail_holdout_low_dep"]
# TCGA: largest |rho| of ITGA3 with purity among the four cancer types named on the page
d["tcga_max_abs_itga3_4types"] = max(abs(n2[f"tcga_{t}_rho_itga3"]) for t in ("BRCA", "MESO", "ESCA", "STAD"))
d["tcga_min_abs_four_4types"] = min(abs(n2[f"tcga_{t}_rho_four"]) for t in ("BRCA", "MESO", "ESCA", "STAD"))
d["tcga_max_abs_four_4types"] = max(abs(n2[f"tcga_{t}_rho_four"]) for t in ("BRCA", "MESO", "ESCA", "STAD"))
# prediction: AUC differences shown as gains
d["gain_kanai_auc_abs"] = abs(n2["gain_kanai_auc"])
d["gain_all_auc_abs"] = abs(n2["gain_four_kanai_cord_auc"])
# organoids other than colorectal and esophageal
d["org_n_other"] = n2["org_n"] - n2["org_n_Colorectal"] - n2["org_n_Oesophageal"]
out = {"02_analysis": n2, "03_derived": d}
(HERE / "numbers.json").write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
print(json.dumps(d, indent=1, sort_keys=True))
