#!/usr/bin/env python3
"""Step 02: collect every number quoted on the page into numbers.json, with derived values computed here.

Reads results/numbers_01.json and results tables (step 01); writes analysis/tmem39a-pigo/numbers.json.
"""
import json
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
n1 = json.loads((RES / "numbers_01.json").read_text())

d = {}
# growth of the double mutant on the authors' fitness scale (minimal medium, Data S17)
d["tmem39a_pigo_suppression_pct"] = 100 * n1["s17_pigo_TMEM39A_S"]
d["tmem39a_pigo_dmf_gain_over_pigo"] = n1["s17_pigo_TMEM39A_DMF"] - n1["s17_pigo_query_smf"]
d["pigo_smf_abs"] = abs(n1["s17_pigo_query_smf"])
# strong suppressors of PIGO loss
d["strong_pigo_only_pct"] = 100 * n1["n_strong_pigo_only"] / n1["n_strong_pigo"]
d["n_strong_pigo_also_pigt_excl_self"] = n1["n_strong_pigo_also_pigt"] - 1   # PIGT guides in the PIGO screen
mx = pd.read_csv(RES / "named_suppressors_matrix.tsv", sep="\t").set_index("gene")
apo = mx.loc[["PAWR", "VDAC2", "BAK1", "BCL2L12", "BBC3", "HRK"]]
d["apop_named_pigo_qgi_min"], d["apop_named_pigo_qgi_max"] = float(apo["qgi_PIGO"].min()), float(apo["qgi_PIGO"].max())
d["apop_named_pigt_qgi_max"] = float(apo["qgi_PIGT"].max())
d["apop_named_pigt2_qgi_max"] = float(apo["qgi_PIGT_second"].max())
d["apop_named_pigt_fdr_min"] = float(apo["fdr_PIGT"].min())
d["apop_named_pigt2_fdr_min"] = float(apo["fdr_PIGT_second"].min())
bcl2_pos = apo[(apo["qgi_BCL2"] > 0.3) & (apo["fdr_BCL2"] < 0.05)]
d["n_apop_named_suppress_bcl2"] = len(bcl2_pos)
d["apop_named_suppress_bcl2"] = sorted(bcl2_pos.index)
gpi = mx.loc[["PIGM", "PIGV", "PGAP2"]]
d["gpi_pigt2_qgi_min"], d["gpi_pigt2_qgi_max"] = float(gpi["qgi_PIGT_second"].min()), float(gpi["qgi_PIGT_second"].max())
prom = pd.read_csv(RES / "suppressor_promiscuity.tsv", sep="\t").set_index("gene")
ap_prom = prom.loc[["PAWR", "VDAC2", "BAK1", "BCL2L12", "BBC3", "HRK"], "n_pos_std_fdr05"]
d["apop_named_n_pos_screens_min"], d["apop_named_n_pos_screens_max"] = int(ap_prom.min()), int(ap_prom.max())
# TMEM39A as a hit in other public screens
d["orcs_other_tmem39a_hit_rate_pct"] = 100 * n1["orcs_other_tmem39a_hit_rate"]
d["orcs_other_median_hit_rate_pct"] = 100 * n1["orcs_other_median_hit_rate"]

d["n_other_queries"] = n1["n_query_screens"] - 1
d["n_queries_with_fitness"] = n1["n_query_screens"] - n1["n_queries_without_fitness"]
al = pd.read_csv(RES / "pigo_pigt_piga_all_genes.tsv", sep="\t").dropna(subset=["qgi", "qgi_PIGT"])
d["fig2a_n_genes"] = int((~al["symbol"].isin(["PIGO", "PIGT"])).sum())
d["tmem39a_pigo_vs_bcl2_gap"] = n1["tmem39a_PIGO_qgi"] - n1["bcl2_TMEM39A_qgi"]

# positive TMEM39A scores at FDR < 0.05 below the |qGI| > 0.3 interaction cut-off (other queries than PIGO)
pr = pd.read_csv(RES / "tmem39a_profile.tsv", sep="\t")
small = pr[(pr["qgi"] > 0) & (pr["qgi"] <= 0.3) & (pr["fdr"] < 0.05)].sort_values("qgi", ascending=False)
d["tmem39a_n_small_pos_fdr05"] = len(small)
if len(small):
    d["tmem39a_small_pos_fdr05_query"] = str(small["query"].iloc[0])
    d["tmem39a_small_pos_fdr05_qgi"] = float(small["qgi"].iloc[0])
    d["tmem39a_small_pos_fdr05_fdr"] = float(small["fdr"].iloc[0])

# other positive TMEM39A partners at the authors' standard (|qGI| > 0.3, FDR < 0.1), and the
# largest positive score with any query other than PIGO, relative to the PIGO score
oth = pr[pr["query"] != "PIGO"]
std = oth[(oth["qgi"] > 0.3) & (oth["fdr"] < 0.1)].sort_values("qgi", ascending=False)
d["tmem39a_n_other_pos_std_fdr01"] = len(std)
d["tmem39a_other_pos_std_fdr01_queries"] = [str(q) for q in std["query"]]
d["tmem39a_other_pos_std_fdr01_qgi"] = [float(q) for q in std["qgi"]]
d["tmem39a_max_other_qgi"] = float(oth["qgi"].max())
d["tmem39a_max_other_over_pigo"] = float(oth["qgi"].max()) / n1["tmem39a_PIGO_qgi"]
d["tmem39a_RAB14_qgi"] = float(oth.loc[oth["query"] == "RAB14", "qgi"].iloc[0])
d["tmem39a_RAB14_fdr"] = float(oth.loc[oth["query"] == "RAB14", "fdr"].iloc[0])

out = {"01_compute": n1, "02_derived": d}
(HERE / "numbers.json").write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
print(json.dumps(d, indent=1, sort_keys=True))
