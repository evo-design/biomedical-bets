#!/usr/bin/env python3
"""Step 03: collect every number quoted on the page into numbers.json, with derived and rounded values computed here.

Reads results/numbers_02.json (step 02) and results tables; writes analysis/gpi-complex-i/numbers.json.
"""
import json
from pathlib import Path

import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
n2 = json.loads((RES / "numbers_02.json").read_text())

d = {}
# derived values used in the text
d["pct_unit_of_cells"] = 100 * n2["n_unit"] / n2["n_cells"]
d["perm_pct_scanwide"] = 100 * n2["perm_p_scanwide"]
d["gpi_median_unit_minus_other"] = n2["gpi_median_unit"] - n2["gpi_median_other"]
d["n_d2_unit_not_in_crispr"] = n2["ncall__RNAi__DEMETER2__GPI"] - n2["n_d2_unit_in_crispr"]
d["lolo_lung_effect_ratio"] = n2["effect__leave_one_lineage_out__drop_Lung__GPI"] / n2["gpi_effect"]
d["n_unit_lung_squamous"] = int((pd.read_csv(RES / "unit_low_lines.tsv", sep="\t")["OncotreeSubtype"]
                                 == "Lung Squamous Cell Carcinoma").sum())
rob = pd.read_csv(RES / "robustness.tsv", sep="\t")
for an in ("nuclear_NDUF_loss", "MT-ND_loss"):
    r = rob[(rob.group == "genetic") & (rob.analysis == an) & (rob.gene == "GPI")].iloc[0]
    q = stats.t.ppf(0.975, r.dof)
    d[f"genetic_ci_lo_{an}"] = r.effect - q * r.se
    d[f"genetic_ci_hi_{an}"] = r.effect + q * r.se
gly = pd.read_csv(RES / "glycolysis_t.tsv", sep="\t")
four = gly[(gly.set == "unit") & gly.gene.isin(["GAPDH", "TPI1", "PGK1", "ENO1"])]
d["unit_four_glyc_t_min"] = float(four.t.min())
d["unit_four_glyc_t_max"] = float(four.t.max())
# glycolytic genes outside the tested list: HK1, the other main hexokinase, in the genome-wide scan of the 25-line call
gw = pd.read_csv(RES / "genomewide_unit.tsv", sep="\t").set_index("gene")
for g in ("HK1",):
    d[f"scan_unit_{g}_t"] = float(gw.loc[g, "t"])
    d[f"scan_unit_{g}_effect"] = float(gw.loc[g, "effect"])
    d[f"scan_unit_{g}_rank"] = int(gw.loc[g, "rank"])
out = {"02_analysis": n2, "03_derived": d}
(HERE / "numbers.json").write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
print(json.dumps(d, indent=1, sort_keys=True))
