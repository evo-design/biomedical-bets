"""Collect the numbers shown on the page into analysis/nt5c-orotidine/numbers.json.

Reads results/numbers_locus.json and results/numbers_ot.json, keeps every value, and adds derived values that the
text quotes (the protein-to-orotidine effect ratio of P68L and the orotidine effect it predicts for the secondary
variant rs9894744 and for two variants conditioned on P68L)."""
import json

import pandas as pd

from common import HERE, RESULTS

num = {}
for f in ("numbers_locus.json", "numbers_ot.json"):
    num.update(json.load(open(RESULTS / f)))

# Allelic series: if orotidine follows NT5C protein, the orotidine z of a second variant should be about its protein
# z times the orotidine/protein z ratio of P68L, after rescaling for sample size (z grows with sqrt(n)).
lead = pd.read_csv(RESULTS / "lead_table.tsv", sep="\t").set_index("stem")
n_otd, n_prot = float(lead.loc["clsa_otd", "n_used"]), float(lead.loc["olink_nt5c", "n_used"])
ratio = (num["z_clsa_otd"] / n_otd ** 0.5) / (num["z_olink_nt5c"] / n_prot ** 0.5)
num["series_ratio_otd_per_protein_P68L"] = ratio
pred = ratio * num["series_olink_z_rs9894744"] / n_prot ** 0.5 * n_otd ** 0.5
num["series_pred_clsa_otd_z_rs9894744"] = pred
num["series_obs_over_pred"] = num["series_clsa_otd_z_rs9894744"] / pred
pred36 = ratio * num["marg_rs3736075_C_olink_nt5c"] / n_prot ** 0.5 * n_otd ** 0.5
num["series_pred_clsa_otd_z_rs3736075"] = pred36
# the same prediction for the two variants after conditioning on P68L (approximate conditional z from 01_locus.py)
for rs, al in (("rs78952063", "A"), ("rs3736075", "C")):
    pz = ratio * num[f"cond_{rs}_{al}_olink_nt5c_given_P68L"] / n_prot ** 0.5 * n_otd ** 0.5
    num[f"series_pred_clsa_otd_z_{rs}_given_P68L"] = pz
# share of people carrying at least one P68L A allele at the CLSA allele frequency, and the number of publications
# (distinct first authors) whose orotidine credible sets sit on the P68L haplotype
f = num["eaf_P68L_clsa"]
num["carrier_freq_P68L_clsa"] = 1 - (1 - f) ** 2
num["carrier_pct_P68L_clsa"] = 100 * num["carrier_freq_P68L_clsa"]
num["eaf_pct_P68L_clsa"] = 100 * f
# variance in orotidine explained by P68L, as a percentage (R2 = z2 / (z2 + n), computed in 01_locus.py)
for stem in ("clsa_otd", "knighteur_otd"):
    num[f"r2_pct_{stem}"] = 100 * num[f"r2_explained_{stem}"]
num["ot_orotidine_n_author_groups_haplotype"] = len(num["ot_orotidine_authors_haplotype"])
# NT5C protein studies shown in figure 1E (two SomaScan studies from Open Targets, three studies from GWAS Catalog files)
num["n_protein_studies_figure"] = 5

with open(HERE / "numbers.json", "w") as f:
    json.dump(num, f, indent=1, sort_keys=True, default=float)
    f.write("\n")
print(f"numbers.json: {len(num)} values")
