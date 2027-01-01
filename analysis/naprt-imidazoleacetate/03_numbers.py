"""Collect the numbers shown on the page into analysis/naprt-imidazoleacetate/numbers.json.

Reads results/numbers_locus.json and results/numbers_ot.json, keeps every value, and adds the rounded or derived
values that the text quotes (ratios of conditional z values, counts of studies, ranges)."""
import json

import pandas as pd

from common import HERE, LEAD, RESULTS, VARIANTS

num = {}
for f in ("numbers_locus.json", "numbers_ot.json"):
    num.update(json.load(open(RESULTS / f)))

# conditional-z ratios: signal 2 (rs1062391-A given the lead) over signal 1 (the lead given rs1062391-A)
for t in ("csf_iaar", "eqtl_NAPRT", "ukb_naprt_protein", "eqtl_TIGD5"):
    a = num[f"cond_lead_vs_sig2_{t}_other_given_lead"]
    b = num[f"cond_lead_vs_sig2_{t}_lead_given_other"]
    num[f"sig2_over_sig1_{t}"] = a / b

# IAA-R replication: sets with z >= 4 outside the discovery spinal-fluid study
rep = [k for k in ("brain_iaar", "clsa_iaar", "sing_iaar", "gckdp_iaar", "gckdu_iaar", "knighteur_iaar",
                   "knightafr_iaar") if num[f"z_{k}"] >= 4]
num["n_iaar_sets_z_ge_4_outside_csf"] = len(rep)
num["n_iaar_sets_total"] = 8
num["n_iaar_sets_positive"] = sum(num[f"z_{k}"] > 0 for k in ("csf_iaar", "brain_iaar", "clsa_iaar", "sing_iaar",
                                                               "gckdp_iaar", "gckdu_iaar", "knighteur_iaar",
                                                               "knightafr_iaar"))
num["n_ot_gwas_named_iaar"] = num["ot_proxy_gwas_iaar_studies"]
num["n_ot_gwas_other"] = num["ot_proxy_gwas_n_studies"] - num["ot_proxy_gwas_iaar_studies"]
num["gtex_n_nonbrain_NAPRT"] = num["gtex_n_tissues_NAPRT"] - num["gtex_n_brain_NAPRT"]

# fine-mapped spinal-fluid IAA-R credible sets (Open Targets SuSiE-inf): posterior probability of each lead
ws = pd.read_csv(RESULTS / "ot_window_sets.tsv", sep="\t")
csf = ws[ws.studyId == "GCST90318022"].set_index("leadVariantId")
num["ot_csf_iaar_n_sets"] = len(csf)
num["ot_csf_iaar_pip_lead"] = float(csf.loc["8_143601980_T_C", "lead_pip"])
num["ot_csf_iaar_pip_sig2"] = float(csf.loc["8_143580183_G_A", "lead_pip"])

# distance from the lead variant to the nearer end of NAPRT, and the gene that contains the lead
genes = pd.read_csv(RESULTS / "genes_region.tsv", sep="\t")
pos = VARIANTS[LEAD][0]
naprt = genes[genes.gene == "NAPRT"].iloc[0]
num["dist_lead_naprt_kb"] = min(abs(pos - naprt.start), abs(pos - naprt.end)) / 1000
inside = genes[(genes.start <= pos) & (genes.end >= pos)].gene.tolist()
num["genes_containing_lead"] = sorted(inside)

with open(HERE / "numbers.json", "w") as f:
    json.dump(num, f, indent=1, sort_keys=True, default=float)
    f.write("\n")
print(f"numbers.json: {len(num)} values")
