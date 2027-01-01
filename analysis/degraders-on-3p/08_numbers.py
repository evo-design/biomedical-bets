#!/usr/bin/env python3
"""Merge the per-analysis number files into numbers.json (keys prefixed by source script)."""
import json, os
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO, DATA, PUBLIC, ATLAS  # noqa: E402,F401
HERE = os.path.dirname(os.path.abspath(__file__))
R = f"{HERE}/results"
src = {"tcga_arms (02_tcga_arms.py)": "numbers_tcga_arms.json", "cptac (04_cptac.py)": "numbers_cptac.json",
       "depmap (05_depmap.py)": "numbers_depmap.json", "tcga_expr (06_tcga_expr.py)": "numbers_tcga_expr.json",
       "prism (07_prism.py)": "numbers_prism.json", "prism_robust (07b_prism_robust.py)": "prism_robust.json",
       "cptac_by_cohort (04b_cptac_by_cohort.py)": "numbers_cptac_by_cohort.json",
       "loci (03_e3_loci.py)": "numbers_loci.json",
       "prism_ranks (07c_prism_ranks.py)": "numbers_prism_ranks.json",
       "figS1 (10_figS1.py)": "numbers_figS1.json",
       "prism_arms (07d_prism_arms.py)": "numbers_prism_arms.json"}
out = {}
for k, f in src.items():
    out[k] = json.load(open(f"{R}/{f}"))
json.dump(out, open(f"{HERE}/numbers.json", "w"), indent=1)
print("wrote numbers.json with", sum(len(v) for v in out.values()), "top-level entries")

# derived values used in the text: percent change = 100 * (2**log2 - 1)
def pct(x):
    return round(100 * (2 ** x - 1), 1)

t = out["tcga_expr (06_tcga_expr.py)"]
c = out["cptac (04_cptac.py)"]
dm = out["depmap (05_depmap.py)"]
pr = out["prism_robust (07b_prism_robust.py)"]
der = {
    "tcga_CRBN_mrna_pct": pct(t["tcga_loss_effects"]["CRBN"]["all"]["effect_log2"]),
    "tcga_VHL_mrna_pct": pct(t["tcga_loss_effects"]["VHL"]["all"]["effect_log2"]),
    "tcga_DCAF1_mrna_pct": pct(t["tcga_loss_effects"]["DCAF1"]["all"]["effect_log2"]),
    "tcga_CRBN_mrna_purity1_pct": pct(t["tcga_CRBN_loss_effect_at_purity1"]),
    "tcga_VHL_mrna_purity1_pct": pct(t["tcga_VHL_loss_effect_at_purity1"]),
    "cptac_CRBN_protein_pct": pct(c["cptac_CRBN_protein_loss_effect_log2"]),
    # VHL: clear cell renal tumors excluded (CPTAC has no mutation calls here, so VHL-mutant tumors stay in)
    "cptac_VHL_noCCRCC_protein_pct": pct(c["cptac_VHL_noCCRCC_protein_loss_effect_log2"]),
    "cptac_DCAF1_protein_pct": pct(c["cptac_DCAF1_protein_loss_effect_log2"]),
    "depmap_CRBN_mrna_pct": pct(dm["depmap_loss_effects"]["rna_CRBN"]["effect_log2"]),
    "depmap_VHL_mrna_pct": pct(dm["depmap_loss_effects"]["rna_VHL"]["effect_log2"]),
    "ccle_CRBN_protein_pct": pct(dm["depmap_loss_effects"]["prot_CRBN"]["effect_log2"]),
    "ccle_VHL_protein_pct": pct(dm["depmap_loss_effects"]["prot_VHL"]["effect_log2"]),
    "ccle_DCAF1_protein_pct": pct(dm["depmap_loss_effects"]["prot_DCAF1"]["effect_log2"]),
    "prism_arv825_3p_fold_viable": pr["loss3p_fold_more_viable"],
    "prism_arv825_3p_fold_viable_betiadj": pr["loss3p_BETi_fold_more_viable"],
    "prism_arv825_3p_fold_viable_betiadj_aneuadj": out["prism_arms (07d_prism_arms.py)"]["loss3p_BETi_aneu_fold_more_viable"],
    "prism_arv825_3p_effect_attenuation_with_crbn_pct": pr["crbn_attenuation_of_3p_effect_pct"],  # same lines, from 07b
}
out["derived (08_numbers.py)"] = der
json.dump(out, open(f"{HERE}/numbers.json", "w"), indent=1)
print(json.dumps(der, indent=1))
