"""Merge the per-step number files into numbers.json and add the derived values quoted on the page."""
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
feline = json.load(open(RES / "numbers_feline.json"))
bulk = json.load(open(RES / "numbers_bulk.json"))

derived = {
    # log2(1 + CPM) differences expressed as approximate fold changes (NECTIN4 baseline CPM is well above 1)
    "fold_pooled_d14": 2 ** feline["pooled_d14"]["est"],
    "fold_within_combo": 2 ** feline["within_combo"]["est"],
    "fold_xeno_ribo_palbo": 2 ** bulk["xeno_ribo_palbo"]["est"],
    # patients behind the estimate and those excluded by the nucleus cutoff in each series
    "n_patients_d0_d14_any": (feline["ret_S1_combination_d0d14"] + feline["ret_S1_letrozole_d0d14"]
                              + feline["ret_S2_combination_d0d14"] + feline["ret_S2_letrozole_d0d14"]),
    "pct_genes_above_nectin4": 100 * feline["genes_larger_than_nectin4"] / feline["n_expressed_genes"],
    "s1_combo_below_cutoff": feline["ret_S1_combination_d0d14"] - feline["ret_S1_combination_ok"],
    "s1_letrozole_below_cutoff": feline["ret_S1_letrozole_d0d14"] - feline["ret_S1_letrozole_ok"],
    "within_combo_pct_up": 100 * feline["within_combo_n_up"] / feline["within_combo_n"],
}
out = {"feline": feline, "bulk": bulk, "derived": derived}
json.dump(out, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(derived, indent=1))
