"""Step 4. Collect every number shown on the page into numbers.json (values unrounded unless a rounding is shown).

Reads   results/tumour_summary.json, results/lines_summary.json, results/proteomics.tsv, results/gtex_summary.json
Writes  numbers.json
"""
import json
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
tum = json.load(open(RES / "tumour_summary.json"))
lin = json.load(open(RES / "lines_summary.json"))
gtx = json.load(open(RES / "gtex_summary.json"))
prot = pd.read_csv(RES / "proteomics.tsv", sep="\t").set_index("gene")

n = {}
t = n["tumours (01_tumours.py)"] = {}
t["n_tumours"] = tum["n_tumours"]
t["n_ratio"] = tum["n_ratio"]
t["median_fpkm"] = tum["median"]
t["ratio_median"] = tum["ratio_median"]
t["ratio_q1"], t["ratio_q3"] = tum["ratio_q1"], tum["ratio_q3"]
t["ratio_median_boot95"] = [tum["boot"]["ratio_median_lo"], tum["boot"]["ratio_median_hi"]]
t["bootstrap_resamples"] = tum["boot"]["n"]
for k in ("cacna1a_ge1", "cacna1a_ge5", "cacna1a_ge10", "dll3_ge1", "dll3_ge5", "dll3_ge10"):
    t[k] = tum[k]
    t[k + "_frac"] = tum[k] / tum["n_tumours"]
t["ne_low_n"] = tum["ne_low_n"]
t["ne_low_cacna1a_max"] = tum["ne_low_cacna1a_max"]
t["ne_low_dll3_max"] = tum["ne_low_dll3_max"]
t["dll3_low_n"] = tum["dll3_low_n"]
t["dll3_low_cacna1a_max"] = tum["dll3_low_cacna1a_max"]
t["dll3_low_cacna1a_median"] = tum["dll3_low_cacna1a_median"]
t["dll3_low_cacna1a_ge5"] = tum["dll3_low_cacna1a_ge5"]
t["spearman"] = tum["spearman"]
t["dll3_bin_n"] = tum["dll3_bin_n"]
t["dll3_bin_cacna1a_median"] = tum["dll3_bin_cacna1a_median"]

ln = n["cell lines (02_lines.py)"] = {}
ln["sclc_models"] = lin["n_models"]
ln["sclc_lines_with_rna"] = lin["n_lines"]
ln["median_tpm"] = lin["median"]
ln["ratio_median"] = lin["ratio_median"]
ln["ratio_q1"], ln["ratio_q3"] = lin["ratio_q1"], lin["ratio_q3"]
for k in ("cacna1a_ge1", "dll3_ge1"):
    ln[k] = lin[k]
    ln[k + "_frac"] = lin[k] / lin["n_lines"]
ln["spearman_dll3"] = lin["spearman_dll3"]
ln["spearman_ascl1"] = lin["spearman_ascl1"]
b = lin["broad_selection"]
ln["broad_selection"] = {"models": b["n_models"], "lines": b["n_lines"], "extra_models": b["n_models"] - lin["n_models"],
                         "extra_lines": b["n_lines"] - lin["n_lines"], "median_tpm_CACNA1A": b["median"]["CACNA1A"],
                         "median_tpm_DLL3": b["median"]["DLL3"], "ratio_median": b["ratio_median"]}
ln["proteomics_sclc_lines"] = int(prot.loc["CACNA1A", "sclc_lines"])
ln["proteomics_quantified"] = {g: int(prot.loc[g, "sclc_quantified"]) for g in prot.index}
ln["proteomics_broad_lines"] = int(prot.loc["CACNA1A", "broad_lines"])
ln["proteomics_broad_quantified"] = {g: int(prot.loc[g, "broad_quantified"]) for g in prot.index}
for k in ["proteomics_n_with_rna", "proteomics_cacna1a_rna_ge10", "proteomics_cacna1a_rna_ge10_cacna1a_quantified",
          "proteomics_cacna1a_rna_ge10_dll3_quantified", "proteomics_cacna1a_quantified_lines"]:
    ln[k] = lin[k]
ln["proteomics_cacna1a_quantified_tpm"] = [round(x, 2) for x in lin["proteomics_cacna1a_quantified_tpm"]]
ln["proteomics_rna_threshold_tpm"] = 10

g = n["GTEx windows (03_gtex.py)"] = {}
g["n_tissues"] = gtx["n_tissues"]
g["n_brain_regions"] = gtx["n_brain_regions"]
for s in ("CACNA1A", "DLL3", "SEZ6"):
    g[s] = {k: v for k, v in gtx[s].items() if k != "nonbrain_top"}
for k in ("window_brain", "window_nerve", "window_brain_lo", "window_brain_hi", "window_nerve_lo", "window_nerve_hi",
          "window_brain_lines", "window_nerve_lines", "window_lung", "window_pituitary", "window_cerebellum_same_region",
          "window_cortex_same_region", "cacna1a_vs_sez6_brain", "cacna1a_vs_sez6_nerve", "n_tissues_window_gt1",
          "n_brain_window_lt1"):
    g[k] = gtx[k]
# "about 20 times": both headline windows rounded to the nearest 10
g["window_brain_nearest10"] = int(round(gtx["window_brain"], -1))
g["window_nerve_nearest10"] = int(round(gtx["window_nerve"], -1))
g["cacna1a_regions_ge_tumour"] = len(gtx["cacna1a_tissues_ge_tumour"])
g["dll3_regions_ge_tumour"] = len(gtx["dll3_tissues_ge_tumour"])
g["cacna1a_tissues_ge_tumour_all_brain"] = all(x.startswith("Brain") for x in gtx["cacna1a_tissues_ge_tumour"])

json.dump(n, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps({"windows": [round(gtx["window_brain"], 1), round(gtx["window_nerve"], 1)],
                  "lines": [lin["n_lines"], round(lin["ratio_median"], 2)]}))
