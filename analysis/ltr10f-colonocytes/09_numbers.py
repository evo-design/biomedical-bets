"""Collect every number quoted on the page into analysis/ltr10f-colonocytes/numbers.json (step 09).

Merges results/numbers_05.json (contrasts and controls), numbers_07.json (copies, marks, copy number) and numbers_08.json
(RNA), adds region-level counts from results/copy_table.tsv and results/subfamilies.tsv, the XRCC4 copy distances from
results/named_copies.tsv and the number of Roadmap adult tissue epigenomes (from the Roadmap metadata, with the filter
of step 06), and rounds nothing (the page shows values at the precision it needs; tools/check_numbers.py matches them).
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats as st

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
num = {}
for f in ("numbers_05.json", "numbers_07.json", "numbers_08.json"):
    d = json.load(open(RES / f))
    dup = set(d) & set(num)
    if dup:
        raise SystemExit(f"duplicate keys in {f}: {sorted(dup)[:5]}")
    num.update(d)
ct = pd.read_csv(RES / "copy_table.tsv", sep="\t")
for s in ("LTR10F", "LTR10A"):
    c = ct[ct.subfamily == s]
    num[f"n_copies_{s}"] = int(len(c))
    num[f"n_copies_{s}_umap90"] = int((c.umap_frac >= 0.9).sum())
    num[f"median_length_{s}"] = float(c.length.median())
    num[f"median_milliDiv_{s}"] = float(c.milliDiv.median())
    num[f"mean_ap1_{s}"] = float(c.n_ap1.mean())
sf = pd.read_csv(RES / "subfamilies.tsv", sep="\t")
num["n_subfamilies_total_100"] = int(len(sf))
# distances (kb) of the two LTR10F copies nearest the XRCC4 TSS, from step 07
nc = pd.read_csv(RES / "named_copies.tsv", sep="\t")
xr = sorted(nc[nc.gene == "XRCC4"].dist_tss.astype(int))
num["named_XRCC4_dist_kb_near"] = xr[0] / 1000
num["named_XRCC4_dist_kb_far"] = xr[1] / 1000
# number of Roadmap adult primary-tissue epigenomes, with the filter step 06 uses (no gestational age, no placenta)
meta = pd.read_csv(DATA / "ltr10f-colonocytes" / "dl" / "roadmap" / "EID_metadata.tab", sep="\t")
num["n_adult_tissue_epigenomes"] = int(((meta.TYPE == "PrimaryTissue") & ~meta.AGE.astype(str).str.contains("GW") &
                                        (meta.ANATOMY != "PLACENTA")).sum())
# Welch t interval over donor values for the primary contrasts: with two organ donors the donor bootstrap can draw
# only three distinct normal groups, so its interval is too narrow
dv = pd.read_csv(RES / "donor_values.tsv", sep="\t")
for key, ga, gb in (("T_vs_Ncol_norm_F", "T", "N_col"), ("T_vs_NFAPcol_norm_F", "T", "NFAP_col")):
    a = np.log2(dv[dv["pop"] == ga].N_LTR10F.to_numpy(float))
    b = np.log2(dv[dv["pop"] == gb].N_LTR10F.to_numpy(float))
    if abs((a.mean() - b.mean()) - num[f"{key}_est"]) > 1e-4:  # donor_values.tsv is written to 6 significant digits
        raise RuntimeError(f"{key}: donor values do not reproduce the contrast estimate")
    va, vb = a.var(ddof=1) / len(a), b.var(ddof=1) / len(b)
    df = (va + vb) ** 2 / (va ** 2 / (len(a) - 1) + vb ** 2 / (len(b) - 1))
    q = st.t.ppf(0.975, df) * np.sqrt(va + vb)
    num[f"{key}_welch_lo"] = float(a.mean() - b.mean() - q)
    num[f"{key}_welch_hi"] = float(a.mean() - b.mean() + q)
    num[f"{key}_welch_df"] = float(df)
# convenient derived values for the text: fold changes from log2 contrasts
for k in list(num):
    if k.endswith("_est") and isinstance(num[k], float) and k.startswith(("T_vs_Ncol", "TCGA_vs", "Ncol_vs",
                                                                           "Ttissue", "P_vs", "G273col", "T_vs_N")):
        num[k[:-4] + "_fold"] = float(2 ** num[k])
        num[k[:-4] + "_inv_fold"] = float(2 ** -num[k])
json.dump(num, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(len(num), "numbers")
