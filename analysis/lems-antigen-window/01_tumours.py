"""Step 1. CACNA1A and DLL3 RNA in 81 small-cell lung cancers (George et al. 2015, cBioPortal sclc_ucologne_2015, FPKM).

Reads   DATA/lems-antigen-window/dl/cbio/sclc_ucologne_2015_rna_seq_mrna.json
Writes  results/tumours.tsv          one row per tumour, FPKM of each fetched gene
        results/tumour_summary.json  medians, quartiles, per-tumour ratio, detection counts, subtype checks,
                                     rank correlations, and a tumour-bootstrap interval for the median ratio
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
RES.mkdir(exist_ok=True)
SRC = DATA / "lems-antigen-window" / "dl" / "cbio" / "sclc_ucologne_2015_rna_seq_mrna.json"
GENES = {773: "CACNA1A", 10683: "DLL3", 429: "ASCL1", 4760: "NEUROD1", 25833: "POU2F3", 3642: "INSM1", 1113: "CHGA",
         4684: "NCAM1", 124925: "SEZ6", 80381: "CD276", 4070: "TACSTD2", 781: "CACNA2D1"}
SEED = 1
N_BOOT = 10000

recs = json.load(open(SRC))
if not recs:
    raise RuntimeError(f"no records in {SRC}")
rows = {}
for r in recs:
    rows.setdefault(r["sampleId"], {})[GENES[r["entrezGeneId"]]] = float(r["value"])
T = pd.DataFrame(rows).T.sort_index()
T.index.name = "sample"
T = T[[g for g in GENES.values() if g in T.columns]]
missing = [g for g in GENES.values() if g not in T.columns]
if missing:
    raise RuntimeError(f"genes missing from the cBioPortal pull: {missing}")
T.to_csv(RES / "tumours.tsv", sep="\t", float_format="%.4f")

both = T.dropna(subset=["CACNA1A", "DLL3"])
ca, dl = both["CACNA1A"], both["DLL3"]
pos = dl > 0
ratio = ca[pos] / dl[pos]


def q(x, p):
    # linear interpolation between order statistics (numpy default)
    return float(np.percentile(np.asarray(x, dtype=float), 100 * p))


out = {"n_tumours": int(len(both)), "n_ratio": int(pos.sum()), "n_dll3_zero": int((~pos).sum())}
out["median"] = {g: float(T[g].median()) for g in T.columns}
out["q1"] = {g: q(T[g].dropna(), 0.25) for g in T.columns}
out["q3"] = {g: q(T[g].dropna(), 0.75) for g in T.columns}
out["ratio_median"] = float(ratio.median())
out["ratio_q1"], out["ratio_q3"] = q(ratio, 0.25), q(ratio, 0.75)
out["ratio_ge1"] = int((ratio >= 1).sum())
for t in (1, 5, 10):
    out[f"cacna1a_ge{t}"] = int((ca >= t).sum())
    out[f"dll3_ge{t}"] = int((dl >= t).sum())

# Subtype: tumours low in both ASCL1 and NEUROD1 (< 1 FPKM)
low = both[(both["ASCL1"] < 1) & (both["NEUROD1"] < 1)]
out["ne_low_n"] = int(len(low))
out["ne_low_cacna1a_min"] = float(low["CACNA1A"].min())
out["ne_low_cacna1a_max"] = float(low["CACNA1A"].max())
out["ne_low_dll3_max"] = float(low["DLL3"].max())
out["ne_low_pou2f3_median"] = float(low["POU2F3"].median())
out["ne_low_samples"] = sorted(low.index.tolist())
# Complementarity: does CACNA1A cover tumours in which DLL3 is low (< 1 FPKM)?
dlow = both[both["DLL3"] < 1]
out["dll3_low_n"] = int(len(dlow))
out["dll3_low_cacna1a_max"] = float(dlow["CACNA1A"].max())
out["dll3_low_cacna1a_median"] = float(dlow["CACNA1A"].median())
out["dll3_low_cacna1a_ge5"] = int((dlow["CACNA1A"] >= 5).sum())
bins = pd.cut(both["DLL3"], [-np.inf, 1, 10, np.inf], right=False, labels=["lt1", "1to10", "ge10"])
out["dll3_bin_n"] = {str(k): int(v) for k, v in bins.value_counts().sort_index().items()}
out["dll3_bin_cacna1a_median"] = {str(k): float(v) for k, v in both.groupby(bins, observed=True)["CACNA1A"].median().items()}
out["dll3_low_cacna1a_ge_dll3_median"] = int((dlow["CACNA1A"] >= both["DLL3"].median()).sum())
out["spearman"] = {g: float(spearmanr(both["CACNA1A"], both[g]).statistic) for g in ("DLL3", "ASCL1", "NEUROD1", "INSM1")}

# Uncertainty of the tumour medians and of the median ratio: resample tumours with replacement (seed 1).
rng = np.random.default_rng(SEED)
cav, dlv = ca.to_numpy(), dl.to_numpy()
idx = rng.integers(0, len(cav), size=(N_BOOT, len(cav)))
bc = np.median(cav[idx], axis=1)
bd = np.median(dlv[idx], axis=1)
br = []
for row in idx:
    d = dlv[row]
    k = d > 0
    br.append(np.median(cav[row][k] / d[k]))
br = np.array(br)
out["boot"] = {"n": N_BOOT, "seed": SEED,
               "ratio_median_lo": float(np.percentile(br, 2.5)), "ratio_median_hi": float(np.percentile(br, 97.5)),
               "median_ratio_of_medians_lo": float(np.percentile(bc / bd, 2.5)),
               "median_ratio_of_medians_hi": float(np.percentile(bc / bd, 97.5))}
np.save(RES / "boot_tumour_medians.npy", np.vstack([bc, bd]))

json.dump(out, open(RES / "tumour_summary.json", "w"), indent=1, sort_keys=True)
print(f"tumours {out['n_tumours']}: CACNA1A {out['median']['CACNA1A']:.3f}, DLL3 {out['median']['DLL3']:.3f} FPKM; "
      f"ratio {out['ratio_median']:.3f} (n {out['n_ratio']}, IQR {out['ratio_q1']:.3f}-{out['ratio_q3']:.3f}, "
      f"95% {out['boot']['ratio_median_lo']:.2f}-{out['boot']['ratio_median_hi']:.2f}); CACNA1A>=1 {out['cacna1a_ge1']}; "
      f"NE-low {out['ne_low_n']} ({out['ne_low_cacna1a_min']:.2f}-{out['ne_low_cacna1a_max']:.2f})")
