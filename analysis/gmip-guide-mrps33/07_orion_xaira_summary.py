"""Summaries of the X-Atlas/Orion screens (HCT116 and HEK293T).

1. Differential-expression tables (PIE release; one row per perturbed gene, all its guide pairs pooled): change in
   MRPS33 (and ARL2, ELF3) mRNA under GMIP knockdown, its rank among all perturbed genes, and the same change under
   every other small-subunit knockdown. Log2 fold changes are clipped at +-5 before ranking, as a few rows carry
   extreme values from near-zero means.
2. Guide-pair sums from 03_xaira_pairs.py (HCT116 single cells): for every guide pair and gene g,
   L(g) = log2((observed UMIs + 0.5) / (expected UMIs + 0.5)), with expected = the pair's total UMIs times g's share of
   all UMIs in non-targeting cells. The same-site test asks whether the PDLIM2 P2 pair, whose guide A seeds the
   MRPS33 site, lowers MRPS33 into the bottom 1% of targeting pairs while the seed-free PDLIM2 P1 pair does not,
   with MRPS33's own pair as the control (the primary same-site test).

Outputs: results/orion_summary.json, results/xaira_pairs_L.tsv.gz, results/xaira_summary.json
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

A = Path(__file__).resolve().parent
sys.path.insert(0, str(A.parents[1] / "shared"))
from paths import DATA  # noqa: E402

R = A / "results"
WORK = DATA / "gmip-guide-mrps33" / "work"
SSU_EXTRA = {"DAP3", "PTCD3", "AURKAIP1", "CHCHD1"}


def is_ssu(g):
    return g.startswith("MRPS") or g in SSU_EXTRA


# ================================================================ DE tables
O = {}
for cell in ["hct116", "hek293t"]:
    t = pd.read_csv(R / f"orion_{cell}_focus.tsv.gz", sep="\t")
    d = {"n_targets": int(t.target.nunique())}
    for f in ["MRPS33", "ARL2", "ELF3"]:
        s = t[t.feature == f].set_index("target")
        if "GMIP" not in s.index:
            continue
        lf = s.log2_fold_change.clip(-5, 5)
        other = lf.drop(f, errors="ignore")
        g = float(lf["GMIP"])
        ssu = [x for x in other.index if is_ssu(x)]
        d[f] = dict(gmip_log2fc=g, gmip_p_adj=float(s.p_adj["GMIP"]), gmip_ncells=int(s.target_ncells["GMIP"]),
                    rank_low=int((other < g).sum()) + 1, n_ranked=int(len(other)),
                    self_log2fc=float(lf[f]) if f in lf.index else None,
                    ssu_n=len(ssu), ssu_median=float(other[ssu].median()) if ssu else None,
                    ssu_min=float(other[ssu].min()) if ssu else None,
                    lowest5=[[k, float(v)] for k, v in other.sort_values().head(5).items()])
    s = t[t.feature == "MRPS33"]
    ssu_rows = s[[is_ssu(x) for x in s.target]].sort_values("target")
    d["mrps33_under_ssu"] = [[r.target, float(np.clip(r.log2_fold_change, -5, 5))] for r in ssu_rows.itertuples()]
    O[cell] = d
(R / "orion_summary.json").write_text(json.dumps(O, indent=1) + "\n")
print(json.dumps({c: {k: v for k, v in d.items() if k != "mrps33_under_ssu"} for c, d in O.items()}, indent=1))

# ================================================================ HCT116 guide pairs
P = pd.read_csv(WORK / "xaira_pairs.tsv", sep="\t")
feats = ["MRPS33", "ARL2", "ELF3", "PDLIM2", "GMIP", "MT-CO1", "MT-CO3", "MT-ND3"]
ctrl = (P.gene_target == "Non-Targeting").values
frac = P.loc[ctrl, feats].sum(axis=0).values / P.loc[ctrl, "total_umis"].sum()
L = np.log2((P[feats].values + 0.5) / (P.total_umis.values[:, None] * frac[None, :] + 0.5))
D = pd.DataFrame(L, columns=feats)
D.insert(0, "n_cells", P.n_cells.values)
D.insert(0, "gene_target", P.gene_target.values)
D.insert(0, "perturbation", P.perturbation.values)
D.to_csv(R / "xaira_pairs_L.tsv.gz", sep="\t", index=False, float_format="%.6g", compression={"method": "gzip", "mtime": 0})
targ = D[~ctrl]
X = {"n_pairs": int(len(D)), "n_targeting_pairs": int(len(targ)), "n_ntc_pairs": int(ctrl.sum()),
     "n_ntc_cells": int(P.loc[ctrl, "n_cells"].sum()), "n_cells": int(P.n_cells.sum())}
labs = {"PDLIM2_P2": "PDLIM2_P2-1|PDLIM2_P2-2", "PDLIM2_P1": "PDLIM2_P1-1|PDLIM2_P1-2",
        "MRPS33": "MRPS33_P1P2-1|MRPS33_P1P2-2", "GMIP": "GMIP_P1P2-1|GMIP_P1P2-2"}
ref33 = targ[targ.gene_target != "MRPS33"]
big = ref33[ref33.n_cells >= 50]
for k, lab in labs.items():
    r = D[D.perturbation == lab]
    if len(r) != 1:
        raise SystemExit(f"{lab}: {len(r)} rows")
    r = r.iloc[0]
    d = {"n_cells": int(r.n_cells)}
    for f in feats:
        ref = targ[targ.gene_target != f][f].values
        d[f] = float(r[f])
        d[f + "_rank_low"] = int(np.sum(ref < r[f]) + 1)
    d["MRPS33_rank_low_ge50"] = int(np.sum(big.MRPS33.values < r.MRPS33) + 1)
    X[k] = d
X["MRPS33_pct1_threshold"] = float(np.percentile(ref33.MRPS33.values, 1))
X["n_pairs_ge50_excl_MRPS33"] = int(len(big))
X["n_ref_pairs_excl_MRPS33"] = int(len(ref33))
X["control_pass"] = bool(X["MRPS33"]["MRPS33"] <= -0.5)
X["pred_P2"] = bool(X["PDLIM2_P2"]["MRPS33"] <= -0.5 and X["PDLIM2_P2"]["MRPS33"] <= X["MRPS33_pct1_threshold"])
X["pred_P1"] = bool(X["PDLIM2_P1"]["MRPS33"] > -0.2)
X["call"] = ("inconclusive (control failed)" if not X["control_pass"] else
             ("support" if X["pred_P2"] and X["pred_P1"] else "not met"))
X["below_P2_max_cells"] = int(ref33[ref33.MRPS33 < X["PDLIM2_P2"]["MRPS33"]].n_cells.max())
X["lowest_ge50"] = big.sort_values("MRPS33").head(8)[["perturbation", "n_cells", "MRPS33"]].values.tolist()
(R / "xaira_summary.json").write_text(json.dumps(X, indent=1) + "\n")
print(json.dumps(X, indent=1))
