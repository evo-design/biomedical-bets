"""Write numbers.json (every number shown on the page) from results/*.tsv.

    python3 analysis/dpep1-mouse-lung/04_numbers.py
"""
import json
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
RES = HERE / "results"


def rd(name):
    return pd.read_csv(RES / name, sep="\t")


def r(x, k=4):
    return float(round(float(x), k))


N = {}

# ---------------------------------------------------------------- CELLxGENE atlases
cx = rd("cxg_summary.tsv").set_index("cls")
N["atlas"] = {c: {"n_cells": int(cx.at[c, "n_cells"]), "n_dpep1": int(cx.at[c, "n_dpep1"]),
                  "fraction": r(cx.at[c, "F_dpep1"]), "pct": r(100 * cx.at[c, "F_dpep1"], 1)} for c in cx.index}
N["atlas"]["mouse_vs_human_prostate_fold"] = r(cx.at["mouse_prostate_fibroblast", "F_dpep1"]
                                               / cx.at["human_prostate_fibroblast", "F_dpep1"], 0)

# prostate: spread between mouse samples and human donors behind the pooled fractions
FIBS_M = ["fibroblast", "fibroblast of connective tissue of prostate"]
mp = rd("cxg_mouse_prostate.tsv")
mp = mp[mp.cell_type.isin(FIBS_M)].groupby("Sample")[["n_cells", "n_Dpep1"]].sum()
mp["pct"] = 100 * mp.n_Dpep1 / mp.n_cells
hp = rd("cxg_human_prostate.tsv")
hp = hp[(hp.disease == "normal") & hp.cell_type.str.startswith("fibroblast of connective tissue of")]
hp = hp.groupby("donor_id")[["n_cells", "n_DPEP1"]].sum()
hp["pct"] = 100 * hp.n_DPEP1 / hp.n_cells
N["atlas"]["prostate_spread"] = {
    "mouse_n_samples": int(len(mp)), "mouse_min_pct": r(mp.pct.min(), 1), "mouse_max_pct": r(mp.pct.max(), 1),
    "human_n_donors": int(len(hp)), "human_max_pct": r(hp.pct.max(), 1),
    "human_max_pct_n_cells": int(hp.n_cells[hp.pct.idxmax()]),
    "human_top_donor_n_cells": int(hp.n_cells.max()),
    "human_top_donor_share_pct": r(100 * hp.n_cells.max() / hp.n_cells.sum(), 1)}

# background detection in non-mesenchymal early adult cells of the mouse atlas (one read can come from ambient RNA)
cm = rd("cxg_mouse_lung.tsv")
ea = cm[cm.development_stage == "early adult stage"].set_index("cell_type")
N["atlas"]["mouse_early_adult_background"] = {
    k: {"n_cells": int(ea.at[k, "n_cells"]), "n_dpep1": int(ea.at[k, "n_Dpep1"]), "pct": r(100 * ea.at[k, "F_Dpep1"], 1)}
    for k in ["capillary endothelial cell", "type II pneumocyte"]}

# ---------------------------------------------------------------- Tsukui et al. 2020, per sample
ts = rd("tsukui_by_sample.tsv")
fib = ts[ts.cls == "fibroblast"]
ec = ts[ts.cls == "endothelial"]


def per(sub):
    return {s.split("_", 1)[1]: {"n": int(n), "n_dpep1": int(k), "fraction": r(f), "pct": r(100 * f, 2)}
            for s, n, k, f in zip(sub["sample"], sub.n, sub.n_dpep1, sub.F_dpep1) if n > 0}


def rng(sub):
    return {"min": r(sub.F_dpep1.min()), "max": r(sub.F_dpep1.max()),
            "min_pct": r(100 * sub.F_dpep1.min(), 1), "max_pct": r(100 * sub.F_dpep1.max(), 1),
            "n_samples": int(len(sub)), "n_cells": int(sub.n.sum())}


mouse_ut = fib[(fib.condition == "untreated") & (fib["sort"] == "GFPp")]
human_nml = fib[(fib.condition == "normal") & (fib["sort"] == "Lin")]
bleo = fib[fib.condition == "bleomycin"]
ipf = fib[fib.condition == "IPF"]
ssc = fib[fib.condition == "SSc-ILD"]
mouse_ec = ec[(ec.condition == "untreated") & (ec["sort"] == "GFPn")]
human_ec = ec[(ec.condition == "normal") & (ec["sort"] == "All")]
N["tsukui"] = {
    "fibroblast": per(fib[fib.n >= 100]),
    "endothelial": per(pd.concat([mouse_ec, human_ec])),
    "mouse_untreated_fibroblast": rng(mouse_ut),
    "human_normal_fibroblast": rng(human_nml) | {"max_pct2": r(100 * human_nml.F_dpep1.max(), 2),
                                                  "min_pct2": r(100 * human_nml.F_dpep1.min(), 2)},
    "mouse_bleomycin_fibroblast": rng(bleo),
    "human_ipf_fibroblast": rng(ipf),
    "human_sscild_fibroblast": rng(ssc),
    "human_fibrotic_fibroblast": rng(pd.concat([ipf, ssc])),
    "mouse_gfpneg_endothelial": rng(mouse_ec) | {"n_dpep1": int(mouse_ec.n_dpep1.sum()),
                                                  "max_pct2": r(100 * mouse_ec.F_dpep1.max(), 2),
                                                  "pooled_pct": r(100 * mouse_ec.n_dpep1.sum() / mouse_ec.n.sum(), 2)},
    "human_normal_endothelial": rng(human_ec) | {"n_dpep1": int(human_ec.n_dpep1.sum()),
                                                  "max_pct2": r(100 * human_ec.F_dpep1.max(), 2),
                                                  "pooled_pct": r(100 * human_ec.n_dpep1.sum() / human_ec.n.sum(), 2)},
    "n_human_normal_donors": int(len(human_nml)),
    "n_mouse_untreated": int(len(mouse_ut)),
    "n_samples": int(ts["sample"].nunique()),
}

# ---------------------------------------------------------------- bulk RNA
cm = rd("cm2019_heart.tsv").set_index("species")
N["cm2019_heart"] = {s.lower().replace(" ", "_"): {"n": int(cm.at[s, "n"]), "median_rpkm": r(cm.at[s, "median_rpkm"], 3)}
                     for s in cm.index}
N["cm2019_heart"]["mouse_over_human"] = r(cm.at["Mouse", "median_rpkm"] / cm.at["Human", "median_rpkm"], 0)
N["cm2019_heart"]["rat_over_human"] = r(cm.at["Rat", "median_rpkm"] / cm.at["Human", "median_rpkm"], 1)
gm = rd("gtex_tms.tsv")
N["gtex_tms"] = {}
for organ in ("Lung", "Heart", "Kidney"):
    h = gm[(gm.organ == organ) & (gm.species == "Human")].iloc[0]
    m = gm[(gm.organ == organ) & (gm.species == "Mouse")].iloc[0]
    N["gtex_tms"][organ.lower()] = {"human_tpm": r(h["median"], 3), "human_n": int(h.n), "mouse_cpm": r(m["median"], 3),
                                    "mouse_n": int(m.n), "mouse_over_human": r(m["median"] / h["median"], 2)}

json.dump(N, open(HERE / "numbers.json", "w"), indent=1)
print(json.dumps(N, indent=1))
