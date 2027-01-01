"""Step 06. Collect every number shown on the page into numbers.json (rounded as displayed), and rank genes by their
rabbit-minus-mouse whole-tissue injury change (results/gene_ranks.tsv)."""
import json

import numpy as np
import pandas as pd

from common import HERE, RES

N = {}
r1 = lambda v: round(float(v), 1)
r2 = lambda v: round(float(v), 2)
r3 = lambda v: round(float(v), 3)
pct = lambda v: round(100 * float(v), 1)

# ---- GSE301379: rabbit and mouse ear pinna ----
lib = pd.read_csv(RES / "gse301379_libraries.tsv", sep="\t").set_index("library")
N["gse301379"] = {
    "cells": {k: int(v) for k, v in lib["cells"].items()},
    "cells_total": int(lib["cells"].sum()),
    "cart_cells": {k: int(v) for k, v in lib["cart_cells"].items()},
    "cart_pct": {k: pct(v) for k, v in lib["cart_frac"].items()},
    "cp_cpm_cart": {k: r1(v) for k, v in lib["cp_cpm_cart"].items()},
    "cp_cpm_cart_int": {k: int(round(v)) for k, v in lib["cp_cpm_cart"].items()},
    "cp_cpm_all": {k: r1(v) for k, v in lib["cp_cpm_all"].items()},
    "cp_cpm_noncart": {k: r1(v) for k, v in lib["cp_cpm_noncart"].items()},
}
c = lib["cp_cpm_cart"]
r0 = (c["R0a"] + c["R0b"]) / 2
N["gse301379"]["cp_cart_rabbit_d0_mean"] = r1(r0)
N["gse301379"]["cp_cart_fold"] = {"R5": int(round(c["R5"] / r0)), "R10a": int(round(c["R10a"] / r0)),
                                  "R10b": int(round(c["R10b"] / r0)), "M5": r2(c["M5"] / c["M0"]),
                                  "M10": r2(c["M10"] / c["M0"])}
N["gse301379"]["cp_cart_fold_R5_nearest10"] = int(round(c["R5"] / r0 / 10) * 10)
a = lib["cp_cpm_all"]
ra0 = (a["R0a"] + a["R0b"]) / 2
N["gse301379"]["cp_all_fold"] = {"R5": int(round(a["R5"] / ra0)), "R10a": int(round(a["R10a"] / ra0)),
                                 "R10b": int(round(a["R10b"] / ra0)), "M5": r2(a["M5"] / a["M0"]),
                                 "M10": r2(a["M10"] / a["M0"])}
N["gse301379"]["cp_cart_over_noncart_R5"] = int(round(c["R5"] / lib.loc["R5", "cp_cpm_noncart"]))
hi = {}
for L in lib.index:
    x = lib.loc[L]
    hi[L] = {"cphigh": int(x["cphigh"]), "cphigh_cart": int(x["cphigh_cart"]),
             "cphigh_cart_pct": pct(x["cphigh_cart"] / x["cphigh"]) if x["cphigh"] else None,
             "cphigh_acan_col2_pct": pct(x["cphigh_acan_col2"] / x["cphigh"]) if x["cphigh"] else None,
             "other_cart_pct_depthmatched": pct(x["other_cart_frac_depthmatched"]) if x["cphigh"] else None,
             "other_acan_col2_pct_depthmatched": pct(x["other_acan_col2_frac_depthmatched"]) if x["cphigh"] else None,
             "other_cart_pct_raw": pct(x["other_cart_frac_raw"]),
             "cphigh_strict": int(x["cphigh_strict"]), "cphigh_cart_strict": int(x["cphigh_cart_strict"])}
N["gse301379"]["cphigh"] = hi
N["gse301379"]["R5_other_cart_pct_depthmatched_strict"] = pct(lib.loc["R5", "other_cart_frac_depthmatched_strict"])
N["gse301379"]["R5_other_cart_pct_depthmatched_2dp"] = round(100 * lib.loc["R5", "other_cart_frac_depthmatched"], 2)
N["gse301379"]["mouse_cphigh_total"] = int(lib.loc[["M0", "M5", "M10"], "cphigh"].sum())
N["gse301379"]["mouse_cphigh_cart_total"] = int(lib.loc[["M0", "M5", "M10"], "cphigh_cart"].sum())

# gene ranks: rabbit-minus-mouse whole-tissue change, floor of days 5 and 10
P = pd.read_csv(RES / "gse301379_pseudobulk.tsv.gz", sep="\t", index_col=0)
cpm = P / P.sum() * 1e6
rank_rows = []
for eps in (1, 5):
    Lg = np.log2(cpm + eps)
    rd5 = Lg["R5"] - Lg[["R0a", "R0b"]].mean(axis=1)
    rd10 = Lg[["R10a", "R10b"]].mean(axis=1) - Lg[["R0a", "R0b"]].mean(axis=1)
    md5, md10 = Lg["M5"] - Lg["M0"], Lg["M10"] - Lg["M0"]
    el = (cpm[["R0a", "R0b", "R5", "R10a", "R10b"]].max(axis=1) >= 2) & (cpm[["M0", "M5", "M10"]].max(axis=1) >= 2)
    t = pd.DataFrame({"rabbit_d5": rd5, "rabbit_d10": rd10, "mouse_d5": md5, "mouse_d10": md10})[el]
    t["contrast_d5"] = t.rabbit_d5 - t.mouse_d5
    t["contrast_d10"] = t.rabbit_d10 - t.mouse_d10
    t["floor"] = t[["contrast_d5", "contrast_d10"]].min(axis=1)
    t["rank"] = t["floor"].rank(ascending=False, method="min").astype(int)
    t["eps"] = eps
    rank_rows.append(t.reset_index())
    N.setdefault("gene_rank", {})[f"eps{eps}"] = {
        "eligible": int(el.sum()), "cp_rank": int(t.loc["CP", "rank"]),
        "cp_rabbit_d5": r2(t.loc["CP", "rabbit_d5"]), "cp_rabbit_d10": r2(t.loc["CP", "rabbit_d10"]),
        "cp_mouse_d5": r2(t.loc["CP", "mouse_d5"]), "cp_mouse_d10": r2(t.loc["CP", "mouse_d10"]),
        "cp_floor": r2(t.loc["CP", "floor"]),
        "second_floor": r2(t["floor"].sort_values(ascending=False).iloc[1]),
        "second_gene": t["floor"].sort_values(ascending=False).index[1]}
R = pd.concat(rank_rows).sort_values(["eps", "rank", "gene"])
R.to_csv(RES / "gene_ranks.tsv", sep="\t", index=False, float_format="%.5g")

# ---- GSE182141: second Acomys / Mus ear series ----
g = pd.read_csv(RES / "gse182141_libraries.tsv", sep="\t")


def chg(col, eps=5):
    out = {}
    for sp, d in g.groupby("species"):
        d = d.set_index("day")
        out[sp] = {int(day): np.log2(d.loc[day, col] + eps) - np.log2(d.loc[0, col] + eps) for day in d.index if day}
    return pd.DataFrame(out)


cp = chg("cp_cpm_all")
mm = chg("mmp3_cpm_all")
N["gse182141"] = {
    "cp_change": {sp: {str(k): r2(v) for k, v in cp[sp].items()} for sp in ("Aco", "Mus")},
    "cp_aco_minus_mus": {str(k): r2(v) for k, v in (cp.Aco - cp.Mus).items()},
    "mmp3_change": {sp: {str(k): r2(v) for k, v in mm[sp].items()} for sp in ("Aco", "Mus")},
    "cart_cells_d0": {sp: int(g[(g.species == sp) & (g.day == 0)].cart_cells.iloc[0]) for sp in ("Aco", "Mus")},
    "cart_pct_d0": {sp: pct(g[(g.species == sp) & (g.day == 0)].cart_frac.iloc[0]) for sp in ("Aco", "Mus")},
    "cart_pct_max": pct(g.cart_frac.max()),
    "cphigh_max_per_library": int(g.cphigh.max()),
    "cphigh_total": int(g.cphigh.sum()),
    "libraries": int(len(g)),
    "cells_total": int(g.cells.sum()),
    "cp_cpm_all": {f"{r.species}{r.day}": r1(r.cp_cpm_all) for r in g.itertuples()},
}

# ---- GSE224433: day-15 healing ear ----
d15 = pd.read_csv(RES / "gse224433_groups.tsv", sep="\t")
sel = lambda grp, ct: d15[(d15.group == grp) & (d15.cell_type == ct)].iloc[0]
N["gse224433"] = {f"{grp}_{ct.replace(' ', '_')}": {"cells": int(sel(grp, ct).cells), "cp_cpm": r1(sel(grp, ct).cp_cpm)}
                  for grp in ("Aco_control", "Mus_control") for ct in ("Chondrocytes", "Fibroblasts", "Endothelium", "all")}
# drug- and growth-factor-treated groups of the same series (chondrocytes): FGFR inhibitor (AZD), ErbB2 inhibitor (TAK),
# ERK inhibitor (PD) in Acomys; FGF2 and NRG1 beads in Mus
N["gse224433"].update({f"{grp.replace('/', '_')}_Chondrocytes": {"cells": int(sel(grp, "Chondrocytes").cells),
                                                                 "cp_cpm": r1(sel(grp, "Chondrocytes").cp_cpm)}
                       for grp in ("Aco_AZD", "Aco_TAK", "Aco_PD", "Mus_Fgf/Nrg")})

# ---- McCabe proteomics ----
pw = pd.read_csv(RES / "protein_cp_by_week.tsv", sep="\t")
N["protein"] = {}
for r in pw.itertuples():
    N["protein"].setdefault(r.norm, {})[r.week] = {
        "interaction": r3(r.interaction), "interaction_2dp": r2(r.interaction), "aco_change": r2(r.aco_change),
        "mus_change": r2(r.mus_change), "loo_min": r2(r.loo_min), "loo_max": r2(r.loo_max),
        "n": [int(r.n_aco_uninj), int(r.n_aco_w), int(r.n_mus_uninj), int(r.n_mus_w)]}
pp = pd.read_csv(RES / "protein_plasma_w2.tsv", sep="\t").set_index("protein")
N["protein"]["plasma_controls_w2_median_all"] = {k: r2(v) for k, v in pp["w2_interaction_median_all"].items()}
N["protein"]["plasma_controls_aco_change"] = {k: r2(v) for k, v in pp["aco_change"].items()}
N["protein"]["plasma_controls_mus_change"] = {k: r2(v) for k, v in pp["mus_change"].items()}
single = pp["cp_w2_interaction_single_ref"].dropna()
N["protein"]["cp_single_ref_min"] = r2(single.min())
N["protein"]["cp_single_ref_max"] = r2(single.max())
N["protein"]["cp_single_ref_n"] = int(len(single))
ps = pd.read_csv(RES / "protein_summary.tsv", sep="\t", index_col=0)["value"]
N["protein"]["n_samples"] = int(ps["n_samples"])
w2 = pw[(pw.norm == "plasma9") & (pw.week == "W2")].iloc[0]
N["protein"]["n_w2_samples"] = int(w2.n_aco_uninj + w2.n_aco_w + w2.n_mus_uninj + w2.n_mus_w)
N["protein"]["n_proteins_all_samples"] = int(ps["n_proteins_all_samples"])
N["protein"]["cp_w2_rank_plasma9"] = int(ps["cp_w2_rank_plasma9"])
N["protein"]["cp_w2_rank_raw"] = int(ps["cp_w2_rank_raw"])
base = {k: float(ps[f"cp_median_intensity_{k}"]) for k in ("Aco_Uninj", "Mus_Uninj", "Aco_W2", "Mus_W2")}
N["protein"]["cp_median_intensity"] = {k: int(round(v)) for k, v in base.items()}
N["protein"]["mus_over_aco_uninj"] = int(round(base["Mus_Uninj"] / base["Aco_Uninj"]))
N["protein"]["mus_over_aco_w2"] = r1(base["Mus_W2"] / base["Aco_W2"])
N["protein"]["alb_entry_is_bovine"] = ps["alb_entry"] == "ALBU_BOVIN"
# spread of the uninjured spiny-mouse baseline, and the week-2 interaction with group medians in place of means
cs = pd.read_csv(RES / "protein_cp_samples.tsv", sep="\t")
med = cs.groupby(["species", "time"])["log2_cp_plasma9"].median()
au = cs[(cs.species == "Aco") & (cs.time == "Uninj")]["log2_cp_plasma9"]
N["protein"]["aco_uninj_range_plasma9"] = r1(au.max() - au.min())
N["protein"]["aco_uninj_n_above_w2_min"] = int((au >= cs[(cs.species == "Aco") & (cs.time == "W2")]["log2_cp_plasma9"].min()).sum())
N["protein"]["plasma9_w2_median_interaction"] = r1((med["Aco", "W2"] - med["Aco", "Uninj"]) - (med["Mus", "W2"] - med["Mus", "Uninj"]))

# ---- Gawriluk bulk ear RNA and back skin ----
gw = pd.read_csv(RES / "gawriluk_cp.tsv", sep="\t").set_index("sym")
gs = pd.read_csv(RES / "gawriluk_summary.tsv", sep="\t", index_col=0)["value"]
N["gawriluk"] = {"symbols": int(gs["symbols"])}
for sym in gw.index:
    x = gw.loc[sym]
    N["gawriluk"][sym] = {"rank_floor": int(x["rank_floor"]), "bit_score": int(x["Bit Score"]),
                          **{f"{s.lower()}_d{d}": r2(x[f"{s} D{d}"]) for s in ("Acomys", "Mus") for d in (5, 10, 15, 20)},
                          **{f"diff_d{d}": r2(x[f"diff_d{d}"]) for d in (5, 10, 15, 20)}}
bs = pd.read_csv(RES / "back_skin_cp.tsv", sep="\t").set_index("species")
N["back_skin"] = {sp: {"d7": r2(bs.loc[sp, "d7_log2_change"]), "d14": r2(bs.loc[sp, "d14_log2_change"]),
                       "n_control": int(bs.loc[sp, "n_control"]), "n_injured": int(bs.loc[sp, "n_injured"])}
                  for sp in bs.index}


def clean(o):
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (np.bool_, bool)):
        return bool(o)
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return float(o)
    return o


json.dump(clean(N), open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(clean(N), indent=1, sort_keys=True))
