"""Collect the scan runs: hits left after leaving out each species or changing the tree, the carriers of the base
hits, and the permulation null.

Outputs: results/runs_table.tsv, results/scan_summary.json.
"""
import glob
import json

import numpy as np
import pandas as pd

from common import BOW, EGL, P_HIT, RES, WORK

expected = [l.split()[0] for l in open(WORK / "scan_runs.txt") if l.strip()]
have = {f.split("/")[-1].replace("_summary.tsv", "") for f in glob.glob(str(RES / "runs" / "*_summary.tsv"))}
assert set(expected) <= have, f"missing scan runs: {sorted(set(expected) - have)}"
runs = pd.concat([pd.read_csv(f, sep="\t") for f in sorted(glob.glob(str(RES / "runs" / "*_summary.tsv")))])
base = runs[runs.run == "base"].iloc[0]
runs["LL_removed"] = base.LL - runs.LL
runs["SL_removed"] = base.SL - runs.SL
runs["p1e4_removed_frac"] = 1 - runs.n_p1e4 / base.n_p1e4
tr = pd.read_csv(RES / "scan_traits.tsv", sep="\t").set_index("species")
runs["LR_left_out"] = [tr.LR.get(e, np.nan) if e != "none" and "," not in e else np.nan for e in runs.exclude]
runs = runs.sort_values("LL")
runs.to_csv(RES / "runs_table.tsv", sep="\t", index=False)

ll = pd.read_csv(RES / "base_LL_hits.tsv.gz", sep="\t")
sl = pd.read_csv(RES / "base_SL_hits.tsv.gz", sep="\t")
llc = ll.carriers.str.split(",")
slc = sl.carriers.str.split(",")
bow = llc.apply(lambda c: BOW in c)
pc = pd.read_csv(RES / "permulation_counts.tsv", sep="\t")
single = runs[runs.run.str.startswith("no_")]
top = single.sort_values("LL_removed", ascending=False).iloc[0]
r = runs.set_index("run")
out = dict(
    ntests=int(base.ntests), n_p1e4=int(base.n_p1e4), LL=int(base.LL), SL=int(base.SL),
    LL_with_bowhead=int(base.LL_with_bowhead), LL_classB=int(base.LL_classB),
    LL_classB_with_bowhead=int((ll.classB & bow).sum()), LL_with_human=int(base.LL_with_human),
    LL_bowhead_with_right_whale=int((bow & llc.apply(lambda c: EGL in c)).sum()),
    LL_bowhead_median_carriers=float(ll[bow].nX.median()), LL_bowhead_doubletons=int((ll[bow].nX == 2).sum()),
    SL_with_right_whale=int(base.SL_with_right_whale), SL_with_bowhead=int(base.SL_with_bowhead),
    nobow=dict(r.loc["nobow", ["n_p1e4", "LL", "SL", "LL_with_human", "LL_classB", "p1e4_removed_frac"]]),
    noEgl=dict(r.loc["noEgl", ["n_p1e4", "LL", "SL", "LL_with_bowhead", "p1e4_removed_frac"]]),
    nobow_nohuman=dict(r.loc["nobow_nohuman", ["n_p1e4", "LL", "SL"]]),
    proxyfull=dict(r.loc["proxyfull", ["n_p1e4", "LL", "SL", "LL_with_bowhead", "SL_with_right_whale"]]),
    equal=dict(r.loc["equal", ["n_p1e4", "LL", "SL", "LL_with_bowhead"]]),
    next_species=top.exclude, next_species_LL_removed=int(top.LL_removed), next_species_LR=float(top.LR_left_out),
    n_single_species_runs=int(len(single)),
    perm=dict(n=int(len(pc)), LL_mean=float(pc.LL.mean()), LL_sd=float(pc.LL.std()), LL_median=float(pc.LL.median()),
              LL_frac_ge_obs=float((pc.LL >= base.LL).mean()), SL_mean=float(pc.SL.mean()),
              SL_frac_ge_obs=float((pc.SL >= base.SL).mean()), p1e4_mean=float(pc.n_p1e4.mean()),
              p1e4_frac_ge_obs=float((pc.n_p1e4 >= base.n_p1e4).mean())))
eq = pd.read_csv(WORK / "scans" / "equal_t3.tsv.gz", sep="\t")
eq = eq[(eq.p < P_HIT) & (eq.beta > 0) & (eq.nLLgroups_np >= 2)]
cc = eq.carriers.str.split(",").explode().value_counts()
assert len(eq) == out["equal"]["LL"]
out["equal_top_carriers"] = [[s, int(n)] for s, n in cc.head(5).items()]
json.dump(out, open(RES / "scan_summary.json", "w"), indent=1, default=lambda x: x.item() if hasattr(x, "item") else str(x))
print(runs[["run", "tree", "n_p1e4", "LL", "LL_with_bowhead", "LL_with_human", "SL", "LL_removed", "p1e4_removed_frac"]].to_string(index=False))
print(json.dumps(out, indent=1, default=lambda x: x.item() if hasattr(x, "item") else str(x)))
