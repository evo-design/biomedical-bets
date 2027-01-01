"""Collect every number shown on the page into numbers.json (from results/)."""
import json

import pandas as pd
from scipy import stats

from common import HERE, RES

r1 = lambda x: round(float(x), 1)  # noqa: E731
r2 = lambda x: round(float(x), 2)  # noqa: E731

lay = json.load(open(RES / "layout.json"))
ac = json.load(open(RES / "array_clock.json"))
rr = json.load(open(RES / "rrbs.json"))
cp = json.load(open(RES / "compare.json"))
POLS = ["hyper", "hypo", "all"]


def rng_(d, keys=POLS, f=r1):
    v = [d[k] for k in keys]
    return {"min": f(min(v)), "max": f(max(v)), "values": [f(x) for x in v]}


def prange(d, keys=POLS):
    v = [d[f"p_{k}"] for k in keys]
    return {"min": float(min(v)), "max": float(max(v))}


C = ac["contrasts"]
contr = {}
for name, key in [("oldhet_oldiso_asrun", "OldHet-OldIso (separate chips)"),
                  ("oldrec_withinA", "OldHetRec-OldIsoRec (chip A)"),
                  ("oldrec_all", "OldHetRec-OldIsoRec (all)"),
                  ("younghet_youngiso_acc_asrun", "YoungHet-YoungIso (separate chips)"),
                  ("younghet_younghetrec_acc_chipC", "YoungHet-YoungHetRec acc (chip C)"),
                  ("short_oldhet_oldiso", "ST_OldHet-ST_OldIso (balanced)"),
                  ("short_control", "ST_OldIso-ST_YoungIso (control)")]:
    contr[name] = {**rng_(C[key]), "p": prange(C[key]), "n1": C[key]["n1"], "n0": C[key]["n0"]}
# detached minus attached young isochronic livers, age acceleration as run (chip B against chips D and B)
pr = pd.read_csv(RES / "array_predictions.tsv", sep="\t")
yir = {}
for pol in POLS:
    acc = pr[f"pred_{pol}"] - pr.chron_months
    x, y = acc[pr.group == "YoungIsoRec"].values, acc[pr.group == "YoungIso"].values
    yir[pol] = float(x.mean() - y.mean())
    yir[f"p_{pol}"] = float(stats.ttest_ind(x, y, equal_var=False).pvalue)
contr["youngisorec_youngiso_acc_asrun"] = {**rng_(yir), "p": prange(yir), "n1": int(len(x)), "n0": int(len(y))}
adj = {}
for k, v in ac["chip_adjusted"].items():
    if k == "chip_coefs":
        continue
    adj[k] = {"est": rng_({p: v[p]["est"] for p in POLS}),
              "p": {"min": float(min(v[p]["p"] for p in POLS)), "max": float(max(v[p]["p"] for p in POLS))}}
stF = {"min": r2(min(ac["short_term_chip_F"][p]["p"] for p in POLS)),
       "max": r2(max(ac["short_term_chip_F"][p]["p"] for p in POLS))}
cv = {"r": rng_({p: ac["cv"][p]["r"] for p in POLS}, f=lambda x: round(float(x), 3))}

ms = cp["measures"]
gap = {}
for k in ["OldHet-OldIso", "OldHetRec-OldIsoRec", "YoungHet-YoungIso", "old_attached_detached_ratio"]:
    rv = [cp["rrbs"][m][k] for m in ms]
    gap[k] = {"array": r2(cp["array"][k]), "rrbs_min": r2(min(rv)), "rrbs_max": r2(max(rv)),
              "rrbs": {m: r2(cp["rrbs"][m][k]) for m in ms},
              "diff": {m: {"est": r2(cp["diff"][m][k]["est"]), "lo": r2(cp["diff"][m][k]["lo"]),
                           "hi": r2(cp["diff"][m][k]["hi"]), "p": round(cp["diff"][m][k]["p"], 3)} for m in ms},
              "ci_excludes_zero": [m for m in ms if cp["diff"][m][k]["lo"] > 0 or cp["diff"][m][k]["hi"] < 0],
              "array_chip_adjusted": r2(cp["array_chip_adjusted"][k]),
              "diff_chip_adjusted": {m: {"est": r2(cp["diff_chip_adjusted"][m][k]["est"]),
                                         "lo": r2(cp["diff_chip_adjusted"][m][k]["lo"]),
                                         "hi": r2(cp["diff_chip_adjusted"][m][k]["hi"]),
                                         "p": round(cp["diff_chip_adjusted"][m][k]["p"], 3)} for m in ms},
              "ci_excludes_zero_chip_adjusted": [m for m in ms if cp["diff_chip_adjusted"][m][k]["lo"] > 0
                                                 or cp["diff_chip_adjusted"][m][k]["hi"] < 0]}
N = {"layout": {k: lay[k] for k in ("n_samples", "n_liver", "n_long", "n_short", "n_chips_liver", "values_match_idat",
                                    "short_chips", "shared_chips", "crosstab", "chron_months", "tissues", "cpgs_compared")},
     "array": {"train_n": ac["train_n"], "overlap_removed": ac["overlap_removed"], "train_cpgs": ac["train_cpgs"],
               "cv": cv, "contrasts": contr, "chip_adjusted": adj, "short_term_chip_F_p": stF},
     "rrbs": {"samples": rr["samples"], "lanes": rr["lanes"], "every_group_on_every_lane": rr["every_group_on_every_lane"],
              "auc": {k: round(v, 3) for k, v in rr["auc_iso_old_vs_young"].items()}, "passing": rr["passing"],
              "r3_cpgs": rr["r3_cpgs"], "clock_cpgs": {k: v["cpgs"] for k, v in rr["clocks"].items()}},
     "compare": {"matched_mice": cp["matched_mice"], "gap_units": gap, "bootstrap_draws": 2000},
     "params": {"top_cpgs_array": 2500, "folds": 5, "rrbs_min_cov_clock": 5, "rrbs_min_cov_signature": 10,
                "rrbs_signature_cpgs": 3000, "rrbs_signature_share": 0.9, "auc_pass": 0.9, "seeds": 3, "ci_level": 95}}
json.dump(N, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(N, indent=1, sort_keys=True)[:5000])
