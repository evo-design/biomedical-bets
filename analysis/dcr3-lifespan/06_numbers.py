#!/usr/bin/env python3
"""Step 06: collect every number shown on the page into numbers.json (rounding done here)."""
import json

import numpy as np
import pandas as pd
from scipy import stats

from lglib import A, RES

ENSG = "ENSG00000243509"
S = json.load(open(RES / "scan_summary.json"))
T = json.load(open(RES / "tnfrsf6b_summary.json"))
R = json.load(open(RES / "tnfrsf6b_refseq_summary.json"))
scan = pd.read_csv(RES / "scan_loss_primary.tsv.gz", sep="\t")
mod = pd.read_csv(RES / "tnfrsf6b_models.tsv", sep="\t")
ev = pd.read_csv(RES / "tnfrsf6b_events.tsv", sep="\t")
oc = pd.read_csv(RES / "tnfrsf6b_orders.tsv", sep="\t")
N = {}


def r(x, k=3):
    return float(round(float(x), k))


# genome-wide scan context
p = S["primary"]
N["scan_species"] = S["n_species"]
N["genes_tested"] = p["n_genes"]
N["n_sims"] = S["n_sims"]
N["lambda"] = r(S["primary_base"]["lam"], 3)
for q in ["05", "10", "25"]:
    N[f"neg_q{q}"] = p[f"neg_q{q}"]
row = scan[scan.ensg == ENSG].iloc[0]
neg = scan[scan.t < 0].sort_values("p", kind="mergesort").reset_index(drop=True)
N["scan_rank_neg"] = int(neg.index[neg.ensg == ENSG][0]) + 1
N["scan_n_neg"] = len(neg)
N["q_neg"] = r(row.q_neg, 3)
N["q_neg_u1"] = r(row.q_neg_u1, 3)
# inflation of the scan against the simulated-trait null, in both directions, and the other tail at TNFRSF6B's P
N["scan_obs_frac05_pct"] = r(100 * p["obs_frac05"], 1)
N["scan_null_fpr05_pct"] = r(100 * p["null_fpr05"], 1)
N["scan_n_pos_le_tnfrsf6b_p"] = int(((scan.t > 0) & (scan.p <= row.p)).sum())
N["genes_u1"] = S["u1"]["n_genes"]

# models
def m(tag):
    x = mod[mod.model == tag]
    if len(x) != 1:
        raise RuntimeError(f"model {tag!r} found {len(x)} times")
    return x.iloc[0]


def model_entry(tag, tdec=2):
    x = m(tag)
    d = dict(p=float(f"{x.p:.2g}"))  # P to two significant digits (small values are shown as a x 10^b)
    if not np.isnan(x.t):
        d["t"] = r(x.t, tdec)
    if not np.isnan(x.n):
        d["n"], d["n_lost"] = int(x.n), int(x.n_lost)
    if not np.isnan(x.beta):
        q = stats.t.ppf(0.975, x.df)   # t quantile on the model's residual degrees of freedom, as for its P value
        d["fold"] = r(10 ** x.beta, 3)
        d["fold_lo"] = r(10 ** (x.beta - q * x.se), 3)
        d["fold_hi"] = r(10 ** (x.beta + q * x.se), 3)
        d["pct_shorter"] = r(100 * (1 - 10 ** x.beta), 0)
        d["pct_shorter_lo"] = r(100 * (1 - 10 ** (x.beta + q * x.se)), 0)
        d["pct_shorter_hi"] = r(100 * (1 - 10 ** (x.beta - q * x.se)), 0)
    if not np.isnan(x.lam):
        d["lam"] = r(x.lam, 3)
    return {k: v for k, v in d.items() if v is not None}


TAGS = {"primary": "primary", "lambda_ml": "primary, lambda refitted", "lambda1": "Brownian motion (lambda 1)",
        "n50": "contig N50 >= 1 Mb", "no_rodents": "without rodents", "no_glires": "without rodents and lagomorphs",
        "rodents_only": "rodents only", "fmat": "plus female age at maturity", "captive": "captive records only",
        "ul": "uncertain losses counted as lost", "rate_base": "species with a substitution-rate value",
        "rate": "plus substitution rate", "zoo": "zoo life expectancy"}
N["models"] = {k: model_entry(v) for k, v in TAGS.items()}
N["loo_order_worst"] = dict(order=T["loo_order_worst"]["order"], p=r(T["loo_order_worst"]["p"], 4))
N["loo_event_worst_p"] = r(T["loo_event_worst_p"], 4)
N["rate_species"] = T["rate_species"]

# counts and events
for k in ["n_called", "n_lost", "n_intact", "lost_shorter", "intact_shorter", "rodents_called", "rodents_lost",
          "hystricognath_called", "hystricognath_lost", "nonhyst_rodents_called", "nonhyst_rodents_lost",
          "orders_with_loss", "events", "events_sharing_sister", "contrasts", "contrasts_pooled",
          "contrasts_sister_trimmed", "sister_lower", "zoo_species", "zoo_lost"]:
    N[k] = int(T[k])
N["lost_shorter_pct"] = r(100 * T["lost_shorter"] / T["n_lost"], 0)
N["intact_shorter_pct"] = r(100 * T["intact_shorter"] / T["n_intact"], 0)
N["median_ratio_lost"] = r(T["median_ratio_lost"], 2)
N["median_ratio_intact"] = r(T["median_ratio_intact"], 2)
N["event_sizes"] = [int(x) for x in T["event_sizes"]]
N["events_singletons"] = int(sum(x == 1 for x in T["event_sizes"]))
N["events_largest"] = int(max(T["event_sizes"]))
N["events_multi"] = int(sum(x > 1 for x in T["event_sizes"]))
N["sign_p"] = r(T["sign_p"], 3)
N["wilcoxon_p"] = r(T["wilcoxon_p"], 4)
N["orders_lost"] = {o: [int(c), int(l)] for o, c, l in zip(oc.order, oc.called, oc.lost) if l > 0}
N["largest_event_orders"] = ev.orders[0]

# RefSeq
for k in ["human_len", "lost_annotated", "lost_with_model", "lost_models_all_low_quality", "intact_annotated",
          "intact_with_model"]:
    N[f"refseq_{k}"] = int(R[k])
N["refseq_lost_model_species"] = R["lost_model_species"]
N["refseq_intact_with_model_pct"] = r(100 * R["intact_with_model"] / R["intact_annotated"], 0)

json.dump(N, open(A / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(N, indent=1))
