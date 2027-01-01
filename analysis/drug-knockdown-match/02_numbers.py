#!/usr/bin/env python3
"""Step 02: summary tables, tests and numbers.json from the step-01 results.

Reads results/pair_context_dose.tsv, results/ceiling_directional.tsv, results/knockdowns.tsv,
results/annotated_targets.tsv and results/proteasome_vs_rpe1.tsv. Writes results/pairs.tsv, results/ceiling_pairs.tsv,
results/subsets.tsv and numbers.json. Single thread, seconds.
"""
import json
import os
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, wilcoxon, fisher_exact

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

HERE = Path(__file__).resolve().parent
TEST = os.environ.get("BB_TEST", "0") == "1"
RES = (DATA / "drug-knockdown-match" / "test") if TEST else (HERE / "results")
OUT = (RES / "numbers.json") if TEST else (HERE / "numbers.json")
SEED = 0
NBOOT = 2000
STRONG_KD = 100      # knockdowns with at least this many genes at FDR < 0.05
TOP = 0.05           # retrieval: annotated target in the top 5% of knockdowns
TOP1 = 0.01
HI = 0.30            # a connectivity score above this counts as a match (descriptive)
LABS = {"K562": "Weissman", "RPE1": "Weissman", "Jurkat": "Weissman", "HepG2": "Weissman", "HCT116": "Xaira",
        "H1": "Arc"}

pcd = pd.read_csv(RES / "pair_context_dose.tsv", sep="\t")
gd = pd.read_csv(RES / "ceiling_directional.tsv", sep="\t")
kd = pd.read_csv(RES / "knockdowns.tsv", sep="\t")
ann = pd.read_csv(RES / "annotated_targets.tsv", sep="\t")
prot = pd.read_csv(RES / "proteasome_vs_rpe1.tsv", sep="\t")
nsig = kd.set_index(["context", "target"]).n_sig.to_dict()
ntar = ann.drop_duplicates("drug").set_index("drug").n_targets.to_dict()

N = {}


def put(k, v, nd=None):
    if isinstance(v, (np.floating, float)):
        v = float(v)
        if nd is not None:
            v = round(v, nd)
    elif isinstance(v, (np.integer,)):
        v = int(v)
    N[k] = v


def pfmt(p):
    """p-value rounded to two significant digits."""
    return float(f"{p:.2g}")


# ------------------------------------------------------------------ drug-target pairs
put("n_pcd_rows_unscored", int((~np.isfinite(pcd.score)).sum()))
pcd = pcd[np.isfinite(pcd.score)].copy()   # a query with < 5 genes in the shared universe is not scored
pcd["kd_nsig"] = [nsig[(c, t)] for c, t in zip(pcd.context, pcd.target)]
agg = dict(score=("score", "median"), frac_rank=("frac_rank", "median"), bg=("bg_median", "median"),
           rand_score=("rand_score", "median"), rand_frac_rank=("rand_frac_rank", "median"),
           n_cand=("n_cand", "median"), drug_genes=("drug_n_genes_05", "max"), n_doses=("dose", "nunique"))
pc = pcd.groupby(["drug", "target", "context"]).agg(**agg).reset_index()
pc["kd_nsig"] = [nsig[(c, t)] for c, t in zip(pc.context, pc.target)]
pairs = pc.groupby(["drug", "target"]).agg(
    score=("score", "median"), frac_rank=("frac_rank", "median"), bg=("bg", "median"),
    rand_score=("rand_score", "median"), rand_frac_rank=("rand_frac_rank", "median"),
    n_contexts=("context", "nunique"), contexts=("context", lambda x: ",".join(sorted(x))),
    kd_nsig_max=("kd_nsig", "max")).reset_index()
pairs["n_targets"] = pairs.drug.map(ntar)
pairs = pairs.sort_values(["drug", "target"]).reset_index(drop=True)

# ------------------------------------------------------------------ knockdown ceiling (symmetric pairs)
gd["key"] = [tuple(sorted((a, b))) for a, b in zip(gd.query_context, gd.ref_context)]
gs = gd.groupby(["target", "key"]).agg(score=("score", "mean"), frac_rank=("frac_rank", "median"),
                                       n_dir=("score", "count")).reset_index()
gs = gs[np.isfinite(gs.score)].copy()
gs["ctx_a"] = [k[0] for k in gs.key]
gs["ctx_b"] = [k[1] for k in gs.key]
gs["cross_lab"] = [LABS[a] != LABS[b] for a, b in zip(gs.ctx_a, gs.ctx_b)]
gs["kd_nsig_min"] = [min(nsig[(a, t)], nsig[(b, t)]) for a, b, t in zip(gs.ctx_a, gs.ctx_b, gs.target)]
gs = gs.drop(columns="key").sort_values(["target", "ctx_a", "ctx_b"]).reset_index(drop=True)

pairs.to_csv(RES / "pairs.tsv", sep="\t", index=False, float_format="%.6g")
pc.to_csv(RES / "pair_context.tsv", sep="\t", index=False, float_format="%.6g")
gs.to_csv(RES / "ceiling_pairs.tsv", sep="\t", index=False, float_format="%.6g")

d = pairs.score.dropna().to_numpy()
g = gs.score.dropna().to_numpy()
put("n_annotated_drugs", ann.drug.nunique())
put("n_annotated_pairs", len(ann))
put("n_pairs", len(d))
put("n_pair_drugs", pairs.drug.nunique())
put("n_pair_targets", pairs.target.nunique())
put("n_pair_context_rows", len(pc))
put("n_ceiling_pairs", len(g))
put("n_ceiling_targets", gs.target.nunique())
put("n_ceiling_directional", int(np.isfinite(gd.frac_rank).sum()))
put("n_ceiling_one_direction", int((gs.n_dir == 1).sum()))  # pairs scoreable in one direction only
put("n_ceiling_one_direction_crosslab", int(((gs.n_dir == 1) & gs.cross_lab).sum()))
put("drug_median", np.median(d), 3)
put("drug_q1", np.percentile(d, 25), 3)
put("drug_q3", np.percentile(d, 75), 3)
put("drug_frac_neg", np.mean(d < 0), 3)
put("drug_frac_hi", np.mean(d > HI), 3)
put("ceiling_median", np.median(g), 3)
put("ceiling_q1", np.percentile(g, 25), 3)
put("ceiling_q3", np.percentile(g, 75), 3)
put("ceiling_frac_hi", np.mean(g > HI), 3)
put("ceiling_frac_neg", np.mean(g < 0), 3)
put("mwu_p", pfmt(mannwhitneyu(d, g, alternative="two-sided").pvalue))
rng = np.random.default_rng(SEED)
boot = np.array([np.median(rng.choice(g, g.size)) - np.median(rng.choice(d, d.size)) for _ in range(NBOOT)])
put("gap_median", np.median(g) - np.median(d), 3)
put("gap_ci_lo", np.percentile(boot, 2.5), 3)
put("gap_ci_hi", np.percentile(boot, 97.5), 3)
put("drug_over_ceiling", np.median(d) / np.median(g), 3)

# background: score against the annotated target versus the median score against all knockdowns
ok = pairs.dropna(subset=["score", "bg"])
put("drug_bg_median", ok.bg.median(), 3)
put("drug_minus_bg_median", (ok.score - ok.bg).median(), 3)
put("drug_vs_bg_p", pfmt(wilcoxon(ok.score - ok.bg).pvalue))
put("rand_score_median", pairs.rand_score.median(), 3)

# target-level paired comparison
tdrug = pairs.groupby("target").score.median()
tgen = gs.groupby("target").score.median()
both = tdrug.index.intersection(tgen.index)
put("n_targets_both", len(both))
put("target_drug_median", tdrug[both].median(), 3)
put("target_ceiling_median", tgen[both].median(), 3)
put("target_wilcoxon_p", pfmt(wilcoxon(tgen[both] - tdrug[both]).pvalue))
put("targets_drug_below_ceiling", int((tdrug[both] < tgen[both]).sum()))

# ------------------------------------------------------------------ retrieval
fr = pairs.frac_rank.dropna()
gfr = gd.frac_rank.dropna()
rfr = pairs.rand_frac_rank.dropna()
put("drug_rank_median", fr.median(), 3)
put("drug_top5_n", int((fr <= TOP).sum()))
put("drug_top5_frac", np.mean(fr <= TOP), 3)
put("drug_top1_n", int((fr <= TOP1).sum()))
put("rand_rank_median", rfr.median(), 3)
put("rand_top5_n", int((rfr <= TOP).sum()))
put("rand_top5_frac", np.mean(rfr <= TOP), 3)
put("ceiling_rank_median", gfr.median(), 3)
put("ceiling_top5_n", int((gfr <= TOP).sum()))
put("ceiling_top5_frac", np.mean(gfr <= TOP), 3)
put("ceiling_top1_frac", np.mean(gfr <= TOP1), 3)
tab = [[int((fr <= TOP).sum()), int((fr > TOP).sum())], [int((gfr <= TOP).sum()), int((gfr > TOP).sum())]]
put("top5_fisher_p", pfmt(fisher_exact(tab).pvalue))
put("drug_vs_rand_rank_p", pfmt(wilcoxon(pairs.dropna(subset=["frac_rank", "rand_frac_rank"]).frac_rank
                                         - pairs.dropna(subset=["frac_rank", "rand_frac_rank"]).rand_frac_rank).pvalue))

# pairs whose annotated target ranks in the top 1% (median over doses and contexts)
top = pairs[pairs.frac_rank <= TOP1].sort_values("frac_rank")
N["top1_pairs"] = [f"{a} | {b}" for a, b in zip(top.drug, top.target)]
top5 = pairs[pairs.frac_rank <= TOP].sort_values("frac_rank")
N["top5_pairs"] = [f"{a} | {b}" for a, b in zip(top5.drug, top5.target)]

# ------------------------------------------------------------------ subsets
rows = []


def subset(name, dd, gg=None):
    dd = np.asarray(dd, dtype=float); dd = dd[np.isfinite(dd)]
    r = dict(subset=name, n_drug=len(dd), drug_median=np.median(dd) if len(dd) else np.nan)
    if gg is not None:
        gg = np.asarray(gg, dtype=float); gg = gg[np.isfinite(gg)]
        r.update(n_ceiling=len(gg), ceiling_median=np.median(gg) if len(gg) else np.nan,
                 p=mannwhitneyu(dd, gg).pvalue if len(dd) and len(gg) else np.nan)
    rows.append(r)
    return r


subset("all pairs", d, g)
r = subset("single-target drugs", pairs[pairs.n_targets == 1].score, g)
put("single_n", r["n_drug"]); put("single_median", r["drug_median"], 3); put("single_p", pfmt(r["p"]))
put("single_top5_n", int((pairs[pairs.n_targets == 1].frac_rank <= TOP).sum()))
put("single_n_drugs", pairs[pairs.n_targets == 1].drug.nunique())
# strong knockdowns: contexts where the target's knockdown has >= STRONG_KD genes at FDR < 0.05
sp = pc[pc.kd_nsig >= STRONG_KD].groupby(["drug", "target"]).score.median()
r = subset("strong knockdowns", sp, gs[gs.kd_nsig_min >= STRONG_KD].score)
put("strong_n", r["n_drug"]); put("strong_median", r["drug_median"], 3)
put("strong_ceiling_n", r["n_ceiling"]); put("strong_ceiling_median", r["ceiling_median"], 3)
# reproducible drug responses: drug-dose conditions in the top third of all Tahoe conditions by split-half r
acty = pd.read_csv(RES / "tahoe_activity.tsv", sep="\t")
cut = float(np.nanpercentile(acty.split_half_r, 100 * 2 / 3))
put("rep_cut", cut, 2)
put("rep_median_all_conditions", float(np.nanmedian(acty.split_half_r)), 2)
act = pcd[pcd.drug_split_half_r >= cut].groupby(["drug", "target", "context"]).score.median()
act = act.groupby(["drug", "target"]).median()
r = subset("reproducible drug responses", act, g)
put("active_n", r["n_drug"]); put("active_median", r["drug_median"], 3); put("active_p", pfmt(r["p"]))
actr = pcd[pcd.drug_split_half_r >= cut].groupby(["drug", "target", "context"]).frac_rank.median()
actr = actr.groupby(["drug", "target"]).median()
put("active_top5_n", int((actr <= TOP).sum()))
put("active_rank_median", float(actr.median()), 3)
put("pair_split_half_median", float(pairs.merge(pcd.groupby(["drug", "target"]).drug_split_half_r.max().rename("r")
                                                .reset_index()).r.median()), 2)
# cross-laboratory ceiling
r = subset("cross-laboratory ceiling", d, gs[gs.cross_lab].score)
put("crosslab_n", r["n_ceiling"]); put("crosslab_median", r["ceiling_median"], 3); put("crosslab_p", pfmt(r["p"]))
r = subset("same-laboratory ceiling", d, gs[~gs.cross_lab].score)
put("samelab_n", r["n_ceiling"]); put("samelab_median", r["ceiling_median"], 3)
# same line: Tahoe HepG2/C3A against Nadig HepG2
hep = pc[pc.context == "HepG2"]
r = subset("same line (HepG2)", hep.score, gs[(gs.ctx_a == "HepG2") | (gs.ctx_b == "HepG2")].score)
put("hepg2_n", r["n_drug"]); put("hepg2_median", r["drug_median"], 3)
put("hepg2_ceiling_n", r["n_ceiling"]); put("hepg2_ceiling_median", r["ceiling_median"], 3)
put("hepg2_top5_n", int((hep.frac_rank <= TOP).sum()))
# per context (drug rows per context; ceiling pairs touching the context)
for c in ["K562", "RPE1", "Jurkat", "HepG2", "HCT116", "H1"]:
    sub = pc[pc.context == c]
    gsub = gs[(gs.ctx_a == c) | (gs.ctx_b == c)]
    rows.append(dict(subset=f"context {c}", n_drug=len(sub), drug_median=sub.score.median(),
                     n_ceiling=len(gsub), ceiling_median=gsub.score.median(), p=np.nan))
    put(f"ctx_{c}_n", len(sub)); put(f"ctx_{c}_median", sub.score.median(), 3)
    put(f"ctx_{c}_top5_n", int((sub.frac_rank <= TOP).sum()))
pd.DataFrame(rows).to_csv(RES / "subsets.tsv", sep="\t", index=False, float_format="%.6g")

# ------------------------------------------------------------------ proteasome inhibitors against RPE1 knockdowns
for drug in sorted(prot.drug.unique()):
    for dose in sorted(prot[prot.drug == drug].dose.unique(), key=lambda s: float(s.replace("uM", ""))):
        s = prot[(prot.drug == drug) & (prot.dose == dose)]
        k = s[s.knockdown == "PSMB5"]
        tag = re.sub(r"[^a-z0-9]+", "_", drug.lower()).strip("_") + "_" + dose.replace("uM", "").replace(".", "p")
        if len(k):
            put(f"{tag}_psmb5_rank", float(k["rank"].iloc[0]))
            put(f"{tag}_psmb5_score", float(k.score.iloc[0]), 2)
        put(f"{tag}_n_cand", int(s.n_cand.iloc[0]))
        top10 = s.sort_values("rank").head(10).knockdown
        put(f"{tag}_top10_psm", int(top10.str.startswith("PSM").sum()))
for nm, t in [("Selinexor", "XPO1"), ("Bortezomib", "PSMB5"), ("Ixazomib", "PSMB5"), ("Ixazomib citrate", "PSMB5"),
              ("Pitavastatin (Calcium)", "HMGCR"), ("Pravastatin (sodium)", "HMGCR")]:
    r = pairs[(pairs.drug == nm) & (pairs.target == t)]
    tag = re.sub(r"[^a-z0-9]+", "_", nm.lower()).strip("_") + "_" + t.lower()
    if len(r):
        put(f"{tag}_score", r.score.iloc[0], 2)
        put(f"{tag}_frac_rank", r.frac_rank.iloc[0], 3)
        N[f"{tag}_contexts"] = r.contexts.iloc[0]
        put(f"{tag}_split_half_r", float(pcd[(pcd.drug == nm) & (pcd.target == t)].drug_split_half_r.max()), 2)

# mTOR inhibitors against MTOR knockdown (direct, potent inhibitors of one kinase)
mt = pairs[pairs.target == "MTOR"].dropna(subset=["score"])
put("mtor_n", len(mt)); put("mtor_rank_median", mt.frac_rank.median(), 3)
put("mtor_top5_n", int((mt.frac_rank <= TOP).sum())); put("mtor_score_median", mt.score.median(), 2)
put("mtor_bg_median", mt.bg.median(), 2)
# selinexor in each context
for c in ["HepG2", "K562", "RPE1"]:
    r = pc[(pc.drug == "Selinexor") & (pc.target == "XPO1") & (pc.context == c)]
    if len(r):
        put(f"selinexor_xpo1_{c}_frac_rank", r.frac_rank.iloc[0], 3)
        put(f"selinexor_xpo1_{c}_bg", r.bg.iloc[0], 2)

step = json.load(open(RES / "step01.json"))
put("n_crc_lines", len(step["linesets"]["crc"]))
put("n_tahoe_lines", len(step["linesets"]["all"]))
put("n_tahoe_conditions", step["n_perts"])

# ------------------------------------------------------------------ knockdown inventory
k2 = kd[kd.scoreable & kd.on_target]
for c in ["K562", "RPE1", "Jurkat", "HepG2", "HCT116", "H1"]:
    put(f"kd_{c}_scoreable", int(kd[(kd.context == c) & kd.scoreable].shape[0]))
    put(f"kd_{c}_eligible", int(k2[k2.context == c].shape[0]))
put("kd_total_eligible", len(k2))

json.dump(N, open(OUT, "w"), indent=1, sort_keys=True)
print(json.dumps(N, indent=1, sort_keys=True))
