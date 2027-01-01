"""Step 6. Locus selection rule (descriptive).

Candidates: genes induced >= 32-fold (log2 ratio of medians >= 5) in SC-beta cells both in attacked grafts and in PBMC
co-culture (results/scislet_genomewide.tsv). Filters: resting adult beta-cell per-donor median <= 1 CPM in every group
without type 1 diabetes (results/adult_beta_gene_summary.tsv), and gnomAD v4.1 LOEUF (upper bound of the
loss-of-function observed/expected ratio, MANE Select transcript) >= 0.6. Ranked by graft induction.

Output: results/locus_selection.tsv (all candidates with each filter marked)
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
import pandas as pd

from common import DL, RES, log

W = pd.read_csv(RES / "scislet_genomewide.tsv", sep="\t", index_col=0)
S = pd.read_csv(RES / "adult_beta_gene_summary.tsv", sep="\t", index_col=0)
g = pd.read_csv(DL / "gnomad" / "gnomad.v4.1.constraint_metrics.tsv", sep="\t", low_memory=False)
g = g[g.mane_select.astype(str).str.lower() == "true"].drop_duplicates("gene").set_index("gene")

cand = W[W.graft_tested & W.cocult_tested & (W.log2_graft >= 5) & (W.log2_cocult >= 5)].copy()
groups = ["HPAP no diabetes", "HPAP autoantibody+", "T2D48 no diabetes", "T2D48 prediabetes", "T2D48 type 2 diabetes"]
med = S.reindex(cand.index)[[f"median_{k}" for k in groups]]
cand["adult_max_group_median"] = med.max(axis=1)
cand["adult_max_donor"] = S.reindex(cand.index)["max_non_t1d"]
cand["LOEUF"] = g.reindex(cand.index)["lof.oe_ci.upper"]
cand["quiet_at_rest"] = cand.adult_max_group_median <= 1
cand["lof_tolerant"] = cand.LOEUF >= 0.6
cand["passes"] = cand.quiet_at_rest & cand.lof_tolerant
cand = cand.sort_values("log2_graft", ascending=False, kind="mergesort")
cand["rank_among_passing"] = np.nan
cand.loc[cand.passes, "rank_among_passing"] = np.arange(1, int(cand.passes.sum()) + 1)
cols = ["graft_inf_median", "graft_ctl_median", "log2_graft", "graft_rank", "cocult_median", "alone_median",
        "log2_cocult", "adult_max_group_median", "adult_max_donor", "LOEUF", "quiet_at_rest", "lof_tolerant", "passes",
        "rank_among_passing"]
cand[cols].to_csv(RES / "locus_selection.tsv", sep="\t", float_format="%.5g")
with pd.option_context("display.width", 250, "display.max_rows", 200):
    log(cand[cols].round(3).to_string())
log("candidates", len(cand), "quiet", int(cand.quiet_at_rest.sum()), "passing", int(cand.passes.sum()))
log("DONE")
