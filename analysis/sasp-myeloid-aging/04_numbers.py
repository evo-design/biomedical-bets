"""Step 04: merge the per-step numbers into numbers.json and add derived values quoted on the page."""
import json

import numpy as np
import pandas as pd

from common import HERE, MIN_SAMPLES, MYELOID_SHARE_MIN, PSEUDO, PSEUDO_ALT, RESULTS, T_RISE, TS_GENE_SHARE, TS_MIN_CELLS

n = {}
for fn in ["numbers_02.json", "numbers_03.json"]:
    n.update(json.load(open(RESULTS / fn)))
n["ts_SenMayo_nonmyeloid_share_pct"] = round(100 - n["ts_SenMayo_myeloid_share_pct"], 1)
n["ts_SenMayo_myeloid_enrichment"] = round(n["ts_SenMayo_myeloid_share_pct"] / n["ts_myeloid_cellfrac_pct"], 1)
n["SenMayo_n_rise_reduced"] = n["SenMayo_n_rise"] - n["SenMayo_n_still_rise"]
# points of Fig. 1A outside the plotted range (-50% to 150%), drawn at the limits
res = pd.read_csv(RESULTS / "gtex_attenuation_per_tissue.tsv", sep="\t")
res = res[np.isclose(res.pseudocount, PSEUDO) & (res.t_base > T_RISE)]
n["fig1a_n_points"] = int(len(res))
n["fig1a_x_min_pct"], n["fig1a_x_max_pct"] = -50, 150
n.update({"param_t_rise": T_RISE, "param_min_samples": MIN_SAMPLES, "param_pseudocount": PSEUDO,
          "param_pseudocount_alt": PSEUDO_ALT, "param_ts_min_cells": TS_MIN_CELLS,
          "param_myeloid_share_min_pct": round(100 * MYELOID_SHARE_MIN)})
n["fig1a_n_clipped"] = int(((res.att_myeloid < n["fig1a_x_min_pct"]) | (res.att_myeloid > n["fig1a_x_max_pct"])).sum())
# each metric's median above covers the tissues where that metric rose; the same comparisons on matched tissues, where
# both metrics rose (base t > T_RISE)
allres = pd.read_csv(RESULTS / "gtex_attenuation_per_tissue.tsv", sep="\t")
allres = allres[np.isclose(allres.pseudocount, PSEUDO)]
att = allres.pivot(index="tissue", columns="metric", values="att_myeloid")
tb = allres.pivot(index="tissue", columns="metric", values="t_base")
for a, b in [("SenMayo", "CDKN2A"), ("SenMayo", "CDKN1A"), ("SenMayo_nonmyeloid", "CDKN2A"),
             ("SenMayo_low_myeloid_corr", "CDKN2A")]:
    both = tb.index[(tb[a] > T_RISE) & (tb[b] > T_RISE)]
    n[f"matched_{a}_vs_{b}_n"] = int(len(both))
    n[f"matched_{a}_vs_{b}_att_{a}"] = round(float(att.loc[both, a].median()), 1)
    n[f"matched_{a}_vs_{b}_att_{b}"] = round(float(att.loc[both, b].median()), 1)
# Tabula Sapiens myeloid share of the transcripts of each myeloid-expressed gene, and of the retained genes that come
# closest to the threshold (at least 30%)
gm = pd.read_csv(TS_GENE_SHARE, sep="\t")
me = gm.myeloid_expressed.astype(bool)
n["ts_myeloid_expressed_gene_share_pct"] = {g: round(100 * float(v), 1) for g, v in
                                            zip(gm.gene[me], gm.median_myeloid_share[me])}
n["ts_kept_gene_myeloid_share_pct"] = {g: round(100 * float(v), 1) for g, v in
                                       zip(gm.gene[~me], gm.median_myeloid_share[~me]) if v >= 0.3}

with open(HERE / "numbers.json", "w") as fh:
    json.dump(n, fh, indent=1, sort_keys=True)
    fh.write("\n")
print(f"numbers.json: {len(n)} values")
