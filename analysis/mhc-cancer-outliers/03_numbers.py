#!/usr/bin/env python3
"""Step 03: collect the values shown on the page into numbers.json (from results/)."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
rd = lambda f: pd.read_csv(RES / f, sep="\t")
out = json.loads((RES / "numbers_02.json").read_text())
NMR, MARA = "Heterocephalus_glaber", "Dolichotis_patagonum"

# every model: slope, SE, P, lambda, n, and 95% interval
m = rd("models.tsv")
for _, r in m.iterrows():
    k = r.model if r.method == "REML" else f"{r.model}_ml"
    out[f"{k}_n"] = int(r.n)
    out[f"{k}_lam"] = float(r.lam)
    out[f"{k}_beta"] = float(r.beta)
    out[f"{k}_se"] = float(r.se)
    out[f"{k}_p"] = float(r.p)
    out[f"{k}_lo95"] = float(r.beta - 1.96 * r.se)
    out[f"{k}_hi95"] = float(r.beta + 1.96 * r.se)
out["cmr_slope_shrink_pct"] = 100 * (1 - out["cmr_incl_beta"] / out["cmr_excl_beta"])
out["icm_slope_shrink_pct"] = 100 * (1 - out["icm_incl_beta"] / out["icm_excl_beta"])

# leave one species out, both samples
for tag in ("incl", "excl"):
    lo = rd(f"loo_{tag}.tsv")
    out[f"loo_{tag}_n_fits"] = int(len(lo))
    out[f"loo_{tag}_n_p05"] = int((lo.p < 0.05).sum())
    out[f"loo_{tag}_max_p"] = float(lo.p.max())
    out[f"loo_{tag}_min_p"] = float(lo.p.min())
    rest = lo[~lo.dropped.isin([NMR, MARA])]
    out[f"loo_{tag}_rest_min_p"] = float(rest.p.min())
    out[f"loo_{tag}_rest_max_p"] = float(rest.p.max())
    out[f"loo_{tag}_rest_min_p_species"] = str(rest.sort_values("p").dropped.iloc[0])
lo = rd("loo_incl.tsv").set_index("dropped")
out["loo_incl_drop_mara_p"] = float(lo.loc[MARA, "p"])
out["loo_incl_drop_nmr_p"] = float(lo.loc[NMR, "p"])
out["loo_incl_p05_species"] = sorted(lo.index[lo.p < 0.05].tolist())

# duplication fraction
du = rd("dupfrac.tsv")
out["dup_n_assemblies"] = int(len(du))
out["dup_threshold"] = 0.15
out["dup_n_above"] = int((du.dup_frac > 0.15).sum())
out["dup_median"] = float(du.dup_frac.median())
out["mara_dup_rank_desc"] = int(du.dup_frac.rank(ascending=False, method="min")[du.Species == MARA].iloc[0])
out["mara_contig_n50_kb"] = out["mara_contig_n50"] / 1000
out["nmr_contig_n50_kb"] = out["nmr_contig_n50"] / 1000
out["nmr_cmr_pct"] = 100 * out["nmr_cmr"]
out["mara_cmr_pct"] = 100 * out["mara_cmr"]
out["median_cmr_pct"] = 100 * out["median_cmr"]
out["mara_dup_frac_pct"] = 100 * out["mara_dup_frac"]
out["nmr_dup_frac_pct"] = 100 * out["nmr_dup_frac"]

# what the duplicated share tracks besides assembly errors: contiguity, closeness to the human reference
md = rd("mhc_dup.tsv")
assert len(md) == out["dup_n_assemblies"] == out["spearman_mhc_dup_n"]
out["dup_n_in_cmr_fit"] = int(md.in_cmr_fit.sum())
out["dup_n_not_in_cmr_fit"] = int((md.in_cmr_fit == 0).sum())
out["dup_n_above_in_cmr_fit"] = int(((md.dup_frac > 0.15) & (md.in_cmr_fit == 1)).sum())
rho, p = stats.spearmanr(md.dup_frac, md.contig_n50)
out["spearman_dup_n50_rho"], out["spearman_dup_n50_p"] = float(rho), float(p)
out["dup_above_max_contig_n50_kb"] = float(md.contig_n50[md.dup_frac > 0.15].max() / 1000)
pri = md["Taxonomic order"] == "Primates"
out["dup_n_primates"] = int(pri.sum())
out["dup_median_primates_pct"] = float(100 * md.dup_frac[pri].median())
out["dup_median_nonprimates_pct"] = float(100 * md.dup_frac[~pri].median())
rho, p = stats.spearmanr(md.MHC[~pri], md.dup_frac[~pri])
out["spearman_mhc_dup_nonprimates_rho"], out["spearman_mhc_dup_nonprimates_p"] = float(rho), float(p)
out["spearman_mhc_dup_nonprimates_n"] = int((~pri).sum())

out["ci_z"] = 1.96
out["ci_level_pct"] = 95
out["dup_threshold_pct"] = 15
out["dup_median_pct"] = 100 * out["dup_median"]
out["parameters"] = {"dup_threshold": 0.15, "weights": "1/log(RDI)", "correlation": "Pagel lambda",
                     "fit": "REML unless noted", "loci_for_duplicate": 2}
(HERE / "numbers.json").write_text(json.dumps(out, indent=1, sort_keys=True, default=float) + "\n")
print(json.dumps({k: v for k, v in out.items() if not isinstance(v, (dict, list))}, indent=0, default=float))
