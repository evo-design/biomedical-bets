#!/usr/bin/env python3
"""Prevalence-aware GTEx observed/expected for the RAC1 neojunction.

06_tcga_gtex.py computes the expected number of GTEx positives as if every GTEx sample used the junction at s_T, the
median share among positive tumours. Only about half of well-powered tumours are positive, so that expectation is
generous. Here each GTEx sample's probability of showing >= 2 junction reads is averaged over the shares of all
well-powered TCGA tumours (exon 5 -> 6 reads >= R, positive or not), so the expectation follows the tumour
distribution of shares, zeros included. O/E = observed GTEx positives / expected, with an exact Poisson interval on
the observed count. Reads results/power_summary.tsv and the per-sample tables written by 06_tcga_gtex.py.
Writes results/numbers_oe_prev.json."""
import numpy as np
import pandas as pd
from sjg import INTER, MIN_READS, RES, p_detect, poisson_ci, write_json

power = pd.read_csv(RES / "power_summary.tsv", sep="\t")
row = power[(power.target == "RAC1_nj") & (power.host == "e5e6")].iloc[0]
R = int(row.R)
t = pd.read_parquet(INTER / "tcga_RAC1_nj.parquet")
t = t[t.kind == "tumour"]
g = pd.read_parquet(INTER / "gtex_RAC1_nj.parquet")
wp = t[t.host_e5e6 >= R]
s = (wp.RAC1_nj / (wp.RAC1_nj + wp.host_e5e6)).to_numpy(float)
h = g.host_e5e6.to_numpy(float)
assert len(wp) == int(row.tcga_tumour_n_wp) and len(g) == int(row.gtex_n), (len(wp), len(g))

expected = 0.0
for chunk in np.array_split(np.arange(len(h)), 50):
    expected += float(np.mean([p_detect(h[chunk], x) for x in s], axis=0).sum())
obs = int((g.RAC1_nj >= MIN_READS).sum())
lo, hi = poisson_ci(obs)
out = dict(oe_prev_tumours=int(len(wp)), oe_prev_tumour_prev=float((wp.RAC1_nj >= MIN_READS).mean()),
           oe_prev_expected=expected, oe_prev_obs=obs, oe_prev=obs / expected, oe_prev_lo=lo / expected,
           oe_prev_hi=hi / expected)
write_json(RES / "numbers_oe_prev.json", out)
for k, v in out.items():
    print(k, v)
