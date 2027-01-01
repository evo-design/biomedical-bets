"""Technical control probes: do spike-in controls shift between arms in the paired changes?

Affymetrix arrays carry poly-A RNA spike-in probes (lys, phe, thr, dap; added before labeling) and hybridization
controls (bioB, bioC, bioD, cre; added before hybridization). Neither should change with treatment. For each pair, the
change (week 24 minus baseline) of the mean of each control family is computed, and the arms are compared with
Welch's t-test on these pair-level scores.

Writes results/control_shifts.tsv.
"""
import numpy as np
import pandas as pd
from scipy.stats import ttest_ind

from common import load_sinus, pairs_of, write_tsv

expr, s, _ = load_sinus()
P = pairs_of(s)
FAMILIES = {
    "poly-A spike-ins": r"^AFFX-(?:r2-Bs-(?:lys|phe|thr|dap)|(?:Phe|Thr|Dap|Lys)X)-",
    "hybridization controls": r"^AFFX-(?:r2-Ec-bio[BCD]|r2-P1-cre|Bio[BCD]|CreX)-",
}
drug = (P.arm == "Dupilumab").values
rows = []
for fam, pat in FAMILIES.items():
    ix = expr.index.str.contains(pat)
    sub = expr.loc[ix]
    ch = sub[list(P.post)].values - sub[list(P.pre)].values          # probes x pairs
    per_probe = ch[:, drug].mean(1) - ch[:, ~drug].mean(1)
    score = ch.mean(0)
    t = ttest_ind(score[drug], score[~drug], equal_var=False)
    rows.append(dict(family=fam, n_probes=int(ix.sum()), mean_difference=float(score[drug].mean() - score[~drug].mean()),
                     welch_p=float(t.pvalue), probes_negative=int((per_probe < 0).sum()),
                     min_probe_difference=float(per_probe.min()), max_probe_difference=float(per_probe.max())))
out = pd.DataFrame(rows)
print(out.to_string())
write_tsv(out, "control_shifts.tsv", float_format="%.6g")
