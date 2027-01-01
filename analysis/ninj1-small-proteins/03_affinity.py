"""Step 3: do the NINJ1-locus associations hold up on the affinity platforms measured in the same donors?

Reads  ST9 (to define the NINJ1-locus set as in step 2) and ST11 (Olink and SomaLogic look-ups of the
       mass-spectrometry pQTLs), both written by 01_tables.py.
Writes results/affinity_rows.tsv   every trans look-up row, flagged NINJ1-locus or other
       results/numbers_03.json

A look-up replicates when the affinity effect has the same sign as the mass-spectrometry effect and P < 0.05 / (number
of trans look-up rows), a Bonferroni threshold. "Spearman corr." is the study's correlation between
the mass-spectrometry and affinity measurements of the same protein across donors.
"""
import math

import numpy as np
import pandas as pd
from scipy.stats import binomtest, fisher_exact

from common import NINJ1_CHR, NINJ1_POS, RES, WINDOW, num, table, write_json

out = {}
st9 = table("ST9")
st9["chr"] = st9["Chromsome"].str.replace(r"\.0$", "", regex=True)
st9["pos"] = pd.to_numeric(st9["Position (hg38)"]).astype("int64")
tr9 = st9[st9["cis/trans"] == "trans"]
hits = set(tr9[(tr9["chr"] == NINJ1_CHR) & ((tr9["pos"] - NINJ1_POS).abs() <= WINDOW)]["Seer ID"])

st11 = num(table("ST11"), ["Position (hg38)", "BETA.mass.spec", "LOG10P.mass.spec", "BETA.affinity",
                           "LOG10P.affinity", "SE.affinity", "N.affinity", "Spearman corr."])
st11["chr"] = st11["Chromosome"].str.replace(r"\.0$", "", regex=True)
out["st11_rows"] = len(st11)
out["st11_rows_somalogic"] = int((st11.platform == "SomaLogic").sum())
out["st11_rows_olink"] = int((st11.platform == "Olink").sum())
if out["st11_rows_somalogic"] + out["st11_rows_olink"] != out["st11_rows"]:
    raise ValueError(f"ST11 rows on neither platform: {sorted(set(st11.platform))}")
out["st11_cis_rows"] = int((st11["cis/trans"] == "cis").sum())
a = st11[st11["cis/trans"] == "trans"].copy()
ntr = len(a)
thr = math.log10(ntr / 0.05)
out["trans_lookups"] = ntr
out["threshold_log10p"] = thr
out["threshold_p"] = 0.05 / ntr
a["ninj1"] = (a["chr"] == NINJ1_CHR) & ((a["Position (hg38)"] - NINJ1_POS).abs() <= WINDOW) & a["Seer ID"].isin(hits)
a["same_sign"] = np.sign(a["BETA.mass.spec"]) == np.sign(a["BETA.affinity"])
a["replicates"] = a["same_sign"] & (a["LOG10P.affinity"] > thr)
an, ao = a[a.ninj1], a[~a.ninj1]
out["ninj1_lookups"] = len(an)
out["ninj1_lookup_groups"] = an["Seer ID"].nunique()
out["ninj1_lookups_somalogic"] = int((an.platform == "SomaLogic").sum())
out["ninj1_lookups_olink"] = int((an.platform == "Olink").sum())
out["ninj1_same_sign"] = int(an.same_sign.sum())
out["ninj1_replicate"] = int(an.replicates.sum())
out["ninj1_max_log10p"] = float(an["LOG10P.affinity"].max())
out["ninj1_min_p"] = float(10 ** -an["LOG10P.affinity"].max())
out["ninj1_nominal"] = int((an["LOG10P.affinity"] > -math.log10(0.05)).sum())
out["ninj1_median_rho"] = float(an["Spearman corr."].median())
out["ninj1_rho_gt03"] = int((an["Spearman corr."] > 0.3).sum())
out["ninj1_rho_gt03_replicate"] = int((an.replicates & (an["Spearman corr."] > 0.3)).sum())
out["other_lookups"] = len(ao)
out["other_same_sign"] = int(ao.same_sign.sum())
out["other_replicate"] = int(ao.replicates.sum())
out["other_replicate_pct"] = 100 * out["other_replicate"] / len(ao)
out["other_median_rho"] = float(ao["Spearman corr."].median())
out["other_rho_gt03"] = int((ao["Spearman corr."] > 0.3).sum())
out["other_rho_gt03_replicate"] = int((ao.replicates & (ao["Spearman corr."] > 0.3)).sum())
out["other_rho_gt03_replicate_pct"] = 100 * out["other_rho_gt03_replicate"] / out["other_rho_gt03"]
out["fisher_p_ninj1_vs_other"] = float(fisher_exact([[out["ninj1_replicate"], len(an) - out["ninj1_replicate"]],
                                                     [out["other_replicate"], len(ao) - out["other_replicate"]]])[1])
out["binom_p_same_sign"] = float(binomtest(out["ninj1_same_sign"], len(an), 0.5).pvalue)
# The same contrast counted per protein group (a group replicates if any of its look-ups does), since several look-ups
# can share one protein. All NINJ1-locus look-ups still share one locus, so neither test treats them as independent.
pg = a.groupby(["Seer ID", "ninj1"]).replicates.any().reset_index()
pn, po = pg[pg.ninj1], pg[~pg.ninj1]
out["ninj1_protein_groups_replicate"] = int(pn.replicates.sum())
out["ninj1_protein_groups"] = len(pn)
out["other_protein_groups_replicate"] = int(po.replicates.sum())
out["other_protein_groups"] = len(po)
out["fisher_p_ninj1_vs_other_protein_level"] = float(fisher_exact(
    [[out["ninj1_protein_groups_replicate"], len(pn) - out["ninj1_protein_groups_replicate"]],
     [out["other_protein_groups_replicate"], len(po) - out["other_protein_groups_replicate"]]])[1])
out["ninj1_same_sign_pct"] = 100 * out["ninj1_same_sign"] / len(an)
a["aligned_beta_aff"] = a["BETA.affinity"] * np.sign(a["BETA.mass.spec"])
for key, d in (("ninj1", a[a.ninj1]), ("other", a[~a.ninj1])):
    out[f"{key}_median_abs_beta_ms"] = float(d["BETA.mass.spec"].abs().median())
    out[f"{key}_median_aligned_beta_aff"] = float(d["aligned_beta_aff"].median())
    out[f"{key}_max_aligned_beta_aff"] = float(d["aligned_beta_aff"].max())
top = an.sort_values("LOG10P.affinity", ascending=False).iloc[0]
sym = table("ST1").set_index("prot.id")["hgnc_symbol"]
a["symbol"] = a["Seer ID"].map(sym)
out["ninj1_top_lookup_symbol"] = str(sym[top["Seer ID"]])
out["ninj1_top_lookup_platform"] = str(top["platform"])
print(f"trans look-ups {ntr} (threshold -log10P {thr:.3f}); NINJ1 rows {len(an)} for {an['Seer ID'].nunique()} groups, "
      f"same sign {out['ninj1_same_sign']}, replicate {out['ninj1_replicate']}, best P {out['ninj1_min_p']:.3g}; "
      f"other rows {len(ao)}, replicate {out['other_replicate']}; rho>0.3: NINJ1 {out['ninj1_rho_gt03_replicate']}/"
      f"{out['ninj1_rho_gt03']} vs other {out['other_rho_gt03_replicate']}/{out['other_rho_gt03']}; "
      f"Fisher P {out['fisher_p_ninj1_vs_other']:.2g}; sign test P {out['binom_p_same_sign']:.2g}")

a[["ID", "Seer ID", "symbol", "Affinity ID", "platform", "chr", "Position (hg38)", "BETA.mass.spec", "LOG10P.mass.spec",
   "BETA.affinity", "aligned_beta_aff", "LOG10P.affinity", "Spearman corr.", "same_sign", "replicates", "ninj1"]].to_csv(
    RES / "affinity_rows.tsv", sep="\t", index=False)
write_json(out, RES / "numbers_03.json")
