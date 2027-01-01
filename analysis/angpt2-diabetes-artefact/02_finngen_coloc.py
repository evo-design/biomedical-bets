"""Step 2: FinnGen R12 type 2 diabetes at rs4841133 and colocalisation with the ANGPT2 credible set at PPP1R3B.

The test is the single-causal-variant colocalisation of coloc (Giambartolomei et al. 2014). Diabetes log Bayes
factors are Wakefield approximate Bayes factors (prior effect SD 0.2) from FinnGen betas and standard errors over
rs4841133 +/- 500 kb. ANGPT2 log Bayes factors are those Open Targets reports for the five members of the credible set
(SuSiE-inf); every other variant gets log BF 0 (main) or the smallest member log BF minus 10 (sensitivity). Priors
p1 = p2 = 1e-4 and p12 = 1e-5 (coloc defaults), with p12 = 5e-6 as a sensitivity.

Writes
  results/finngen_lead.tsv          FinnGen T2D at rs4841133, case and control counts, the regional top variant
  results/finngen_region.tsv        position and -log10 P of every variant in the window (for the regional plot)
  results/coloc.tsv                 posterior probabilities H0-H4 for each prior and fill choice
"""
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from common import DL, LEAD, RES, finngen, write_tsv  # noqa: E402


def labf(beta, se, W=0.2 ** 2):
    z = beta / se
    r = W / (W + se ** 2)
    return 0.5 * (np.log(1 - r) + r * z * z)


def logsumexp(x):
    x = np.asarray(x, float)
    m = x.max()
    return m + math.log(np.exp(x - m).sum())


def coloc(l1, l2, p1=1e-4, p2=1e-4, p12=1e-5):
    l1, l2 = np.asarray(l1, float), np.asarray(l2, float)
    s1, s2, s12 = logsumexp(l1), logsumexp(l2), logsumexp(l1 + l2)
    a = s1 + s2
    if not s12 < a:
        raise RuntimeError("H3 term undefined: sum of joint BFs not below product of sums")
    lh = np.array([0.0, math.log(p1) + s1, math.log(p2) + s2,
                   math.log(p1) + math.log(p2) + a + math.log1p(-math.exp(s12 - a)), math.log(p12) + s12])
    return dict(zip(["H0", "H1", "H2", "H3", "H4"], np.exp(lh - logsumexp(lh))))


man = pd.read_csv(DL / "finngen" / "finngen_R12_manifest.tsv", sep="\t")
man = man[man["phenocode"] == "T2D"]
if len(man) != 1:
    raise RuntimeError("T2D not found once in the FinnGen manifest")
reg = finngen("T2D_rs4841133_500kb.tsv.gz")
lead = reg[reg["id"] == LEAD]
if len(lead) != 1:
    raise RuntimeError(f"{LEAD} not found once in FinnGen")
lead = lead.iloc[0]
top = reg.loc[reg["pval"].idxmin()]
write_tsv(pd.DataFrame([{
    "variant": LEAD, "rsid": lead["rsids"], "beta_alt": lead["beta"], "se": lead["sebeta"], "p": lead["pval"],
    "af_alt": lead["af_alt"], "or_alt": math.exp(lead["beta"]), "n_cases": int(man["num_cases"].iloc[0]),
    "n_controls": int(man["num_controls"].iloc[0]), "window_variants": len(reg), "region_top": top["id"],
    "region_top_rsid": top["rsids"], "region_top_p": top["pval"]}]), RES / "finngen_lead.tsv")

members = pd.read_csv(RES / "ppp1r3b_set_members.tsv", sep="\t")
bf = dict(zip(members["variant"], members["logBF"]))
missing = sorted(set(bf) - set(reg["id"]))
if missing:
    raise RuntimeError(f"credible-set members missing from FinnGen: {missing}")
l2 = labf(reg["beta"].to_numpy(), reg["sebeta"].to_numpy())
rows = []
for fill_label, fill in [("logBF 0 outside the set", 0.0), ("min logBF - 10 outside the set", min(bf.values()) - 10)]:
    l1 = np.array([bf.get(i, fill) for i in reg["id"]])
    for p12 in (1e-5, 5e-6):
        h = coloc(l1, l2, p12=p12)
        rows.append({"fill": fill_label, "p1": 1e-4, "p2": 1e-4, "p12": p12, **h, "n_variants": len(reg),
                     "n_set_members_in_finngen": len(bf)})
write_tsv(pd.DataFrame(rows), RES / "coloc.tsv")

out = reg[["pos", "id", "rsids", "pval", "mlogp", "beta", "sebeta"]].copy()
out["in_angpt2_set"] = out["id"].isin(bf)
write_tsv(out, RES / "finngen_region.tsv")
print(pd.DataFrame(rows).to_string())
print(f"lead beta {lead['beta']} se {lead['sebeta']} p {lead['pval']} af {lead['af_alt']}; top {top['id']} {top['pval']}")
