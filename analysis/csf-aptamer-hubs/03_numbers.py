"""Collect every value the page shows into numbers.json.

Inputs: results/hub_effects.tsv and results/krt18_controls.tsv (02_hubs.py), results/specificity.json and
results/specificity_loci.tsv (01_specificity.py), and results/ld.tsv (the Ensembl linkage-disequilibrium reply, copied by
02_hubs.py).

Expected z on spinal-fluid Olink assumes the SomaScan per-allele effect in SD units: expected z = SomaScan beta / Olink
standard error at the same variant. The largest same-direction share is the end of the Olink 95% confidence interval
nearest the SomaScan effect, divided by the SomaScan effect. Variance explained is 2 f (1 - f) beta^2 (SD units).
For the KRT18 controls every file is aligned to the allele that raises KRT18 on plasma Olink, and the expected
spinal-fluid z is the plasma beta divided by the spinal-fluid standard error.
"""
import json
import math

import numpy as np
import pandas as pd

from common import HERE, RES

GWS = 5e-8
H = pd.read_csv(RES / "hub_effects.tsv", sep="\t")
K = pd.read_csv(RES / "krt18_controls.tsv", sep="\t")
spec = json.load(open(RES / "specificity.json"))
loci = pd.read_csv(RES / "specificity_loci.tsv", sep="\t")
ld = pd.read_csv(RES / "ld.tsv", sep="\t", dtype=str).to_dict("records")


def sig(x, n=3):
    """Round to n significant digits (for display values)."""
    if x == 0 or not np.isfinite(x):
        return x
    return float(f"{x:.{n}g}")


def p_parts(p):
    """P value as display mantissa (2 digits) and exponent."""
    e = math.floor(math.log10(p))
    m = round(p / 10 ** e, 1)
    if m >= 10:
        m, e = m / 10, e + 1
    return m, e


def key(r):
    platform = {"SomaScan": "somascan", "Olink": "olink", "mass spectrometry": "ms"}[r.assay]
    cohort = r.cohort.split()[0].lower().replace("-", "")
    target = r.target.replace(" (aptamer ", "_").replace(")", "")
    return f"{r.fluid.lower()}_{platform}_{cohort}_{target}"


out = {"hub": {}}
for rs, g in H.groupby("variant"):
    d = {}
    for r in g.itertuples(index=False):
        k = key(r)
        if k in d:
            raise SystemExit(f"duplicate key {k}")
        under = r.p < 1e-300            # the file prints its floor (4.9e-324) for UK Biobank AGT
        p_m, p_e = (None, None) if under else p_parts(r.p)
        d[k] = dict(target=r.target, assay=r.assay, fluid=r.fluid, cohort=r.cohort, beta=sig(r.beta), se=sig(r.se, 2),
                    z=sig(r.z), p=None if under else sig(r.p, 2), p_mantissa=p_m, p_exponent=p_e,
                    ci_lo=sig(r.beta - 1.96 * r.se), ci_hi=sig(r.beta + 1.96 * r.se), eaf_A=sig(r.eaf_A, 2),
                    n=None if pd.isna(r.n) else int(r.n))
    out["hub"][rs] = d

# genome-wide significant spinal-fluid SomaScan aptamers at each hub variant (harmonised files)
csf_soma = H[(H.fluid == "CSF") & (H.assay == "SomaScan")]
gws = {}
for rs, g in csf_soma.groupby("variant"):
    hit = g[g.p <= GWS].sort_values("z", key=abs, ascending=False)
    cis = {"rs17679445": "PNPO", "rs4762": "AGT", "rs35837081": "AGT"}[rs]
    trans = hit[hit.target != cis]
    gws[rs] = dict(n_all=int(len(hit)), n_trans=int(len(trans)), targets=list(hit.target),
                   all_same_sign=bool((np.sign(hit.z) == np.sign(hit.z.iloc[0])).all()) if len(hit) else None,
                   abs_z_min=sig(trans.z.abs().min()) if len(trans) else None,
                   abs_z_max=sig(trans.z.abs().max()) if len(trans) else None)
out["gws"] = gws

# spinal-fluid Olink at the same variants: expected z if Olink saw the SomaScan effect, and the largest share allowed
pairs = [("rs17679445", "KRT18"), ("rs4762", "TPMT"), ("rs4762", "TG"), ("rs4762", "HRAS"),
         ("rs35837081", "TPMT"), ("rs35837081", "TG"), ("rs35837081", "HRAS")]
olink = {}
for rs, t in pairs:
    s = csf_soma[(csf_soma.variant == rs) & (csf_soma.target == t)].iloc[0]
    o = H[(H.variant == rs) & (H.target == t) & (H.fluid == "CSF") & (H.assay == "Olink")].iloc[0]
    lo, hi = o.beta - 1.96 * o.se, o.beta + 1.96 * o.se
    near = lo if s.beta < 0 else hi
    olink[f"{rs}_{t}"] = dict(z_expected=sig(s.beta / o.se), z_expected_fifth=sig(0.2 * s.beta / o.se, 2),
                              z_observed=sig(o.z), max_share=sig(max(near / s.beta, 0.0), 2),
                              max_share_pct=sig(100 * max(near / s.beta, 0.0), 2))
out["olink_csf"] = olink
trio = [olink[f"rs4762_{t}"] for t in ("TPMT", "TG", "HRAS")]
out["olink_csf_rs4762"] = dict(z_expected_min=min(x["z_expected"] for x in trio),
                               z_expected_max=max(x["z_expected"] for x in trio),
                               max_share_pct_min=min(x["max_share_pct"] for x in trio),
                               max_share_pct_max=max(x["max_share_pct"] for x in trio),
                               abs_z_observed_max=max(abs(x["z_observed"]) for x in trio))

# variance explained by the hub variant on the largest aptamers
var = {}
for rs, t in [("rs17679445", "KRT18"), ("rs4762", "PUS7"), ("rs4762", "SPRN")]:
    r = csf_soma[(csf_soma.variant == rs) & (csf_soma.target == t)].iloc[0]
    v = 2 * r.eaf_A * (1 - r.eaf_A) * r.beta ** 2
    var[f"{rs}_{t}"] = dict(frac=sig(v, 2), pct=sig(100 * v, 2))
out["variance_explained"] = var

# how often one variant or region moves many aptamers (curated catalog associations, Western 2024)
fr = spec["frac_ge"]
out["specificity"] = dict(n_rows=spec["n_rows"], n_lead_variants=spec["n_lead_variants"], n_loci=spec["n_loci"],
                          pct_leads_ge4=sig(100 * fr["4"], 2), pct_leads_ge8=sig(100 * fr["8"], 2),
                          pct_leads_ge3=sig(100 * fr["3"], 2),
                          agt_locus_traits=spec["hub_loci"]["rs4762"]["n_traits"],
                          pnpo_locus_traits=spec["hub_loci"]["rs17679445"]["n_traits"],
                          loci_ge_agt=int((loci.n_traits >= spec["hub_loci"]["rs4762"]["n_traits"]).sum()),
                          loci_ge_pnpo=int((loci.n_traits >= spec["hub_loci"]["rs17679445"]["n_traits"]).sum()),
                          curated_rs17679445=len(spec["curated_traits_at_hub"]["rs17679445"]),
                          curated_rs4762=len(spec["curated_traits_at_hub"]["rs4762"]),
                          curated_rs35837081=len(spec["curated_traits_at_hub"]["rs35837081"]))

# KRT18 controls: plasma Olink KRT18 pQTL leads read in the two spinal-fluid files
pl = K[(K.assay == "Olink") & (K.fluid == "plasma")].set_index("variant")
flip = np.sign(pl.z)                                # align to the allele that raises plasma Olink KRT18
K["z_up"] = K.z * K.variant.map(flip)
K["beta_up"] = K.beta * K.variant.map(flip)
K["z_expected"] = np.where(K.fluid == "CSF", K.variant.map(pl.beta.abs()) / K.se, np.nan)
K.to_csv(RES / "krt18_controls_aligned.tsv", sep="\t", index=False)
csf = K[K.fluid == "CSF"]
out["krt18_controls"] = dict(
    n=int(len(pl)), plasma_z_min=sig(pl.z.abs().min(), 2), plasma_z_max=sig(pl.z.abs().max(), 3),
    n_in_csf=int(csf.variant.nunique()),
    csf_abs_z_max=sig(csf.z.abs().max()),
    csf_olink_z_expected_min=sig(csf[csf.assay == "Olink"].z_expected.min(), 2),
    csf_olink_z_expected_max=sig(csf[csf.assay == "Olink"].z_expected.max(), 2))

out["ld"] = dict(r2=sig(float(ld[0]["r2"]), 3), d_prime=sig(float(ld[0]["d_prime"]), 3))
json.dump(out, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True, allow_nan=False)
print(json.dumps({k: v for k, v in out.items() if k != "hub"}, indent=1))
