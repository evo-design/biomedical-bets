"""Align every study to the UK Biobank effect alleles, compare each UK Biobank lead with its effect elsewhere, and write
numbers.json with every value the page shows.

Expected effects assume the UK Biobank per-allele effect in SD units: expected z = UK Biobank beta / the other study's
standard error. The cross-platform meta-analysis reports P values only, so its expected |z| uses its sample size and
the UK Biobank allele frequency, |beta| * sqrt(2 f (1 - f) n), and its observed |z| is unsigned.
The slope for each study is a regression through the origin of its effects on the UK Biobank effects across the leads
outside the CP region, weighted by the inverse variance of the study's effects.
Distance clumping leaves some leads in linkage (several in the MHC, three rare variants on chromosome 15), so a
sensitivity analysis keeps one lead per locus (leads within 1 Mb of each other chained into one locus, and the extended
MHC as one locus; the strongest UK Biobank lead of each) and repeats the counts, slopes, and CP deviations.

Writes results/replication.tsv (one row per lead and study), results/replication_summary.tsv, and numbers.json.
Ceruloplasmin effects (Estonian Biobank serum ceruloplasmin genome-wide study, n = 4,964) are taken from the
publication (Nurm et al. 2026, Table 3) and listed in CERULOPLASMIN below.
"""
import json
import math

import numpy as np
import pandas as pd
from scipy import stats

from common import CP_LEAD, EXPECTED_Z_MIN, HERE, RES, STUDIES, VARIANTS

CP_REGION = ("3", 149183074 - 500_000, 149183074 + 500_000)
LOCUS_GAP = 1_000_000                       # sensitivity analysis: leads closer than this are one locus
MHC = ("6", 25_000_000, 34_000_000)         # extended MHC (GRCh38), one locus in the sensitivity analysis
# Nurm et al. 2026 (BMC Genomics), Table 3: serum ceruloplasmin per effect allele (SD of rank-normalized levels)
CERULOPLASMIN = {"rs10935742": ("C", 0.24, 3.934e-11), "rs34004251": ("A", 0.14, 1.352e-9),
                 "rs190025003": ("T", -0.62, 3.764e-11)}   # rs190025003: r2 = 1 with ATP7B rs76151636 (H1069Q)


def sig(x, n=2):
    """Round to n significant digits (for display values)."""
    if x == 0 or not np.isfinite(x):
        return x
    return float(f"{x:.{n}g}")


def cp_dev(cp, slope, slope_se):
    """CP deviation from the trend: (observed - slope * UK Biobank effect) divided by the standard error of that
    difference, which combines the study's standard error, the UK Biobank standard error, and the slope's standard
    error (the CP lead is not in the slope fit, so the three are independent)."""
    return (cp.beta_s - slope * cp.beta_ukb) / math.sqrt(cp.se_s ** 2 + (slope * cp.se_ukb) ** 2
                                                        + (cp.beta_ukb * slope_se) ** 2)


def p_parts(mlogp):
    """P value as mantissa and exponent from -log10 P."""
    e = math.floor(-mlogp)
    m = 10 ** (-mlogp - e)
    if round(m, 1) >= 10:
        m, e = m / 10, e + 1
    return round(m, 1), e


rows = pd.read_csv(RES / "rows.tsv", sep="\t", dtype={"chr": str})
leads = pd.read_csv(RES / "ukb_leads.tsv", sep="\t", dtype={"chr": str})
leads["maf"] = np.minimum(leads.eaf, 1 - leads.eaf)
leads["in_cp"] = (leads.chr == CP_REGION[0]) & leads.pos.between(CP_REGION[1], CP_REGION[2])
if leads[leads.lead == CP_LEAD].empty:
    raise SystemExit("the CP lead is not among the UK Biobank leads")

out = []
for key in ("estbb", "karjalainen", "lotta", "clsa"):
    r = rows[rows.study == key]
    m = leads.merge(r, on=["chr", "pos"], suffixes=("_ukb", ""))
    m = m[m.apply(lambda x: {x.ea, x.oa} == {x.ea_ukb, x.oa_ukb}, axis=1)].copy()
    flip = np.where(m.ea == m.ea_ukb, 1.0, -1.0)
    m["beta_s"] = m.beta * flip
    m["se_s"] = m.se
    if key == "lotta":
        n = STUDIES["lotta"]["n"]
        m["z_exp"] = m.beta_ukb.abs() * np.sqrt(2 * m.maf * (1 - m.maf) * n)
        m["z_obs"] = stats.norm.isf(10 ** (-m.mlogp) / 2)            # unsigned
    else:
        m["z_exp"] = m.beta_ukb / m.se_s
        m["z_obs"] = m.beta_s / m.se_s
    m["study"] = key
    out.append(m[["study", "lead", "rsid", "chr", "pos", "ea_ukb", "beta_ukb", "se_ukb", "mlogp_ukb", "maf", "in_cp",
                  "beta_s", "se_s", "mlogp", "z_exp", "z_obs"]])
rep = pd.concat(out, ignore_index=True)
rep["ratio"] = rep.beta_s / rep.beta_ukb
rep.to_csv(RES / "replication.tsv", sep="\t", index=False)

summ, num = [], {"studies": {}}
for key, g in rep.groupby("study", sort=False):
    other = g[~g.in_cp]
    cp = g[g.lead == CP_LEAD]
    if len(cp) != 1:
        raise SystemExit(f"{key}: CP lead row missing")
    cp = cp.iloc[0]
    cal = other[other.z_exp.abs() >= EXPECTED_Z_MIN]
    if key == "lotta":
        repl = cal.mlogp > 7.30103
        d = dict(n_leads=len(g), n_cal=len(cal), n_cal_replicated=int(repl.sum()),
                 cp_z_exp=sig(cp.z_exp), cp_z_obs=sig(cp.z_obs), cp_p=sig(10 ** -cp.mlogp))
    else:
        repl = (np.sign(cal.beta_s) == np.sign(cal.beta_ukb)) & (cal.mlogp > 7.30103)
        w = 1 / other.se_s ** 2
        slope = float((w * other.beta_s * other.beta_ukb).sum() / (w * other.beta_ukb ** 2).sum())
        slope_se = float(1 / np.sqrt((w * other.beta_ukb ** 2).sum()))
        dev = cp_dev(cp, slope, slope_se)
        # how unusual is the CP ratio among the calibration leads
        ratio_rank = int((cal.ratio < cp.ratio).sum())
        d = dict(n_leads=len(g), n_cal=len(cal), n_cal_replicated=int(repl.sum()),
                 slope=sig(slope), slope_se=sig(slope_se, 1),
                 cp_beta=sig(cp.beta_s), cp_se=sig(cp.se_s), cp_p=sig(10 ** -cp.mlogp), cp_z_exp=sig(cp.z_exp),
                 cp_z_obs=sig(cp.z_obs), cp_ratio=sig(cp.ratio), cp_dev_z=sig(dev),
                 cp_ci_lo=sig(cp.beta_s - 1.96 * cp.se_s), cp_ci_hi=sig(cp.beta_s + 1.96 * cp.se_s),
                 cp_diff_z_vs_ukb=sig((cp.beta_s - cp.beta_ukb) / math.hypot(cp.se_s, cp.se_ukb)))
        if len(cal):
            d.update(cal_ratio_median=sig(float(cal.ratio.median())), cal_ratio_min=sig(float(cal.ratio.min())),
                     n_cal_ratio_below_cp=ratio_rank)
    d.update(label=STUDIES[key]["label"], n=STUDIES[key]["n"])
    num["studies"][key] = d
    summ.append(dict(study=key, **d))
pd.DataFrame(summ).to_csv(RES / "replication_summary.tsv", sep="\t", index=False)

# ---------------------------------------------------------------- sensitivity analysis: one lead per locus
L = leads.sort_values(["chr", "pos"]).reset_index(drop=True)
L["mhc"] = (L.chr == MHC[0]) & L.pos.between(MHC[1], MHC[2])
locus, prev = [], None
for r in L.itertuples():
    same = prev is not None and r.chr == prev.chr and (r.pos - prev.pos <= LOCUS_GAP or (r.mhc and prev.mhc))
    locus.append(locus[-1] if same else (locus[-1] + 1 if locus else 0))
    prev = r
L["locus"] = locus
keep = set(L.loc[L.groupby("locus").mlogp.idxmax(), "lead"])
if CP_LEAD not in keep:
    raise SystemExit("the CP lead is not the strongest lead of its locus")
sens = dict(n_loci=int(L.locus.nunique()), n_mhc_leads=int(L.mhc.sum()), locus_gap_mb=LOCUS_GAP // 1_000_000,
            cp_rank=int((L[L.lead.isin(keep)].mlogp > leads.loc[leads.lead == CP_LEAD, "mlogp"].iloc[0]).sum()) + 1)
for key, g in rep[rep.lead.isin(keep)].groupby("study", sort=False):
    other = g[~g.in_cp]
    cp = g[g.lead == CP_LEAD].iloc[0]
    cal = other[other.z_exp.abs() >= EXPECTED_Z_MIN]
    if key == "lotta":
        sens[key] = dict(n_leads=len(g), n_cal=len(cal), n_cal_replicated=int((cal.mlogp > 7.30103).sum()))
        continue
    repl = (np.sign(cal.beta_s) == np.sign(cal.beta_ukb)) & (cal.mlogp > 7.30103)
    w = 1 / other.se_s ** 2
    slope = float((w * other.beta_s * other.beta_ukb).sum() / (w * other.beta_ukb ** 2).sum())
    sens[key] = dict(n_leads=len(g), n_cal=len(cal), n_cal_replicated=int(repl.sum()), slope=sig(slope),
                     slope_se=sig(float(1 / np.sqrt((w * other.beta_ukb ** 2).sum())), 1),
                     cp_dev_z=sig(cp_dev(cp, slope, float(1 / np.sqrt((w * other.beta_ukb ** 2).sum())))))
num["one_lead_per_locus"] = sens

# 33-cohort meta-analysis: share of its sample in plasma cohorts (Karjalainen et al. 2024), the CP ratio expected if the
# plasma cohorts alone carried the full UK Biobank effect and the serum cohorts none (equal information per person)
kj = STUDIES["karjalainen"]
if kj["n_serum"] + kj["n_plasma"] != kj["n"]:
    raise SystemExit("33-cohort serum and plasma sample sizes do not add up to the total")
num["studies"]["karjalainen"].update(n_plasma=kj["n_plasma"], n_serum=kj["n_serum"],
                                     plasma_share=sig(kj["n_plasma"] / kj["n"]))

# ---------------------------------------------------------------- UK Biobank values at CP and the lead count
cpl = leads[leads.lead == CP_LEAD].iloc[0]
mant, expo = p_parts(cpl.mlogp)
num["ukb"] = dict(n=STUDIES["ukb"]["n"], n_leads=int(len(leads)), cp_beta=sig(cpl.beta), cp_se=sig(cpl.se),
                  cp_eaf=sig(cpl.eaf), cp_p_mantissa=mant, cp_p_exponent=expo, cp_p=float(f"{mant}e{expo}"),
                  cp_rank=int((leads.mlogp > cpl.mlogp).sum()) + 1)
named = pd.read_csv(RES / "ukb_named.tsv", sep="\t", dtype={"chr": str})
s2 = named[named.rsid_named == "rs34004251"].iloc[0]
num["ukb"]["rs34004251_beta"] = sig(s2.beta * (1 if s2.ea == "A" else -1))

# ---------------------------------------------------------------- PheWeb (UK Biobank + Estonian Biobank meta-analysis)
ph = pd.read_csv(RES / "pheweb_summary.tsv", sep="\t").set_index("rsid")
num["meta"] = {rs: dict(beta=sig(r.his_beta), se=sig(r.his_se), p=sig(r.his_p), n_traits=int(r.n_traits),
                        n_traits_p_1e5=int(r.n_traits_p_1e5), his_rank=int(r.his_rank))
               for rs, r in ph.iterrows()}

# ---------------------------------------------------------------- ceruloplasmin dose-response check
cer = {}
for rs in ("rs10935742", "rs34004251"):
    a, b, p = CERULOPLASMIN[rs]
    if a != VARIANTS[rs][3]:
        raise SystemExit(f"{rs}: ceruloplasmin effect allele {a} differs from the histidine effect allele")
    cer[rs] = dict(cer_beta=b, his_beta=float(ph.loc[rs, "his_beta"]), his_per_cer=float(ph.loc[rs, "his_beta"]) / b)
a, b_atp, p = CERULOPLASMIN["rs190025003"]
h = ph.loc["rs76151636"]
exp = [cer[rs]["his_per_cer"] * b_atp for rs in cer]
num["ceruloplasmin"] = dict(
    cp_lead=cer["rs10935742"]["cer_beta"], cp_second=cer["rs34004251"]["cer_beta"], atp7b=b_atp,
    atp7b_his_beta=sig(h.his_beta), atp7b_his_se=sig(h.his_se), atp7b_his_p=sig(h.his_p),
    atp7b_expected_min=sig(min(exp)), atp7b_expected_max=sig(max(exp)),
    atp7b_expected_z_min=sig(min(exp) / h.his_se), atp7b_expected_z_max=sig(max(exp) / h.his_se),
    his_per_cer_min=sig(min(-cer[rs]["his_per_cer"] for rs in cer)),
    his_per_cer_max=sig(max(-cer[rs]["his_per_cer"] for rs in cer)))
json.dump(cer, open(RES / "ceruloplasmin.json", "w"), indent=1)

json.dump(num, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True, allow_nan=False)
print(json.dumps(num, indent=1))
