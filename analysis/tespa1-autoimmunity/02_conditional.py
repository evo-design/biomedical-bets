#!/usr/bin/env python3
"""Step 2: approximate two-variant conditional analysis of R282C against every linked variant, from FinnGen release 12
summary statistics.

Partners: every variant with r2 >= 0.5 to R282C in the FinnGen LD server (SISu v4.2 panel), plus every member of the
SuSiE credible set that contains R282C in any of the four fine-mapped endpoints (one more variant, 12:55828338:G:C).
Linkage: the in-sample r2 to R282C reported in FinnGen's own fine-mapping output for non-thyroid autoimmune disease
(column lead_r2_99 of the 99% credible set led by R282C, which contains every partner), i.e. LD from the FinnGen
genotypes that gave the summary statistics. For each endpoint and partner j,
    z(R282C | j) = (z_R282C - r z_j) / sqrt(1 - r^2),   z(j | R282C) = (z_j - r z_R282C) / sqrt(1 - r^2),
with r = +sqrt(r2) when both alleles are minor (coupling phase; D' > 0.85 for every partner in the SISu panel) and
-sqrt(r2) otherwise. Call per endpoint: PASS if R282C keeps |z| >= 1.96 given every partner and no partner keeps
|z| >= 1.96 given R282C; PARTNER PREFERRED if some partner keeps |z| >= 1.96 given R282C while R282C falls below 1.96
given that partner; otherwise INCONCLUSIVE. The residual z of a partner is also recorded with its sign relative to
R282C's marginal z (same or opposite direction). Sensitivity: every in-sample r2 shifted by -0.03 and +0.03, and the
SISu v4.2 reference-panel r2 in place of the in-sample r2.

Writes results/conditional_pairs.tsv, results/conditional_calls.tsv, results/numbers_conditional.json.
"""
import json
import math
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

DL = DATA / "tespa1-autoimmunity" / "dl"
OUT = HERE / "results"
LEAD = "12:54963054:G:A"
Z = 1.96
R2_MIN = 0.5
# Twelve atopic and autoimmune endpoints (composite first), then the two lymphoma endpoints and inflammatory bowel
# disease: the 15 endpoints of Fig. 1B.
ENDPOINTS = ["AUTOIMMUNE", "AUTOIMMUNE_NONTHYROID", "L12_ATOPIC", "ALLERG_RHINITIS", "J10_ASTHMA_EXMORE",
             "ASTHMA_CHILD_EXMORE", "T1D",
             "M13_RHEUMA", "L12_PSORIASIS", "E4_HYTHY_AI_STRICT", "K11_COELIAC", "D3_SARCOIDOSIS",
             "C3_NONHODGKIN_EXALLC", "CD2_NONFOLLICULAR_LYMPHOMA_EXALLC", "K11_IBD_STRICT"]


def load_ss(ep):
    df = pd.read_csv(DL / "finngen" / f"ss_{ep}.tsv", sep="\t", dtype={"#chrom": str})
    df["v"] = df["#chrom"] + ":" + df["pos"].astype(str) + ":" + df["ref"] + ":" + df["alt"]
    return df.set_index("v")


ld = json.load(open(DL / "ld" / "ld_R282C_sisu42_w5M_r2ge0.1.json"))["ld"]
ldd = {}
for x in ld:
    other = x["variation2"] if x["variation1"] == LEAD else x["variation1"]
    ldd[other] = (float(x["r2"]), float(x["d_prime"]))
partners_r2 = sorted(v for v, (r2, dp) in ldd.items() if r2 >= R2_MIN)

# Members of the SuSiE credible set that contains R282C, in each fine-mapped endpoint
SUSIE = ["AUTOIMMUNE", "AUTOIMMUNE_NONTHYROID", "L12_ATOPIC", "ALLERG_RHINITIS"]
sus = {ep: pd.read_csv(DL / "finngen" / f"susie_{ep}.tsv", sep="\t", low_memory=False) for ep in SUSIE}
cs_members = {}
for ep, s in sus.items():
    lead_rows = s[(s.v == LEAD) & (s.cs != -1)]
    if len(lead_rows) != 1:
        raise RuntimeError(f"{ep}: expected R282C in one credible set, found {len(lead_rows)}")
    lr = lead_rows.iloc[0]
    cs_members[ep] = sorted(s[(s.region == lr.region) & (s.cs == lr.cs)].v)
extra = sorted({v for m in cs_members.values() for v in m} - set(partners_r2) - {LEAD})
print(f"credible-set members added to the partner set: {extra}")
partners = sorted(set(partners_r2) | set(extra))
missing_ld = [v for v in partners if v not in ldd]
if missing_ld:
    raise RuntimeError(f"no SISu LD for partners {missing_ld}")

# In-sample r2 to R282C from FinnGen's fine-mapping of non-thyroid autoimmune disease (99% credible set led by R282C)
nt = sus["AUTOIMMUNE_NONTHYROID"].set_index("v")
cs99 = nt.loc[LEAD, "cs_99"]
if cs99 == -1 or float(nt.loc[LEAD, "lead_r2_99"]) != 1.0:
    raise RuntimeError("R282C does not lead a 99% credible set for AUTOIMMUNE_NONTHYROID")
r2_in = {}
for v in partners:
    if v not in nt.index or nt.loc[v, "cs_99"] != cs99 or pd.isna(nt.loc[v, "lead_r2_99"]):
        raise RuntimeError(f"no in-sample r2 to R282C for partner {v}")
    r2_in[v] = float(nt.loc[v, "lead_r2_99"])
print(f"{len(partners)} partners ({len(partners_r2)} with SISu r2 >= {R2_MIN}); credible-set sizes "
      f"{ {ep: len(m) for ep, m in cs_members.items()} }")
LDSRC = {"finngen": r2_in, "sisu": {v: ldd[v][0] for v in partners}}
SPECS = [("finngen", 0.0), ("finngen", -0.03), ("finngen", 0.03), ("sisu", 0.0)]


def cond(zi, zj, r):
    return (zi - r * zj) / math.sqrt(1 - r * r)


ss = {ep: load_ss(ep) for ep in ENDPOINTS}
pairs, calls = [], []
for ep in ENDPOINTS:
    df = ss[ep]
    zl = float(df.loc[LEAD].beta / df.loc[LEAD].sebeta)
    for src, shift in SPECS:
        rows = []
        for v in partners:
            if v not in df.index:
                raise RuntimeError(f"{ep}: partner {v} missing from summary statistics")
            r2 = min(max(LDSRC[src][v] + shift, 0.0), 0.999)
            sign = 1.0 if float(df.loc[v].af_alt) < 0.5 else -1.0
            r = sign * math.sqrt(r2)
            zj = float(df.loc[v].beta / df.loc[v].sebeta)
            zpl = cond(zj, zl, r)
            rows.append({"endpoint": ep, "ld": src, "r2_shift": shift, "partner": v, "pos": int(v.split(":")[1]),
                         "nearest_genes": str(df.loc[v].nearest_genes), "r2": r2, "r2_finngen": r2_in[v],
                         "r2_sisu": ldd[v][0], "d_prime": ldd[v][1], "in_r2_set": v in partners_r2,
                         "z_lead": zl, "z_partner": zj, "p_partner": float(df.loc[v].pval),
                         "z_lead_given_partner": cond(zl, zj, r), "z_partner_given_lead": zpl,
                         "same_direction": bool(zpl * zl > 0)})
        lead_ok = all(abs(x["z_lead_given_partner"]) >= Z for x in rows)
        no_partner = all(abs(x["z_partner_given_lead"]) < Z for x in rows)
        pref = sorted(x["partner"] for x in rows if abs(x["z_partner_given_lead"]) >= Z and abs(x["z_lead_given_partner"]) < Z)
        keep = sorted(x["partner"] for x in rows if abs(x["z_partner_given_lead"]) >= Z)
        keep_same = sorted(x["partner"] for x in rows if abs(x["z_partner_given_lead"]) >= Z and x["same_direction"])
        call = "PASS" if (lead_ok and no_partner) else ("PARTNER_PREFERRED" if pref else "INCONCLUSIVE")
        mn = min(rows, key=lambda x: abs(x["z_lead_given_partner"]))
        mx = max(rows, key=lambda x: abs(x["z_partner_given_lead"]))
        r13 = [x for x in rows if x["in_r2_set"]]
        mx13 = max(r13, key=lambda x: abs(x["z_partner_given_lead"]))
        top = max([(LEAD, zl)] + [(x["partner"], x["z_partner"]) for x in rows], key=lambda t: abs(t[1]))
        calls.append({"endpoint": ep, "ld": src, "r2_shift": shift, "call": call, "z_lead": zl,
                      "min_abs_z_lead_given_partner": abs(mn["z_lead_given_partner"]), "closest_partner": mn["partner"],
                      "max_abs_z_partner_given_lead": abs(mx["z_partner_given_lead"]), "strongest_partner": mx["partner"],
                      "strongest_same_direction": mx["same_direction"],
                      "max_abs_z_partner_given_lead_r2set": abs(mx13["z_partner_given_lead"]),
                      "strongest_partner_r2set": mx13["partner"],
                      "n_partners_keep": len(keep), "partners_keep": ";".join(keep),
                      "partners_keep_same_direction": ";".join(keep_same), "partners_preferred": ";".join(pref),
                      "top_marginal_variant": top[0]})
        if shift == 0.0:
            pairs.extend(rows)

pairs = pd.DataFrame(pairs)
calls = pd.DataFrame(calls)

# Regional association table for the locus map (Fig. 2A): -log10 P for three endpoints over 54.4-56.7 Mb.
REG = ["AUTOIMMUNE_NONTHYROID", "E4_HYTHY_AI_STRICT", "L12_ATOPIC"]
base = ss[REG[0]]
win = base[(base.pos >= 54_400_000) & (base.pos <= 56_700_000)].index
reg = pd.DataFrame({"v": win, "pos": base.loc[win, "pos"].astype(int).values})
for ep in REG:
    reg[f"mlogp_{ep}"] = ss[ep].reindex(win)["mlogp"].round(4).values
reg["r2_lead"] = [1.0 if v == LEAD else ldd.get(v, (float("nan"), 0))[0] for v in win]
reg["partner"] = reg.v.isin(partners)
reg.sort_values("pos").to_csv(OUT / "regional.tsv", sep="\t", index=False, float_format="%.6g")
pairs.to_csv(OUT / "conditional_pairs.tsv", sep="\t", index=False, float_format="%.6g")
calls.to_csv(OUT / "conditional_calls.tsv", sep="\t", index=False, float_format="%.6g")

c0 = calls[(calls.ld == "finngen") & (calls.r2_shift == 0.0)].set_index("endpoint")
cS = calls[calls.ld == "sisu"].set_index("endpoint")
p0 = pairs[pairs.ld == "finngen"]
pS = pairs[pairs.ld == "sisu"]


def call_summary(c, ep):
    return {"call": c.loc[ep, "call"], "min_lead": float(c.loc[ep, "min_abs_z_lead_given_partner"]),
            "max_partner": float(c.loc[ep, "max_abs_z_partner_given_lead"]),
            "max_partner_r2set": float(c.loc[ep, "max_abs_z_partner_given_lead_r2set"]),
            "n_keep": int(c.loc[ep, "n_partners_keep"]), "z_lead": float(c.loc[ep, "z_lead"]),
            "closest_partner": c.loc[ep, "closest_partner"], "strongest_partner": c.loc[ep, "strongest_partner"],
            "strongest_same_direction": bool(c.loc[ep, "strongest_same_direction"])}


dr2 = [r2_in[v] - ldd[v][0] for v in partners_r2]
num = {"n_partners": len(partners), "n_partners_r2": len(partners_r2), "cs_extra": extra,
       "n_cs": {ep: len(m) for ep, m in cs_members.items()},
       "r2_min_partner": min(ldd[v][0] for v in partners_r2), "r2_max_partner": max(ldd[v][0] for v in partners_r2),
       "r2_finngen_min_partner": min(r2_in[v] for v in partners_r2),
       "r2_finngen_max_partner": max(r2_in[v] for v in partners_r2),
       "r2_finngen_minus_sisu": [min(dr2), max(dr2)], "n_endpoints": len(ENDPOINTS),
       "dprime_min_partner": min(ldd[v][1] for v in partners_r2),
       "partner_span_mb": [min(int(v.split(":")[1]) for v in partners_r2) / 1e6,
                           max(int(v.split(":")[1]) for v in partners_r2) / 1e6],
       "calls": {ep: call_summary(c0, ep) for ep in ENDPOINTS},
       "calls_sisu": {ep: call_summary(cS, ep) for ep in ENDPOINTS},
       "calls_shift": {f"{r.endpoint}|{r.ld}|{r.r2_shift:+.2f}": r.call for r in calls.itertuples()},
       "keep_composite": {r.partner: abs(r.z_partner_given_lead) for r in p0[(p0.endpoint == "AUTOIMMUNE")].itertuples()
                          if abs(r.z_partner_given_lead) >= Z}}
# the credible-set variant outside the r2 >= 0.5 set, for non-thyroid autoimmune disease and the composite
num["cs_extra_detail"] = {}
for v in extra:
    d = {"r2_finngen": r2_in[v], "r2_sisu": ldd[v][0], "d_prime": ldd[v][1],
         "af": float(ss["AUTOIMMUNE_NONTHYROID"].loc[v, "af_alt"]),
         "nearest_genes": str(ss["AUTOIMMUNE_NONTHYROID"].loc[v, "nearest_genes"]),
         "pip_nonthyroid": float(nt.loc[v, "prob"]), "pip_r282c_nonthyroid": float(nt.loc[LEAD, "prob"])}
    for ep in ("AUTOIMMUNE_NONTHYROID", "AUTOIMMUNE"):
        a = p0[(p0.endpoint == ep) & (p0.partner == v)].iloc[0]
        b = pS[(pS.endpoint == ep) & (pS.partner == v)].iloc[0]
        d[ep] = {"z_partner": float(a.z_partner), "p_partner": float(a.p_partner),
                 "partner_given_lead": float(a.z_partner_given_lead), "lead_given_partner": float(a.z_lead_given_partner),
                 "partner_given_lead_sisu": float(b.z_partner_given_lead),
                 "lead_given_partner_sisu": float(b.z_lead_given_partner)}
    num["cs_extra_detail"][v] = d
# non-thyroid autoimmune disease against the 13 variants with r2 >= 0.5, under every LD specification
ntc = calls[calls.endpoint == "AUTOIMMUNE_NONTHYROID"]
num["nonthyroid_r2set"] = {f"{r.ld}|{r.r2_shift:+.2f}": {"max_partner": float(r.max_abs_z_partner_given_lead_r2set),
                                                        "min_lead": float(r.min_abs_z_lead_given_partner)}
                           for r in ntc.itertuples()}
hy = p0[(p0.endpoint == "E4_HYTHY_AI_STRICT")].set_index("partner")
num["hypothyroid_56340993"] = {"partner_given_lead": float(abs(hy.loc["12:56340993:C:T", "z_partner_given_lead"])),
                               "lead_given_partner": float(abs(hy.loc["12:56340993:C:T", "z_lead_given_partner"])),
                               "r2": float(hy.loc["12:56340993:C:T", "r2"])}
num["window_top"] = {}
for ep in REG:
    top = reg.loc[reg[f"mlogp_{ep}"].idxmax()]
    num["window_top"][ep] = {"variant": top.v, "mlogp": float(top[f"mlogp_{ep}"]),
                             "r2_lead": None if pd.isna(top.r2_lead) else float(top.r2_lead),
                             "nearest_genes": str(ss[ep].loc[top.v, "nearest_genes"]),
                             "af": float(ss[ep].loc[top.v, "af_alt"]),
                             "mlogp_r282c": float(reg.loc[reg.v == LEAD, f"mlogp_{ep}"].iloc[0])}
json.dump(num, open(OUT / "numbers_conditional.json", "w"), indent=1, sort_keys=True)
pd.set_option("display.width", 220)
print(calls.to_string(index=False))
