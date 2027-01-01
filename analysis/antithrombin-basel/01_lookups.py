#!/usr/bin/env python3
"""Antithrombin Basel (SERPINC1 p.Pro73Leu) and antithrombin Dublin (p.Val30Glu) in FinnGen, UK Biobank and MVP.

Reads the per-endpoint row extracts written by fetch_data.sh and writes
  results/lookups.tsv   one row per variant x cohort x endpoint: log OR, SE, P, OR with 95% CI, allele frequency,
                        power to detect OR 2 (two-sided alpha 0.05), and for FinnGen the carrier count, the expected
                        number of carrier cases under no effect, and the largest absolute excess risk in carriers
                        compatible with the upper 95% confidence bound
  results/lookups.json  the same keyed by variant | cohort | endpoint, plus antithrombin activity and the variant
                        record (genotyping, imputation quality, frequencies)
Odds ratios are exp(beta), CIs exp(beta +/- 1.96 SE). A missing row raises an error.
"""
import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
RES.mkdir(exist_ok=True)
DL = DATA / "antithrombin-basel" / "dl"
FG = DL / "finngen"
Z = stats.norm.isf(0.025)

VARIANTS = {"Basel": (173914743, "G", "A", "rs121909551", "p.Pro73Leu"),
            "Dublin": (173914872, "A", "T", "rs2227624", "p.Val30Glu")}
RELEASE = ["I9_VTE", "I9_PULMEMB", "I9_PHLETHROMBDVTLOW", "I9_STR", "C_STROKE", "I9_TIA", "I9_MI_STRICT", "I9_CHD",
           "I9_IHD", "D3_COAGOTHER"]
UKBB = ["I9_VTE", "I9_PULMEMB", "I9_PHLETHROMBDVTLOW", "I9_STR", "C_STROKE", "I9_TIA", "I9_MI_STRICT", "I9_CHD"]
MVP = ["I9_MI_STRICT", "I9_IHD", "I9_PULMEMB"]


def read(path):
    df = pd.read_csv(path, sep="\t", dtype=str)
    df.columns = [c.lstrip("#") for c in df.columns]
    if df.empty:
        raise RuntimeError(f"no rows in {path}")
    return df


def row(df, var, poscol, refcol, altcol):
    pos, ref, alt = VARIANTS[var][:3]
    r = df[(df[poscol].astype(int) == pos) & (df[refcol] == ref) & (df[altcol] == alt)]
    if len(r) != 1:
        raise RuntimeError(f"{var}: {len(r)} matching rows")
    return r.iloc[0]


def power(se, odds=2.0):
    d = math.log(odds) / se
    return float(stats.norm.cdf(d - Z) + stats.norm.cdf(-d - Z))


def record(var, cohort, ep, b, se, p, af):
    b, se, p, af = float(b), float(se), float(p), float(af)
    return dict(variant=var, cohort=cohort, endpoint=ep, beta=b, se=se, p=p, OR=math.exp(b),
                OR_lo=math.exp(b - Z * se), OR_hi=math.exp(b + Z * se), af=af, power_OR2=power(se))


man = pd.read_csv(FG / "finngen_R12_manifest.tsv", sep="\t").set_index("phenocode")
rows = []
for ep in RELEASE:
    df = read(FG / f"release_{ep}.tsv")
    nca, nco = int(man.loc[ep, "num_cases"]), int(man.loc[ep, "num_controls"])
    for var in VARIANTS:
        r = row(df, var, "pos", "ref", "alt")
        d = record(var, "FinnGen", ep, r.beta, r.sebeta, r.pval, r.af_alt)
        af, afc, afn = float(r.af_alt), float(r.af_alt_cases), float(r.af_alt_controls)
        carriers = 2 * af * (1 - af) * (nca + nco)          # expected heterozygotes in the analysis
        exp_cases = 2 * afn * nca                           # carrier cases expected under no effect
        p0 = exp_cases / carriers                           # carriers' risk under no effect (baseline risk)

        def excess(odds_ratio):
            """Absolute excess risk in carriers at this odds ratio: baseline odds times the odds ratio, as a risk."""
            return p0 * odds_ratio / (1 - p0 + p0 * odds_ratio) - p0
        d.update(n_cases=nca, n_controls=nco, carriers=carriers, carrier_cases=2 * afc * nca,
                 expected_carrier_cases=exp_cases, prevalence=nca / (nca + nco), baseline_risk=p0,
                 # largest absolute excess risk in carriers compatible with the upper 95% bound
                 max_abs_excess=max(0.0, excess(d["OR_hi"])),
                 # the excess an odds ratio of 2 would imply, for scale
                 abs_excess_if_OR2=excess(2.0))
        rows.append(d)
for ep in UKBB:
    df = read(FG / f"ukbb_meta_{ep}.tsv")
    for var in VARIANTS:
        r = row(df, var, "POS", "REF", "ALT")
        d = record(var, "UK Biobank", ep, r.UKBB_beta, r.UKBB_sebeta, r.UKBB_pval, r.UKBB_af_alt)
        # FinnGen versus UK Biobank heterogeneity
        fb, fse = float(r.FINNGEN_beta), float(r.FINNGEN_sebeta)
        zd = (fb - d["beta"]) / math.sqrt(fse ** 2 + d["se"] ** 2)
        d.update(p_het_finngen=float(2 * stats.norm.sf(abs(zd))), meta_beta=float(r.all_inv_var_meta_beta),
                 meta_se=float(r.all_inv_var_meta_sebeta), meta_p=float(r.all_inv_var_meta_p))
        d["meta_OR"], d["meta_OR_lo"], d["meta_OR_hi"] = (math.exp(d["meta_beta"]),
                                                          math.exp(d["meta_beta"] - Z * d["meta_se"]),
                                                          math.exp(d["meta_beta"] + Z * d["meta_se"]))
        rows.append(d)
for ep in MVP:
    df = read(FG / f"mvp_ukbb_meta_{ep}.tsv")
    for var in VARIANTS:
        r = row(df, var, "POS", "REF", "ALT")
        if r.MVP_EUR_beta in ("NA", "") or pd.isna(r.MVP_EUR_beta):
            print(f"WARNING {var} {ep}: no MVP European estimate", file=sys.stderr)
            continue
        rows.append(record(var, "MVP (European)", ep, r.MVP_EUR_beta, r.MVP_EUR_sebeta, r.MVP_EUR_pval,
                           r.MVP_EUR_af_alt))
tab = pd.DataFrame(rows).sort_values(["variant", "cohort", "endpoint"]).reset_index(drop=True)
tab.to_csv(RES / "lookups.tsv", sep="\t", index=False, float_format="%.6g")

out = {f"{r['variant']} | {r['cohort']} | {r['endpoint']}": {k: v for k, v in r.items() if not (isinstance(v, float) and np.isnan(v))}
       for r in tab.to_dict("records")}
# antithrombin activity (Kanta laboratory values, rank-normalized)
lab = read(FG / "lab_3000515.tsv")
# people with an antithrombin activity measurement, from FinnGen's Kanta laboratory GWAS summary table
kanta = pd.read_csv(FG / "kanta_labs_summary.txt", sep="\t", dtype=str)
kanta = kanta[kanta.OMOPID == "3000515"]
if len(kanta) != 1:
    raise RuntimeError(f"OMOP 3000515: {len(kanta)} rows in kanta_labs_summary.txt")
n_lab = int(kanta.iloc[0].N_total)
out["antithrombin_activity"] = {"n_tested": n_lab}
for var in VARIANTS:
    r = row(lab, var, "pos", "ref", "alt")
    b, se, af = float(r.beta), float(r.sebeta), float(r.af_alt)
    out["antithrombin_activity"][var] = dict(beta=b, se=se, lo=b - Z * se, hi=b + Z * se, p=float(r.pval),
                                             af=af, carriers=2 * af * (1 - af) * n_lab)
# variant record from the FinnGen browser
a = json.load(open(DL / "api" / "finngen_r12_variant_1_173914743_G_A.json"))["variant"]["annotation"]["annot"]
chips = [k for k in a if k.startswith("CHIP_AxiomGT1")]
out["basel_variant_record"] = dict(
    info=float(a["INFO"]), af=float(a["AF"]), ac_het=int(a["AC_Het"]), ac_hom=int(a["AC_Hom"]),
    n_axiom_batches=len(chips), n_axiom_batches_genotyped=int(sum(a[k] == "1" for k in chips)),
    gnomad_exome_af_fin=float(a["EXOME_AF_fin"]), gnomad_exome_af_nfe=float(a["EXOME_AF_nfe"]),
    enrichment_fin_vs_nfe=float(a["EXOME_AF_fin"]) / float(a["EXOME_AF_nfe"]))
json.dump(out, open(RES / "lookups.json", "w"), indent=1, sort_keys=True)

pd.set_option("display.width", 220)
show = tab[["variant", "cohort", "endpoint", "OR", "OR_lo", "OR_hi", "p", "af", "power_OR2"]]
print(show.to_string(index=False, float_format=lambda x: f"{x:.4g}"))
b = tab[(tab.variant == "Basel") & (tab.cohort == "FinnGen")]
print(b[["endpoint", "carriers", "carrier_cases", "expected_carrier_cases", "max_abs_excess", "abs_excess_if_OR2"]]
      .to_string(index=False, float_format=lambda x: f"{x:.4g}"))
print(out["antithrombin_activity"], out["basel_variant_record"])
