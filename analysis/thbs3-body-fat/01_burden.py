#!/usr/bin/env python3
"""Gene-burden results of THBS3 in Genebass (UK Biobank exomes) for body-composition and related traits.

Reads the cached Genebass PheWAS of THBS3 (pLoF, missense|LC and synonymous burden sets) and gene QC, and writes
  results/burden_traits.tsv   selected traits x sex x burden set: beta, SE, signed z, P, n
  results/burden.json         CAF and expected allele count, exome-wide hits, sex contrasts, side signals,
                              the THBS3 rows of Kosmicki et al. 2026 Table S27, and the gene count of Table S4
The burden betas are in the units of Genebass's trait definitions; z and P are what the page compares.
"""
import json

import numpy as np
import openpyxl
import pandas as pd
from scipy import stats

from common import ENSG, GB, GB_SIG, GENE, KOS, RES, aid, load_json, phewas

RES.mkdir(exist_ok=True)

# Traits drawn in Fig. 1B (custom Genebass definitions, available for both sexes and each sex).
TRAITS = [
    ("BFPadjBMI", "Body-fat % adjusted for BMI", "impedance"),
    ("body_fat_percent", "Body-fat %", "impedance"),
    ("WCadjBMI", "Waist adjusted for BMI", "tape"),
    ("HCadjBMI", "Hip adjusted for BMI", "tape"),
    ("FFMIadjBMI", "Fat-free mass index adjusted for BMI", "impedance"),
    ("WBFFMadjBMI", "Fat-free mass adjusted for BMI", "impedance"),
    ("BMI", "BMI", "scale"),
    ("height", "Height", "stadiometer"),
    ("HGSadjHtWt", "Grip strength adjusted for height and weight", "dynamometer"),
]
# Further rows reported in the text (both sexes): standard UK Biobank fields, inverse-normal transformed.
EXTRA = {
    "body_fat_pct_23099": "continuous-23099-both_sexes--irnt",
    "fat_mass_23100": "continuous-23100-both_sexes--irnt",
    "ffm_23101": "continuous-23101-both_sexes--irnt",
    "trunk_fat_pct_23127": "continuous-23127-both_sexes--irnt",
    "creatinine_30700": "continuous-30700-both_sexes--irnt",
    "cystatin_c_30720": "continuous-30720-both_sexes--irnt",
    "grip_unadjusted": "continuous-hand_grip_strength_custom-both_sexes--custom",
}
# Connective-tissue side signals (binary), named in the limitations.
SIDE = {
    "carpal_tunnel_surgery_selfreport": "categorical-20004-both_sexes-1501-",
    "carpal_tunnel_release_opcs_A651": "categorical-41200-both_sexes-A651-",
    "G56_upper_limb_mononeuropathy": "icd_first_occurrence-131074-both_sexes--",
    "M65_synovitis_tenosynovitis": "icd_first_occurrence-131938-both_sexes--",
}

rows = []
pws = {bs: phewas(bs) for bs in ("pLoF", "missense|LC", "synonymous")}
for bs, pw in pws.items():
    idx = pw.set_index("analysis_id")
    for code, label, kind in TRAITS:
        for sex in ("both", "female", "male"):
            a = aid(code, sex)
            if a not in idx.index:
                raise RuntimeError(f"{a} missing from the {bs} PheWAS")
            r = idx.loc[a]
            rows.append(dict(burden_set=bs, trait=code, label=label, readout=kind, sex=sex, analysis_id=a,
                             n=int(r.n_cases), beta=float(r.BETA_Burden), se=float(r.se), z=float(r.z),
                             p=float(r.Pvalue_Burden), n_variants=int(r.total_variants)))
    for name, a in EXTRA.items():
        r = idx.loc[a]
        rows.append(dict(burden_set=bs, trait=name, label=r.description, readout="standard field", sex="both",
                         analysis_id=a, n=int(r.n_cases), beta=float(r.BETA_Burden), se=float(r.se), z=float(r.z),
                         p=float(r.Pvalue_Burden), n_variants=int(r.total_variants)))
tab = pd.DataFrame(rows).sort_values(["burden_set", "trait", "sex"]).reset_index(drop=True)
tab.to_csv(RES / "burden_traits.tsv", sep="\t", index=False, float_format="%.6g")


def get(bs, trait, sex):
    r = tab[(tab.burden_set == bs) & (tab.trait == trait) & (tab.sex == sex)]
    if len(r) != 1:
        raise RuntimeError(f"{bs} {trait} {sex}: {len(r)} rows")
    return r.iloc[0]


def sexdiff(trait, bs="pLoF"):
    f, m = get(bs, trait, "female"), get(bs, trait, "male")
    zd = (f.beta - m.beta) / np.sqrt(f.se ** 2 + m.se ** 2)
    return dict(beta_female=f.beta, beta_male=m.beta, ratio=f.beta / m.beta, z_diff=zd, p_diff=2 * stats.norm.sf(abs(zd)))


out = {}
# gene QC: cumulative allele frequency (CAF) of pLoF and the expected allele count (2 x CAF x n)
gq = pd.DataFrame(load_json(GB / "geneqc_pLoF.json"))
g = gq[gq.gene_id == ENSG]
if len(g) != 1:
    raise RuntimeError(f"gene QC rows for {GENE}: {len(g)}")
caf = float(g.CAF.iloc[0])
n_f = int(get("pLoF", "FFMIadjBMI", "female").n)
out["caf_pLoF"] = caf
out["caf_pLoF_pct"] = 100 * caf
out["expected_ac_women_ffmi"] = 2 * caf * n_f
out["approx_carriers_both_bfp"] = 2 * caf * int(get("pLoF", "BFPadjBMI", "both").n)
out["keep_gene_burden"] = bool(g.keep_gene_burden.iloc[0])
out["lambda_gc_burden_pLoF"] = float(g.annotation_lambda_gc_burden.iloc[0])
out["lambda_gc_burden_synonymous"] = float(g.synonymous_lambda_gc_burden.iloc[0])

pl = pws["pLoF"]
out["n_phenotypes_tested"] = int(pl.Pvalue_Burden.notna().sum())
hits = pl[pl.Pvalue_Burden < GB_SIG].sort_values("Pvalue_Burden")
out["exome_wide_hits"] = [dict(analysis_id=r.analysis_id, description=r.description, beta=float(r.BETA_Burden),
                               p=float(r.Pvalue_Burden)) for r in hits.itertuples()]
out["n_exome_wide_hits"] = len(hits)
out["sex_contrast"] = {t: sexdiff(t) for t in ("FFMIadjBMI", "BFPadjBMI", "WCadjBMI", "height")}
idx = pl.set_index("analysis_id")
out["side_signals"] = {k: dict(description=str(idx.loc[a].description), n_cases=int(idx.loc[a].n_cases),
                               beta=float(idx.loc[a].BETA_Burden), p=float(idx.loc[a].Pvalue_Burden))
                       for k, a in SIDE.items()}

# Kosmicki et al. 2026 supplementary tables: THBS3 rows (height burden in S6, impedance PheWAS rows in S27)
wb = openpyxl.load_workbook(KOS, read_only=True)
s27 = [r for r in list(wb["Table S27"].iter_rows(values_only=True))[2:] if r[0] == GENE]
if not s27:
    raise RuntimeError("no THBS3 rows in Kosmicki Table S27")
hdr27 = list(wb["Table S27"].iter_rows(values_only=True))[1]
out["kosmicki_s27_header"] = [str(h) for h in hdr27[:6]]
out["kosmicki_s27_thbs3"] = [dict(trait=str(r[1]), type=str(r[2]), mask=str(r[3]), effect=float(r[4]), p=float(r[5]))
                             for r in s27]
s4 = list(wb["Table S4"].iter_rows(values_only=True))
hdr4 = None
for i, r in enumerate(s4[:5]):
    if r and "Gene symbol" in [str(x) for x in r]:
        hdr4 = i
if hdr4 is None:
    raise RuntimeError("Table S4 header not found")
genes4 = [r[0] for r in s4[hdr4 + 1:] if r and r[0]]
out["kosmicki_s4_n_genes"] = len(genes4)
out["kosmicki_s4_has_thbs3"] = GENE in genes4

json.dump(out, open(RES / "burden.json", "w"), indent=1, sort_keys=True)
f = get("pLoF", "FFMIadjBMI", "female")
b = get("pLoF", "BFPadjBMI", "both")
print(f"FFMIadjBMI women beta {f.beta:.6g} P {f.p:.4g}; BFPadjBMI both beta {b.beta:.6g} P {b.p:.4g}; "
      f"CAF {caf:.4g}; expected AC {2 * caf * n_f:.1f}; hits {len(hits)}")
for t, d in out["sex_contrast"].items():
    print(f"sex contrast {t}: z_diff {d['z_diff']:.2f} P {d['p_diff']:.3g}")
print("Kosmicki S27 THBS3:", out["kosmicki_s27_thbs3"])
