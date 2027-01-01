#!/usr/bin/env python3
"""Gene-burden rows of the gene for the configured traits in three masks, phenome-wide summaries and gene QC.

Writes results/burden.tsv, results/phewas_summary.tsv, results/phewas_plof.tsv and results/numbers_01.json.
"""
import numpy as np
from scipy import stats

import config as C
from gb_common import (EXOME_WIDE_P, MASKS, RES, aid, burden_row, cds_length, dump, load, phewas, row_aid, signed_z,
                       write_tsv)

num, rows, summ = {}, [], []
for m in MASKS:
    key = m.replace("|", "")
    for code, name in C.TRAITS.items():
        r = burden_row(m, code)
        z = signed_z(r["BETA_Burden"], r["Pvalue_Burden"])
        rows.append(dict(mask=m, field=code, trait=name, beta_burden=r["BETA_Burden"], p_burden=r["Pvalue_Burden"],
                         z_burden=z, p_skato=r["Pvalue"], p_skat=r["Pvalue_SKAT"], total_variants=r["total_variants"]))
        num[f"burden_{key}_{code}_beta"] = r["BETA_Burden"]
        num[f"burden_{key}_{code}_p"] = r["Pvalue_Burden"]
        num[f"burden_{key}_{code}_z"] = z
        num[f"burden_{key}_{code}_p_skato"] = r["Pvalue"]
        num[f"burden_{key}_{code}_nvar"] = r["total_variants"]
    pw = [r for r in phewas(m)["phewas"] if r.get("Pvalue_Burden") is not None]
    p = np.array([r["Pvalue_Burden"] for r in pw], float)
    p = p[(p > 0) & (p <= 1)]
    lam = float(np.median(stats.chi2.isf(p, 1)) / stats.chi2.ppf(0.5, 1))
    sig = sorted([r for r in pw if r["Pvalue_Burden"] < EXOME_WIDE_P], key=lambda r: r["Pvalue_Burden"])
    order = sorted(pw, key=lambda r: r["Pvalue_Burden"])
    num[f"phewas_{key}_n_pheno"] = len(pw)
    num[f"phewas_{key}_n_sig"] = len(sig)
    num[f"phewas_{key}_lambda_burden"] = lam
    for code in C.TRAITS:
        num[f"phewas_{key}_rank_{code}"] = 1 + [row_aid(r) for r in order].index(aid(code))
    for r in sig:
        summ.append(dict(mask=m, analysis_id=row_aid(r), beta_burden=r["BETA_Burden"], p_burden=r["Pvalue_Burden"]))
    if m == "pLoF":   # every pLoF burden P value, for the phenome-wide panel of the figure
        write_tsv(RES / "phewas_plof.tsv", [dict(analysis_id=row_aid(r), p_burden=r["Pvalue_Burden"]) for r in pw],
                  ["analysis_id", "p_burden"])
        num["cds_length_nt"] = cds_length(phewas(m)["gene"])
    print(f"{m}: {len(pw)} phenotypes, {len(sig)} with P_burden < {EXOME_WIDE_P}: "
          + ", ".join(f"{row_aid(r)} {r['Pvalue_Burden']:.3g}" for r in sig) + f"; lambda {lam:.3f}")
for q in load("gene_analysis_qc.json"):
    key = q["annotation"].replace("|", "")
    num[f"geneqc_{key}_caf"] = q["CAF"]
    num[f"geneqc_{key}_lambda_burden"] = q["annotation_lambda_gc_burden"]
    num[f"geneqc_{key}_keep_burden"] = bool(q["keep_gene_burden"])
write_tsv(RES / "burden.tsv", rows, ["mask", "field", "trait", "beta_burden", "p_burden", "z_burden", "p_skato",
                                     "p_skat", "total_variants"])
write_tsv(RES / "phewas_summary.tsv", summ, ["mask", "analysis_id", "beta_burden", "p_burden"])
dump("numbers_01.json", num)
for r in rows:
    print(f"  {r['mask']:12s} {r['trait']:28s} beta {r['beta_burden']:+.5f} P {r['p_burden']:.3g} z {r['z_burden']:+.2f} "
          f"nvar {r['total_variants']}")
