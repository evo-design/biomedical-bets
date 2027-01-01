#!/usr/bin/env python3
"""ATG4C pLoF burden in Genebass (UK Biobank exomes): liver enzymes, SHBG, testosterone, and phenome context.

Writes
  results/genebass_traits.tsv   the traits of common.TRAITS: beta, SE, signed z, P, n
  results/phewas.tsv            every phenotype of the ATG4C pLoF PheWAS (for the phenome panel), sorted
  results/genebass.json         CAF, Bonferroni and exome-wide hits, and the context rows named on the page
"""
import json

import numpy as np
import pandas as pd

from common import ENSG, GB, GB_SIG, GENE, RES, TRAITS, load_json, phewas

RES.mkdir(exist_ok=True)
pw = phewas()
pw["se"] = np.abs(pw.BETA_Burden) / np.abs(pw.z).replace(0, np.nan)
idx = pw.set_index("analysis_id")

rows = []
for key, label, a, _ in TRAITS:
    r = idx.loc[a]
    rows.append(dict(trait=key, label=label, analysis_id=a, n=int(r.n_cases), beta=float(r.BETA_Burden),
                     se=float(r.se), z=float(r.z), p=float(r.Pvalue_Burden), n_variants=int(r.total_variants)))
pd.DataFrame(rows).to_csv(RES / "genebass_traits.tsv", sep="\t", index=False, float_format="%.6g")

ph = pw[["analysis_id", "trait_type", "description", "coding_description", "category", "n_cases", "BETA_Burden",
         "Pvalue_Burden", "z"]].copy()
ph["top_category"] = ph.category.fillna("Other").str.split(" > ").str[0]
ph.sort_values(["Pvalue_Burden", "analysis_id"]).to_csv(RES / "phewas.tsv", sep="\t", index=False, float_format="%.6g")

out = {}
gq = pd.DataFrame(load_json(GB / "geneqc_pLoF.json"))
g = gq[gq.gene_id == ENSG]
if len(g) != 1:
    raise RuntimeError(f"gene QC rows for {GENE}: {len(g)}")
out["caf_pLoF"] = float(g.CAF.iloc[0])
out["caf_pLoF_pct"] = 100 * out["caf_pLoF"]
n_ph = int(pw.Pvalue_Burden.notna().sum())
bonf = 0.05 / n_ph
out.update(n_phenotypes=n_ph, bonferroni=bonf)
hits = pw[pw.Pvalue_Burden < bonf].sort_values("Pvalue_Burden")
out["bonferroni_hits"] = [dict(analysis_id=r.analysis_id, description=r.description,
                               coding=None if pd.isna(r.coding_description) else r.coding_description,
                               beta=float(r.BETA_Burden), p=float(r.Pvalue_Burden)) for r in hits.itertuples()]
out["n_bonferroni_hits"] = len(hits)
out["n_exome_wide_hits"] = int((pw.Pvalue_Burden < GB_SIG).sum())
CONTEXT = {
    "crohns_disease": "categorical-CrohnsDisease_custom-both_sexes--custom",
    "colorectal_cancer": "categorical-ColorectalCancer_custom-both_sexes--custom",
    "neutrophil_count": "continuous-30140-both_sexes--irnt",
    "varicose_vein_surgery": "categorical-20004-both_sexes-1479-",
    "trunk_fat_pct": "continuous-23127-both_sexes--irnt",
    "bmi": "continuous-21001-both_sexes--irnt",
    "hdl": "continuous-30760-both_sexes--irnt",
    "ffmi_adj_bmi": "continuous-FFMIadjBMI_custom-both_sexes--custom",
    "heel_bmd_adj_ht_wt": "continuous-BMDadjHtWt_custom-both_sexes--custom",
}
out["context"] = {k: dict(description=str(idx.loc[a].description), beta=float(idx.loc[a].BETA_Burden),
                          p=float(idx.loc[a].Pvalue_Burden), n_cases=int(idx.loc[a].n_cases))
                  for k, a in CONTEXT.items()}
json.dump(out, open(RES / "genebass.json", "w"), indent=1, sort_keys=True)
for r in rows:
    print(f"{r['trait']:13s} beta {r['beta']:+.6g} z {r['z']:+.2f} P {r['p']:.4g} n {r['n']}")
print(f"CAF {out['caf_pLoF_pct']:.3f}%; {n_ph} phenotypes; Bonferroni {bonf:.3g}: {len(hits)} hits; "
      f"exome-wide {out['n_exome_wide_hits']}")
print({k: (v['beta'], v['p']) for k, v in out['context'].items()})
