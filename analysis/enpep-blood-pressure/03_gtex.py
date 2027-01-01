#!/usr/bin/env python3
"""ENPEP mRNA in carriers of the stop-gain rs33966350-A across GTEx release v10 tissues.

Reads the cached GTEx portal single-variant eQTL responses (13 brain tissues, pituitary, kidney cortex and
subcutaneous adipose). The normalised effect size (NES) is the portal's covariate-adjusted slope of normalised ENPEP
expression on the number of A alleles; its standard error and P value come with it, and the carrier counts are read
from the per-donor genotypes in the same response. The scan of all brain tissues is exploratory.

Writes results/gtex_v10_enpep.tsv and results/numbers_gtex.json.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

HERE = Path(__file__).resolve().parent
API = DATA / "enpep-blood-pressure" / "dl" / "api" / "gtex"
RES = HERE / "results"
RES.mkdir(exist_ok=True)

BRAIN = [("Brain_Nucleus_accumbens_basal_ganglia", "Nucleus accumbens"), ("Brain_Putamen_basal_ganglia", "Putamen"),
         ("Brain_Caudate_basal_ganglia", "Caudate"), ("Brain_Hypothalamus", "Hypothalamus"),
         ("Brain_Hippocampus", "Hippocampus"), ("Brain_Amygdala", "Amygdala"), ("Brain_Substantia_nigra", "Substantia nigra"),
         ("Brain_Cortex", "Cortex"), ("Brain_Frontal_Cortex_BA9", "Frontal cortex (BA9)"),
         ("Brain_Anterior_cingulate_cortex_BA24", "Anterior cingulate cortex"), ("Brain_Cerebellum", "Cerebellum"),
         ("Brain_Cerebellar_Hemisphere", "Cerebellar hemisphere"), ("Brain_Spinal_cord_cervical_c-1", "Spinal cord (C1)")]
OTHER = [("Pituitary", "Pituitary"), ("Kidney_Cortex", "Kidney cortex"), ("Adipose_Subcutaneous", "Subcutaneous adipose")]

recs = []
for group, tissues in (("brain", BRAIN), ("other", OTHER)):
    for t, label in tissues:
        d = json.loads((API / f"dyneqtl_gtex_v10_{t}.json").read_text())
        g = np.asarray(d["genotypes"])
        if d["gencodeId"] != "ENSG00000138792.10" or d["variantId"] != "chr4_110510288_G_A_b38":
            raise RuntimeError(f"{t}: unexpected gene or variant in response")
        if int((g == 1).sum()) != d["hetCount"] or int((g == 0).sum()) != d["homoRefCount"]:
            raise RuntimeError(f"{t}: genotype counts disagree with the response summary")
        recs.append({"tissue": t, "label": label, "group": group, "nes": d["nes"], "se": d["error"], "p": d["pValue"],
                     "t": d["tStatistic"], "het": d["hetCount"], "hom_alt": d["homoAltCount"], "hom_ref": d["homoRefCount"],
                     "n_donors": int(len(g)), "maf": d["maf"]})
tab = pd.DataFrame(recs)
tab["ci_lo"] = tab.nes - 1.96 * tab.se
tab["ci_hi"] = tab.nes + 1.96 * tab.se
tab.to_csv(RES / "gtex_v10_enpep.tsv", sep="\t", index=False, float_format="%.6g")

br = tab[tab.group == "brain"]
num = {"gtex_release": "v10", "gtex_n_brain_tissues": int(len(br)),
       "gtex_brain_negative_n": int((br.nes < 0).sum()),
       "gtex_brain_negative_p05_n": int(((br.nes < 0) & (br.p < 0.05)).sum()),
       "gtex_brain_positive_p05_n": int(((br.nes > 0) & (br.p < 0.05)).sum()),
       "gtex_brain_het_min": int(br.het.min()), "gtex_brain_het_max": int(br.het.max()),
       "gtex_brain_donors_min": int(br.n_donors.min()), "gtex_brain_donors_max": int(br.n_donors.max()),
       "gtex_brain_hom_alt_total": int(br.hom_alt.sum()),
       "gtex_brain_nes_median": float(br.nes.median())}
for _, r in tab.iterrows():
    num[f"gtex_{r.tissue}"] = {"nes": r.nes, "se": r.se, "p": r.p, "het": int(r.het), "n_donors": int(r.n_donors),
                               "ci_lo": r.ci_lo, "ci_hi": r.ci_hi}
json.dump(num, open(RES / "numbers_gtex.json", "w"), indent=1, sort_keys=True)
print(tab[["label", "nes", "se", "p", "het", "n_donors"]].to_string(index=False))
print(json.dumps({k: v for k, v in num.items() if not k.startswith("gtex_B") and not isinstance(v, dict)}, indent=1))
