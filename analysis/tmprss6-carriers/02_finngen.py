#!/usr/bin/env python3
"""Can the UK Biobank result be checked in FinnGen? Count TMPRSS6 loss-of-function variants in the public FinnGen R12
results for iron-deficiency anaemia (D3_ANAEMIA_IRONDEF).

Inputs: DL/finngen/ (tabix rows inside the Ensembl TMPRSS6 gene), DL/ensembl/vep_finngen_*.json (Variant Effect
Predictor, canonical transcript), DL/genebass/analysis_<D50>.json (the 58 UK Biobank pLoF variants).
Output: results/finngen_tmprss6.tsv (every FinnGen variant with its canonical TMPRSS6 consequence) and
results/finngen_summary.json.
"""
import json

import pandas as pd

from common import DL, RES, GENE, D50, LOF_TERMS

RES.mkdir(parents=True, exist_ok=True)
fg = pd.read_csv(DL / "finngen" / "R12_D3_ANAEMIA_IRONDEF_TMPRSS6.tsv", sep="\t")
fg.columns = [c.lstrip("#") for c in fg.columns]
fg["vid"] = fg["chrom"].astype(str) + "-" + fg["pos"].astype(str) + "-" + fg["ref"] + "-" + fg["alt"]
fg["maf"] = fg["af_alt"].where(fg["af_alt"] <= 0.5, 1 - fg["af_alt"])

cons = {}
for f in sorted((DL / "ensembl").glob("vep_finngen_*.json")):
    for v in json.loads(f.read_text()):
        c, p, _, ref, alt = v["input"].split()[:5]
        terms = set()
        for tc in v.get("transcript_consequences") or []:
            if tc.get("gene_id") == GENE and tc.get("canonical") == 1:
                terms |= set(tc.get("consequence_terms", []))
        cons[f"{c}-{p}-{ref}-{alt}"] = terms
missing = [k for k in fg.vid if k not in cons]
if missing:
    raise RuntimeError(f"{len(missing)} FinnGen variants have no VEP record, e.g. {missing[:3]}")
fg["consequence"] = fg.vid.map(lambda k: ",".join(sorted(cons[k])) or "none")
fg["lof"] = fg.vid.map(lambda k: bool(cons[k] & LOF_TERMS))
gb = {x["annotation"]: set(x["marker_ids"]) for x in json.loads((DL / "genebass" / f"analysis_{D50}.json").read_text())}
fg["in_ukb_plof"] = fg.vid.isin(gb["pLoF"])
fg = fg.sort_values(["pos", "ref", "alt"])
fg[["vid", "rsids", "maf", "consequence", "lof", "in_ukb_plof", "beta", "sebeta", "pval"]].to_csv(
    RES / "finngen_tmprss6.tsv", sep="\t", index=False)

out = dict(n_variants=int(len(fg)), n_rare=int((fg.maf < 0.01).sum()), n_lof=int(fg.lof.sum()),
           n_ukb_plof_present=int(fg.in_ukb_plof.sum()), n_missense=int(fg.consequence.str.contains("missense").sum()),
           n_ukb_plof=len(gb["pLoF"]))
(RES / "finngen_summary.json").write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
print(json.dumps(out, indent=1))
print("02_finngen.py: done", flush=True)
