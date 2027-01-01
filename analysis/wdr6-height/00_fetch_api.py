#!/usr/bin/env python3
"""Fetch and cache the public web-API responses used by this analysis (called by fetch_data.sh after the FinnGen
downloads). Raw responses go to DATA/wdr6-height/dl/. Existing non-empty files are kept, so re-runs use the
responses retrieved on 25-26 December 2026. Network errors propagate after retries.

  Genebass (main.genebass.org; UK Biobank 394,841 exomes, SAIGE-GENE):
    WDR6 gene-burden PheWAS for the pLoF, missense|LC and synonymous sets; per-variant QC and annotation;
    per-variant associations with standing height (field 50) and trunk fat-free mass (field 23129).
  Ensembl REST: the WDR6 gene with its transcripts and exons; VEP consequences on every transcript (MANE Select
    flagged) for the UK Biobank high-confidence pLoF variants and for every rare variant in the FinnGen region.
  IMPC statistical-results Solr API: Wdr6 knockout lean mass and body length.
"""
import json
import urllib.parse

import pandas as pd

from common import DL, ENSG, HEIGHT, TRUNK_FFM, MAX_AF, fetch_json

GB = "https://main.genebass.org/api"
JSON = {"Content-Type": "application/json", "Accept": "application/json"}

# ---------------------------------------------------------------- Genebass
for bs in ("pLoF", "missense|LC", "synonymous"):
    j = fetch_json(f"{GB}/phewas/{ENSG}?burdenSet={urllib.parse.quote(bs)}",
                   DL / "genebass" / f"phewas_{bs.replace('|', '_')}.json")
    if not j.get("phewas"):
        raise RuntimeError(f"Genebass PheWAS returned no rows for {bs}")
vq = fetch_json(f"{GB}/gene/{ENSG}/variant-qc", DL / "genebass" / "variant_qc.json")
for name, aid in (("height", HEIGHT), ("trunk_ffm", TRUNK_FFM)):
    va = fetch_json(f"{GB}/gene/{ENSG}/variant-associations/{aid}", DL / "genebass" / f"variants_{name}.json")
    if not va:
        raise RuntimeError(f"Genebass variant associations empty for {aid}")

# ---------------------------------------------------------------- Ensembl gene structure
fetch_json(f"https://rest.ensembl.org/lookup/id/{ENSG}?expand=1", DL / "ensembl" / "gene_WDR6.json", headers=JSON)

# ---------------------------------------------------------------- VEP on all transcripts, MANE flagged
vq = pd.DataFrame(vq)
va = pd.DataFrame(json.load(open(DL / "genebass" / "variants_height.json")))
hc = vq[(vq.lof == "HC") & vq.variant_id.isin(va.variant_id)].copy()
ukb = sorted(set(hc.variant_id))
fg = pd.read_csv(DL / "finngen" / "HEIGHT_IRN_WDR6.tsv", sep="\t")
fg.columns = [c.lstrip("#") for c in fg.columns]
rare = fg[(fg.af_alt < MAX_AF) | (fg.af_alt > 1 - MAX_AF)]
fgv = sorted(set(rare.chrom.astype(str) + "-" + rare.pos.astype(str) + "-" + rare.ref + "-" + rare.alt))
for tag, ids in (("ukb_plof", ukb), ("finngen", fgv)):
    inputs = []
    for v in ids:
        c, p, r, a = v.split("-")
        inputs.append(f"{c} {p} {v} {r} {a} . . .")
    for i in range(0, len(inputs), 150):
        body = json.dumps({"variants": inputs[i:i + 150], "canonical": 1, "mane": 1}).encode()
        fetch_json("https://rest.ensembl.org/vep/homo_sapiens/region", DL / "ensembl" / f"vep_{tag}_{i // 150:02d}.json",
                   data=body, headers=JSON)

# ---------------------------------------------------------------- IMPC
q = urllib.parse.quote('marker_symbol:Wdr6 AND (parameter_name:"Body length" OR parameter_name:"Lean mass")')
fl = "parameter_name,procedure_name,zygosity,p_value,genotype_effect_parameter_estimate,colony_id,phenotyping_center,status"
fetch_json(f"https://www.ebi.ac.uk/mi/impc/solr/statistical-result/select?q={q}&fl={fl}&wt=json&rows=50",
           DL / "impc" / "wdr6_size.json")
print("00_fetch_api.py: done", flush=True)
