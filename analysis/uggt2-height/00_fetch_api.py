#!/usr/bin/env python3
"""Fetch and cache the public web-API responses used by this analysis (called by fetch_data.sh after the region
downloads). Raw responses go to DATA/uggt2-height/dl/. Existing non-empty files are kept, so re-runs use the responses
retrieved on 25-26 December 2026. Network errors propagate after retries.

  Genebass (main.genebass.org; UK Biobank 394,841 exomes, SAIGE-GENE):
    UGGT2 gene-burden PheWAS for the pLoF, missense|LC and synonymous sets; per-variant QC and annotation;
    per-variant associations with standing height (field 50).
  Ensembl REST: UGGT2 gene lookup (canonical protein length).
  IMPC statistical-results Solr API: Uggt2 knockout body length and tibia length, and for the same results the
    genotype-by-sex interaction flag and the female and male genotype P values (retrieved 28 December 2026).
"""
import urllib.parse

from common import DL, ENSG, HEIGHT, fetch_json

GB = "https://main.genebass.org/api"
JSON = {"Content-Type": "application/json", "Accept": "application/json"}

# ---------------------------------------------------------------- Genebass
for bs in ("pLoF", "missense|LC", "synonymous"):
    j = fetch_json(f"{GB}/phewas/{ENSG}?burdenSet={urllib.parse.quote(bs)}",
                   DL / "genebass" / f"phewas_{bs.replace('|', '_')}.json")
    if not j.get("phewas"):
        raise RuntimeError(f"Genebass PheWAS returned no rows for {bs}")
fetch_json(f"{GB}/gene/{ENSG}/variant-qc", DL / "genebass" / "variant_qc.json")
va = fetch_json(f"{GB}/gene/{ENSG}/variant-associations/{HEIGHT}", DL / "genebass" / "variants_height.json")
if not va:
    raise RuntimeError(f"Genebass variant associations empty for {HEIGHT}")

# ---------------------------------------------------------------- Ensembl
fetch_json(f"https://rest.ensembl.org/lookup/id/{ENSG}?expand=1", DL / "ensembl" / "gene_UGGT2.json", headers=JSON)

# ---------------------------------------------------------------- IMPC body length and tibia length
q = urllib.parse.quote('marker_symbol:Uggt2 AND parameter_name:("Body length" OR "Tibia length")')
fl = ("parameter_name,procedure_name,zygosity,p_value,genotype_effect_parameter_estimate,colony_id,"
      "phenotyping_center,status,pipeline_stable_id")
fetch_json(f"https://www.ebi.ac.uk/mi/impc/solr/statistical-result/select?q={q}&fl={fl}&wt=json&rows=50",
           DL / "impc" / "uggt2_length.json")
# When IMPC flags a genotype-by-sex interaction, its headline P value is sex-specific, so fetch both sexes.
fl_sex = ("parameter_name,zygosity,status,pipeline_stable_id,p_value,interaction_significant,"
          "female_ko_effect_p_value,male_ko_effect_p_value")
fetch_json(f"https://www.ebi.ac.uk/mi/impc/solr/statistical-result/select?q={q}&fl={fl_sex}&wt=json&rows=50",
           DL / "impc" / "uggt2_length_by_sex.json")
print("00_fetch_api.py: done", flush=True)
