"""Download the public inputs of analysis/catsper2-splice-switch. Existing non-empty files are kept.

Usage: python3 fetch_api.py OUTDIR
  gnomad/v4_15-43632936-T-A.json       gnomAD v4.1 GraphQL record of rs7169097 (exome, genome, ancestry groups, flags)
  ensembl/CATSPER2_gene.json           Ensembl REST gene model with all transcripts and exons (GRCh38)
  ensembl/rs7169097.json               Ensembl variation record (ancestral allele)
  ensembl/region_43632900_43632970.txt reference sequence, minus strand (transcript orientation)
  ensembl/epo_mammals.json             EPO multiple alignments around the acceptor (mammals and primates sets)
  ensembl/epo_primates.json
  ensembl/<transcript>_protein.json    proteins of the MANE transcript and one alternative-acceptor transcript
  uniprot/Q96P56.json                  UniProt CATSPER2 entry (membrane segments)
  refseq/NM_001282309.3.gb             RefSeq record that annotates the in-frame alternative acceptor
  clinvar/402497.json                  ClinVar record of NM_172095.4(CATSPER2):c.1179-2A>T (rs7169097)
  snaptron/catsper2_junctions.tsv      Snaptron gtexv2 junctions whose intron start lies near the exon 11 acceptor (either=1)
  snaptron/gtexv2_samples.tsv          Snaptron gtexv2 sample table (GTEx v8 run metadata)
"""
import json
import sys
import time
import urllib.request
from pathlib import Path

OUT = Path(sys.argv[1])
UA = {"User-Agent": "biomedical-bets-analysis/1.0"}


def get(url, dest, data=None, headers=None, pause=0.4):
    dest = Path(dest)
    if dest.exists() and dest.stat().st_size > 0:
        return
    dest.parent.mkdir(parents=True, exist_ok=True)
    req = urllib.request.Request(url, data=data, headers={**UA, **(headers or {})})
    with urllib.request.urlopen(req, timeout=300) as r:
        body = r.read()
    if not body:
        raise RuntimeError(f"empty response from {url}")
    dest.write_bytes(body)
    time.sleep(pause)


Q = """query($v:String!,$d:DatasetId!){ variant(variantId:$v, dataset:$d){ variant_id rsids pos ref alt flags
  exome{ ac an homozygote_count filters populations{ id ac an homozygote_count } }
  genome{ ac an homozygote_count filters populations{ id ac an homozygote_count } }
  transcript_consequences{ gene_symbol transcript_id is_canonical is_mane_select consequence_terms hgvsc hgvsp lof lof_flags lof_filter }
  in_silico_predictors{ id value flags } } }"""
get("https://gnomad.broadinstitute.org/api", OUT / "gnomad" / "v4_15-43632936-T-A.json",
    data=json.dumps({"query": Q, "variables": {"v": "15-43632936-T-A", "d": "gnomad_r4"}}).encode(),
    headers={"Content-Type": "application/json"}, pause=2)
E = "https://rest.ensembl.org"
J = {"Content-Type": "application/json"}
get(f"{E}/lookup/symbol/homo_sapiens/CATSPER2?expand=1", OUT / "ensembl" / "CATSPER2_gene.json", headers=J)
get(f"{E}/variation/human/rs7169097", OUT / "ensembl" / "rs7169097.json", headers=J)
get(f"{E}/sequence/region/human/15:43632900..43632970:-1", OUT / "ensembl" / "region_43632900_43632970.txt",
    headers={"Content-Type": "text/plain"})
get(f"{E}/alignment/region/homo_sapiens/15:43632926-43632946:1?method=EPO;species_set_group=mammals",
    OUT / "ensembl" / "epo_mammals.json", headers=J)
get(f"{E}/alignment/region/homo_sapiens/15:43632926-43632946:1?method=EPO;species_set_group=primates",
    OUT / "ensembl" / "epo_primates.json", headers=J)
for t in ("ENST00000396879", "ENST00000321596"):
    get(f"{E}/sequence/id/{t}?type=protein", OUT / "ensembl" / f"{t}_protein.json", headers=J)
get("https://rest.uniprot.org/uniprotkb/Q96P56.json", OUT / "uniprot" / "Q96P56.json")
get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NM_001282309.3&rettype=gb&retmode=text",
    OUT / "refseq" / "NM_001282309.3.gb")
get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=clinvar&id=402497&retmode=json",
    OUT / "clinvar" / "402497.json")
get("https://snaptron.cs.jhu.edu/gtexv2/snaptron?regions=chr15:43632900-43632960&either=1",
    OUT / "snaptron" / "catsper2_junctions.tsv")
get("https://snaptron.cs.jhu.edu/data/gtexv2/samples.tsv", OUT / "snaptron" / "gtexv2_samples.tsv")
print("api downloads complete")
