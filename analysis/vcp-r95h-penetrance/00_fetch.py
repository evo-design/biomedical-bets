"""Download every input of analysis/vcp-r95h-penetrance into DATA/vcp-r95h-penetrance/ (existing files are kept).

  orthologs.json            NCBI Datasets v2 ortholog report for human VCP (Gene ID 7415)
  orthologs_protein.faa     RefSeq protein sequences of those genes (Datasets gene download, FASTA_PROTEIN)
  taxonomy.tsv              NCBI Taxonomy lineage (with ranks) of every ortholog species (E-utilities efetch)
  uniprot_vcp_mammalia.fasta / .tsv   UniProtKB records with gene name VCP in Mammalia (taxon 40674), with lineage
  uniprot_P55072.fasta      human VCP (UniProt P55072)
  gnomad_r95h.json          gnomAD v4.1 (gnomad_r4) record of 9-35067909-C-T (VCP c.284G>A, p.Arg95His): exome and
                            genome counts by population, and exome carrier ages
  gnomad_vcp_clinvar.json   ClinVar variants in VCP with gnomAD v4.1 counts, from the gnomAD browser API
  gnomad_vcp_clinvar_variants.json   gnomAD v4.1 exome AC and AN from the variant record of each ClinVar P/LP missense
                            variant of VCP present in gnomAD exomes (the gene-level list can give a subset's AN)
  clinvar_1513178.json      ClinVar esummary of variation 1513178 (NM_007126.5(VCP):c.284G>A)

All are public APIs. The UniProt, gnomAD, and ClinVar answers can change between releases; the files fetched on
2026-12-27 (gnomad_vcp_clinvar_variants.json on 2026-12-30) are the ones behind the page.
"""
import io
import json
import sys
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

OUT = DATA / "vcp-r95h-penetrance"
OUT.mkdir(parents=True, exist_ok=True)
UA = {"User-Agent": "bb-fetch/0.1"}
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
GNOMAD = "https://gnomad.broadinstitute.org/api"
VARIANT = "9-35067909-C-T"


def get(url, data=None, headers=None, tries=5):
    h = dict(UA)
    h.update(headers or {})
    for k in range(tries):
        try:
            req = urllib.request.Request(url, data=data, headers=h)
            with urllib.request.urlopen(req, timeout=600) as r:
                return r.read()
        except Exception as e:  # retry transient errors, then fail loudly
            if k == tries - 1:
                raise
            print(f"retry {k + 1}: {url[:100]} ({e})", file=sys.stderr)
            time.sleep(10 * (k + 1))


def keep(path):
    if path.exists() and path.stat().st_size > 0:
        print(f"{path.name}: kept")
        return True
    return False


def gnomad(query, variables):
    body = json.dumps({"query": query, "variables": variables}).encode()
    r = json.loads(get(GNOMAD, data=body, headers={"Content-Type": "application/json"}))
    if r.get("errors"):
        raise SystemExit(f"gnomAD errors: {r['errors']}")
    return r


# 1. NCBI orthologs and their proteins
p = OUT / "orthologs.json"
if not keep(p):
    d = json.loads(get("https://api.ncbi.nlm.nih.gov/datasets/v2/gene/id/7415/orthologs?page_size=1000"))
    if d.get("next_page_token") or len(d["reports"]) != d["total_count"]:
        raise SystemExit("ortholog report is paged; fetch all pages")
    p.write_text(json.dumps(d))
orth = json.loads(p.read_text())
gene_ids = [int(r["gene"]["gene_id"]) for r in orth["reports"]]
print(f"orthologs: {len(gene_ids)}")

p = OUT / "orthologs_protein.faa"
if not keep(p):
    body = json.dumps({"gene_ids": gene_ids, "include_annotation_type": ["FASTA_PROTEIN"]}).encode()
    z = zipfile.ZipFile(io.BytesIO(get("https://api.ncbi.nlm.nih.gov/datasets/v2/gene/download", data=body,
                                       headers={"Content-Type": "application/json"})))
    p.write_bytes(z.read("ncbi_dataset/data/protein.faa"))

# 2. taxonomy
p = OUT / "taxonomy.tsv"
if not keep(p):
    taxids = sorted({int(r["gene"]["tax_id"]) for r in orth["reports"]})
    rows = []
    for i in range(0, len(taxids), 150):
        chunk = taxids[i:i + 150]
        xml = get(f"{EUTILS}/efetch.fcgi?db=taxonomy&retmode=xml&id={','.join(map(str, chunk))}")
        root = ET.fromstring(xml)
        for t in root.findall("Taxon"):
            ranks = {x.findtext("Rank"): x.findtext("ScientificName") for x in t.findall("LineageEx/Taxon")}
            rows.append([t.findtext("TaxId"), t.findtext("ScientificName"), t.findtext("Lineage"),
                         ranks.get("order", ""), ranks.get("class", "")])
        time.sleep(0.4)
    if len(rows) != len(taxids):
        raise SystemExit(f"taxonomy: {len(rows)} records for {len(taxids)} ids")
    with open(p, "w") as fo:
        fo.write("tax_id\tscientific_name\tlineage\torder\tclass\n")
        for r in rows:
            fo.write("\t".join(r) + "\n")

# 3. UniProt
q = urllib.parse.urlencode({"query": "(gene_exact:VCP) AND (taxonomy_id:40674)", "format": "fasta"})
p = OUT / "uniprot_vcp_mammalia.fasta"
if not keep(p):
    p.write_bytes(get(f"https://rest.uniprot.org/uniprotkb/stream?{q}"))
p = OUT / "uniprot_vcp_mammalia.tsv"
if not keep(p):
    q = urllib.parse.urlencode({"query": "(gene_exact:VCP) AND (taxonomy_id:40674)", "format": "tsv",
                                "fields": "accession,organism_name,lineage"})
    p.write_bytes(get(f"https://rest.uniprot.org/uniprotkb/stream?{q}"))
p = OUT / "uniprot_P55072.fasta"
if not keep(p):
    p.write_bytes(get("https://rest.uniprot.org/uniprotkb/P55072.fasta"))

# 4. gnomAD
p = OUT / "gnomad_r95h.json"
if not keep(p):
    qv = """query($v:String!){ variant(variantId:$v, dataset:gnomad_r4){ variant_id rsids
      exome{ ac an homozygote_count populations{ id ac an homozygote_count }
             age_distribution{ het{ bin_edges bin_freq n_smaller n_larger } } }
      genome{ ac an homozygote_count populations{ id ac an homozygote_count } }
      transcript_consequences{ gene_symbol hgvsp hgvsc canonical } } }"""
    p.write_text(json.dumps(gnomad(qv, {"v": VARIANT})))
p = OUT / "gnomad_vcp_clinvar.json"
if not keep(p):
    qg = """query($g:String!){ gene(gene_symbol:$g, reference_genome:GRCh38){ clinvar_variants{ variant_id
      clinical_significance review_status major_consequence hgvsp gold_stars clinvar_variation_id
      gnomad{ exome{ ac an } genome{ ac an } } } } }"""
    p.write_text(json.dumps(gnomad(qg, {"g": "VCP"})))
# The gene-level list gives some sites the allele number of only one exome subset (833,110 or about 628,770), so the
# exome counts of every ClinVar P/LP missense variant present there are taken from the variant record itself.
p = OUT / "gnomad_vcp_clinvar_variants.json"
if not keep(p):
    PLP = {"Pathogenic", "Likely pathogenic", "Pathogenic/Likely pathogenic"}
    cv = json.loads((OUT / "gnomad_vcp_clinvar.json").read_text())["data"]["gene"]["clinvar_variants"]
    ids = sorted({x["variant_id"] for x in cv if x["major_consequence"] == "missense_variant"
                  and x["clinical_significance"] in PLP and ((x.get("gnomad") or {}).get("exome") or {}).get("ac")})
    qe = """query($v:String!){ variant(variantId:$v, dataset:gnomad_r4){ variant_id exome{ ac an filters } } }"""
    res = {}
    for vid in ids:
        res[vid] = gnomad(qe, {"v": vid})["data"]["variant"]
        time.sleep(0.5)
    p.write_text(json.dumps(res))

# 5. ClinVar
p = OUT / "clinvar_1513178.json"
if not keep(p):
    p.write_bytes(get(f"{EUTILS}/esummary.fcgi?db=clinvar&id=1513178&retmode=json"))
print("00_fetch.py: done")
