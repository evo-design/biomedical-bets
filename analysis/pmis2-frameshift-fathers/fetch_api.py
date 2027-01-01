"""Download the public inputs of analysis/pmis2-frameshift-fathers that come from APIs or remote indexed files.
Existing non-empty files are kept, so a second run downloads nothing.

Usage: python3 fetch_api.py OUTDIR
  gnomad/v4_19-35586327-CT-C.json   gnomAD v4.1 GraphQL record (exome, genome, ancestry and sex strata, consequences)
  ensembl/*                          Ensembl REST: PMIS2 transcripts (lookup, CDS, protein), rs144944215 (ancestral
                                     allele), EPO alignments around the site, GRCh38 reference sequence
  uniprot/A0A1W2PS18.json            UniProt entry of human PMIS2 (transmembrane features, protein existence)
  1kg/chr19_PMIS2.vcf                1000 Genomes 30x (NYGC) genotypes in a 61-bp window, read by remote tabix
  panukb/continuous-2405_window.tsv  Pan-UK Biobank field 2405 (number of children fathered) rows near the site
  finngen/finngen_R12_*_window.tsv   FinnGen R12 male and female infertility rows near the site
"""
import json
import sys
import time
import urllib.request
from pathlib import Path

import pysam

OUT = Path(sys.argv[1])
UA = {"User-Agent": "biomedical-bets-analysis/1.0"}


def get(url, dest, data=None, headers=None, pause=0.4):
    dest = Path(dest)
    if dest.exists() and dest.stat().st_size > 0:
        return
    dest.parent.mkdir(parents=True, exist_ok=True)
    req = urllib.request.Request(url, data=data, headers={**UA, **(headers or {})})
    with urllib.request.urlopen(req, timeout=120) as r:
        body = r.read()
    if not body:
        raise RuntimeError(f"empty response from {url}")
    dest.write_bytes(body)
    time.sleep(pause)


# gnomAD v4.1
Q = """query($v:String!,$d:DatasetId!){ variant(variantId:$v, dataset:$d){ variant_id rsids pos ref alt
  exome{ ac an homozygote_count hemizygote_count filters populations{ id ac an homozygote_count hemizygote_count } }
  genome{ ac an homozygote_count hemizygote_count filters populations{ id ac an homozygote_count hemizygote_count } }
  transcript_consequences{ gene_symbol transcript_id is_canonical is_mane_select consequence_terms hgvsc hgvsp lof lof_flags lof_filter }
  in_silico_predictors{ id value flags } } }"""
get("https://gnomad.broadinstitute.org/api", OUT / "gnomad" / "v4_19-35586327-CT-C.json",
    data=json.dumps({"query": Q, "variables": {"v": "19-35586327-CT-C", "d": "gnomad_r4"}}).encode(),
    headers={"Content-Type": "application/json"}, pause=2)

# Ensembl REST (GRCh38)
E = "https://rest.ensembl.org"
J = {"Content-Type": "application/json"}
for t in ("ENST00000640449", "ENST00000646476"):
    get(f"{E}/lookup/id/{t}", OUT / "ensembl" / f"{t}.lookup.json", headers=J)
    get(f"{E}/sequence/id/{t}?type=cds", OUT / "ensembl" / f"{t}.cds.txt", headers={"Content-Type": "text/plain"})
    get(f"{E}/sequence/id/{t}?type=protein", OUT / "ensembl" / f"{t}.pep.txt", headers={"Content-Type": "text/plain"})
get(f"{E}/lookup/symbol/homo_sapiens/PMIS2?expand=1", OUT / "ensembl" / "gene.json", headers=J)
get(f"{E}/variation/human/rs144944215", OUT / "ensembl" / "rs144944215.json", headers=J)
get(f"{E}/sequence/region/human/19:35586280..35586380:1", OUT / "ensembl" / "ref_35586280_35586380.txt",
    headers={"Content-Type": "text/plain"})
get(f"{E}/alignment/region/homo_sapiens/19:35586290-35586360:1?method=EPO;species_set_group=mammals",
    OUT / "ensembl" / "epo_mammals.json", headers=J)

# UniProt
get("https://rest.uniprot.org/uniprotkb/A0A1W2PS18.json", OUT / "uniprot" / "A0A1W2PS18.json")

# 1000 Genomes 30x (NYGC) raw genotypes, remote tabix (GRCh38)
VCF = ("https://1000genomes.s3.amazonaws.com/1000G_2504_high_coverage/working/20201028_3202_raw_GT_with_annot/"
       "20201028_CCDG_14151_B01_GRM_WGS_2020-08-05_chr19.recalibrated_variants.vcf.gz")
dest = OUT / "1kg" / "chr19_PMIS2.vcf"
if not (dest.exists() and dest.stat().st_size > 0):
    dest.parent.mkdir(parents=True, exist_ok=True)
    vf = pysam.VariantFile(VCF)
    with pysam.VariantFile(str(dest), "w", header=vf.header) as out:
        n = 0
        for r in vf.fetch("chr19", 35586300, 35586360):
            out.write(r)
            n += 1
    if n == 0:
        raise RuntimeError("no 1000 Genomes records in the PMIS2 window")

# Pan-UK Biobank, field 2405 (GRCh37), remote tabix with the header from the first block
PAN = "https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_flat_files/continuous-2405-both_sexes.tsv.bgz"
dest = OUT / "panukb" / "continuous-2405_window.tsv"
if not (dest.exists() and dest.stat().st_size > 0):
    dest.parent.mkdir(parents=True, exist_ok=True)
    tbx = pysam.TabixFile(PAN, index=PAN + ".tbi")
    hdr = tbx.header[0] if tbx.header else None
    if hdr is None:
        import gzip
        import io
        raw = urllib.request.urlopen(urllib.request.Request(PAN, headers={**UA, "Range": "bytes=0-65535"}),
                                     timeout=60).read()
        with gzip.GzipFile(fileobj=io.BytesIO(raw)) as g:
            hdr = g.readline().decode().rstrip("\n")
    rows = list(tbx.fetch("19", 36077200, 36077260))
    if not rows:
        raise RuntimeError("no Pan-UKB rows in the PMIS2 window")
    dest.write_text(hdr.lstrip("#") + "\n" + "\n".join(rows) + "\n")

# FinnGen R12 (GRCh38), remote tabix
for ep in ("N14_MALEINFERT", "N14_FEMALEINFERT"):
    url = f"https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_{ep}.gz"
    dest = OUT / "finngen" / f"finngen_R12_{ep}_window.tsv"
    if dest.exists() and dest.stat().st_size > 0:
        continue
    dest.parent.mkdir(parents=True, exist_ok=True)
    tbx = pysam.TabixFile(url, index=url + ".tbi")
    rows = list(tbx.fetch("19", 35586320, 35586335))
    if not rows:
        raise RuntimeError(f"no FinnGen {ep} rows in the PMIS2 window")
    dest.write_text(tbx.header[0].lstrip("#") + "\n" + "\n".join(rows) + "\n")
print("api downloads complete")
