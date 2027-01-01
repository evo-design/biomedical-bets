#!/usr/bin/env python3
"""Download the public records used by the pnpla3-b6-exon analysis (called by fetch_data.sh).

Every response is cached under DATA/pnpla3-b6-exon/ and reused when present, so a second run downloads nothing.

  ensembl/lk_<genome>.json, sq_<genome>.json   Ensembl REST: Pnpla3 gene record and the gene region +/- 5 kb, in the
                                               GRCm39 (C57BL/6J) reference, 15 other mouse strain assemblies, three
                                               other Mus species, and rat
  ensembl/lookupx_mus_musculus.json            Ensembl REST: every GRCm39 Pnpla3 transcript with exons
  ensembl/prot_<id>.json                       Ensembl REST: protein sequences (mouse canonical, rat, human)
  ensembl/var_rs227648187.json                 Ensembl REST: the variant record of the deletion site
  uniprot/<acc>.txt                            UniProt REST: Q91WW7 (reviewed mouse PNPLA3), E9QNZ9, Q9NST1 (human)
  ncbi/<acc>.gb                                NCBI E-utilities: GenBank cDNA records AY037763 and BC028792
  eva/15_84071900-84072060.json                EVA REST: Mouse Genomes Project (PRJEB53906) genotypes at the site
  mgi/MGI_PhenoGenoMP.rpt                      MGI report of genotypes, backgrounds, and phenotypes (knock-in lines)
"""
import json
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

OUT = DATA / "pnpla3-b6-exon"
FLANK = 5000
GENOMES = ["mus_musculus", "mus_musculus_c57bl6nj", "mus_musculus_129s1svimj", "mus_musculus_aj", "mus_musculus_akrj",
           "mus_musculus_balbcj", "mus_musculus_c3hhej", "mus_musculus_cbaj", "mus_musculus_dba2j",
           "mus_musculus_fvbnj", "mus_musculus_lpj", "mus_musculus_nodshiltj", "mus_musculus_nzohlltj",
           "mus_musculus_casteij", "mus_musculus_pwkphj", "mus_musculus_wsbeij", "mus_spretus", "mus_caroli",
           "mus_pahari", "rattus_norvegicus"]
PROTEINS = ["ENSMUST00000045289", "ENSRNOT00000015767", "ENST00000216180"]
UNIPROT = ["Q91WW7", "E9QNZ9", "Q9NST1"]
GENBANK = ["AY037763", "BC028792"]
EVA_REGION = "15:84071900-84072060"


def fetch(url, dest, headers=None, binary=False):
    """Download url to dest unless dest exists and is non-empty; retry on server errors."""
    dest = Path(dest)
    if dest.exists() and dest.stat().st_size > 0:
        print(f"have {dest}")
        return
    dest.parent.mkdir(parents=True, exist_ok=True)
    last = None
    for attempt in range(6):
        try:
            req = urllib.request.Request(url, headers=headers or {})
            with urllib.request.urlopen(req, timeout=300) as r:
                data = r.read()
            tmp = dest.with_suffix(dest.suffix + ".part")
            tmp.write_bytes(data)
            tmp.rename(dest)
            print(f"got  {url} -> {dest}")
            time.sleep(0.4)
            return
        except urllib.error.HTTPError as e:
            last = f"HTTP {e.code}"
            if e.code in (400, 404):
                break
            time.sleep(float(e.headers.get("Retry-After") or 2 * 2 ** attempt))
        except Exception as e:  # network hiccup: retry, then fail loudly below
            last = repr(e)
            time.sleep(2 * 2 ** attempt)
    raise RuntimeError(f"download failed: {url} ({last})")


JSON = {"Content-Type": "application/json", "Accept": "application/json"}
ENS = "https://rest.ensembl.org"

for g in GENOMES:
    lk = OUT / "ensembl" / f"lk_{g}.json"
    fetch(f"{ENS}/lookup/symbol/{g}/Pnpla3?expand=0", lk, JSON)
    d = json.loads(lk.read_text())
    reg = f"{d['seq_region_name']}:{max(1, d['start'] - FLANK)}..{d['end'] + FLANK}:1"
    fetch(f"{ENS}/sequence/region/{g}/{reg}?", OUT / "ensembl" / f"sq_{g}.json", JSON)
fetch(f"{ENS}/lookup/symbol/mus_musculus/Pnpla3?expand=1", OUT / "ensembl" / "lookupx_mus_musculus.json", JSON)
fetch(f"{ENS}/variation/mus_musculus/rs227648187?", OUT / "ensembl" / "var_rs227648187.json", JSON)
for p in PROTEINS:
    fetch(f"{ENS}/sequence/id/{p}?type=protein", OUT / "ensembl" / f"prot_{p}.json", JSON)
for acc in UNIPROT:
    fetch(f"https://rest.uniprot.org/uniprotkb/{acc}.txt", OUT / "uniprot" / f"{acc}.txt")
for acc in GENBANK:
    fetch(f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={acc}&rettype=gb&retmode=text",
          OUT / "ncbi" / f"{acc}.gb")
fetch(f"https://www.ebi.ac.uk/eva/webservices/rest/v1/segments/{EVA_REGION}/variants?species=mmusculus_grcm39&limit=100",
      OUT / "eva" / f"{EVA_REGION.replace(':', '_')}.json")
fetch("https://www.informatics.jax.org/downloads/reports/MGI_PhenoGenoMP.rpt", OUT / "mgi" / "MGI_PhenoGenoMP.rpt")
