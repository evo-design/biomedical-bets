#!/usr/bin/env python3
"""Download the public records used by the olfml1-b6-truncation analysis (called by fetch_data.sh).

Every response is cached under DATA/olfml1-b6-truncation/ and reused when present, so a second run downloads nothing.

  ensembl/info_data.json           Ensembl REST /info/data: the Ensembl release served (01 requires release 116)
  ensembl/olfml1_lk_<genome>.json, olfml1_sq_<genome>.json   Ensembl REST: Olfml1 gene record and gene region +/- 3 kb
                                   in GRCm39 (C57BL/6J), the other mouse strain assemblies, other Mus species, and rat
  ensembl/lookupx_<gene>.json      Ensembl REST: GRCm39 gene records with transcripts (Olfml1, Acbd4, Hyi, Abhd1)
  ensembl/prot_mouse_canonical.json  Ensembl REST: protein of the GRCm39 Olfml1 canonical transcript
  uniprot/<acc>.txt                UniProt REST: Q6UWY5 (human OLFML1), Q66H86 (rat), Q8BSH2 (mouse)
  uniprot/search_olfml1_mouse.tsv  UniProt REST: all mouse Olfml1 entries (accession, status, length)
  ncbi/<acc>.gb                    NCBI E-utilities: GenBank and RefSeq records (Olfml1 cDNAs and RefSeq mRNAs of the
                                   four genes, Acbd4 cDNAs)
  eva/<gene>.json                  EVA REST: Mouse Genomes Project (PRJEB53906) genotypes at the four lesion sites
  ensembl/acbd4_region.json        Ensembl REST: GRCm39 chr11:102994600-102995000 (Acbd4 exons around its lesion)
  mgi/MRK_List2.rpt, mgi/MGI_PhenotypicAllele.rpt, mgi/MGI_PhenoGenoMP.rpt   MGI marker types, alleles, and
                                   genotype-phenotype annotations
  mgi/allele_MGI7730719.html       MGI allele page of the IMPC Acbd4 knockout (deleted interval)
"""
import json
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

OUT = DATA / "olfml1-b6-truncation"
FLANK = 3000
GENOMES = ["mus_musculus", "mus_musculus_c57bl6nj", "mus_musculus_129s1svimj", "mus_musculus_aj", "mus_musculus_akrj",
           "mus_musculus_balbcj", "mus_musculus_c3hhej", "mus_musculus_cbaj", "mus_musculus_dba2j",
           "mus_musculus_fvbnj", "mus_musculus_lpj", "mus_musculus_nodshiltj", "mus_musculus_nzohlltj",
           "mus_musculus_casteij", "mus_musculus_pwkphj", "mus_musculus_wsbeij", "mus_spretus", "mus_caroli",
           "mus_pahari", "rattus_norvegicus"]
GENES = ["Olfml1", "Acbd4", "Hyi", "Abhd1"]
UNIPROT = ["Q6UWY5", "Q66H86", "Q8BSH2"]
GENBANK = ["AK032948", "AK140277", "BC047207", "NM_172907", "NM_026601", "NM_021304", "NM_025988", "BC048371",
           "AK008243", "AK079604"]
EVA = {"olfml1": "7:107189590-107189630", "acbd4": "11:102994900-102994960", "hyi": "4:118217500-118217570",
       "abhd1": "5:31111490-31111510"}
JSON = {"Content-Type": "application/json", "Accept": "application/json"}
ENS = "https://rest.ensembl.org"


def fetch(url, dest, headers=None, optional=False):
    """Download url to dest unless dest exists and is non-empty; retry on server errors."""
    dest = Path(dest)
    if dest.exists() and dest.stat().st_size > 0:
        print(f"have {dest}")
        return True
    dest.parent.mkdir(parents=True, exist_ok=True)
    last = None
    for attempt in range(6):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=headers or {}), timeout=300) as r:
                data = r.read()
            tmp = dest.with_suffix(dest.suffix + ".part")
            tmp.write_bytes(data)
            tmp.rename(dest)
            print(f"got  {url} -> {dest}")
            time.sleep(0.4)
            return True
        except urllib.error.HTTPError as e:
            last = f"HTTP {e.code}"
            if e.code in (400, 404):
                break
            time.sleep(float(e.headers.get("Retry-After") or 2 * 2 ** attempt))
        except Exception as e:  # network hiccup: retry, then fail below
            last = repr(e)
            time.sleep(2 * 2 ** attempt)
    if optional:
        print(f"WARNING: {url} not available ({last}); recorded as missing", file=sys.stderr)
        (dest.parent / (dest.name + ".missing")).write_text(f"{last}\n")
        return False
    raise RuntimeError(f"download failed: {url} ({last})")


fetch(f"{ENS}/info/data?", OUT / "ensembl" / "info_data.json", JSON)
for g in GENOMES:
    lk = OUT / "ensembl" / f"olfml1_lk_{g}.json"
    # some assemblies have no Olfml1 gene record; they are reported as missing rather than failing the run
    if (lk.parent / (lk.name + ".missing")).exists():
        continue
    if not fetch(f"{ENS}/lookup/symbol/{g}/Olfml1?expand=0", lk, JSON, optional=True):
        continue
    d = json.loads(lk.read_text())
    reg = f"{d['seq_region_name']}:{max(1, d['start'] - FLANK)}..{d['end'] + FLANK}:1"
    fetch(f"{ENS}/sequence/region/{g}/{reg}?", OUT / "ensembl" / f"olfml1_sq_{g}.json", JSON)
for gene in GENES:
    fetch(f"{ENS}/lookup/symbol/mus_musculus/{gene}?expand=1", OUT / "ensembl" / f"lookupx_{gene}.json", JSON)
lx = json.loads((OUT / "ensembl" / "lookupx_Olfml1.json").read_text())
canon = [t for t in lx["Transcript"] if t.get("is_canonical")][0]["id"]
fetch(f"{ENS}/sequence/id/{canon}?type=protein", OUT / "ensembl" / "prot_mouse_canonical.json", JSON)
for acc in UNIPROT:
    fetch(f"https://rest.uniprot.org/uniprotkb/{acc}.txt", OUT / "uniprot" / f"{acc}.txt")
fetch("https://rest.uniprot.org/uniprotkb/search?query=gene_exact:Olfml1+AND+organism_id:10090"
      "&fields=accession,reviewed,protein_name,length&format=tsv", OUT / "uniprot" / "search_olfml1_mouse.tsv")
for acc in GENBANK:
    fetch(f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={acc}&rettype=gb&retmode=text",
          OUT / "ncbi" / f"{acc}.gb")
for gene, reg in EVA.items():
    fetch(f"https://www.ebi.ac.uk/eva/webservices/rest/v1/segments/{reg}/variants?species=mmusculus_grcm39&limit=100",
          OUT / "eva" / f"{gene}.json")
for rpt in ("MRK_List2.rpt", "MGI_PhenotypicAllele.rpt", "MGI_PhenoGenoMP.rpt"):
    fetch(f"https://www.informatics.jax.org/downloads/reports/{rpt}", OUT / "mgi" / rpt)
fetch(f"{ENS}/sequence/region/mus_musculus/11:102994600..102995000:1?", OUT / "ensembl" / "acbd4_region.json", JSON)
fetch("https://www.informatics.jax.org/allele/MGI:7730719", OUT / "mgi" / "allele_MGI7730719.html",
      {"User-Agent": "Mozilla/5.0 (compatible; research-script)"})
