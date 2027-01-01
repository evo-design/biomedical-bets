"""Fetch the small API inputs of analysis/maia-egg-receptor into the directory given as the first argument.

Ensembl REST (release 116): orthologues of human FCRL3 and FCRL5 in all Compara species, the rodent genomes in
Ensembl, golden hamster orthologues of reference genes, and the golden hamster orthologue of mouse Fcrl6. NCBI Datasets v2: ortholog sets of FCRL3 (GeneID 115352)
and FCRL5 (GeneID 83416) and the taxonomy of every species in them. UniProt and NCBI Protein: sequences for the
immunogen comparison and the FCRL phylogeny. Existing non-empty files are kept; requests are sequential and spaced.
"""
import json
import sys
import time
import urllib.request
from pathlib import Path

OUT = Path(sys.argv[1])
OUT.mkdir(parents=True, exist_ok=True)
ENS = "https://rest.ensembl.org"
NCBI = "https://api.ncbi.nlm.nih.gov/datasets/v2"
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"

# UniProt accessions (human and mouse) and NCBI RefSeq proteins of other species, with short labels.
UNIPROT = {"Hsa_FCRL1": "Q96LA6", "Hsa_FCRL2": "Q96LA5", "Hsa_FCRL3": "Q96P31", "Hsa_FCRL4": "Q96PJ5",
           "Hsa_FCRL5": "Q96RD9", "Hsa_FCRL6": "Q6DN72", "Hsa_FCGR1A": "P12314", "Hsa_FCGR2A": "P12318",
           "Hsa_FCGR2B": "P31994", "Hsa_FCGR3A": "P08637", "Hsa_FCGRT": "P55899",
           "Mmu_Fcrl5": "Q68SN8", "Mmu_Fcrl1": "Q8R4Y0"}
REFSEQ = {"Cpo_FCRL3": "XP_063109518.1", "Cpo_Fcrl5": "XP_063109508.1", "Cpo_Fcrl1": "XP_023419506.2",
          "Cpo_Fcrl2": "XP_003466688.2",
          "Itr_FCRL3": "XP_077883402.1", "Itr_FCRL5": "XP_077883412.1",
          "Mau_LOC101842634": "XP_021088695.1", "Mau_Fcrl1": "XP_021088713.1", "Mau_Fcrl2": "XP_012976009.1",
          "Mau_Fcrl6": "XP_021087591.1",
          "Cgr_LOC100760293": "XP_035307223.1", "Cgr_Fcrl1": "XP_035307879.1", "Cgr_Fcrl2": "XP_035307224.1"}
HAMSTER_REF = ["IZUMO1R", "ZP2", "ZP3", "FCRL5", "FCRL1", "FCGR2B", "FCGR3A", "FCGRT"]


def get(url, dest, headers=None, pause=0.4):
    dest = Path(dest)
    if dest.exists() and dest.stat().st_size > 0:
        return dest.read_bytes()
    req = urllib.request.Request(url, headers=headers or {})
    for attempt in range(4):
        try:
            with urllib.request.urlopen(req, timeout=120) as r:
                data = r.read()
            break
        except Exception as e:  # retry transient network errors, then fail loudly
            if attempt == 3:
                raise
            print(f"retry {url}: {e}", file=sys.stderr)
            time.sleep(5 * (attempt + 1))
    tmp = dest.with_suffix(dest.suffix + ".part")
    tmp.write_bytes(data)
    tmp.rename(dest)
    time.sleep(pause)
    return data


JS = {"Content-Type": "application/json"}
for g in ("FCRL3", "FCRL5"):
    get(f"{ENS}/homology/symbol/human/{g}?type=orthologues;format=condensed", OUT / f"ensembl_orthologues_{g}.json", JS)
get(f"{ENS}/info/genomes/taxonomy/Rodentia?", OUT / "ensembl_rodentia.json", JS)
get(f"{ENS}/info/software?", OUT / "ensembl_release.json", JS)
for g in HAMSTER_REF:
    get(f"{ENS}/homology/symbol/human/{g}?type=orthologues;target_species=mesocricetus_auratus;format=condensed",
        OUT / f"ensembl_maur_{g}.json", JS)
# Compara links mouse Fcrl6, but not human FCRL6, to a golden hamster gene; step 5 checks the hamster Fcrl6 match.
get(f"{ENS}/homology/symbol/mouse/Fcrl6?type=orthologues;target_species=mesocricetus_auratus;format=condensed",
    OUT / "ensembl_maur_mmu_Fcrl6.json", JS)

taxa = set()
for name, gid in (("FCRL3", 115352), ("FCRL5", 83416)):
    d = json.loads(get(f"{NCBI}/gene/id/{gid}/orthologs?page_size=1000", OUT / f"ncbi_orthologs_{name}.json"))
    if d.get("total_count") != len(d.get("reports", [])):
        raise SystemExit(f"NCBI ortholog set for {name} is paged: {d.get('total_count')} vs {len(d['reports'])}")
    taxa |= {r["gene"]["tax_id"] for r in d["reports"]}
taxa = sorted(taxa, key=int)
for i in range(0, len(taxa), 100):
    get(f"{NCBI}/taxonomy/taxon/{','.join(taxa[i:i + 100])}/dataset_report", OUT / f"ncbi_taxonomy_{i // 100}.json")

get("https://rest.uniprot.org/uniprotkb/Q96P31.json", OUT / "uniprot_Q96P31.json")
for label, acc in UNIPROT.items():
    get(f"https://rest.uniprot.org/uniprotkb/{acc}.fasta", OUT / f"seq_{label}.fasta")
for label, acc in REFSEQ.items():
    get(f"{EUTILS}?db=protein&id={acc}&rettype=fasta&retmode=text", OUT / f"seq_{label}.fasta", pause=0.5)
print(f"API inputs in {OUT}")
