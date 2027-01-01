"""Download the sequence inputs (called by fetch_data.sh). Files that already exist are kept.

- Genome regions around CXCL11 for 42 carnivore assemblies (regions.tsv: accession, start, end), from NCBI E-utilities.
- Reference coding sequences: cat CXCL9, CXCL10, and CXCL11 (NCBI RefSeq mRNAs), human CXCL11 (Ensembl
  ENST00000306621), mouse 129S1/SvImJ Cxcl11 (Ensembl ENSMUST00200015507); the cat CXCL11 genomic region; mouse Cxcl11
  regions of C57BL/6J (GRCm39) and 129S1/SvImJ and the rat Cxcl11 region (GRCr8) (Ensembl REST).
- The canFam4 (UU_Cfam_GSD_1.0) CXCL9-11 locus, chr32:39480001-39680000, from the UCSC Genome Browser API, and the cat
  CXCL9-11 proteins used to place CXCL9 and CXCL10 exons on it.
- Annotation records quoted on the page: UniProt O14625 (human CXCL11 signal peptide and disulfide bonds), the Ensembl
  dog CXCL11 transcript model ENSCAFT00845052923 (ROS_Cfam_1.0) with its human orthology call, and the RefSeq protein
  records of dog (XP_091293922) and red fox (XP_025848815) CXCL11.
"""
import csv
import json
import sys
import time
from pathlib import Path

import requests
from Bio.Seq import Seq

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "shared"))
from paths import DATA  # noqa: E402

D = DATA / "wild-mammal-knockouts" / "cxcl11_canids"
UA = {"User-Agent": "generic-research-client/1.0 (python-requests)"}
EF = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"


def get(url, **kw):
    for i in range(6):
        r = requests.get(url, headers=UA, timeout=300, **kw)
        if r.status_code == 429 or r.status_code >= 500:
            print("WARN", r.status_code, url, "retrying", file=sys.stderr)
            time.sleep(10 * (i + 1))
            continue
        r.raise_for_status()
        return r
    r.raise_for_status()


def write(path, header, seq):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".part")
    with open(tmp, "w") as f:
        f.write(f">{header}\n")
        for i in range(0, len(seq), 80):
            f.write(seq[i:i + 80] + "\n")
    tmp.rename(path)
    print("wrote", path, len(seq))


def fasta_seq(text):
    return "".join(x.strip() for x in text.splitlines() if not x.startswith(">")).upper()


def efetch_region(acc, s, e):
    seq = fasta_seq(get(EF, params={"db": "nuccore", "id": acc, "rettype": "fasta", "retmode": "text",
                                    "seq_start": s, "seq_stop": e}).text)
    time.sleep(0.5)
    if len(seq) != e - s + 1:
        raise RuntimeError(f"{acc}:{s}-{e} returned {len(seq)} bases")
    return seq


def efetch_cds(mrna, gene):
    txt = get(EF, params={"db": "nuccore", "id": mrna, "rettype": "fasta_cds_na", "retmode": "text"}).text
    time.sleep(0.5)
    recs = [r for r in txt.split(">") if r.strip()]
    rec = [r for r in recs if f"[gene={gene}]" in r][0]
    return rec.splitlines()[0], fasta_seq(">" + rec)


# genome regions
for r in csv.DictReader(open(HERE / "regions.tsv"), delimiter="\t"):
    out = D / "regions" / f"{r['label']}.fna"
    if out.exists() and out.stat().st_size:
        continue
    s, e = int(r["start"]), int(r["end"])
    write(out, f"{r['seq_accession']}:{s}-{e}", efetch_region(r["seq_accession"], s, e))

# reference coding sequences and regions
cds = {"cat_CXCL11_cds.fna": ("XM_023253037.2", "CXCL11"), "cat_CXCL10_cds.fna": ("XM_003985274.4", "CXCL10"),
       "cat_CXCL9_cds.fna": ("XM_045056213.1", "CXCL9")}
for fn, (acc, g) in cds.items():
    out = D / "ref" / fn
    if not (out.exists() and out.stat().st_size):
        h, seq = efetch_cds(acc, g)
        write(out, h, seq)
out = D / "ref" / "cat_CXCL11_region.fna"
if not (out.exists() and out.stat().st_size):
    write(out, "NC_058371.1:143582000-143595000", efetch_region("NC_058371.1", 143582000, 143595000))
ENS = "https://rest.ensembl.org"
for fn, tid in (("human_CXCL11_cds.fna", "ENST00000306621"), ("mouse_ENSMUST00200015507_cds.fna", "ENSMUST00200015507")):
    out = D / "ref" / fn
    if not (out.exists() and out.stat().st_size):
        seq = get(f"{ENS}/sequence/id/{tid}?type=cds", params={"content-type": "text/plain"}).text.strip().upper()
        write(out, tid, seq)
for fn, sp, reg in (("region_mus_musculus_Cxcl11.fna", "mus_musculus", "5:92502403..92518344"),
                    ("region_mus_musculus_129s1svimj_Cxcl11.fna", "mus_musculus_129s1svimj", "5:88254841..88270886"),
                    ("region_rattus_norvegicus_Cxcl11.fna", "rattus_norvegicus", "14:15968720..15981567")):
    out = D / "ref" / fn
    if not (out.exists() and out.stat().st_size):
        seq = get(f"{ENS}/sequence/region/{sp}/{reg}:1", params={"content-type": "text/plain"}).text.strip().upper()
        write(out, f"{sp}|{reg.replace('..', '-')}", seq)

# canFam4 locus and cat proteins
out = D / "rna" / "dog_canFam4_cxcl_locus.fa"
if not (out.exists() and out.stat().st_size):
    j = get("https://api.genome.ucsc.edu/getData/sequence",
            params={"genome": "canFam4", "chrom": "chr32", "start": 39480000, "end": 39680000}).json()
    write(out, "locus chr32:39480001-39680000 canFam4 (1-based; region pos p -> chr32:39480000+p)", j["dna"].upper())
out = D / "ref" / "cat_proteins.faa"
if not (out.exists() and out.stat().st_size):
    with open(out, "w") as f:
        for g in ("CXCL9", "CXCL10", "CXCL11"):
            seq = fasta_seq(open(D / "ref" / f"cat_{g}_cds.fna").read())
            f.write(f">cat_{g}\n{str(Seq(seq).translate()).rstrip('*')}\n")

# annotation records quoted on the page (read by 04_numbers.py)
A = D / "annot"
A.mkdir(parents=True, exist_ok=True)


def save_text(path, text):
    tmp = path.with_suffix(".part")
    tmp.write_text(text)
    tmp.rename(path)
    print("wrote", path, len(text))


out = A / "uniprot_O14625.json"
if not (out.exists() and out.stat().st_size):
    save_text(out, get("https://rest.uniprot.org/uniprotkb/O14625.json").text)
TX = "ENSCAFT00845052923"
out = A / f"ensembl_lookup_{TX}.json"
if not (out.exists() and out.stat().st_size):
    save_text(out, get(f"{ENS}/lookup/id/{TX}", params={"expand": 1, "content-type": "application/json"}).text)
gene_id = json.load(open(out))["Parent"]
out = A / f"ensembl_genomic_{TX}.txt"   # unspliced transcript sequence, in transcript orientation
if not (out.exists() and out.stat().st_size):
    save_text(out, get(f"{ENS}/sequence/id/{TX}", params={"type": "genomic", "content-type": "text/plain"}).text)
out = A / "ensembl_homology_human.json"
if not (out.exists() and out.stat().st_size):
    save_text(out, get(f"{ENS}/homology/id/canis_lupus_familiaris/{gene_id}",
                       params={"target_species": "homo_sapiens", "type": "orthologues", "sequence": "none",
                               "content-type": "application/json"}).text)
for acc in ("XP_091293922", "XP_025848815"):
    out = A / f"refseq_{acc}.gp"
    if not (out.exists() and out.stat().st_size):
        save_text(out, get(EF, params={"db": "protein", "id": acc, "rettype": "gp", "retmode": "text"}).text)
        time.sleep(0.5)
