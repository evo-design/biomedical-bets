"""Download the public data used by analysis/pde3b-human-adiposity (called by fetch_data.sh).

Usage: python3 -I fetch_api.py DL_DIR
Every file is saved under DL_DIR; an existing non-empty file is kept. Network errors are retried with backoff and then
raised. Inputs:
  Backman et al. 2021 UK Biobank exome gene-burden summary statistics for eight traits (GWAS Catalog FTP over HTTP,
    about 5 MB each), checked against the GWAS Catalog md5 sums
  All of Us All-by-All API: PDE3B gene-burden PheWAS (all masks, ancestries, and phenotypes) and the p.Arg783Ter
    variant PheWAS (meta-analysis across ancestries, exomes); live and unversioned, see fetch_data.sh for the
    retrieval date and md5 sums of the copies used
  FinnGen R12 summary statistics (public bucket, remote tabix with pysam): p.Arg783Ter in BMI, weight, and height
  IMPC Solr statistical-result core: Pde3b body composition (DXA) results
  gnomAD v4.1 GraphQL API: PDE3B variants with exome population counts (frequency of each loss-of-function allele)
"""
import gzip
import hashlib
import json
import os
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

DL = Path(sys.argv[1]).resolve()
DL.mkdir(parents=True, exist_ok=True)
UA = {"User-Agent": "biomedical-bets-fetch/1.0"}
GWASCAT = "http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics"
BACKMAN = ["GCST90083263", "GCST90082671", "GCST90082891", "GCST90082670", "GCST90082889", "GCST90083018",
           "GCST90083030", "GCST90083017"]
AOU = "https://allbyall.researchallofus.org/api"
FG_BUCKET = "https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release"
FG = ["BMI_IRN", "WEIGHT_IRN", "HEIGHT_IRN"]
STOP = ("11", 14843853, "C", "T")
IMPC = ("https://www.ebi.ac.uk/mi/impc/solr/statistical-result/select?q=marker_symbol:Pde3b%20AND%20"
        "procedure_stable_id:*DXA*&rows=100&wt=json")


def get(url, timeout=600):
    last = None
    for k in range(6):
        try:
            req = urllib.request.Request(url, headers=UA)
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read()
        except urllib.error.HTTPError as e:   # a client error (4xx other than 429) is a bad request: fail now
            if 400 <= e.code < 500 and e.code != 429:
                raise RuntimeError(f"{url}: HTTP {e.code}") from e
            last = e
        except (urllib.error.URLError, TimeoutError, ConnectionError) as e:
            last = e
        print(f"retry {k} {url}: {last!r}", flush=True)
        time.sleep(10 * 2 ** k)
    raise RuntimeError(f"failed {url}: {last!r}")


def have(dest):
    if dest.exists() and dest.stat().st_size > 0:
        print("have", dest)
        return True
    return False


def fetch_json(url, dest):
    if have(dest):
        return
    raw = get(url)
    if raw[:2] == b"\x1f\x8b":
        raw = gzip.decompress(raw)
    d = json.loads(raw)
    if isinstance(d, dict) and d.get("errors"):
        raise RuntimeError(f"API errors for {dest.name}: {json.dumps(d['errors'])[:500]}")
    dest.write_text(json.dumps(d))
    print("got ", dest)


# Backman 2021 gene-burden files: the folder is named by the block of 1,000 accessions
for acc in BACKMAN:
    dest = DL / f"{acc}_buildGRCh38.tsv.gz"
    if have(dest):
        continue
    n = int(acc[4:])
    lo = (n - 1) // 1000 * 1000 + 1
    folder = f"{GWASCAT}/GCST{lo:08d}-GCST{lo + 999:08d}/{acc}"
    md5 = {ln.split()[1]: ln.split()[0] for ln in get(f"{folder}/md5sum.txt").decode().splitlines() if ln.strip()}
    raw = get(f"{folder}/{acc}_buildGRCh38.tsv.gz")
    if hashlib.md5(raw).hexdigest() != md5[f"{acc}_buildGRCh38.tsv.gz"]:
        raise RuntimeError(f"md5 mismatch for {acc}")
    dest.write_bytes(raw)
    print("got ", dest, flush=True)

fetch_json(f"{AOU}/genes/phewas/ENSG00000152270?gene_contract=burden_direction_v1", DL / "aou_pde3b_gene_phewas.json")
fetch_json(f"{AOU}/variants/associations/phewas/11-14843853-C-T/full?ancestry_group=meta&sequencing_type=exome",
           DL / "aou_r783x_phewas_exome.json")
fetch_json(IMPC, DL / "impc_pde3b_dxa.json")

Q_GENE = """query{ gene(gene_symbol:"PDE3B", reference_genome:GRCh38){ gene_id
  variants(dataset:gnomad_r4){ variant_id rsids hgvsp hgvsc consequence lof transcript_id
    exome { ac an filters populations { id ac an } } } } }"""
dest = DL / "gnomad_r4_pde3b_variants.json"
if not have(dest):
    body = json.dumps({"query": Q_GENE}).encode()
    last = None
    for k in range(6):
        try:
            req = urllib.request.Request("https://gnomad.broadinstitute.org/api", data=body,
                                         headers=dict(UA, **{"Content-Type": "application/json"}))
            with urllib.request.urlopen(req, timeout=600) as r:
                d = json.loads(r.read())
            break
        except (urllib.error.URLError, TimeoutError, ConnectionError) as e:
            last = e
            print(f"retry {k} gnomAD: {e!r}", flush=True)
            time.sleep(10 * 2 ** k)
    else:
        raise RuntimeError(f"gnomAD query failed: {last!r}")
    if d.get("errors"):
        raise RuntimeError(f"gnomAD errors: {json.dumps(d['errors'])[:500]}")
    dest.write_text(json.dumps(d))
    print("got ", dest)

out = DL / "finngen_r12_r783x.tsv"
if not have(out):
    import pysam
    tbi = DL / "tbi"
    tbi.mkdir(exist_ok=True)
    os.chdir(tbi)                      # pysam caches remote indexes in the working directory
    rows, header = [], None
    for ph in FG:
        url = f"{FG_BUCKET}/finngen_R12_{ph}.gz"
        for k in range(5):
            try:
                tb = pysam.TabixFile(url, index=url + ".tbi")
                break
            except OSError as e:
                print(f"retry {k} {ph}: {e!r}", flush=True)
                time.sleep(10 * 2 ** k)
        else:
            raise RuntimeError(f"failed to open FinnGen {ph}")
        header = tb.header[-1].lstrip("#").split("\t")
        hit = [ln.split("\t") for ln in tb.fetch(STOP[0], STOP[1] - 1, STOP[1])]
        hit = [x for x in hit if int(x[1]) == STOP[1] and x[2] == STOP[2] and x[3] == STOP[3]]
        if len(hit) != 1:
            raise RuntimeError(f"FinnGen {ph}: expected one row for p.Arg783Ter, found {len(hit)}")
        rows.append([ph] + hit[0])
        tb.close()
        print("finngen", ph, flush=True)
    with open(out, "w") as f:
        f.write("\t".join(["phenotype"] + header) + "\n")
        for r in rows:
            f.write("\t".join(r) + "\n")
    print("got ", out)
