"""Download the gene-level records used to assign the locus (public REST APIs, JSON) and extract KYAT3 rows from eQTLGen.

Outputs (DATA/kyat3-hmtb/dl/api/):
  gtex_eqtl_rs2765527.json       GTEx v8 significant single-tissue eQTLs of chr1_88960577_T_C_b38 (all genes, tissues)
  ensembl_ld_rs2765527_EUR.json  variants in LD with rs2765527 (r2 >= 0.8, 500 kb window, 1000 Genomes phase 3 EUR)
  ensembl_vep_ld.json            Ensembl VEP consequences (canonical transcripts flagged) for rs2765527 and its LD set
  ensembl_genes_locus.json       protein-coding genes overlapping the locus window
and DATA/kyat3-hmtb/dl/eqtlgen/kyat3_rows.tsv: every row of the eQTLGen cis-eQTL file (FDR < 0.05) whose gene is
KYAT3 (Ensembl ENSG00000137944; eQTLGen lists it under its former symbol CCBL2), with the header (the whole file is
downloaded by fetch_data.sh).
Existing non-empty files are kept.
"""
import gzip
import json
import sys
import time
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import ANCHOR, CHROM, DL, GTEX_VARIANT, WIN_HI, WIN_LO  # noqa: E402

OUT = DL / "api"
EQTLGEN = DL / "eqtlgen" / "2019-12-11-cis-eQTLsFDR0.05-ProbeLevel-CohortInfoRemoved-BonferroniAdded.txt.gz"


def request(url, data=None, tries=6):
    headers = {"Content-Type": "application/json", "Accept": "application/json"}
    for i in range(tries):
        try:
            req = urllib.request.Request(url, data=data, headers=headers)
            with urllib.request.urlopen(req, timeout=180) as r:
                return json.load(r)
        except Exception as e:  # retry with backoff, then fail loudly
            print(f"WARN {url} attempt {i + 1}: {e}", flush=True)
            if i == tries - 1:
                raise
            time.sleep(10 * 2 ** i)


def save(name, fn):
    dest = OUT / name
    if dest.exists() and dest.stat().st_size > 0:
        print("have", dest)
        return json.load(open(dest))
    obj = fn()
    tmp = dest.with_suffix(".part")
    json.dump(obj, open(tmp, "w"), indent=1, sort_keys=True)
    tmp.rename(dest)
    print("wrote", dest)
    return obj


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    save(f"gtex_eqtl_{ANCHOR}.json", lambda: request(
        "https://gtexportal.org/api/v2/association/singleTissueEqtl?"
        f"variantId={GTEX_VARIANT}&datasetId=gtex_v8&itemsPerPage=1000"))
    ld = save(f"ensembl_ld_{ANCHOR}_EUR.json", lambda: request(
        f"https://rest.ensembl.org/ld/human/{ANCHOR}/1000GENOMES:phase_3:EUR?r2=0.8;window_size=500"))
    ids = sorted({ANCHOR} | {x["variation2"] for x in ld})
    save("ensembl_vep_ld.json", lambda: request(
        "https://rest.ensembl.org/vep/human/id?canonical=1", data=json.dumps({"ids": ids}).encode()))
    save("ensembl_genes_locus.json", lambda: request(
        f"https://rest.ensembl.org/overlap/region/human/{CHROM}:{WIN_LO}-{WIN_HI}?feature=gene;biotype=protein_coding"))

    dest = DL / "eqtlgen" / "kyat3_rows.tsv"
    if dest.exists() and dest.stat().st_size > 0:
        print("have", dest)
        return
    n = 0
    tmp = dest.with_suffix(".part")
    with gzip.open(EQTLGEN, "rt") as f, open(tmp, "w") as fo:
        hdr = f.readline()
        fo.write(hdr)
        gi = hdr.rstrip("\n").split("\t").index("Gene")
        for line in f:
            if line.split("\t")[gi] == "ENSG00000137944":
                fo.write(line)
                n += 1
    if n == 0:
        raise RuntimeError("no KYAT3 rows in the eQTLGen file")
    tmp.rename(dest)
    print(f"wrote {dest} ({n} rows)")


if __name__ == "__main__":
    main()
