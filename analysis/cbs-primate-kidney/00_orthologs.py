"""Ortholog identifiers in common.GENES: fetch them from Ensembl release 75 BioMart, or check them against the table.

    python3 analysis/cbs-primate-kidney/00_orthologs.py fetch   # query BioMart, write orthologs_e75.tsv, then check
    python3 analysis/cbs-primate-kidney/00_orthologs.py check   # no network: common.GENES must match orthologs_e75.tsv

fetch asks the Ensembl release 75 archive BioMart (http://feb2014.archive.ensembl.org, the annotation era of the
developmental atlas) for the macaque, mouse, rat, rabbit, and opossum homologs of the eleven human genes in
common.GENES, one species per query, and writes every homolog with its orthology type to orthologs_e75.tsv in this
folder (retrieved December 28, 2026). check requires each non-human identifier in common.GENES to be the single
ortholog_one2one homolog of its human gene, and each gene left out of common.GENES for a species to have no
one-to-one ortholog there (opossum ALDOB).
"""
import csv
import sys
import time
from pathlib import Path

import requests

from common import AN, GENES

MART = "http://feb2014.archive.ensembl.org/biomart/martservice"
SPECIES = {"macaque": "mmulatta", "mouse": "mmusculus", "rat": "rnorvegicus", "rabbit": "ocuniculus",
           "opossum": "mdomestica"}
TABLE = AN / "orthologs_e75.tsv"
QUERY = ('<?xml version="1.0" encoding="UTF-8"?><!DOCTYPE Query><Query virtualSchemaName="default" formatter="TSV" '
         'header="0" uniqueRows="1"><Dataset name="hsapiens_gene_ensembl" interface="default">'
         '<Filter name="ensembl_gene_id" value="{ids}"/><Attribute name="ensembl_gene_id"/>'
         '<Attribute name="{sp}_homolog_ensembl_gene"/><Attribute name="{sp}_homolog_orthology_type"/>'
         '</Dataset></Query>')


def fetch():
    human = {GENES[g]["human"]: g for g in GENES}
    rows = []
    for species, sp in SPECIES.items():
        for attempt in range(5):
            r = requests.post(MART, data={"query": QUERY.format(ids=",".join(human), sp=sp)}, timeout=600)
            if r.status_code < 500 and not r.text.lstrip().startswith("<"):
                break
            print(f"WARN {species}: HTTP {r.status_code}, retrying", file=sys.stderr)
            time.sleep(30 * (attempt + 1))
        r.raise_for_status()
        if "Query ERROR" in r.text or r.text.lstrip().startswith("<"):
            raise SystemExit(f"{species}: BioMart error: {r.text[:300]}")
        n = 0
        for line in r.text.splitlines():
            p = line.split("\t")
            if len(p) == 3 and p[1]:
                rows.append({"gene": human[p[0]], "human": p[0], "species": species, "ortholog": p[1],
                             "orthology_type": p[2]})
                n += 1
        if n == 0:
            raise SystemExit(f"{species}: BioMart returned no homologs")
        print(species, n, "homologs")
    rows.sort(key=lambda x: (list(GENES).index(x["gene"]), list(SPECIES).index(x["species"]), x["ortholog"]))
    with open(TABLE, "w", newline="") as fo:
        w = csv.DictWriter(fo, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print("wrote", TABLE, len(rows))


def check():
    one2one = {}
    for r in csv.DictReader(open(TABLE), delimiter="\t"):
        if r["orthology_type"] == "ortholog_one2one":
            one2one.setdefault((r["gene"], r["species"]), []).append(r["ortholog"])
    bad = []
    for g, ids in GENES.items():
        for species in SPECIES:
            want = one2one.get((g, species), [])
            have = ids.get(species)
            if have is None and want:
                bad.append(f"{g} {species}: left out, but release 75 has one-to-one ortholog(s) {want}")
            elif have is not None and want != [have]:
                bad.append(f"{g} {species}: common.py has {have}, release 75 one-to-one ortholog(s) {want}")
    if bad:
        raise SystemExit("ortholog identifiers do not match orthologs_e75.tsv:\n  " + "\n  ".join(bad))
    print(f"common.GENES: all {sum(len(v) - 1 for v in GENES.values())} non-human identifiers are the release 75 "
          "one-to-one orthologs")


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "check"
    if mode == "fetch":
        fetch()
    elif mode != "check":
        raise SystemExit(__doc__)
    check()
