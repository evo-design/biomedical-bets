"""Extract the GWAS Catalog rows this analysis needs from the release files of December 8, 2026.

    python -I catalog.py GWASCAT_DIR OUT_DIR

Reads, from GWASCAT_DIR (filled by fetch_data.sh),
  gwas-catalog-download-studies-v1.0.3.1.tsv            every catalogued study (accession, trait, publication, folder)
  gwas-catalog-associations_ontology-annotated-full.zip  every curated association (top hits, p <= 1e-5)
and writes, to OUT_DIR,
  studies.tsv       studies of the UK Biobank Olink publication (accession, PubMed ID, trait, folder)
  associations.tsv  curated associations of the UK Biobank Olink study and the INTERVAL SomaScan study
Both are sorted, so a re-run writes identical files."""
import csv
import io
import sys
import zipfile
from pathlib import Path

PMIDS_STUDIES = {"39789286": "olink_plasma"}     # Loya et al. 2025, UK Biobank Pharma Proteomics Project, Olink
PMIDS_ASSOC = {"39789286", "29875488"}            # Loya et al. 2025; Sun et al. 2018 (INTERVAL, SomaScan)
KEEP = ["PUBMEDID", "STUDY ACCESSION", "DISEASE/TRAIT", "SNPS", "CHR_ID", "CHR_POS", "STRONGEST SNP-RISK ALLELE",
        "RISK ALLELE FREQUENCY", "P-VALUE", "OR or BETA", "95% CI (TEXT)", "MAPPED_GENE"]


def main():
    src, out = Path(sys.argv[1]), Path(sys.argv[2])
    out.mkdir(parents=True, exist_ok=True)
    csv.field_size_limit(1 << 30)
    rows = []
    with open(src / "gwas-catalog-download-studies-v1.0.3.1.tsv", newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["PUBMED ID"] in PMIDS_STUDIES:
                rows.append((r["STUDY ACCESSION"], r["PUBMED ID"], PMIDS_STUDIES[r["PUBMED ID"]], r["DISEASE/TRAIT"],
                             r["SUMMARY STATS LOCATION"]))
    if not rows:
        raise SystemExit("no studies found for the publication")
    rows.sort()
    with open(out / "studies.tsv", "w") as f:
        f.write("accession\tpmid\tdataset\ttrait\tfolder\n")
        for r in rows:
            f.write("\t".join(r) + "\n")
    print(f"studies: {len(rows)}", {d: sum(r[2] == d for r in rows) for d in PMIDS_STUDIES.values()})

    z = zipfile.ZipFile(src / "gwas-catalog-associations_ontology-annotated-full.zip")
    name = [n for n in z.namelist() if n.endswith(".tsv")]
    if len(name) != 1:
        raise SystemExit(f"expected one TSV in the associations zip, found {name}")
    arows = []
    with z.open(name[0]) as fb:
        reader = csv.DictReader(io.TextIOWrapper(fb, encoding="utf-8", newline=""), delimiter="\t")
        for r in reader:
            if r["PUBMEDID"] in PMIDS_ASSOC:
                arows.append(tuple(r[k] for k in KEEP))
    if not arows:
        raise SystemExit("no associations found for the two publications")
    arows.sort()
    with open(out / "associations.tsv", "w") as f:
        f.write("\t".join(KEEP) + "\n")
        for r in arows:
            f.write("\t".join(x.replace("\t", " ") for x in r) + "\n")
    print(f"associations: {len(arows)}")


if __name__ == "__main__":
    main()
