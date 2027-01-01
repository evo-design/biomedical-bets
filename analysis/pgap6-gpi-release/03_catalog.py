"""GWAS Catalog associations near PGAP6, for the independent-cohort rows of the contactin-1 and NCAM2 signal.

Streams the bulk association table (December 8, 2026 release) and keeps every association on chromosome 16 between
250,000 and 520,000 (GRCh38). From these it writes:
  results/catalog_window_rows.tsv   every association in the window (all traits)
  results/catalog_replication.tsv   the strongest row for contactin-1 (CNTN1) and NCAM2 levels in each study that does
                                    not include UK Biobank (the Olink reanalysis, PubMed 39789286; the Olink
                                    meta-analysis of Koprulu et al. 2026, PubMed 42097137) and is not a protein ratio
                                    (Suhre et al. 2024), with the lead's LD with rs2071916 in 1000 Genomes GBR and YRI
                                    (Ensembl REST)"""
import csv
import io
import json
import sys
import zipfile

import pandas as pd

sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, REPO  # noqa: E402

A = REPO / "analysis/pgap6-gpi-release"
DL = DATA / "pgap6-gpi-release/dl"
RES = A / "results"
CHROM, LO, HI = "16", 250_000, 520_000
ZIP = DL / "gwascat/gwas-catalog-associations_ontology-annotated-full.zip"
KEEP = ["PUBMEDID", "FIRST AUTHOR", "DATE", "STUDY ACCESSION", "DISEASE/TRAIT", "MAPPED_TRAIT", "INITIAL SAMPLE SIZE",
        "CHR_ID", "CHR_POS", "SNPS", "STRONGEST SNP-RISK ALLELE", "RISK ALLELE FREQUENCY", "P-VALUE", "PVALUE_MLOG",
        "OR or BETA", "95% CI (TEXT)", "MAPPED_GENE", "PLATFORM [SNPS PASSING QC]"]


def main():
    with zipfile.ZipFile(ZIP) as z:
        name = [n for n in z.namelist() if n.endswith(".tsv")]
        if len(name) != 1:
            raise SystemExit(f"expected one TSV in {ZIP}, found {name}")
        rows = []
        with z.open(name[0]) as fh:
            rd = csv.DictReader(io.TextIOWrapper(fh, encoding="utf-8", errors="replace"), delimiter="\t")
            for r in rd:
                if r["CHR_ID"] != CHROM:
                    continue
                try:
                    pos = int(r["CHR_POS"])
                except ValueError:
                    continue
                if LO <= pos <= HI:
                    rows.append({k: r.get(k, "") for k in KEEP})
    if not rows:
        raise SystemExit("no catalog rows in the window")
    df = pd.DataFrame(rows)
    df["pos"] = df.CHR_POS.astype(int)
    df["p"] = pd.to_numeric(df["P-VALUE"], errors="coerce")
    df = df.sort_values(["STUDY ACCESSION", "pos", "SNPS"]).reset_index(drop=True)
    df.to_csv(RES / "catalog_window_rows.tsv", sep="\t", index=False)
    print(f"catalog rows in chr16:{LO}-{HI}: {len(df)}")

    trait = df["DISEASE/TRAIT"].str.lower()
    is_cntn1 = trait.str.contains("contactin-1|contactin 1|cntn1", regex=True)
    is_ncam2 = trait.str.contains("ncam2|neural cell adhesion molecule 2", regex=True)
    ratio = trait.str.contains("ratio")
    with_ukb = df.PUBMEDID.isin(["39789286", "42097137"])
    sub = df[(is_cntn1 | is_ncam2) & ~ratio & ~with_ukb].copy()
    sub["protein"] = ["CNTN1" if c else "NCAM2" for c in is_cntn1[sub.index]]
    best = sub.sort_values("p").groupby(["protein", "STUDY ACCESSION"]).head(1)
    best["lead_rsid"] = best.SNPS.str.split(";").str[0].str.strip()

    def ld(rsid, pop):
        f = DL / f"ensembl/ld_rs2071916_{rsid}_{pop}.json"
        if rsid == "rs2071916":
            return 1.0
        if not f.exists():
            raise SystemExit(f"no Ensembl LD file for lead {rsid} ({pop}): add it to fetch_data.sh step 7")
        d = json.load(open(f))
        return float(d[0]["r2"]) if d else float("nan")

    best["r2_rs2071916_GBR"] = best.lead_rsid.map(lambda r: ld(r, "GBR"))
    best["r2_rs2071916_YRI"] = best.lead_rsid.map(lambda r: ld(r, "YRI"))
    best = best.sort_values(["protein", "p"])
    best[["protein", "PUBMEDID", "FIRST AUTHOR", "DATE", "STUDY ACCESSION", "DISEASE/TRAIT", "INITIAL SAMPLE SIZE",
          "lead_rsid", "STRONGEST SNP-RISK ALLELE", "P-VALUE", "PVALUE_MLOG", "OR or BETA", "95% CI (TEXT)",
          "r2_rs2071916_GBR", "r2_rs2071916_YRI"]].to_csv(RES / "catalog_replication.tsv", sep="\t", index=False)
    print(best[["protein", "FIRST AUTHOR", "lead_rsid", "P-VALUE", "r2_rs2071916_GBR", "r2_rs2071916_YRI"]].to_string(index=False))


if __name__ == "__main__":
    main()
