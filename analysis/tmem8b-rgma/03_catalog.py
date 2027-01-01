"""GWAS Catalog associations at the TMEM8B locus for RGMA, RGMB, and hemojuvelin in every cohort.

Streams the bulk association table (December 8, 2026 release), keeps every association on chromosome 9 between
35,588,033 and 36,088,033 (GRCh38; rs1885372 +/- 250 kb), and writes the rows below. Rows without a catalog position
whose SNPS field is a chromosome:position label (such as chr9:35870004) are placed by that label, as submitted; a build
difference of a few bases does not matter for a 250 kb window.
  results/catalog_window_rows.tsv   every association in the window (all traits)
  results/catalog_rgm_rows.tsv      the strongest row per study for RGMA, RGMB, and hemojuvelin levels (ratio traits
                                    excluded), with the lead's LD with rs1885372 in 1000 Genomes GBR (Ensembl REST)"""
import csv
import io
import json
import re
import sys
import zipfile

import pandas as pd

sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, REPO  # noqa: E402

A = REPO / "analysis/tmem8b-rgma"
DL = DATA / "tmem8b-rgma/dl"
RES = A / "results"
CHROM, LO, HI = "9", 35_588_033, 36_088_033
ZIP = DL / "gwascat/gwas-catalog-associations_ontology-annotated-full.zip"
LABEL = re.compile(r"chr(\w+):(\d+)")
KEEP = ["PUBMEDID", "FIRST AUTHOR", "DATE", "STUDY ACCESSION", "DISEASE/TRAIT", "MAPPED_TRAIT", "INITIAL SAMPLE SIZE",
        "CHR_ID", "CHR_POS", "SNPS", "STRONGEST SNP-RISK ALLELE", "RISK ALLELE FREQUENCY", "P-VALUE", "PVALUE_MLOG",
        "OR or BETA", "95% CI (TEXT)", "MAPPED_GENE", "PLATFORM [SNPS PASSING QC]"]


def main():
    RES.mkdir(exist_ok=True)
    with zipfile.ZipFile(ZIP) as z:
        name = [n for n in z.namelist() if n.endswith(".tsv")]
        if len(name) != 1:
            raise SystemExit(f"expected one TSV in {ZIP}, found {name}")
        rows = []
        with z.open(name[0]) as fh:
            rd = csv.DictReader(io.TextIOWrapper(fh, encoding="utf-8", errors="replace"), delimiter="\t")
            n_label = 0
            for r in rd:
                chrom, pos = r["CHR_ID"], r["CHR_POS"]
                if not pos.isdigit():
                    m = LABEL.fullmatch(r["SNPS"].strip())
                    if m is None:
                        continue
                    chrom, pos = m.group(1), m.group(2)
                    placed = True
                else:
                    placed = False
                if chrom != CHROM or not LO <= int(pos) <= HI:
                    continue
                n_label += placed
                rows.append(dict({k: r.get(k, "") for k in KEEP}, pos=int(pos),
                                 position_source="SNPS label" if placed else "catalog"))
    if not rows:
        raise SystemExit("no catalog rows in the window")
    print(f"rows placed by their SNPS chromosome:position label: {n_label}")
    df = pd.DataFrame(rows)
    df["p"] = pd.to_numeric(df["P-VALUE"], errors="coerce")
    df = df.sort_values(["STUDY ACCESSION", "pos", "SNPS"]).reset_index(drop=True)
    df.to_csv(RES / "catalog_window_rows.tsv", sep="\t", index=False)
    print(f"catalog rows in chr{CHROM}:{LO}-{HI}: {len(df)}")

    t = df["DISEASE/TRAIT"].str.lower()
    prot = pd.Series("", index=df.index)
    prot[t.str.contains(r"\brgma\b|repulsive guidance molecule a\b|repulsive guidance molecule bmp co-receptor a",
                        regex=True)] = "RGMA"
    prot[t.str.contains(r"\brgmb\b|repulsive guidance molecule b\b|bmp co-receptor b", regex=True)] = "RGMB"
    prot[t.str.contains(r"hemojuvelin|\bhjv\b|\bhfe2\b", regex=True)] = "HJV"
    ratio = t.str.contains("ratio")           # protein-to-protein ratio traits (Suhre et al. 2024) are not levels
    sub = df[(prot != "") & ~ratio].copy()
    sub["protein"] = prot[sub.index]
    best = sub.sort_values("p").groupby(["protein", "STUDY ACCESSION"]).head(1).copy()
    best["lead_rsid"] = best.SNPS.str.split(";").str[0].str.strip()

    def ld(rsid):
        if rsid == "rs1885372":
            return 1.0
        f = DL / f"ensembl/ld_rs1885372_{rsid}_GBR.json"
        if not f.exists():
            return float("nan")
        d = json.load(open(f))
        return float(d[0]["r2"]) if d else float("nan")

    best["r2_rs1885372_GBR"] = best.lead_rsid.map(ld)
    best = best.sort_values(["protein", "p"])
    best[["protein", "PUBMEDID", "FIRST AUTHOR", "DATE", "STUDY ACCESSION", "DISEASE/TRAIT", "INITIAL SAMPLE SIZE",
          "lead_rsid", "pos", "position_source", "STRONGEST SNP-RISK ALLELE", "P-VALUE", "PVALUE_MLOG", "OR or BETA",
          "95% CI (TEXT)", "r2_rs1885372_GBR"]].to_csv(RES / "catalog_rgm_rows.tsv", sep="\t", index=False)
    print(best[["protein", "FIRST AUTHOR", "STUDY ACCESSION", "INITIAL SAMPLE SIZE", "lead_rsid", "P-VALUE",
                "95% CI (TEXT)", "r2_rs1885372_GBR"]].to_string(index=False))


if __name__ == "__main__":
    main()
