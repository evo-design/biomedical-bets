"""GWAS Catalog associations near PIGC, for the alpha2delta and CD14 rows of other cohorts.

Streams the bulk association table (December 8, 2026 release) and keeps every association on chromosome 1 within
250 kb of rs1063412 (chr1:172,441,827, GRCh38). Rows without a mapped position whose variant is given as chr1:<pos>
are placed by that position. From these it writes:
  results/catalog_window_rows.tsv   every association in the window (all traits)
  results/catalog_a2d.tsv           the strongest alpha2delta-1 (CACNA2D1) or alpha2delta-3 (CACNA2D3) row of each study,
                                    with the lead's LD with rs1063412 in 1000 Genomes GBR (Ensembl REST) where available
  results/catalog_cd14.tsv          the strongest CD14 row of each study outside UK Biobank, with the same LD
UK Biobank Olink studies are left out of both tables."""
import json
import sys
import zipfile

import pandas as pd

sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, REPO  # noqa: E402

A = REPO / "analysis/pigc-gpi-proteins"
DL = DATA / "pigc-gpi-proteins/dl"
RES = A / "results"
POS = 172_441_827
LO, HI = POS - 250_000, POS + 250_000
COLS = ["PUBMEDID", "FIRST AUTHOR", "DATE", "DISEASE/TRAIT", "INITIAL SAMPLE SIZE", "CHR_ID", "CHR_POS", "SNPS",
        "STRONGEST SNP-RISK ALLELE", "P-VALUE", "PVALUE_MLOG", "OR or BETA", "95% CI (TEXT)", "STUDY ACCESSION",
        "MAPPED_GENE"]
# UK Biobank Olink studies (the reanalysis of Loya et al., Sun et al. 2023, the rare-variant study of Dhindsa et al. 2023,
# and the meta-analysis of Koprulu et al. 2026, which includes UK Biobank)
UKB = {"39789286", "37794186", "37794183", "42097137"}


def ld(rs):
    f = DL / f"ensembl/ld_rs1063412_{rs}_GBR.json"
    if rs == "rs1063412":
        return 1.0
    if not f.exists():
        return float("nan")
    d = json.loads(f.read_text())
    return float(d[0]["r2"]) if d else float("nan")


def main():
    z = zipfile.ZipFile(DL / "gwascat/gwas-catalog-associations_ontology-annotated-full.zip")
    name = [n for n in z.namelist() if n.endswith(".tsv")]
    if len(name) != 1:
        raise SystemExit(f"expected one table in the association archive, found {name}")
    df = pd.read_csv(z.open(name[0]), sep="\t", dtype=str, usecols=COLS)
    snp_pos = df.SNPS.str.extract(r"^chr(\w+):(\d+)$")
    df["chrom"] = df.CHR_ID.fillna(snp_pos[0])
    df["pos"] = pd.to_numeric(df.CHR_POS, errors="coerce").fillna(pd.to_numeric(snp_pos[1], errors="coerce"))
    w = df[(df.chrom == "1") & df.pos.between(LO, HI)].copy()
    w["P"] = pd.to_numeric(w["P-VALUE"], errors="coerce")
    w["PVALUE_MLOG"] = pd.to_numeric(w["PVALUE_MLOG"], errors="coerce")
    w = w.sort_values(["DISEASE/TRAIT", "P"]).reset_index(drop=True)
    w.to_csv(RES / "catalog_window_rows.tsv", sep="\t", index=False)
    print(f"catalog rows in window: {len(w)}")

    def strongest(mask, label):
        s = w[mask & ~w.PUBMEDID.isin(UKB)].sort_values(["P", "STUDY ACCESSION"])
        s = s.groupby("STUDY ACCESSION", as_index=False).head(1).copy()
        s["lead_rsid"] = s["STRONGEST SNP-RISK ALLELE"].str.split("-").str[0]
        s["r2_rs1063412_GBR"] = s.lead_rsid.map(lambda r: ld(r) if r.startswith("rs") else float("nan"))
        s["distance_bp"] = (s.pos - POS).astype(int)
        s.insert(0, "protein", label(s))
        return s.sort_values("P")

    a2d = strongest(w["DISEASE/TRAIT"].str.contains(r"CACNA2D[13]|alpha-2/delta-[13]", regex=True),
                    lambda s: s["DISEASE/TRAIT"].str.contains(r"CACNA2D1|alpha-2/delta-1", regex=True).map(
                        {True: "CACNA2D1", False: "CACNA2D3"}))
    a2d.to_csv(RES / "catalog_a2d.tsv", sep="\t", index=False)
    cd14 = strongest(w["DISEASE/TRAIT"].str.contains(r"CD14|Monocyte differentiation antigen", regex=True),
                     lambda s: ["CD14"] * len(s))
    cd14.to_csv(RES / "catalog_cd14.tsv", sep="\t", index=False)
    show = ["protein", "FIRST AUTHOR", "PUBMEDID", "INITIAL SAMPLE SIZE", "lead_rsid", "distance_bp", "P-VALUE",
            "OR or BETA", "95% CI (TEXT)", "r2_rs1063412_GBR"]
    print(a2d[show].to_string(index=False))
    print(cd14[show].to_string(index=False))


if __name__ == "__main__":
    main()
